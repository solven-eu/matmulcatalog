package eu.solven.matmul;

import java.util.function.IntUnaryOperator;

/**
 * The columns of one factor under construction, kept EXACT (issue #73): what a composition
 * operator (Kronecker product, concat, projection, recombination) fills, column by column, before
 * {@link #build()} packs a {@link SparseFactorMatrix}.
 *
 * <p>A column comes either as integer numerators over its own {@code long} denominator
 * ({@link #scaled}: the fast path, no object per entry) or as {@link Rational}s ({@link #exact}:
 * the big-denominator path). {@link #build()} brings every column to one shared denominator; on
 * {@code long} overflow it falls back to {@link Rational}s, never to a rounded value.</p>
 */
public final class ExactColumnsBuilder {

	private final int rows;
	private final int[][] colRows;
	private final long[][] colNums;
	private final long[] colDen;
	private final Rational[][] colExact;
	private boolean anyExact;

	public ExactColumnsBuilder(int rows, int cols) {
		this.rows = rows;
		this.colRows = new int[cols][];
		this.colNums = new long[cols][];
		this.colDen = new long[cols];
		this.colExact = new Rational[cols][];
	}

	/** Column {@code col} = {@code nums[i] / den} at {@code rows[i]}. */
	public void scaled(int col, int[] rows, long[] nums, long den) {
		colRows[col] = rows;
		colNums[col] = nums;
		colDen[col] = den;
	}

	/** Column {@code col} = {@code vals[i]} at {@code rows[i]}. */
	public void exact(int col, int[] rows, Rational[] vals) {
		colRows[col] = rows;
		colExact[col] = vals;
		anyExact = true;
	}

	/**
	 * Column {@code col} = column {@code srcCol} of {@code src}, each row re-indexed through
	 * {@code reindex}; a row mapped to a negative index is dropped.
	 */
	public void copy(int col, FactorMatrix src, int srcCol, IntUnaryOperator reindex) {
		if (src instanceof SparseFactorMatrix s && !s.isBig()) {
			int[] r = s.columnRows(srcCol);
			long[] v = s.columnNumerators(srcCol);
			int w = 0;
			for (int i = 0; i < r.length; i++) {
				int to = reindex.applyAsInt(r[i]);
				if (to < 0) continue;
				r[w] = to;
				v[w] = v[i];
				w++;
			}
			scaled(col, java.util.Arrays.copyOf(r, w), java.util.Arrays.copyOf(v, w), s.smallDenominator());
			return;
		}
		java.util.List<Integer> r = new java.util.ArrayList<>();
		java.util.List<Rational> v = new java.util.ArrayList<>();
		forEachExact(src, srcCol, (row, q) -> {
			int to = reindex.applyAsInt(row);
			if (to >= 0) {
				r.add(to);
				v.add(q);
			}
		});
		exact(col, r.stream().mapToInt(Integer::intValue).toArray(), v.toArray(new Rational[0]));
	}

	/** Exact non-zeros of any factor's column ({@link Rational#ofDouble} for a non-exact implementation). */
	public static void forEachExact(FactorMatrix f, int col, SparseFactorMatrix.ExactConsumer consumer) {
		if (f instanceof SparseFactorMatrix s) {
			s.forEachExactInColumn(col, consumer);
		} else {
			f.forEachInColumn(col, (row, val) -> {
				if (val != 0.0) consumer.accept(row, Rational.ofDouble(val));
			});
		}
	}

	/**
	 * A factor's non-zeros grouped by column, rows ascending, EXACT: {@code nums[c][i] / den} for
	 * a small-layout {@link SparseFactorMatrix} ({@code vals == null}), else {@code vals[c][i]}
	 * ({@code nums == null}).
	 */
	public record Snapshot(int[][] rows, long[][] nums, long den, Rational[][] vals) {
		public boolean scaled() {
			return nums != null;
		}

		public Rational value(int col, int i) {
			return nums != null ? Rational.of(nums[col][i], den) : vals[col][i];
		}
	}

	public static Snapshot snapshot(FactorMatrix f) {
		int cols = f.cols();
		int[][] rows = new int[cols][];
		if (f instanceof SparseFactorMatrix s && !s.isBig()) {
			long[][] nums = new long[cols][];
			for (int c = 0; c < cols; c++) {
				rows[c] = s.columnRows(c);
				nums[c] = s.columnNumerators(c);
			}
			return new Snapshot(rows, nums, s.smallDenominator(), null);
		}
		Rational[][] vals = new Rational[cols][];
		for (int c = 0; c < cols; c++) {
			java.util.List<Integer> r = new java.util.ArrayList<>();
			java.util.List<Rational> v = new java.util.ArrayList<>();
			forEachExact(f, c, (row, q) -> {
				r.add(row);
				v.add(q);
			});
			rows[c] = r.stream().mapToInt(Integer::intValue).toArray();
			vals[c] = v.toArray(new Rational[0]);
		}
		return new Snapshot(rows, null, 0L, vals);
	}

	/** {@code a·b} when it fits a positive {@code long}, else {@code 0}. */
	public static long denominatorProduct(long a, long b) {
		return Math.multiplyHigh(a, b) == 0L && a * b > 0L ? a * b : 0L;
	}

	/** Has column {@code col} been set (possibly to an empty column)? */
	public boolean isSet(int col) {
		return colRows[col] != null;
	}

	public SparseFactorMatrix build() {
		int cols = colRows.length;
		if (!anyExact) {
			SparseFactorMatrix fast = buildScaled(cols);
			if (fast != null) return fast;
		}
		int[][] rs = new int[cols][];
		Rational[][] vs = new Rational[cols][];
		for (int c = 0; c < cols; c++) {
			if (colRows[c] == null) {
				rs[c] = new int[0];
				vs[c] = new Rational[0];
			} else if (colExact[c] != null) {
				rs[c] = colRows[c];
				vs[c] = colExact[c];
			} else {
				rs[c] = colRows[c];
				vs[c] = new Rational[colNums[c].length];
				for (int i = 0; i < vs[c].length; i++) vs[c][i] = Rational.of(colNums[c][i], colDen[c]);
			}
		}
		return SparseFactorMatrix.fromExactColumns(rows, rs, vs);
	}

	/** All columns scaled: one shared {@code long} denominator, or {@code null} on overflow. */
	private SparseFactorMatrix buildScaled(int cols) {
		try {
			long lcm = 1L;
			for (int c = 0; c < cols; c++) {
				if (colRows[c] == null) continue;
				long d = colDen[c];
				if (lcm % d != 0L) lcm = Math.multiplyExact(lcm / gcd(lcm, d), d);
			}
			int[][] rs = new int[cols][];
			long[][] ns = new long[cols][];
			for (int c = 0; c < cols; c++) {
				if (colRows[c] == null) {
					rs[c] = new int[0];
					ns[c] = new long[0];
					continue;
				}
				rs[c] = colRows[c];
				long by = lcm / colDen[c];
				if (by == 1L) {
					ns[c] = colNums[c];
				} else {
					ns[c] = new long[colNums[c].length];
					for (int i = 0; i < ns[c].length; i++) ns[c][i] = Math.multiplyExact(colNums[c][i], by);
				}
			}
			return SparseFactorMatrix.fromScaledColumns(rows, rs, ns, lcm);
		} catch (ArithmeticException overflow) {
			return null;
		}
	}

	private static long gcd(long a, long b) {
		while (b != 0L) {
			long t = a % b;
			a = b;
			b = t;
		}
		return Math.abs(a);
	}
}
