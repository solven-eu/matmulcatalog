package eu.solven.matmul;

import java.math.BigInteger;

/**
 * Column-major (CSC) sparse {@link FactorMatrix} with <b>exact rational</b> coefficients.
 *
 * <p>Storage: one {@code colPtr[cols+1]} and one {@code rowIdx[nnz]} for the whole matrix (not an
 * array per column: the 2026-12-21 sweep heap dump held 15 M per-column arrays), and the values as
 * integer numerators over ONE shared denominator — {@code int[]} numerators and a {@code long}
 * denominator in the common case, {@code BigInteger}s when a value does not fit (issue #73's
 * 100-digit denominators). The representation is canonical: the denominator is the lcm of the
 * entries' reduced denominators, so numerators and denominator are coprime, and two equal matrices
 * store equal arrays.</p>
 *
 * <p>No {@code double} is stored. The {@code double} accessors of {@link FactorMatrix} are computed
 * on demand ({@code num/den}), exact for integers and dyadic fractions; exact consumers (content
 * hash, writer, exact verifier) read {@link #exact}. A {@code double} given to the builders is read
 * with {@link Rational#ofDouble} (the catalog's historical semantics: a rounded ⅓ is ⅓).</p>
 *
 * <p>Immutable.</p>
 */
public final class SparseFactorMatrix implements FactorMatrix {

	private final int rows;
	private final int cols;
	private final int[] colPtr; // column c spans [colPtr[c], colPtr[c+1])
	private final int[] rowIdx; // ascending within a column
	// Exactly one of the two value layouts is set.
	private final int[] inum; // small: numerators
	private final long lden; // small: shared denominator (≥ 1)
	private final BigInteger[] bnum; // big: numerators
	private final BigInteger bden; // big: shared denominator

	private SparseFactorMatrix(int rows, int cols, int[] colPtr, int[] rowIdx, int[] inum, long lden, BigInteger[] bnum,
			BigInteger bden) {
		this(rows, cols, colPtr, rowIdx, inum, lden, bnum, bden, false);
	}

	/**
	 * {@code alreadyShared}: {@code bnum} is a rearrangement of another matrix's numerators, which
	 * {@link #shareEqualValues} already deduplicated, so hashing them again finds nothing to share. A row
	 * permutation ({@link #mapRows}: every orientation and transpose) re-hashed every numerator: 8% of a
	 * 49..56 Q materialize sweep (JFR, 2027-01-02).
	 */
	private SparseFactorMatrix(int rows, int cols, int[] colPtr, int[] rowIdx, int[] inum, long lden, BigInteger[] bnum,
			BigInteger bden, boolean alreadyShared) {
		this.rows = rows;
		this.cols = cols;
		this.colPtr = colPtr;
		this.rowIdx = rowIdx;
		this.inum = inum;
		this.lden = lden;
		this.bnum = bnum == null ? null : alreadyShared ? bnum : shareEqualValues(bnum);
		this.bden = bden;
	}

	/**
	 * {@code nums} with equal values sharing one instance (in place; BigInteger is immutable). A big-layout
	 * factor holds one numerator per non-zero, but few distinct ones (a rational scheme's values scaled to one
	 * denominator): a 33..40 Q sweep held 115 M BigIntegers, 9.6 GB, for a few thousand distinct values, and
	 * its heavy shapes ran out of a 10 GB heap (2027-01-01). Shared, a non-zero costs its 8-byte reference.
	 */
	private static BigInteger[] shareEqualValues(BigInteger[] nums) {
		java.util.HashMap<BigInteger, BigInteger> seen = new java.util.HashMap<>();
		for (int i = 0; i < nums.length; i++) {
			BigInteger v = nums[i];
			BigInteger first = seen.putIfAbsent(v, v);
			if (first != null) nums[i] = first;
		}
		return nums;
	}

	// ── builders ─────────────────────────────────────────────────────────────────────

	/** Compress a dense {@code [rows][cols]} matrix (values read with {@link Rational#ofDouble}). */
	public static SparseFactorMatrix fromDense(double[][] dense) {
		int rows = dense.length;
		int cols = rows == 0 ? 0 : dense[0].length;
		SparseFactorMatrix fast = integralFromDense(dense, rows, cols);
		if (fast != null) return fast;
		int[][] colRows = new int[cols][];
		Rational[][] colVals = new Rational[cols][];
		int[] tmpIdx = new int[rows];
		Rational[] tmpVal = new Rational[rows];
		for (int col = 0; col < cols; col++) {
			int c = 0;
			for (int row = 0; row < rows; row++) {
				double v = dense[row][col];
				if (v != 0.0) {
					Rational q = Rational.ofDouble(v);
					if (q.isZero()) continue;
					tmpIdx[c] = row;
					tmpVal[c] = q;
					c++;
				}
			}
			colRows[col] = java.util.Arrays.copyOf(tmpIdx, c);
			colVals[col] = java.util.Arrays.copyOf(tmpVal, c);
		}
		return fromExactColumns(rows, colRows, colVals);
	}

	/** Compress a dense {@code [rows][cols]} grid of exact values ({@code null} = 0). */
	public static SparseFactorMatrix fromExactDense(Rational[][] dense, int cols) {
		int rows = dense.length;
		int[][] colRows = new int[cols][];
		Rational[][] colVals = new Rational[cols][];
		int[] tmpIdx = new int[rows];
		Rational[] tmpVal = new Rational[rows];
		for (int col = 0; col < cols; col++) {
			int c = 0;
			for (int row = 0; row < rows; row++) {
				Rational q = dense[row][col];
				if (q != null && !q.isZero()) {
					tmpIdx[c] = row;
					tmpVal[c] = q;
					c++;
				}
			}
			colRows[col] = java.util.Arrays.copyOf(tmpIdx, c);
			colVals[col] = java.util.Arrays.copyOf(tmpVal, c);
		}
		return fromExactColumns(rows, colRows, colVals);
	}

	/**
	 * Build from per-column COO arrays of {@code double}s (values read with {@link Rational#ofDouble}).
	 * Columns may be unsorted (the Kronecker builder's composite rows are not monotone).
	 */
	public static SparseFactorMatrix fromColumns(int rows, int[][] colRows, double[][] colVals) {
		int cols = colRows.length;
		SparseFactorMatrix fast = integralFromColumns(rows, colRows, colVals);
		if (fast != null) return fast;
		Rational[][] q = new Rational[cols][];
		for (int c = 0; c < cols; c++) {
			double[] rv = colVals[c];
			Rational[] qc = new Rational[colRows[c].length];
			for (int i = 0; i < qc.length; i++) qc[i] = Rational.ofDouble(rv[i]);
			q[c] = qc;
		}
		return fromExactColumns(rows, colRows, q);
	}

	/**
	 * Build from per-column COO arrays of exact values; columns may be unsorted, zero entries are
	 * dropped. A row may not appear twice in one column.
	 */
	public static SparseFactorMatrix fromExactColumns(int rows, int[][] colRows, Rational[][] colVals) {
		int cols = colRows.length;
		int[] colPtr = new int[cols + 1];
		int nnz = 0;
		for (int c = 0; c < cols; c++) {
			for (Rational q : colVals[c]) if (!q.isZero()) nnz++;
			colPtr[c + 1] = nnz;
		}
		int[] rowIdx = new int[nnz];
		Rational[] vals = new Rational[nnz];
		BigInteger lcm = BigInteger.ONE;
		for (int c = 0; c < cols; c++) {
			int[] ri = colRows[c];
			Rational[] rv = colVals[c];
			int at = colPtr[c];
			int start = at;
			for (int i = 0; i < ri.length; i++) {
				if (rv[i].isZero()) continue;
				// insertion into [start, at) keeping rows ascending (columns are short)
				int j = at - 1;
				while (j >= start && rowIdx[j] > ri[i]) {
					rowIdx[j + 1] = rowIdx[j];
					vals[j + 1] = vals[j];
					j--;
				}
				if (j >= start && rowIdx[j] == ri[i]) {
					throw new IllegalArgumentException("row " + ri[i] + " twice in column " + c);
				}
				rowIdx[j + 1] = ri[i];
				vals[j + 1] = rv[i];
				at++;
				BigInteger d = rv[i].den();
				if (!d.equals(BigInteger.ONE) && lcm.mod(d).signum() != 0) {
					lcm = lcm.divide(lcm.gcd(d)).multiply(d);
				}
			}
		}
		return pack(rows, cols, colPtr, rowIdx, vals, lcm);
	}

	/**
	 * Build from columns of integer numerators over ONE shared denominator: value
	 * {@code colNums[c][i] / den}. Rows need not be sorted; zeros are dropped; a row may not
	 * appear twice in one column. The result is reduced to the canonical layout (the smallest
	 * shared denominator), so it equals what {@link #fromExactColumns} builds from the same
	 * values. This is the composition operators' path: no {@link Rational} per entry.
	 */
	public static SparseFactorMatrix fromScaledColumns(int rows, int[][] colRows, long[][] colNums, long den) {
		if (den <= 0) throw new IllegalArgumentException("denominator must be positive: " + den);
		int cols = colRows.length;
		int[] colPtr = new int[cols + 1];
		int nnz = 0;
		for (int c = 0; c < cols; c++) {
			for (long v : colNums[c]) if (v != 0L) nnz++;
			colPtr[c + 1] = nnz;
		}
		int[] rowIdx = new int[nnz];
		long[] num = new long[nnz];
		long g = den;
		for (int c = 0; c < cols; c++) {
			int[] ri = colRows[c];
			long[] rv = colNums[c];
			int start = colPtr[c], at = start;
			for (int i = 0; i < ri.length; i++) {
				if (rv[i] == 0L) continue;
				int j = at - 1;
				while (j >= start && rowIdx[j] > ri[i]) {
					rowIdx[j + 1] = rowIdx[j];
					num[j + 1] = num[j];
					j--;
				}
				if (j >= start && rowIdx[j] == ri[i]) {
					throw new IllegalArgumentException("row " + ri[i] + " twice in column " + c);
				}
				rowIdx[j + 1] = ri[i];
				num[j + 1] = rv[i];
				at++;
				if (g != 1L) g = gcd(g, Math.abs(rv[i]));
			}
		}
		long d = den / g;
		boolean fits = true;
		for (int i = 0; i < nnz; i++) {
			num[i] /= g;
			if (num[i] < Integer.MIN_VALUE || num[i] > Integer.MAX_VALUE) fits = false;
		}
		if (fits && d < (1L << 62)) {
			int[] in = new int[nnz];
			for (int i = 0; i < nnz; i++) in[i] = (int) num[i];
			return new SparseFactorMatrix(rows, cols, colPtr, rowIdx, in, d, null, null);
		}
		BigInteger[] bn = new BigInteger[nnz];
		for (int i = 0; i < nnz; i++) bn[i] = BigInteger.valueOf(num[i]);
		return new SparseFactorMatrix(rows, cols, colPtr, rowIdx, null, 0L, bn, BigInteger.valueOf(d));
	}

	private static long gcd(long a, long b) {
		while (b != 0L) {
			long t = a % b;
			a = b;
			b = t;
		}
		return a;
	}

	/** Rows of column {@code col}'s non-zeros, ascending (a copy). */
	public int[] columnRows(int col) {
		return java.util.Arrays.copyOfRange(rowIdx, colPtr[col], colPtr[col + 1]);
	}

	/**
	 * Numerators of column {@code col} over {@link #smallDenominator()} (a copy), rows as in
	 * {@link #columnRows}. Small layout only: check {@link #isBig()} first.
	 */
	public long[] columnNumerators(int col) {
		if (inum == null) throw new IllegalStateException("big layout: use forEachExactInColumn");
		long[] out = new long[colPtr[col + 1] - colPtr[col]];
		for (int i = 0; i < out.length; i++) out[i] = inum[colPtr[col] + i];
		return out;
	}

	/** The shared denominator of the small layout. Small layout only: check {@link #isBig()} first. */
	public long smallDenominator() {
		if (inum == null) throw new IllegalStateException("big layout: use denominator()");
		return lden;
	}

	/** The {@code double} is exactly an {@code int}-range integer (the Z/ZT fast path; no Rational). */
	private static boolean isSmallInt(double v) {
		return v == Math.rint(v) && v >= Integer.MIN_VALUE && v <= Integer.MAX_VALUE;
	}

	/** Integer fast path of {@link #fromDense}: null as soon as one value is not a small integer. */
	private static SparseFactorMatrix integralFromDense(double[][] dense, int rows, int cols) {
		int nnz = 0;
		for (double[] row : dense) {
			for (double v : row) {
				if (v == 0.0) continue;
				if (!isSmallInt(v)) return null;
				nnz++;
			}
		}
		int[] colPtr = new int[cols + 1];
		int[] rowIdx = new int[nnz];
		int[] num = new int[nnz];
		int at = 0;
		for (int col = 0; col < cols; col++) {
			for (int row = 0; row < rows; row++) {
				double v = dense[row][col];
				if (v != 0.0) {
					rowIdx[at] = row;
					num[at++] = (int) v;
				}
			}
			colPtr[col + 1] = at;
		}
		return new SparseFactorMatrix(rows, cols, colPtr, rowIdx, num, 1L, null, null);
	}

	/** Integer fast path of {@link #fromColumns}: null as soon as one value is not a small integer. */
	private static SparseFactorMatrix integralFromColumns(int rows, int[][] colRows, double[][] colVals) {
		int cols = colRows.length;
		int[] colPtr = new int[cols + 1];
		int nnz = 0;
		for (int c = 0; c < cols; c++) {
			for (double v : colVals[c]) {
				if (v == 0.0) continue;
				if (!isSmallInt(v)) return null;
				nnz++;
			}
			colPtr[c + 1] = nnz;
		}
		int[] rowIdx = new int[nnz];
		int[] num = new int[nnz];
		for (int c = 0; c < cols; c++) {
			int[] ri = colRows[c];
			double[] rv = colVals[c];
			int start = colPtr[c], at = start;
			for (int i = 0; i < ri.length; i++) {
				if (rv[i] == 0.0) continue;
				int j = at - 1;
				while (j >= start && rowIdx[j] > ri[i]) {
					rowIdx[j + 1] = rowIdx[j];
					num[j + 1] = num[j];
					j--;
				}
				if (j >= start && rowIdx[j] == ri[i]) throw new IllegalArgumentException("row " + ri[i] + " twice in column " + c);
				rowIdx[j + 1] = ri[i];
				num[j + 1] = (int) rv[i];
				at++;
			}
		}
		return new SparseFactorMatrix(rows, cols, colPtr, rowIdx, num, 1L, null, null);
	}

	/** Scale every value to the shared denominator {@code lcm} and pick the small or big layout. */
	private static SparseFactorMatrix pack(int rows, int cols, int[] colPtr, int[] rowIdx, Rational[] vals,
			BigInteger lcm) {
		int nnz = vals.length;
		BigInteger[] nums = new BigInteger[nnz];
		boolean small = lcm.bitLength() < 63;
		// Shared as they are built, not only in the constructor: the transient array held one instance per
		// non-zero until then (see shareEqualValues).
		java.util.HashMap<BigInteger, BigInteger> shared = new java.util.HashMap<>();
		for (int i = 0; i < nnz; i++) {
			BigInteger nv = vals[i].num().multiply(lcm.divide(vals[i].den()));
			BigInteger first = shared.putIfAbsent(nv, nv);
			if (first != null) nv = first;
			nums[i] = nv;
			if (small && nv.bitLength() >= 32) small = false;
		}
		if (small) {
			int[] in = new int[nnz];
			for (int i = 0; i < nnz; i++) in[i] = nums[i].intValue();
			return new SparseFactorMatrix(rows, cols, colPtr, rowIdx, in, lcm.longValue(), null, null);
		}
		// Shared above: the constructor need not hash them a second time.
		return new SparseFactorMatrix(rows, cols, colPtr, rowIdx, null, 0L, nums, lcm, true);
	}

	// ── exact reads ──────────────────────────────────────────────────────────────────

	/**
	 * Approximate retained heap of this matrix, for cache weighers: the small layout is two {@code int}s per
	 * non-zero; the big layout holds one {@link BigInteger} per non-zero (object header, fields and its
	 * {@code int[]} magnitude: ~56 bytes plus the digits), which a flat per-non-zero estimate undercounts
	 * ~6× (a dense rational pin decoded into the parse cache, 2026-12-31).
	 */
	public long estimatedBytes() {
		long base = 4L * rowIdx.length + 4L * colPtr.length + 48;
		if (inum != null) return base + 4L * inum.length;
		// Equal values share one instance (shareEqualValues): count each distinct instance once.
		long big = 0;
		java.util.Set<BigInteger> counted = java.util.Collections.newSetFromMap(new java.util.IdentityHashMap<>());
		for (BigInteger b : bnum) {
			if (counted.add(b)) big += 56 + 4L * ((b.bitLength() + 31) / 32);
		}
		return base + 8L * bnum.length + big;
	}

	/** Are all coefficients integers (shared denominator 1)? */
	public boolean isIntegral() {
		return inum != null ? lden == 1L : bden.equals(BigInteger.ONE);
	}

	/** The shared denominator. */
	public BigInteger denominator() {
		return inum != null ? BigInteger.valueOf(lden) : bden;
	}

	/** Uses the big layout (a numerator above 31 bits or a denominator above 62 bits)? */
	public boolean isBig() {
		return inum == null;
	}

	/** Exact coefficient of {@code (row, col)}. */
	public Rational exact(int row, int col) {
		int i = find(row, col);
		return i < 0 ? Rational.ZERO : exactAt(i);
	}

	private Rational exactAt(int i) {
		if (inum != null) return lden == 1L ? Rational.ofInt(inum[i]) : Rational.of(inum[i], lden);
		return new Rational(bnum[i], bden);
	}

	/** Every coefficient is an {@code int} (small storage, denominator 1): {@link #forEachIntInColumn} applies. */
	public boolean isSmallIntegral() {
		return inum != null && lden == 1L;
	}

	/** Non-zeros of column {@code col} as ints, rows ascending; only when {@link #isSmallIntegral()}. */
	public void forEachIntInColumn(int col, IntConsumer consumer) {
		if (!isSmallIntegral()) throw new IllegalStateException("not a small integral matrix");
		for (int i = colPtr[col]; i < colPtr[col + 1]; i++) consumer.accept(rowIdx[i], inum[i]);
	}

	@FunctionalInterface
	public interface IntConsumer {
		void accept(int row, int value);
	}

	/** Exact non-zeros of column {@code col}, rows ascending. */
	public void forEachExactInColumn(int col, ExactConsumer consumer) {
		for (int i = colPtr[col]; i < colPtr[col + 1]; i++) consumer.accept(rowIdx[i], exactAt(i));
	}

	@FunctionalInterface
	public interface ExactConsumer {
		void accept(int row, Rational value);
	}

	// ── FactorMatrix (double views, computed) ───────────────────────────────────────

	private double valueAt(int i) {
		if (inum != null) {
			if (lden == 1L) return inum[i];
			// Both exactly representable: one IEEE division, correctly rounded. Beyond 2^53 that division rounds
			// twice (each operand first), so go exact.
			if (inum[i] >= -(1L << 53) && inum[i] <= (1L << 53) && lden <= (1L << 53)) return (double) inum[i] / (double) lden;
			return Rational.correctlyRounded(BigInteger.valueOf(inum[i]), BigInteger.valueOf(lden));
		}
		// The quotient rounded once, as Rational.doubleValue does, without reducing the fraction first: the value
		// (and so its rounding) does not depend on the reduction, and the gcd cost 5% of a sweep (JFR, 2027-01-02).
		return Rational.correctlyRounded(bnum[i], bden);
	}

	@Override
	public int rows() {
		return rows;
	}

	@Override
	public int cols() {
		return cols;
	}

	private int find(int row, int col) {
		int lo = colPtr[col], hi = colPtr[col + 1] - 1;
		while (lo <= hi) {
			int mid = (lo + hi) >>> 1;
			int v = rowIdx[mid];
			if (v < row) lo = mid + 1;
			else if (v > row) hi = mid - 1;
			else return mid;
		}
		return -1;
	}

	@Override
	public double get(int row, int col) {
		int i = find(row, col);
		return i < 0 ? 0.0 : valueAt(i);
	}

	@Override
	public void forEachInColumn(int col, ColumnConsumer consumer) {
		for (int i = colPtr[col]; i < colPtr[col + 1]; i++) consumer.accept(rowIdx[i], valueAt(i));
	}

	@Override
	public void forEachNonZero(EntryConsumer consumer) {
		for (int col = 0; col < cols; col++) {
			for (int i = colPtr[col]; i < colPtr[col + 1]; i++) consumer.accept(rowIdx[i], col, valueAt(i));
		}
	}

	@Override
	public double dotColumn(int col, double[] dense) {
		double s = 0.0;
		for (int i = colPtr[col]; i < colPtr[col + 1]; i++) s += valueAt(i) * dense[rowIdx[i]];
		return s;
	}

	@Override
	public void axpyColumn(int col, double scalar, double[] target) {
		for (int i = colPtr[col]; i < colPtr[col + 1]; i++) target[rowIdx[i]] += scalar * valueAt(i);
	}

	@Override
	public int nonZeros() {
		return rowIdx.length;
	}

	/** Number of non-zeros of column {@code col}. */
	public int columnNonZeros(int col) {
		return colPtr[col + 1] - colPtr[col];
	}

	/**
	 * A copy with every row index {@code r} relabelled to {@code rowMap(r)} and the row count set to
	 * {@code newRows}; columns and values unchanged. {@code rowMap} must be injective over the stored
	 * rows (an index permutation / transpose).
	 */
	public SparseFactorMatrix mapRows(int newRows, java.util.function.IntUnaryOperator rowMap) {
		int nnz = rowIdx.length;
		int[] nRow = new int[nnz];
		int[] perm = new int[nnz];
		for (int i = 0; i < nnz; i++) {
			nRow[i] = rowMap.applyAsInt(rowIdx[i]);
			perm[i] = i;
		}
		// sort each column's slice by the new row, carrying the value index
		for (int c = 0; c < cols; c++) {
			int s = colPtr[c], e = colPtr[c + 1];
			for (int i = s + 1; i < e; i++) {
				int kr = nRow[i], kp = perm[i];
				int j = i - 1;
				while (j >= s && nRow[j] > kr) {
					nRow[j + 1] = nRow[j];
					perm[j + 1] = perm[j];
					j--;
				}
				nRow[j + 1] = kr;
				perm[j + 1] = kp;
			}
		}
		if (inum != null) {
			int[] nv = new int[nnz];
			for (int i = 0; i < nnz; i++) nv[i] = inum[perm[i]];
			return new SparseFactorMatrix(newRows, cols, colPtr, nRow, nv, lden, null, null);
		}
		BigInteger[] nv = new BigInteger[nnz];
		for (int i = 0; i < nnz; i++) nv[i] = bnum[perm[i]];
		return new SparseFactorMatrix(newRows, cols, colPtr, nRow, null, 0L, nv, bden, true);
	}

	/**
	 * Materialise a fresh dense {@code [rows][cols]} {@code double} copy.
	 *
	 * @deprecated AVOID — defeats the sparse storage (the large-shape OOMs) and rounds non-dyadic
	 *     fractions. Prefer {@link #forEachExactInColumn} or the sparse {@code double} reads.
	 */
	@Deprecated
	public double[][] toDense() {
		double[][] dense = new double[rows][cols];
		for (int col = 0; col < cols; col++) {
			for (int i = colPtr[col]; i < colPtr[col + 1]; i++) dense[rowIdx[i]][col] = valueAt(i);
		}
		return dense;
	}
}
