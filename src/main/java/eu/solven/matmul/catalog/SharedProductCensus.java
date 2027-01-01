package eu.solven.matmul.catalog;

import java.math.BigInteger;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import eu.solven.matmul.FactorMatrix;
import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.Rational;
import eu.solven.matmul.SparseFactorMatrix;

/**
 * Census of the products of a scheme that could be saved <em>without any new construction</em>: products
 * that coincide after a composition or a projection (the June 2026 finding behind FMM's
 * {@code ⟨27,28,28⟩=10413} vs our projection's 10442, and {@code ⟨17,17,17⟩} 2934 → 2931; see
 * {@code docs/notes/kin-row-unification.md}). An analysis only: it counts, it does not rewrite the
 * scheme. The rewriting op (pair merge / slice reduction recorded with explicit indices and scalars) is
 * {@code SharedFactorMerge} / {@code Lineage.MergeShared}, built separately (branch
 * {@code product-merges}); this class must not become a second implementation of it.
 *
 * <p>What is counted, exactly (rationals; in characteristic 2 for a scheme valid over F₂ only):</p>
 * <ul>
 *   <li><b>dead</b>: products with a zero factor (they contribute nothing; DCE).</li>
 *   <li><b>pairs</b> per two-factor key {@code (u,v)}, {@code (u,w)}, {@code (v,w)}: products whose two
 *       factors are the same directions (up to a scalar). A group of {@code g} such products is one
 *       product ({@code g − 1} saved): the third factor is the scaled sum. {@code (u,v)} is the "kin"
 *       case (the same multiplication computed twice).</li>
 *   <li><b>slices</b> per axis: products sharing one factor direction {@code u} form the slice
 *       {@code u ⊗ S}, {@code S = Σ c_k v_k ⊗ w_k}; it needs only {@code rank(S)} products, saving
 *       {@code |group| − rank(S)} (the two-factor pairs are the {@code rank(S) = 1} sub-case). Rank is
 *       exact: a modular rank equal to the group size proves full rank over ℚ; any deficiency is
 *       recomputed over ℚ.</li>
 * </ul>
 *
 * <p>{@link Result#mergeable()} = dead + the best single axis's slice saving. Slice groups on one axis
 * are disjoint, so they can be rewritten simultaneously: the count is <b>realisable</b> by one merge
 * layer, hence a lower bound on what shared-factor merging can save. It is <em>not</em> the optimum
 * (merging on one axis can create new shared factors on another; the iterated greedy of
 * {@code SharedFactorMerge} may save more). Optimality tier: <b>bound</b>.</p>
 *
 * <p>Field: a characteristic-0 slice rewrite stays valid over ℚ/ℝ/ℂ, but a new denominator may drop
 * {@code Z}/{@code F_p}; a {@code ρ = 1} pair merge with ratio ±1 keeps integrality. The census does not
 * track that; a candidate record must be re-proven by the op ({@code ProvenFields}).</p>
 */
public final class SharedProductCensus {
	private SharedProductCensus() {}

	/** Mersenne prime 2^61−1: the modular full-rank shortcut. */
	private static final long P61 = (1L << 61) - 1;

	/**
	 * @param dead       products with a zero factor
	 * @param pairsUv    products saved by merging products sharing (u,v) directions (kin: same multiplication)
	 * @param pairsUw    … sharing (u,w)
	 * @param pairsVw    … sharing (v,w)
	 * @param sliceSaved per axis U/V/W: Σ over groups sharing that factor of (|group| − rank of the slice)
	 * @param slices     per axis: number of groups whose slice is rank-deficient (saving &gt; 0)
	 * @param maxSlice   largest single-group saving, any axis
	 * @param charP      0 (computed over ℚ) or 2 (computed over F₂: an F₂-only scheme)
	 */
	public record Result(int rank, int dead, int pairsUv, int pairsUw, int pairsVw, int[] sliceSaved, int[] slices,
			int maxSlice, int charP) {
		/** dead + best axis's slice saving: realisable in one simultaneous merge layer (a bound). */
		public int mergeable() {
			return dead + Math.max(sliceSaved[0], Math.max(sliceSaved[1], sliceSaved[2]));
		}

		/** The axis ({@code "U"}, {@code "V"}, {@code "W"}) of {@link #mergeable()}'s slice part, or "-". */
		public String bestAxis() {
			int best = Math.max(sliceSaved[0], Math.max(sliceSaved[1], sliceSaved[2]));
			if (best == 0) return "-";
			return sliceSaved[0] == best ? "U" : sliceSaved[1] == best ? "V" : "W";
		}
	}

	/** Census over ℚ (characteristic 0). */
	public static Result of(NonCubicBilinearAlgorithm a) {
		return of(a, 0);
	}

	/**
	 * Census in characteristic {@code charP} (0 = ℚ, 2 = F₂: coefficients read mod 2, for a scheme valid
	 * over F₂ only — merging it over ℚ would be meaningless).
	 */
	public static Result of(NonCubicBilinearAlgorithm a, int charP) {
		if (charP != 0 && charP != 2) throw new IllegalArgumentException("charP must be 0 or 2, got " + charP);
		int r = a.r;
		Col[][] cols = new Col[3][r];
		FactorMatrix[] fs = { a.u(), a.v(), a.w() };
		for (int ax = 0; ax < 3; ax++) {
			for (int k = 0; k < r; k++) cols[ax][k] = Col.of(fs[ax], k, charP);
		}
		boolean[] dead = new boolean[r];
		int nDead = 0;
		for (int k = 0; k < r; k++) {
			if (cols[0][k].isZero() || cols[1][k].isZero() || cols[2][k].isZero()) {
				dead[k] = true;
				nDead++;
			}
		}
		int uv = pairSaving(cols, dead, 0, 1), uw = pairSaving(cols, dead, 0, 2), vw = pairSaving(cols, dead, 1, 2);
		int[] saved = new int[3], slices = new int[3];
		int maxSlice = 0;
		for (int ax = 0; ax < 3; ax++) {
			Map<String, List<Integer>> groups = new LinkedHashMap<>();
			for (int k = 0; k < r; k++) {
				if (!dead[k]) groups.computeIfAbsent(cols[ax][k].key, x -> new ArrayList<>()).add(k);
			}
			for (List<Integer> g : groups.values()) {
				if (g.size() < 2) continue;
				int rho = sliceRank(cols, ax, g, charP);
				int s = g.size() - rho;
				if (s > 0) {
					saved[ax] += s;
					slices[ax]++;
					maxSlice = Math.max(maxSlice, s);
				}
			}
		}
		return new Result(r, nDead, uv, uw, vw, saved, slices, maxSlice, charP);
	}

	private static int pairSaving(Col[][] cols, boolean[] dead, int a, int b) {
		Map<String, Integer> count = new HashMap<>();
		int live = 0;
		for (int k = 0; k < dead.length; k++) {
			if (dead[k]) continue;
			live++;
			count.merge(cols[a][k].key + "|" + cols[b][k].key, 1, Integer::sum);
		}
		return live - count.size();
	}

	/**
	 * rank of {@code S = Σ_{k∈g} c_k x_k ⊗ y_k}, {@code x,y} the two other axes, {@code c_k} the scalar of
	 * product {@code k}'s shared factor relative to the group's first. Over ℚ: modular first (full rank
	 * mod p ⇒ full rank over ℚ), exact rationals only on a deficiency.
	 */
	static int sliceRank(Col[][] cols, int ax, List<Integer> g, int charP) {
		int x = (ax + 1) % 3, y = (ax + 2) % 3;
		if (charP == 2) return sliceRankMod(cols, ax, x, y, g, 2);
		int modRank = sliceRankMod(cols, ax, x, y, g, P61);
		if (modRank == g.size()) return modRank;
		return sliceRankExact(cols, ax, x, y, g);
	}

	/**
	 * rank(S) mod {@code p}, with S as a {@code |g|}-term sum: rows {@code b} of a basis of span{x_k} give
	 * {@code rank(S) = rank(Y)}, {@code Y_b = Σ_k X[b,k]·c_k·y_k}. Computed as rank of the
	 * {@code |x-support| × |y-support|} matrix {@code S} directly (supports are small: the union of the
	 * group's columns).
	 */
	private static int sliceRankMod(Col[][] cols, int ax, int x, int y, List<Integer> g, long p) {
		Col ref = cols[ax][g.get(0)];
		Map<Integer, Integer> xi = new HashMap<>(), yi = new HashMap<>();
		for (int k : g) {
			for (int row : cols[x][k].rows) xi.putIfAbsent(row, xi.size());
			for (int row : cols[y][k].rows) yi.putIfAbsent(row, yi.size());
		}
		int nx = xi.size(), ny = yi.size();
		if ((long) nx * ny > 50_000_000L) {
			// Too large to densify (never seen in the catalog: supports are a few hundred at most).
			throw new IllegalStateException("slice too large: " + nx + "×" + ny);
		}
		long[][] s = new long[nx][ny];
		for (int k : g) {
			Col cx = cols[x][k], cy = cols[y][k];
			long c = cols[ax][k].ratioTo(ref, p);
			for (int i = 0; i < cx.rows.length; i++) {
				long xv = mulMod(c, cx.mod(i, p), p);
				int ri = xi.get(cx.rows[i]);
				for (int j = 0; j < cy.rows.length; j++) {
					int cj = yi.get(cy.rows[j]);
					s[ri][cj] = (s[ri][cj] + mulMod(xv, cy.mod(j, p), p)) % p;
				}
			}
		}
		return rankMod(s, p);
	}

	private static int sliceRankExact(Col[][] cols, int ax, int x, int y, List<Integer> g) {
		Col ref = cols[ax][g.get(0)];
		Map<Integer, Integer> xi = new HashMap<>(), yi = new HashMap<>();
		for (int k : g) {
			for (int row : cols[x][k].rows) xi.putIfAbsent(row, xi.size());
			for (int row : cols[y][k].rows) yi.putIfAbsent(row, yi.size());
		}
		Rational[][] s = new Rational[xi.size()][yi.size()];
		for (Rational[] row : s) java.util.Arrays.fill(row, Rational.ZERO);
		for (int k : g) {
			Col cx = cols[x][k], cy = cols[y][k];
			Rational c = cols[ax][k].ratioTo(ref);
			for (int i = 0; i < cx.rows.length; i++) {
				Rational xv = c.multiply(cx.vals[i]);
				int ri = xi.get(cx.rows[i]);
				for (int j = 0; j < cy.rows.length; j++) {
					int cj = yi.get(cy.rows[j]);
					s[ri][cj] = s[ri][cj].add(xv.multiply(cy.vals[j]));
				}
			}
		}
		return rankExact(s);
	}

	static int rankMod(long[][] m, long p) {
		int rows = m.length, cols = rows == 0 ? 0 : m[0].length, rank = 0;
		for (int c = 0; c < cols && rank < rows; c++) {
			int piv = -1;
			for (int i = rank; i < rows; i++) if (m[i][c] != 0) { piv = i; break; }
			if (piv < 0) continue;
			long[] t = m[piv]; m[piv] = m[rank]; m[rank] = t;
			long inv = powMod(m[rank][c], p - 2, p);
			for (int i = rank + 1; i < rows; i++) {
				if (m[i][c] == 0) continue;
				long f = mulMod(m[i][c], inv, p);
				for (int j = c; j < cols; j++) {
					if (m[rank][j] != 0) m[i][j] = Math.floorMod(m[i][j] - mulMod(f, m[rank][j], p), p);
				}
			}
			rank++;
		}
		return rank;
	}

	static int rankExact(Rational[][] m) {
		int rows = m.length, cols = rows == 0 ? 0 : m[0].length, rank = 0;
		for (int c = 0; c < cols && rank < rows; c++) {
			int piv = -1;
			for (int i = rank; i < rows; i++) if (!m[i][c].isZero()) { piv = i; break; }
			if (piv < 0) continue;
			Rational[] t = m[piv]; m[piv] = m[rank]; m[rank] = t;
			for (int i = rank + 1; i < rows; i++) {
				if (m[i][c].isZero()) continue;
				Rational f = m[i][c].multiply(inverse(m[rank][c]));
				for (int j = c; j < cols; j++) {
					if (!m[rank][j].isZero()) m[i][j] = m[i][j].subtract(f.multiply(m[rank][j]));
				}
			}
			rank++;
		}
		return rank;
	}

	private static Rational inverse(Rational q) {
		return new Rational(q.den(), q.num());
	}

	/** {@code a·b mod p} for {@code a, b ∈ [0, p)}, {@code p} = 2 or the Mersenne prime 2^61−1. */
	static long mulMod(long a, long b, long p) {
		if (p == 2) return (a & b) & 1L;
		long hi = Math.multiplyHigh(a, b), lo = a * b;
		long x = (lo & P61) + ((lo >>> 61) | (hi << 3));
		while (x >= P61) x -= P61;
		return x;
	}

	private static long powMod(long b, long e, long p) {
		return BigInteger.valueOf(b).modPow(BigInteger.valueOf(e), BigInteger.valueOf(p)).longValue();
	}

	/**
	 * One factor column, exact: non-zero rows ascending and their values, plus its direction key (the
	 * column divided by its first non-zero, so proportional columns share it).
	 */
	static final class Col {
		final int[] rows;
		final Rational[] vals;
		final String key;

		private Col(int[] rows, Rational[] vals, String key) {
			this.rows = rows;
			this.vals = vals;
			this.key = key;
		}

		boolean isZero() {
			return rows.length == 0;
		}

		static Col of(FactorMatrix f, int k, int charP) {
			if (charP == 0 && f instanceof SparseFactorMatrix s && s.isSmallIntegral()) {
				Col fast = ofSmallIntegral(s, k);
				if (fast != null) return fast;
			}
			List<Integer> rs = new ArrayList<>();
			List<Rational> vs = new ArrayList<>();
			if (f instanceof SparseFactorMatrix s) {
				s.forEachExactInColumn(k, (row, q) -> {
					rs.add(row);
					vs.add(q);
				});
			} else {
				f.forEachInColumn(k, (row, d) -> {
					rs.add(row);
					vs.add(Rational.ofDouble(d));
				});
			}
			if (charP == 2) {
				// Mod 2: keep the rows whose value is odd (an even denominator cannot reduce: refused).
				List<Integer> odd = new ArrayList<>();
				for (int i = 0; i < rs.size(); i++) {
					Rational q = vs.get(i);
					if (q.den().testBit(0) == false) throw new IllegalArgumentException("even denominator: not over F2");
					if (q.num().testBit(0)) odd.add(rs.get(i));
				}
				int[] rows = odd.stream().mapToInt(Integer::intValue).toArray();
				Rational[] vals = new Rational[rows.length];
				java.util.Arrays.fill(vals, Rational.ONE);
				StringBuilder sb = new StringBuilder();
				for (int row : rows) sb.append(row).append(',');
				return new Col(rows, vals, rows.length == 0 ? "0" : sb.toString());
			}
			int[] rows = rs.stream().mapToInt(Integer::intValue).toArray();
			Rational[] vals = vs.toArray(new Rational[0]);
			if (rows.length == 0) return new Col(rows, vals, "0");
			Rational inv = inverse(vals[0]);
			StringBuilder sb = new StringBuilder(rows.length * 6);
			for (int i = 0; i < rows.length; i++) sb.append(rows[i]).append(':').append(vals[i].multiply(inv)).append(',');
			return new Col(rows, vals, sb.toString());
		}

		/**
		 * Over ℚ, a column of ints led by ±1: its key without any {@code Rational} arithmetic (the normalised
		 * values are the ints times ±1, printed as {@link Rational#toString} prints an integer). Null when the
		 * lead is another int: the quotients are fractions, left to the general path. On a ⟨33..40⟩ scheme the
		 * general path was a fifth of a materialize sweep (a gcd per coefficient, JFR 2027-01-01).
		 */
		private static Col ofSmallIntegral(SparseFactorMatrix s, int k) {
			int[] count = { 0 };
			s.forEachIntInColumn(k, (row, v) -> count[0]++);
			int[] rows = new int[count[0]];
			int[] ints = new int[count[0]];
			int[] i = { 0 };
			s.forEachIntInColumn(k, (row, v) -> {
				rows[i[0]] = row;
				ints[i[0]++] = v;
			});
			Rational[] vals = new Rational[rows.length];
			if (rows.length == 0) return new Col(rows, vals, "0");
			int lead = ints[0];
			if (lead != 1 && lead != -1) return null;
			StringBuilder sb = new StringBuilder(rows.length * 6);
			for (int j = 0; j < rows.length; j++) {
				vals[j] = Rational.ofInt(ints[j]);
				sb.append(rows[j]).append(':').append((long) ints[j] * lead).append(',');
			}
			return new Col(rows, vals, sb.toString());
		}

		/** The scalar c with {@code this = c·ref} (same key). */
		Rational ratioTo(Col ref) {
			return vals[0].multiply(inverse(ref.vals[0]));
		}

		long ratioTo(Col ref, long p) {
			return mulMod(mod(0, p), powMod(ref.mod(0, p), p - 2, p), p);
		}

		private long[] residues;

		long mod(int i, long p) {
			if (p == 2) return 1L; // F2 columns keep only the odd rows, value 1
			if (residues == null) {
				long[] rs = new long[vals.length];
				BigInteger bp = BigInteger.valueOf(p);
				for (int j = 0; j < vals.length; j++) {
					BigInteger den = vals[j].den().mod(bp);
					if (den.signum() == 0) throw new ArithmeticException("denominator divisible by " + p);
					rs[j] = vals[j].num().mod(bp).multiply(den.modInverse(bp)).mod(bp).longValue();
				}
				residues = rs;
			}
			return residues[i];
		}
	}
}
