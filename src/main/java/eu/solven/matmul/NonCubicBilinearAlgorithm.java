package eu.solven.matmul;

/**
 * A bilinear algorithm for non-cubic matrix multiplication {@code ⟨n, m, p⟩}:
 * compute {@code C = A·B} where {@code A} is {@code n×m}, {@code B} is
 * {@code m×p}, {@code C} is {@code n×p}.
 *
 * <p>For {@code k = 0..r-1}:</p>
 * <pre>
 *   M_k = (Σ_{i,j} U[i·m + j][k] · A[i][j]) · (Σ_{j,l} V[j·p + l][k] · B[j][l])
 *   C[i][l] = Σ_k W[i·p + l][k] · M_k
 * </pre>
 *
 * <p>Row-major flatten throughout. When {@code n == m == p}, this is
 * equivalent to {@link BilinearAlgorithm}; use {@link #asCubic} / {@link #fromCubic}
 * to convert.</p>
 */
public class NonCubicBilinearAlgorithm {

	public final int n;
	public final int m;
	public final int p;
	public final int r;

	// Factor matrices, stored COLUMN-MAJOR SPARSE (task #7). A factor is ~3–5 %
	// dense, so this is ~15–25× smaller than the historical dense double[][] —
	// the memory fix for caching many large schemes (e.g. PanTA cubes). Consumers
	// read via u()/v()/w() (sparse-efficient: dotColumn / axpyColumn /
	// forEachInColumn) or, where a dense array is genuinely needed, denseU()/…
	// which materialise on demand.
	private final FactorMatrix uMat;
	private final FactorMatrix vMat;
	private final FactorMatrix wMat;

	/**
	 * The content hash, computed once per instance: the factors are final and immutable, so it never
	 * changes. A freshly built scheme was hashed four times on its way to disk (cycle guard, file name,
	 * DAG guard, stub stamp) and its replay once more; at max dim 33..64 that was a third of a sweep
	 * (JFR, 2027-01-01).
	 */
	private volatile String contentHashMemo;

	/**
	 * {@code compute(this)}, evaluated at most once per instance (a race computes it twice, harmlessly:
	 * the function is pure). Only {@code SchemeIO.contentHash} calls it.
	 */
	public String memoContentHash(java.util.function.Function<NonCubicBilinearAlgorithm, String> compute) {
		String h = contentHashMemo;
		if (h == null) {
			h = compute.apply(this);
			contentHashMemo = h;
		}
		return h;
	}

	/** Factor matrix {@code U} (coefficients of A-entries per product). */
	public FactorMatrix u() { return uMat; }

	/** Factor matrix {@code V} (coefficients of B-entries per product). */
	public FactorMatrix v() { return vMat; }

	/** Factor matrix {@code W} (output combination of products per C-entry). */
	public FactorMatrix w() { return wMat; }

	// ── Dense materialisation hatch — AVOID (see @Deprecated) ──────────────────────────
	// These allocate the FULL dense [dim²][r] double[][] factor. That materialisation is
	// the memory blow-up behind the large-shape OOMs (the ⟨30,32,32⟩ Verifier dump, the
	// materialise sweeps). The factors are stored COLUMN-MAJOR SPARSE precisely so callers
	// DON'T need this — read via u()/v()/w() + forEachInColumn / dotColumn / axpyColumn.
	// Kept only for genuine double[][] interop (BilinearAlgorithm, asCubic). If you must
	// use one, grab it ONCE and reuse — never per element, never in a composition or
	// verification hot path. New code (and AI agents): prefer the sparse path and treat a
	// denseU/V/W call as a smell to justify. @Deprecated so the compiler/IDE flags every use.

	/**
	 * Dense {@code [n·m][r]} view of {@code U} — materialises the full dense factor.
	 *
	 * @deprecated AVOID where possible — this allocates a dense {@code (n·m)×r}
	 *     {@code double[][]} (and callers that build the dense matmul tensor on top OOM on
	 *     large shapes). Prefer the SPARSE accessor {@link #u()} with
	 *     {@link FactorMatrix#forEachInColumn} / {@link FactorMatrix#dotColumn} /
	 *     {@link FactorMatrix#axpyColumn}. Use a dense view only for genuine
	 *     {@code double[][]} interop, grabbed once and reused.
	 */
	@Deprecated
	public double[][] denseU() { return ((SparseFactorMatrix) uMat).toDense(); }

	/**
	 * Dense {@code [m·p][r]} view of {@code V} — materialises the full dense factor.
	 *
	 * @deprecated AVOID — see {@link #denseU()}; prefer {@link #v()} + sparse-column access.
	 */
	@Deprecated
	public double[][] denseV() { return ((SparseFactorMatrix) vMat).toDense(); }

	/**
	 * Dense {@code [n·p][r]} view of {@code W} — materialises the full dense factor.
	 *
	 * @deprecated AVOID — see {@link #denseU()}; prefer {@link #w()} + sparse-column access.
	 */
	@Deprecated
	public double[][] denseW() { return ((SparseFactorMatrix) wMat).toDense(); }

	/**
	 * Every U/V/W coefficient is an integer, decided on the EXACT values. Never test this on the
	 * {@code double} view ({@link #denseU()} + a tolerance): {@code 1 + 1/d} for a large {@code d} rounds to
	 * {@code 1.0}, which called rational schemes integer (Aviv Orly's, 2026-12-31). Guard:
	 * {@code TestExactOnlyDecisions}.
	 */
	public boolean isIntegral() {
		return isIntegral(uMat) && isIntegral(vMat) && isIntegral(wMat);
	}

	private static boolean isIntegral(FactorMatrix f) {
		if (f instanceof SparseFactorMatrix s) return s.isIntegral();
		// A non-sparse factor holds plain doubles: a double is an integer iff it equals its rounding (no tolerance).
		boolean[] ok = { true };
		f.forEachNonZero((row, col, v) -> ok[0] &= Double.isFinite(v) && v == Math.rint(v));
		return ok[0];
	}

	/** The ⟨n,m,p⟩ shape of this algorithm (orientation-significant). */
	public Shape shape() {
		return Shape.of(n, m, p);
	}

	public NonCubicBilinearAlgorithm(int n, int m, int p, double[][] U, double[][] V, double[][] W) {
		int dimU = n * m, dimV = m * p, dimW = n * p;
		if (U.length != dimU) {
			throw new IllegalArgumentException("U rows must be n·m = " + dimU + ", got " + U.length);
		}
		if (V.length != dimV) {
			throw new IllegalArgumentException("V rows must be m·p = " + dimV + ", got " + V.length);
		}
		if (W.length != dimW) {
			throw new IllegalArgumentException("W rows must be n·p = " + dimW + ", got " + W.length);
		}
		int rank = U[0].length;
		for (int i = 0; i < dimU; i++) {
			if (U[i].length != rank) throw new IllegalArgumentException("U row " + i + " has wrong rank");
		}
		for (int i = 0; i < dimV; i++) {
			if (V[i].length != rank) throw new IllegalArgumentException("V row " + i + " has wrong rank");
		}
		for (int i = 0; i < dimW; i++) {
			if (W[i].length != rank) throw new IllegalArgumentException("W row " + i + " has wrong rank");
		}
		this.n = n;
		this.m = m;
		this.p = p;
		this.r = rank;
		this.uMat = SparseFactorMatrix.fromDense(U);
		this.vMat = SparseFactorMatrix.fromDense(V);
		this.wMat = SparseFactorMatrix.fromDense(W);
	}

	/**
	 * Build directly from (already-sparse) factor matrices, with no dense
	 * round-trip. Used by the orientation operators ({@link #cyclicShift},
	 * {@link #transpose}), which only re-index rows of an existing scheme.
	 */
	private NonCubicBilinearAlgorithm(int n, int m, int p,
			FactorMatrix u, FactorMatrix v, FactorMatrix w) {
		if (u.rows() != n * m || v.rows() != m * p || w.rows() != n * p) {
			throw new IllegalArgumentException("factor row counts do not match ⟨"
					+ n + "," + m + "," + p + "⟩");
		}
		if (v.cols() != u.cols() || w.cols() != u.cols()) {
			throw new IllegalArgumentException("U/V/W must share the rank (column count)");
		}
		this.n = n;
		this.m = m;
		this.p = p;
		this.r = u.cols();
		this.uMat = u;
		this.vMat = v;
		this.wMat = w;
	}

	/**
	 * Build from already-sparse factor matrices, with no dense round-trip — for
	 * composition operators (e.g. the Kronecker product) that produce sparse
	 * factors directly. Factors must be immutable and sized for ⟨n,m,p⟩.
	 */
	public static NonCubicBilinearAlgorithm fromFactors(int n, int m, int p,
			FactorMatrix u, FactorMatrix v, FactorMatrix w) {
		return new NonCubicBilinearAlgorithm(n, m, p, u, v, w);
	}

	/**
	 * Build from dense grids of EXACT coefficients ({@code null} = 0) — the readers' path, so a
	 * fraction never passes through a {@code double} (issue #73).
	 */
	public static NonCubicBilinearAlgorithm fromExactDense(int n, int m, int p, Rational[][] U, Rational[][] V,
			Rational[][] W) {
		if (U.length != n * m || V.length != m * p || W.length != n * p) {
			throw new IllegalArgumentException("factor row counts do not match ⟨" + n + "," + m + "," + p + "⟩");
		}
		int rank = U.length == 0 ? 0 : U[0].length;
		return new NonCubicBilinearAlgorithm(n, m, p, SparseFactorMatrix.fromExactDense(U, rank),
				SparseFactorMatrix.fromExactDense(V, rank), SparseFactorMatrix.fromExactDense(W, rank));
	}

	/**
	 * The elementary "naive" scheme for ⟨n,m,p⟩: one product per (i,j,l) triple,
	 * rank n·m·p, every factor column a single {@code 1}. Built directly as sparse
	 * factor matrices — NO dense {@code double[][]} round-trip (a width-1 block like
	 * ⟨1,32,32⟩ would otherwise allocate an ~8 MB mostly-zero matrix). This is the
	 * single source of truth for trivial/width-1 sub-blocks, shared by recombination
	 * construct and lineage replay so the two agree bit-for-bit.
	 */
	public static NonCubicBilinearAlgorithm naive(int n, int m, int p) {
		int r = n * m * p;
		int[][] uCols = new int[r][], vCols = new int[r][], wCols = new int[r][];
		double[][] vals = new double[r][];
		double[] one = { 1.0 };
		int k = 0;
		for (int i = 0; i < n; i++)
			for (int j = 0; j < m; j++)
				for (int l = 0; l < p; l++) {
					uCols[k] = new int[] { i * m + j };
					vCols[k] = new int[] { j * p + l };
					wCols[k] = new int[] { i * p + l };
					vals[k] = one;   // immutable, safe to share across columns
					k++;
				}
		return new NonCubicBilinearAlgorithm(n, m, p,
				SparseFactorMatrix.fromColumns(n * m, uCols, vals),
				SparseFactorMatrix.fromColumns(m * p, vCols, vals),
				SparseFactorMatrix.fromColumns(n * p, wCols, vals));
	}

	public boolean isCubic() {
		return n == m && m == p;
	}

	public int dimU() { return n * m; }
	public int dimV() { return m * p; }
	public int dimW() { return n * p; }

	/** Lift a cubic algorithm into the non-cubic representation. */
	public static NonCubicBilinearAlgorithm fromCubic(BilinearAlgorithm alg) {
		return new NonCubicBilinearAlgorithm(alg.n, alg.n, alg.n, alg.U, alg.V, alg.W);
	}

	/**
	 * Project to a cubic algorithm. Throws if {@code !isCubic()}.
	 */
	public BilinearAlgorithm asCubic() {
		if (!isCubic()) {
			throw new IllegalStateException(
					"not cubic: ⟨" + n + "," + m + "," + p + "⟩");
		}
		return new BilinearAlgorithm(n, denseU(), denseV(), denseW());
	}

	/**
	 * Returns the algorithm for the cyclically-shifted format
	 * {@code ⟨m, p, n⟩} derived from this one.
	 *
	 * <p>Matmul tensor identity: {@code T(A, B, C) = T(B, C, A)} under
	 * cyclic re-labelling of the trilinear slots (since
	 * {@code Σ A_{ij} B_{jk} C_{ik}} is invariant under cyclic relabelling
	 * of the index roles). For factor matrices that means
	 * {@code U_new = V}, {@code V_new = W} with an index-transpose, and
	 * {@code W_new = U} with an index-transpose.</p>
	 *
	 * <p>Three applications return to the original format
	 * {@code ⟨n,m,p⟩}. Used by block-decomposition constructors to
	 * obtain mixed-shape sub-algorithms (e.g. derive {@code ⟨4,4,3⟩},
	 * {@code ⟨4,3,4⟩}, {@code ⟨3,4,4⟩} from a single catalog entry).</p>
	 */
	public NonCubicBilinearAlgorithm cyclicShift() {
		int newN = m, newM = p, newP = n;
		SparseFactorMatrix su = (SparseFactorMatrix) uMat;
		SparseFactorMatrix sv = (SparseFactorMatrix) vMat;
		SparseFactorMatrix sw = (SparseFactorMatrix) wMat;

		// U' = V — both over the (m, p) flatten, same indexing; reuse (immutable).
		FactorMatrix newU = sv;
		// V' from W: new row k·n+i, old row i·p+k (i ∈ [n], k ∈ [p]).
		FactorMatrix newV = sw.mapRows(newM * newP, old -> (old % p) * n + (old / p));
		// W' from U: new row j·n+i, old row i·m+j (i ∈ [n], j ∈ [m]).
		FactorMatrix newW = su.mapRows(newN * newP, old -> (old % m) * n + (old / m));

		return new NonCubicBilinearAlgorithm(newN, newM, newP, newU, newV, newW);
	}

	/**
	 * Returns the algorithm for the transposed format {@code ⟨p, m, n⟩}.
	 *
	 * <p>Matmul tensor identity: {@code (AB)^T = B^T A^T}. If {@code A} is
	 * {@code n×m} and {@code B} is {@code m×p}, then {@code C^T = B^T·A^T}
	 * is a {@code ⟨p, m, n⟩} matmul where {@code A_new = B^T} (p×m) and
	 * {@code B_new = A^T} (m×n). The factor matrices map as:</p>
	 *
	 * <ul>
	 *   <li>{@code U_new[k·m + j] = V[j·p + k]} (swap U and V with index transpose)</li>
	 *   <li>{@code V_new[j·n + i] = U[i·m + j]}</li>
	 *   <li>{@code W_new[k·n + i] = W[i·p + k]} (W index transposed)</li>
	 * </ul>
	 *
	 * <p>Combined with {@link #cyclicShift} (the cyclic Z/3 in S₃) this
	 * transpose-involution generates the full S₃ action on tensor slots —
	 * 6 orientations total for cubic bases. Different orientations of the
	 * same algorithm have different U/V/W column-support multisets per
	 * axis, which can produce different sub-shape distributions when used
	 * as outer bases under min-reduction.</p>
	 */
	public NonCubicBilinearAlgorithm transpose() {
		int newN = p, newM = m, newP = n;
		SparseFactorMatrix su = (SparseFactorMatrix) uMat;
		SparseFactorMatrix sv = (SparseFactorMatrix) vMat;
		SparseFactorMatrix sw = (SparseFactorMatrix) wMat;

		// U' from V: new row k·m+j, old row j·p+k (j ∈ [m], k ∈ [p]).
		FactorMatrix newU = sv.mapRows(newN * newM, old -> (old % p) * m + (old / p));
		// V' from U: new row j·n+i, old row i·m+j (i ∈ [n], j ∈ [m]).
		FactorMatrix newV = su.mapRows(newM * newP, old -> (old % m) * n + (old / m));
		// W' from W: new row k·n+i, old row i·p+k (i ∈ [n], k ∈ [p]).
		FactorMatrix newW = sw.mapRows(newN * newP, old -> (old % p) * n + (old / p));

		return new NonCubicBilinearAlgorithm(newN, newM, newP, newU, newV, newW);
	}

	/**
	 * Returns the algorithm for the requested cyclic orientation of this
	 * algorithm's format. If {@code (newN, newM, newP)} is reachable via
	 * 0–2 cyclic shifts, the corresponding algorithm is returned;
	 * otherwise empty (non-cyclic permutations like swap-axis are not yet
	 * implemented).
	 */
	public java.util.Optional<NonCubicBilinearAlgorithm> orientAs(int newN, int newM, int newP) {
		// Try all 6 elements of the S₃ orbit: 3 cyclic shifts of this, plus
		// 3 cyclic shifts of this.transpose(). Together these cover the full
		// symmetric group action on matmul tensor slots (⟨9,11,12⟩ ↔ ⟨9,12,11⟩
		// requires the transpose+cyclic² composition, not just cyclic).
		NonCubicBilinearAlgorithm cur = this;
		for (int i = 0; i < 3; i++) {
			if (cur.n == newN && cur.m == newM && cur.p == newP) {
				return java.util.Optional.of(cur);
			}
			cur = cur.cyclicShift();
		}
		NonCubicBilinearAlgorithm t = this.transpose();
		for (int i = 0; i < 3; i++) {
			if (t.n == newN && t.m == newM && t.p == newP) {
				return java.util.Optional.of(t);
			}
			t = t.cyclicShift();
		}
		return java.util.Optional.empty();
	}

	/**
	 * The 6 S₃ axis-role orientations, in {@link #orientAs} search order, each as the permutation
	 * {@code perm[targetAxis] = sourceAxis}. Row k is reachable by {@link #applyOrientation}(k):
	 * codes 0–2 are {@code cyclicShift^k} of {@code this}; codes 3–5 are {@code transpose()} then
	 * {@code cyclicShift^(k-3)}. ({@code cyclicShift}: (n,m,p)→(m,p,n); {@code transpose}: (n,m,p)→(p,m,n).)
	 */
	public static final int[][] ORIENT_PERMS = {
			{ 0, 1, 2 }, { 1, 2, 0 }, { 2, 0, 1 }, // id, cyc, cyc²
			{ 2, 1, 0 }, { 1, 0, 2 }, { 0, 2, 1 } // T, T·cyc, T·cyc²
	};

	/** Apply the {@code code}-th S₃ orientation (see {@link #ORIENT_PERMS}). */
	public NonCubicBilinearAlgorithm applyOrientation(int code) {
		NonCubicBilinearAlgorithm a = (code < 3) ? this : this.transpose();
		for (int i = 0; i < code % 3; i++) {
			a = a.cyclicShift();
		}
		return a;
	}

	/**
	 * The EXPLICIT axis-role permutation {@code perm[targetAxis] = sourceAxis} that {@link #orientAs}
	 * would pick to reach {@code (newN,newM,newP)} — i.e. the first of {@link #ORIENT_PERMS} whose
	 * orientation matches the requested shape. Empty if unreachable. Used to make an {@code OrientAs}
	 * lineage op UNAMBIGUOUS (record this perm instead of re-inferring it at replay, where a future
	 * {@code orientAs} change could silently pick a different valid orientation when dims repeat).
	 */
	public java.util.Optional<int[]> orientPermFor(int newN, int newM, int newP) {
		for (int code = 0; code < 6; code++) {
			NonCubicBilinearAlgorithm o = applyOrientation(code);
			if (o.n == newN && o.m == newM && o.p == newP) {
				return java.util.Optional.of(ORIENT_PERMS[code].clone());
			}
		}
		return java.util.Optional.empty();
	}

	/**
	 * Shape-only variant of {@link #orientPermFor}: the axis-role perm {@code [targetAxis]=sourceAxis}
	 * that orients {@code (sn,sm,sp)} to {@code (tn,tm,tp)} (the first matching {@link #ORIENT_PERMS}).
	 * Depends only on the shapes (the oriented shape is {@code (src[perm[0]],src[perm[1]],src[perm[2]])}),
	 * so a constructor can stamp it without holding the alg. Empty if the shapes aren't S₃-related.
	 */
	public static java.util.Optional<int[]> orientPermForShapes(int sn, int sm, int sp, int tn, int tm, int tp) {
		int[] src = { sn, sm, sp };
		for (int[] perm : ORIENT_PERMS) {
			if (src[perm[0]] == tn && src[perm[1]] == tm && src[perm[2]] == tp) {
				return java.util.Optional.of(perm.clone());
			}
		}
		return java.util.Optional.empty();
	}

	/** Re-orient by an EXPLICIT axis-role permutation {@code perm[targetAxis] = sourceAxis} (one of
	 *  {@link #ORIENT_PERMS}) — deterministic, no shape search. Throws if {@code perm} is not a known
	 *  S₃ orientation. */
	public NonCubicBilinearAlgorithm orientByPerm(int[] perm) {
		for (int code = 0; code < 6; code++) {
			if (java.util.Arrays.equals(ORIENT_PERMS[code], perm)) {
				return applyOrientation(code);
			}
		}
		throw new IllegalArgumentException("not an S₃ orientation perm: " + java.util.Arrays.toString(perm));
	}
}
