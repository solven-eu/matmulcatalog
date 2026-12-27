package eu.solven.matmul.recombination;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Random;

import eu.solven.matmul.FactorMatrix;
import eu.solven.matmul.NonCubicBilinearAlgorithm;

/**
 * Dead products of an uneven block recombination, and the leaf orientation that maximises them.
 *
 * <p>On uneven blocks a base product's operand is a <em>sum of blocks of different sizes</em> embedded
 * top-left in the sub-block: Strassen's {@code A11 + A22} with {@code A11} 6×5 and {@code A22} 5×6 is a
 * 6×6 operand whose entry (5,5) no block reaches. {@link Recombination#constructWithAllocation} skips
 * those padded entries, so a leaf product whose U (or V, or W) column lies entirely on such entries
 * embeds as a <em>zero</em> column: a product that computes nothing, yet is counted in the rank. Aviv
 * Orly's ⟨11,11,20⟩:1510 (issue #32) is exactly the 1511 recombination minus one such product.</p>
 *
 * <p>Which leaf products die depends on how the leaf is laid on the sub-block: relabelling the leaf's
 * indices on each axis ({@code Lineage.AxisPermute}) moves its single-entry products onto the dead
 * cells. {@link #plan} chooses that relabelling for one leaf shape, jointly over every base product
 * the leaf fills (one leaf per oriented shape, {@code LineageReplayer.applyRecomb}). It is a greedy
 * with restarts: the count is a <b>bound</b> (a valid lower bound on what dies; a better relabelling,
 * or a GL change of basis of the leaf, may kill more).</p>
 *
 * <p>The products die in the built scheme; {@code Lineage.Dce} removes them at replay.</p>
 */
public final class RecombinationDce {

	private RecombinationDce() {}

	/**
	 * The live cells of one base product's sub-block operands: {@code liveU[i·b+j]} iff some block of
	 * the product's U support reaches entry (i,j) of the {@code a×b} operand (same for V over
	 * {@code b×c}, W over {@code a×c}).
	 */
	public record BlockMasks(int k, int a, int b, int c, boolean[] liveU, boolean[] liveV, boolean[] liveW) {
		public String shapeKey() {
			return a + "x" + b + "x" + c;
		}
	}

	/** Per base product (null for an empty sub-block). */
	public static BlockMasks[] masks(NonCubicBilinearAlgorithm base, int[] allocA, int[] allocB, int[] allocC) {
		int[][] sizes = Recombination.recombineWithAllocation(base, (x, y, z) -> 0, allocA, allocB, allocC)
				.smallMatrixSizes;
		BlockMasks[] out = new BlockMasks[base.r];
		for (int k = 0; k < base.r; k++) {
			int a = sizes[k][0], b = sizes[k][1], c = sizes[k][2];
			if (a == 0 || b == 0 || c == 0) continue;
			out[k] = new BlockMasks(k, a, b, c, live(base.u(), k, base.m, allocA, allocB, a, b),
					live(base.v(), k, base.p, allocB, allocC, b, c), live(base.w(), k, base.p, allocA, allocC, a, c));
		}
		return out;
	}

	private static boolean[] live(FactorMatrix f, int k, int baseCols, int[] allocRow, int[] allocCol, int rows,
			int cols) {
		boolean[] live = new boolean[rows * cols];
		f.forEachInColumn(k, (row, val) -> {
			if (val == 0.0) return;
			int bi = row / baseCols, bj = row % baseCols;
			int ri = Math.min(rows, allocRow[bi]), cj = Math.min(cols, allocCol[bj]);
			for (int i = 0; i < ri; i++) {
				for (int j = 0; j < cj; j++) live[i * cols + j] = true;
			}
		});
		return live;
	}

	/** Does any mask have a dead cell? (No dead cell: no product can die, skip the planning.) */
	public static boolean anyDeadCell(BlockMasks m) {
		return !all(m.liveU) || !all(m.liveV) || !all(m.liveW);
	}

	private static boolean all(boolean[] b) {
		for (boolean x : b) if (!x) return false;
		return true;
	}

	/**
	 * A relabelling of a leaf ({@code perm*[old] = new}, {@code Lineage.AxisPermute} semantics) and the
	 * number of leaf products it kills, summed over the base products the leaf fills.
	 */
	public record Plan(int[] permN, int[] permM, int[] permP, int dead, List<long[][][]> isos) {
		public Plan(int[] permN, int[] permM, int[] permP, int dead) {
			this(permN, permM, permP, dead, List.of());
		}

		/** No relabelling (the isotropies, if any, are applied first, then the permutation). */
		public boolean identity() {
			return isId(permN) && isId(permM) && isId(permP);
		}

		private static boolean isId(int[] p) {
			for (int i = 0; i < p.length; i++) if (p[i] != i) return false;
			return true;
		}
	}

	/** Supports of a leaf's products: {@code [q][f]} = list of (row, col) cells of factor f ∈ {U,V,W}. */
	private static int[][][][] supports(NonCubicBilinearAlgorithm kernel) {
		int[][][][] out = new int[kernel.r][3][][];
		FactorMatrix[] fs = { kernel.u(), kernel.v(), kernel.w() };
		int[] cols = { kernel.m, kernel.p, kernel.p };
		for (int f = 0; f < 3; f++) {
			for (int q = 0; q < kernel.r; q++) {
				List<int[]> cells = new ArrayList<>();
				int cc = cols[f];
				fs[f].forEachInColumn(q, (row, val) -> {
					if (val != 0.0) cells.add(new int[] { row / cc, row % cc });
				});
				out[q][f] = cells.toArray(new int[0][]);
			}
		}
		return out;
	}

	/** Number of {@code kernel} products dead under {@code plan} over the given masks. */
	public static int countDead(NonCubicBilinearAlgorithm kernel, List<BlockMasks> masks, int[] permN, int[] permM,
			int[] permP) {
		return countDead(supports(kernel), masks, permN, permM, permP);
	}

	private static int countDead(int[][][][] sup, List<BlockMasks> masks, int[] pn, int[] pm, int[] pp) {
		int dead = 0;
		for (BlockMasks bm : masks) {
			for (int[][][] q : sup) {
				if (deadUnder(q, bm, pn, pm, pp)) dead++;
			}
		}
		return dead;
	}

	private static boolean deadUnder(int[][][] q, BlockMasks bm, int[] pn, int[] pm, int[] pp) {
		return allDead(q[0], bm.liveU, bm.b, pn, pm) || allDead(q[1], bm.liveV, bm.c, pm, pp)
				|| allDead(q[2], bm.liveW, bm.c, pn, pp);
	}

	private static boolean allDead(int[][] cells, boolean[] live, int cols, int[] pr, int[] pc) {
		for (int[] cell : cells) {
			if (live[pr[cell[0]] * cols + pc[cell[1]]]) return false;
		}
		return true;
	}

	/**
	 * Greedy relabelling of {@code kernel} (shape {@code a×b×c}, the shape of every mask) that maximises
	 * its dead products over {@code masks}: candidate kills (a leaf product, one factor, one base
	 * product) are placed one by one, smallest support first, each extending the partial relabelling
	 * when it can; {@code restarts} shuffled orders keep the best. Identity when nothing can die.
	 */
	public static Plan plan(NonCubicBilinearAlgorithm kernel, List<BlockMasks> masks, int restarts, long seed) {
		int a = kernel.n, b = kernel.m, c = kernel.p;
		int[][][][] sup = supports(kernel);
		int[] idN = identity(a), idM = identity(b), idP = identity(c);
		Plan best = new Plan(idN, idM, idP, countDead(sup, masks, idN, idM, idP));
		boolean anyDead = false;
		for (BlockMasks bm : masks) anyDead |= anyDeadCell(bm);
		if (!anyDead) return best;
		// candidates: (q, f, mask index), restricted to small supports (a dead cell region is small).
		List<int[]> cands = new ArrayList<>();
		for (int mi = 0; mi < masks.size(); mi++) {
			BlockMasks bm = masks.get(mi);
			int[] deadCells = { countFalse(bm.liveU), countFalse(bm.liveV), countFalse(bm.liveW) };
			for (int q = 0; q < sup.length; q++) {
				for (int f = 0; f < 3; f++) {
					int s = sup[q][f].length;
					if (s > 0 && s <= deadCells[f]) cands.add(new int[] { q, f, mi, s });
				}
			}
		}
		if (cands.isEmpty()) return best;
		Random rnd = new Random(seed);
		for (int it = 0; it <= restarts; it++) {
			List<int[]> order = new ArrayList<>(cands);
			if (it > 0) java.util.Collections.shuffle(order, rnd);
			order.sort((x, y) -> Integer.compare(x[3], y[3])); // stable: shuffled within a support size
			int[] pn = filled(a), pm = filled(b), pp = filled(c);
			boolean[] un = new boolean[a], um = new boolean[b], up = new boolean[c];
			for (int[] cand : order) {
				int[][] cells = sup[cand[0]][cand[1]];
				BlockMasks bm = masks.get(cand[2]);
				int f = cand[1];
				int[] pr = f == 0 ? pn : f == 1 ? pm : pn;
				int[] pc = f == 0 ? pm : f == 1 ? pp : pp;
				boolean[] ur = f == 0 ? un : f == 1 ? um : un;
				boolean[] uc = f == 0 ? um : f == 1 ? up : up;
				boolean[] live = f == 0 ? bm.liveU : f == 1 ? bm.liveV : bm.liveW;
				int cols = f == 0 ? bm.b : bm.c;
				tryPlace(cells, pr, pc, ur, uc, live, cols);
			}
			complete(pn, un);
			complete(pm, um);
			complete(pp, up);
			int dead = countDead(sup, masks, pn, pm, pp);
			if (dead > best.dead) best = new Plan(pn, pm, pp, dead);
		}
		return best;
	}

	/** Extend the partial maps so every cell of {@code cells} lands on a dead cell; false (unchanged) if
	 *  no extension with ≤ 4 new assignments does. */
	private static boolean tryPlace(int[][] cells, int[] pr, int[] pc, boolean[] ur, boolean[] uc, boolean[] live,
			int cols) {
		List<Integer> freeR = new ArrayList<>(), freeC = new ArrayList<>();
		for (int[] cell : cells) {
			if (pr[cell[0]] < 0 && !freeR.contains(cell[0])) freeR.add(cell[0]);
			if (pc[cell[1]] < 0 && !freeC.contains(cell[1])) freeC.add(cell[1]);
		}
		if (freeR.size() + freeC.size() > 4) return false;
		// already fully assigned: just check
		if (freeR.isEmpty() && freeC.isEmpty()) return allDead(cells, live, cols, pr, pc);
		return assign(0, freeR, freeC, cells, pr, pc, ur, uc, live, cols);
	}

	private static boolean assign(int idx, List<Integer> freeR, List<Integer> freeC, int[][] cells, int[] pr,
			int[] pc, boolean[] ur, boolean[] uc, boolean[] live, int cols) {
		int total = freeR.size() + freeC.size();
		if (idx == total) return allDead(cells, live, cols, pr, pc);
		boolean isRow = idx < freeR.size();
		int old = isRow ? freeR.get(idx) : freeC.get(idx - freeR.size());
		int[] map = isRow ? pr : pc;
		boolean[] used = isRow ? ur : uc;
		// try new indices from the far end first (dead cells sit bottom-right)
		for (int nw = used.length - 1; nw >= 0; nw--) {
			if (used[nw]) continue;
			map[old] = nw;
			used[nw] = true;
			if (partialOk(cells, pr, pc, live, cols) && assign(idx + 1, freeR, freeC, cells, pr, pc, ur, uc, live, cols)) {
				return true;
			}
			map[old] = -1;
			used[nw] = false;
		}
		return false;
	}

	private static boolean partialOk(int[][] cells, int[] pr, int[] pc, boolean[] live, int cols) {
		for (int[] cell : cells) {
			int r = pr[cell[0]], c = pc[cell[1]];
			if (r >= 0 && c >= 0 && live[r * cols + c]) return false;
		}
		return true;
	}

	private static void complete(int[] map, boolean[] used) {
		int next = 0;
		for (int i = 0; i < map.length; i++) {
			if (map[i] >= 0) continue;
			while (used[next]) next++;
			map[i] = next;
			used[next] = true;
		}
	}

	private static int countFalse(boolean[] b) {
		int n = 0;
		for (boolean x : b) if (!x) n++;
		return n;
	}

	private static int[] identity(int n) {
		int[] p = new int[n];
		for (int i = 0; i < n; i++) p[i] = i;
		return p;
	}

	private static int[] filled(int n) {
		int[] p = new int[n];
		Arrays.fill(p, -1);
		return p;
	}

	/** Relabel {@code kernel}'s axes ({@code perm*[old] = new}), exactly (no dense round-trip). */
	public static NonCubicBilinearAlgorithm permute(NonCubicBilinearAlgorithm k, int[] pn, int[] pm, int[] pp) {
		int n = k.n, m = k.m, p = k.p;
		eu.solven.matmul.ExactColumnsBuilder u = new eu.solven.matmul.ExactColumnsBuilder(n * m, k.r);
		eu.solven.matmul.ExactColumnsBuilder v = new eu.solven.matmul.ExactColumnsBuilder(m * p, k.r);
		eu.solven.matmul.ExactColumnsBuilder w = new eu.solven.matmul.ExactColumnsBuilder(n * p, k.r);
		for (int q = 0; q < k.r; q++) {
			copySorted(u, q, k.u(), m, pn, pm);
			copySorted(v, q, k.v(), p, pm, pp);
			copySorted(w, q, k.w(), p, pn, pp);
		}
		return NonCubicBilinearAlgorithm.fromFactors(n, m, p, u.build(), v.build(), w.build());
	}

	private static void copySorted(eu.solven.matmul.ExactColumnsBuilder out, int col, FactorMatrix src, int cols,
			int[] pr, int[] pc) {
		java.util.TreeMap<Integer, eu.solven.matmul.Rational> m = new java.util.TreeMap<>();
		eu.solven.matmul.ExactColumnsBuilder.forEachExact(src, col, (row, q) -> {
			if (q.signum() != 0) m.put(pr[row / cols] * cols + pc[row % cols], q);
		});
		out.exact(col, m.keySet().stream().mapToInt(Integer::intValue).toArray(),
				m.values().toArray(new eu.solven.matmul.Rational[0]));
	}

	/**
	 * Drop the products with an all-zero U, V or W column (they add nothing to the tensor): the replay of
	 * {@code Lineage.Dce}. Exact, column order otherwise kept.
	 */
	public static NonCubicBilinearAlgorithm dropDeadProducts(NonCubicBilinearAlgorithm a) {
		List<Integer> kept = new ArrayList<>();
		for (int q = 0; q < a.r; q++) {
			if (nonZero(a.u(), q) && nonZero(a.v(), q) && nonZero(a.w(), q)) kept.add(q);
		}
		if (kept.size() == a.r) return a;
		int r2 = kept.size();
		eu.solven.matmul.ExactColumnsBuilder u = new eu.solven.matmul.ExactColumnsBuilder(a.n * a.m, r2);
		eu.solven.matmul.ExactColumnsBuilder v = new eu.solven.matmul.ExactColumnsBuilder(a.m * a.p, r2);
		eu.solven.matmul.ExactColumnsBuilder w = new eu.solven.matmul.ExactColumnsBuilder(a.n * a.p, r2);
		for (int c = 0; c < r2; c++) {
			int q = kept.get(c);
			u.copy(c, a.u(), q, java.util.function.IntUnaryOperator.identity());
			v.copy(c, a.v(), q, java.util.function.IntUnaryOperator.identity());
			w.copy(c, a.w(), q, java.util.function.IntUnaryOperator.identity());
		}
		return NonCubicBilinearAlgorithm.fromFactors(a.n, a.m, a.p, u.build(), v.build(), w.build());
	}

	private static boolean nonZero(FactorMatrix f, int col) {
		boolean[] any = { false };
		f.forEachInColumn(col, (row, val) -> {
			if (val != 0.0) any[0] = true;
		});
		return any[0];
	}

	// ── change of basis (Lineage.Isotropy) ─────────────────────────────────────────────────────────

	/**
	 * Replay of {@code Lineage.Isotropy}: {@code (U, V, W) → (Pᵀ U Q⁻ᵀ, Qᵀ V R⁻ᵀ, P⁻¹ W R)} per product
	 * (from {@code AB = P⁻¹ (P A Q⁻¹)(Q B R⁻¹) R}), exact. {@code null} = identity.
	 */
	public static NonCubicBilinearAlgorithm isotropy(NonCubicBilinearAlgorithm k, long[][] p, long[][] q, long[][] r) {
		eu.solven.matmul.Rational[][] P = rat(p, k.n), Q = rat(q, k.m), R = rat(r, k.p);
		eu.solven.matmul.Rational[][] Pi = inverse(P), Qi = inverse(Q), Ri = inverse(R);
		// U' = Pᵀ U Qiᵀ : U'[a][b] = Σ P[i][a] U[i][j] Qi[b][j]
		eu.solven.matmul.ExactColumnsBuilder u = new eu.solven.matmul.ExactColumnsBuilder(k.n * k.m, k.r);
		eu.solven.matmul.ExactColumnsBuilder v = new eu.solven.matmul.ExactColumnsBuilder(k.m * k.p, k.r);
		eu.solven.matmul.ExactColumnsBuilder w = new eu.solven.matmul.ExactColumnsBuilder(k.n * k.p, k.r);
		for (int c = 0; c < k.r; c++) {
			sandwich(u, c, k.u(), k.n, k.m, transpose(P), transpose(Qi));
			sandwich(v, c, k.v(), k.m, k.p, transpose(Q), transpose(Ri));
			sandwich(w, c, k.w(), k.n, k.p, Pi, R);
		}
		return NonCubicBilinearAlgorithm.fromFactors(k.n, k.m, k.p, u.build(), v.build(), w.build());
	}

	/** Column {@code c} of {@code out} = {@code L · F_c · Rt} with {@code F_c} the {@code rows×cols} matrix of
	 *  column {@code c} of {@code f}. */
	private static void sandwich(eu.solven.matmul.ExactColumnsBuilder out, int c, FactorMatrix f, int rows, int cols,
			eu.solven.matmul.Rational[][] L, eu.solven.matmul.Rational[][] Rt) {
		java.util.TreeMap<Integer, eu.solven.matmul.Rational> acc = new java.util.TreeMap<>();
		eu.solven.matmul.ExactColumnsBuilder.forEachExact(f, c, (row, val) -> {
			if (val.isZero()) return;
			int i = row / cols, j = row % cols;
			for (int a = 0; a < rows; a++) {
				if (L[a][i].isZero()) continue;
				eu.solven.matmul.Rational li = L[a][i].multiply(val);
				for (int b = 0; b < cols; b++) {
					if (Rt[j][b].isZero()) continue;
					acc.merge(a * cols + b, li.multiply(Rt[j][b]), eu.solven.matmul.Rational::add);
				}
			}
		});
		acc.values().removeIf(eu.solven.matmul.Rational::isZero);
		out.exact(c, acc.keySet().stream().mapToInt(Integer::intValue).toArray(),
				acc.values().toArray(new eu.solven.matmul.Rational[0]));
	}

	private static eu.solven.matmul.Rational[][] rat(long[][] m, int n) {
		eu.solven.matmul.Rational[][] out = new eu.solven.matmul.Rational[n][n];
		for (int i = 0; i < n; i++) {
			for (int j = 0; j < n; j++) {
				out[i][j] = m == null ? (i == j ? eu.solven.matmul.Rational.ONE : eu.solven.matmul.Rational.ZERO)
						: eu.solven.matmul.Rational.of(m[i][j]);
			}
		}
		return out;
	}

	private static eu.solven.matmul.Rational[][] transpose(eu.solven.matmul.Rational[][] m) {
		int n = m.length;
		eu.solven.matmul.Rational[][] t = new eu.solven.matmul.Rational[n][n];
		for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) t[j][i] = m[i][j];
		return t;
	}

	/** Exact Gauss–Jordan inverse; throws if singular. */
	static eu.solven.matmul.Rational[][] inverse(eu.solven.matmul.Rational[][] m) {
		int n = m.length;
		eu.solven.matmul.Rational[][] a = new eu.solven.matmul.Rational[n][2 * n];
		for (int i = 0; i < n; i++) {
			for (int j = 0; j < n; j++) a[i][j] = m[i][j];
			for (int j = 0; j < n; j++) a[i][n + j] = i == j ? eu.solven.matmul.Rational.ONE : eu.solven.matmul.Rational.ZERO;
		}
		for (int col = 0; col < n; col++) {
			int piv = -1;
			for (int r = col; r < n; r++) if (!a[r][col].isZero()) { piv = r; break; }
			if (piv < 0) throw new ArithmeticException("Isotropy: singular matrix");
			eu.solven.matmul.Rational[] tmp = a[piv]; a[piv] = a[col]; a[col] = tmp;
			eu.solven.matmul.Rational pv = a[col][col];
			eu.solven.matmul.Rational inv = new eu.solven.matmul.Rational(pv.den(), pv.num());
			for (int j = 0; j < 2 * n; j++) a[col][j] = a[col][j].multiply(inv);
			for (int r = 0; r < n; r++) {
				if (r == col || a[r][col].isZero()) continue;
				eu.solven.matmul.Rational fct = a[r][col];
				for (int j = 0; j < 2 * n; j++) a[r][j] = a[r][j].subtract(fct.multiply(a[col][j]));
			}
		}
		eu.solven.matmul.Rational[][] out = new eu.solven.matmul.Rational[n][n];
		for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) out[i][j] = a[i][n + j];
		return out;
	}

	/**
	 * A unimodular integer matrix {@code X} with {@code X e_t = x}, when {@code x} has an entry ±1
	 * (else {@code null}): the identity with column {@code t} replaced by {@code x} — and, when
	 * {@code x_t ≠ ±1}, column {@code s} (where {@code x_s = ±1}) replaced by {@code e_t}.
	 */
	static long[][] completeToUnimodular(long[] x, int t) {
		int n = x.length;
		int s = -1;
		if (Math.abs(x[t]) == 1) s = t;
		else for (int i = 0; i < n; i++) if (Math.abs(x[i]) == 1) { s = i; break; }
		if (s < 0) return null;
		long[][] X = new long[n][n];
		for (int i = 0; i < n; i++) X[i][i] = 1;
		for (int i = 0; i < n; i++) X[i][t] = x[i];
		if (s != t) {
			for (int i = 0; i < n; i++) X[i][s] = 0;
			X[t][s] = 1;
		}
		return X;
	}

	/** Exact integer inverse of a unimodular matrix (null if not integral). */
	static long[][] integerInverse(long[][] X) {
		eu.solven.matmul.Rational[][] inv = inverse(rat(X, X.length));
		long[][] out = new long[X.length][X.length];
		for (int i = 0; i < X.length; i++) {
			for (int j = 0; j < X.length; j++) {
				if (!inv[i][j].isInteger()) return null;
				out[i][j] = inv[i][j].num().longValueExact();
			}
		}
		return out;
	}

	/**
	 * A change of basis that moves factor {@code f} (0=U, 1=V, 2=W) of leaf product {@code q} onto the
	 * single cell {@code (a, b)} of that factor, when the factor is a rank-one integer matrix
	 * {@code x yᵀ} whose vectors each have an entry ±1. Returns {@code {P, Q, R}} for
	 * {@code Lineage.Isotropy} (identity = null), or {@code null}.
	 *
	 * <p>U' = Pᵀ U Q⁻ᵀ = (Pᵀx)(Q⁻¹y)ᵀ: take {@code Pᵀ = X⁻¹} (X e_a = x) and {@code Q = Y} (Y e_b = y).
	 * V' = Qᵀ V R⁻ᵀ: {@code Qᵀ = X⁻¹}, {@code R = Y}. W' = P⁻¹ W R = (P⁻¹x)(Rᵀy)ᵀ: {@code P = X},
	 * {@code Rᵀ = Y⁻¹}.</p>
	 */
	public static long[][][] isotropyToCell(NonCubicBilinearAlgorithm k, int f, int q, int a, int b) {
		FactorMatrix fm = f == 0 ? k.u() : f == 1 ? k.v() : k.w();
		int rows = f == 0 ? k.n : f == 1 ? k.m : k.n;
		int cols = f == 0 ? k.m : k.p;
		long[][] x_y = rankOneInteger(fm, q, rows, cols);
		if (x_y == null) return null;
		long[][] X = completeToUnimodular(x_y[0], a), Y = completeToUnimodular(x_y[1], b);
		if (X == null || Y == null) return null;
		long[][] Xi = integerInverse(X), Yi = integerInverse(Y);
		if (Xi == null || Yi == null) return null;
		return switch (f) {
			case 0 -> new long[][][] { transposeL(Xi), Y, null };
			case 1 -> new long[][][] { null, transposeL(Xi), Y };
			default -> new long[][][] { X, null, transposeL(Yi) };
		};
	}

	private static long[][] transposeL(long[][] m) {
		long[][] t = new long[m.length][m.length];
		for (int i = 0; i < m.length; i++) for (int j = 0; j < m.length; j++) t[j][i] = m[i][j];
		return t;
	}

	/** {@code {x, y}} with column {@code q} = {@code x yᵀ} (integers, x primitive-ish), or null if not
	 *  rank one with integer entries. */
	static long[][] rankOneInteger(FactorMatrix fm, int q, int rows, int cols) {
		double[][] m = new double[rows][cols];
		boolean[] any = { false };
		fm.forEachInColumn(q, (row, val) -> {
			m[row / cols][row % cols] = val;
			if (val != 0) any[0] = true;
		});
		if (!any[0]) return null;
		int i0 = -1;
		for (int i = 0; i < rows && i0 < 0; i++) for (int j = 0; j < cols; j++) if (m[i][j] != 0) { i0 = i; break; }
		double[] y = m[i0].clone();
		// x_i = m[i][j*] / y[j*] for a pivot j* with y ≠ 0; check every row is x_i·y
		int jp = -1;
		for (int j = 0; j < cols; j++) if (y[j] != 0) { jp = j; break; }
		long[] xl = new long[rows], yl = new long[cols];
		for (int j = 0; j < cols; j++) {
			if (y[j] != Math.rint(y[j])) return null;
			yl[j] = (long) y[j];
		}
		for (int i = 0; i < rows; i++) {
			double xi = m[i][jp] / y[jp];
			if (xi != Math.rint(xi)) return null;
			for (int j = 0; j < cols; j++) if (Math.abs(m[i][j] - xi * y[j]) > 1e-12) return null;
			xl[i] = (long) xi;
		}
		return new long[][] { xl, yl };
	}

	/**
	 * {@link #plan} or, when it kills more, a change of basis ({@link #isotropyToCell}) that moves a
	 * rank-one factor shared (up to scale) by the most leaf products onto a dead cell. Each candidate is
	 * checked by transforming the leaf and counting.
	 */
	public static Plan planWithIsotropy(NonCubicBilinearAlgorithm kernel, List<BlockMasks> masks, int restarts,
			long seed) {
		Plan best = plan(kernel, masks, restarts, seed);
		boolean anyDead = false;
		for (BlockMasks bm : masks) anyDead |= anyDeadCell(bm);
		if (!anyDead) return best;
		// Rounds of one change of basis each (each round must raise the count), then a relabelling.
		List<long[][][]> isos = new ArrayList<>();
		NonCubicBilinearAlgorithm cur = kernel;
		int curDead = countDead(kernel, masks, identity(kernel.n), identity(kernel.m), identity(kernel.p));
		for (int round = 0; round < 4; round++) {
			long[][][] step = bestIsotropy(cur, masks, curDead);
			if (step == null) break;
			cur = isotropy(cur, step[0], step[1], step[2]);
			isos.add(step);
			curDead = countDead(cur, masks, identity(cur.n), identity(cur.m), identity(cur.p));
		}
		if (isos.isEmpty()) return best;
		Plan after = plan(cur, masks, restarts, seed);
		if (after.dead() > best.dead()) {
			best = new Plan(after.permN(), after.permM(), after.permP(), after.dead(), List.copyOf(isos));
		}
		return best;
	}

	/** The single change of basis that most raises the dead count above {@code baseline}, or null. */
	private static long[][][] bestIsotropy(NonCubicBilinearAlgorithm kernel, List<BlockMasks> masks, int baseline) {
		int[] idN = identity(kernel.n), idM = identity(kernel.m), idP = identity(kernel.p);
		FactorMatrix[] fs = { kernel.u(), kernel.v(), kernel.w() };
		java.util.Map<String, Integer>[] classSize = new java.util.Map[3];
		String[][] keyOf = new String[3][kernel.r];
		for (int f = 0; f < 3; f++) {
			classSize[f] = new java.util.HashMap<>();
			for (int q = 0; q < kernel.r; q++) {
				keyOf[f][q] = propKey(fs[f], q);
				classSize[f].merge(keyOf[f][q], 1, Integer::sum);
			}
		}
		record Cand(int f, int q, int a, int b, int score) {}
		List<Cand> cands = new ArrayList<>();
		for (int f = 0; f < 3; f++) {
			java.util.Set<String> tried = new java.util.HashSet<>();
			for (BlockMasks bm : masks) {
				boolean[] live = f == 0 ? bm.liveU : f == 1 ? bm.liveV : bm.liveW;
				int cols = f == 0 ? bm.b : bm.c;
				for (int cell = 0; cell < live.length; cell++) {
					if (live[cell]) continue;
					int a = cell / cols, b = cell % cols;
					int masksDead = 0;
					for (BlockMasks o : masks) {
						boolean[] ol = f == 0 ? o.liveU : f == 1 ? o.liveV : o.liveW;
						if (!ol[cell]) masksDead++;
					}
					for (int q = 0; q < kernel.r; q++) {
						if (!tried.add(f + ":" + cell + ":" + keyOf[f][q])) continue;
						cands.add(new Cand(f, q, a, b, classSize[f].get(keyOf[f][q]) * masksDead));
					}
				}
			}
		}
		cands.sort((x, y) -> Integer.compare(y.score, x.score));
		long[][][] best = null;
		int bestDead = baseline;
		int checked = 0;
		for (Cand c : cands) {
			if (checked >= 16) break;
			long[][][] iso = isotropyToCell(kernel, c.f, c.q, c.a, c.b);
			if (iso == null) continue;
			checked++;
			NonCubicBilinearAlgorithm t = isotropy(kernel, iso[0], iso[1], iso[2]);
			int dead = countDead(t, masks, idN, idM, idP);
			if (dead > bestDead) {
				bestDead = dead;
				best = iso;
			}
		}
		return best;
	}

	/** Key of a factor column up to a nonzero scalar (first nonzero normalised to 1). */
	private static String propKey(FactorMatrix f, int q) {
		java.util.TreeMap<Integer, Double> m = new java.util.TreeMap<>();
		f.forEachInColumn(q, (row, val) -> {
			if (val != 0) m.put(row, val);
		});
		if (m.isEmpty()) return "0";
		double first = m.firstEntry().getValue();
		StringBuilder sb = new StringBuilder();
		for (java.util.Map.Entry<Integer, Double> e : m.entrySet()) {
			sb.append(e.getKey()).append('=').append(Math.round(e.getValue() / first * 1e9)).append(';');
		}
		return sb.toString();
	}
}
