package eu.solven.matmul.recombination;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Random;
import java.util.TreeMap;

import eu.solven.matmul.ExactColumnsBuilder;
import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.Rational;

/**
 * Kin-row reduction on block recombinations (the {@code KinRowReduction} planned in
 * {@code docs/notes/kin-row-unification.md}): <em>create</em> coincidences by an explicit change of basis
 * of each leaf ({@code Lineage.Isotropy}, de Groote's equivalence), then <em>merge</em> them
 * ({@code Lineage.MergeShared}). The lineage reads {@code MergeShared(Recombination(…, [Isotropy(leaf)…]))}.
 *
 * <p>Changes of basis of the leaves of an uneven block recombination that make products <em>merge</em>
 * (two instances computing the same bilinear form) or <em>die</em> (a factor on cells no block
 * reaches), planned jointly.
 *
 * <h2>Why products can merge</h2>
 * <p>Base product {@code k} feeds its leaf with operand {@code X_k = Σ α_k(IJ)·A_IJ}, each block
 * embedded top-left. On uneven blocks a leaf cell is reached by a <em>subset</em> of those blocks:
 * with Strassen on rows {@code 4+3} and inner {@code 7+6}, row 3 of {@code A11 + A22} reads {@code A11}
 * only — the same form as row 3 of {@code A21 − A11} (up to sign). Call {@code x} an <em>agreement
 * cell</em> of {@code (k,k')} when the forms {@code k} and {@code k'} read at {@code x} are
 * proportional. A leaf product {@code t} used by both {@code k} and {@code k'} (same leaf shape) whose
 * {@code u} and {@code v} lie on agreement cells computes the same multiplication twice: the two
 * instances merge into one whose {@code w} is the sum (and likewise for {@code (u,w)}, {@code (v,w)}).
 * {@link SharedFactorMerge} does the merge; this class makes it happen.</p>
 *
 * <h2>Placing a product by a change of basis</h2>
 * <p>{@code Lineage.Isotropy} maps a leaf product {@code u = a bᵀ, v = c dᵀ, w = e fᵀ} (rank-one
 * factors) to {@code (Pᵀa)(Q⁻¹b)ᵀ, (Qᵀc)(R⁻¹d)ᵀ, (P⁻¹e)(Rᵀf)ᵀ}. Putting {@code u} on the single cell
 * {@code (i,j)} is a <em>column</em> constraint ({@code P⁻ᵀ e_i ∝ a}, {@code Q e_j ∝ b}); putting {@code v}
 * on {@code (j',l)} is a <em>dual</em> constraint on {@code Q} ({@code Qᵀc ∝ e_j'}, i.e. {@code c} orthogonal
 * to every column of {@code Q} but {@code j'}) and a column constraint on {@code R}; {@code w} gives dual
 * constraints on {@code P⁻ᵀ} and {@code R}. Each of the three spaces of a leaf collects such constraints;
 * {@link Space#solve} returns an invertible matrix meeting them, or {@code null}. A greedy with restarts
 * accepts merge and kill candidates one by one while every space stays solvable, then the
 * recombination is built and compressed exactly: the rank it reports is the truth, the plan only a
 * proposal. Everything is a <b>bound</b> (greedy, single-cell targets, rank-one factors only).</p>
 */
public final class KinRowReduction {
	private KinRowReduction() {}

	/** A recombination: base, allocations, and one leaf per oriented sub-block shape ("axbxc"). */
	public record Recomb(NonCubicBilinearAlgorithm base, int[] allocA, int[] allocB, int[] allocC,
			Map<String, NonCubicBilinearAlgorithm> leaves) {}

	/** A leaf's change of basis ({@code Lineage.Isotropy} arguments; {@code null} = identity). */
	public record LeafIso(long[][] p, long[][] q, long[][] r) {
		public boolean identity() {
			return p == null && q == null && r == null;
		}
	}

	/** Outcome: per sub-block shape its isotropy, the built + compressed scheme, ranks. */
	public record Plan(Map<String, LeafIso> isos, int plainRank, int rank, int merges, int kills,
			NonCubicBilinearAlgorithm alg, List<SharedFactorMerge.Step> steps) {}

	// ── cell forms ──────────────────────────────────────────────────────────────────────────────

	/** {@code forms[k][f][cell]}: key of the global form read at a leaf cell, {@code null} = dead. */
	static String[][][] forms(NonCubicBilinearAlgorithm base, int[] aA, int[] aB, int[] aC, int[][] sizes) {
		int[] cA = cum(aA), cB = cum(aB), cC = cum(aC);
		int M = cB[aB.length], P = cC[aC.length];
		String[][][] out = new String[base.r][3][];
		for (int k = 0; k < base.r; k++) {
			int a = sizes[k][0], b = sizes[k][1], c = sizes[k][2];
			if (a == 0 || b == 0 || c == 0) continue;
			out[k][0] = formsOf(base.u(), k, base.m, aA, aB, cA, cB, M, a, b);
			out[k][1] = formsOf(base.v(), k, base.p, aB, aC, cB, cC, P, b, c);
			out[k][2] = formsOf(base.w(), k, base.p, aA, aC, cA, cC, P, a, c);
		}
		return out;
	}

	private static String[] formsOf(eu.solven.matmul.FactorMatrix f, int k, int baseCols, int[] aR, int[] aC,
			int[] cR, int[] cC, int globalCols, int rows, int cols) {
		List<int[]> blocks = new ArrayList<>();
		List<Rational> coefs = new ArrayList<>();
		ExactColumnsBuilder.forEachExact(f, k, (row, q) -> {
			if (q.isZero()) return;
			blocks.add(new int[] { row / baseCols, row % baseCols });
			coefs.add(q);
		});
		String[] out = new String[rows * cols];
		for (int i = 0; i < rows; i++) {
			for (int j = 0; j < cols; j++) {
				TreeMap<Integer, Rational> form = new TreeMap<>();
				for (int t = 0; t < blocks.size(); t++) {
					int bi = blocks.get(t)[0], bj = blocks.get(t)[1];
					if (i < aR[bi] && j < aC[bj]) form.put((cR[bi] + i) * globalCols + cC[bj] + j, coefs.get(t));
				}
				if (form.isEmpty()) continue;
				Rational inv = SharedFactorMerge.inverse(form.firstEntry().getValue());
				StringBuilder sb = new StringBuilder();
				for (Map.Entry<Integer, Rational> e : form.entrySet())
					sb.append(e.getKey()).append(':').append(e.getValue().multiply(inv)).append(',');
				out[i * cols + j] = sb.toString();
			}
		}
		return out;
	}

	private static int[] cum(int[] a) {
		int[] c = new int[a.length + 1];
		for (int i = 0; i < a.length; i++) c[i + 1] = c[i] + a[i];
		return c;
	}

	// ── rank-one factors ────────────────────────────────────────────────────────────────────────

	/** {@code x = col ⊗ row} of an {@code rows×cols} factor column, or {@code null} if not rank one. */
	record Outer(Rational[] left, Rational[] right) {}

	static Outer rankOne(SharedFactorMerge.Vec x, int rows, int cols) {
		if (x.isZero()) return null;
		int i0 = x.idx()[0] / cols, j0 = x.idx()[0] % cols;
		Rational piv = x.val()[0];
		Rational[] left = zeros(rows), right = zeros(cols);
		Map<Integer, Rational> m = new HashMap<>();
		for (int q = 0; q < x.idx().length; q++) m.put(x.idx()[q], x.val()[q]);
		Rational pinv = SharedFactorMerge.inverse(piv);
		int nl = 0, nr = 0;
		for (int q = 0; q < x.idx().length; q++) {
			int i = x.idx()[q] / cols, j = x.idx()[q] % cols;
			if (j == j0) {
				left[i] = x.val()[q];
				nl++;
			}
			if (i == i0) {
				right[j] = x.val()[q].multiply(pinv);
				nr++;
			}
		}
		if ((long) nl * nr != x.idx().length) return null;
		for (int q = 0; q < x.idx().length; q++) {
			int i = x.idx()[q] / cols, j = x.idx()[q] % cols;
			if (left[i].isZero() || right[j].isZero() || !left[i].multiply(right[j]).equals(x.val()[q])) return null;
		}
		return new Outer(left, right);
	}

	/** Number of rank-one factors over all products (how much room the planner has on a leaf). */
	public static int rankOneFactors(NonCubicBilinearAlgorithm L) {
		int n = 0;
		for (int t = 0; t < L.r; t++) {
			if (rankOne(SharedFactorMerge.column(L.u(), t), L.n, L.m) != null) n++;
			if (rankOne(SharedFactorMerge.column(L.v(), t), L.m, L.p) != null) n++;
			if (rankOne(SharedFactorMerge.column(L.w(), t), L.n, L.p) != null) n++;
		}
		return n;
	}

	// ── constraint spaces ───────────────────────────────────────────────────────────────────────

	/**
	 * Constraints on an invertible {@code D×D} matrix {@code X} (columns {@code x_l}): {@code col[l]}
	 * prescribes {@code x_l ∝ col[l]}; {@code dual[l] = g} prescribes {@code Xᵀg ∝ e_l} (g orthogonal to
	 * every column but {@code x_l}).
	 */
	static final class Space {
		final int dim;
		final Rational[][] col, dual;

		Space(int dim) {
			this.dim = dim;
			this.col = new Rational[dim][];
			this.dual = new Rational[dim][];
		}

		Space copy() {
			Space s = new Space(dim);
			System.arraycopy(col, 0, s.col, 0, dim);
			System.arraycopy(dual, 0, s.dual, 0, dim);
			return s;
		}

		boolean empty() {
			for (int l = 0; l < dim; l++) if (col[l] != null || dual[l] != null) return false;
			return true;
		}

		boolean addCol(int l, Rational[] v) {
			if (col[l] != null) return parallel(col[l], v);
			col[l] = v;
			return true;
		}

		boolean addDual(int l, Rational[] g) {
			if (dual[l] != null) return parallel(dual[l], g);
			dual[l] = g;
			return true;
		}

		/** An invertible {@code X} (columns) meeting every constraint, or {@code null}. */
		Rational[][] solve() {
			for (int l = 0; l < dim; l++) {
				if (col[l] == null) continue;
				for (int i = 0; i < dim; i++) {
					if (dual[i] == null) continue;
					boolean zero = dot(col[l], dual[i]).isZero();
					if (i != l && !zero) return null;
					if (i == l && zero) return null;
				}
			}
			Rational[][] X = new Rational[dim][];
			Echelon ech = new Echelon(dim);
			for (int l = 0; l < dim; l++) {
				if (col[l] == null) continue;
				if (!ech.add(col[l])) return null;
				X[l] = col[l];
			}
			Random rnd = new Random(31L * dim);
			for (int l = 0; l < dim; l++) {
				if (X[l] != null) continue;
				List<Rational[]> rows = new ArrayList<>();
				for (int i = 0; i < dim; i++) if (i != l && dual[i] != null) rows.add(dual[i]);
				List<Rational[]> ns = nullspace(rows, dim);
				Rational[] pick = null;
				List<Rational[]> tries = new ArrayList<>();
				// prefer e_l (keeps the change of basis close to the identity), then the basis
				Rational[] el = zeros(dim);
				el[l] = Rational.ONE;
				boolean elOk = true;
				for (Rational[] g : rows) if (!dot(el, g).isZero()) elOk = false;
				if (elOk) tries.add(el);
				tries.addAll(ns);
				for (int t = 0; t < 24 && ns.size() > 1; t++) {
					Rational[] comb = zeros(dim);
					for (Rational[] b : ns) {
						long c = rnd.nextInt(5) - 2;
						if (c == 0) continue;
						for (int q = 0; q < dim; q++) comb[q] = comb[q].add(b[q].multiply(Rational.of(c)));
					}
					tries.add(comb);
				}
				for (Rational[] cand : tries) {
					if (isZero(cand)) continue;
					if (dual[l] != null && dot(cand, dual[l]).isZero()) continue;
					if (ech.add(cand)) {
						pick = cand;
						break;
					}
				}
				if (pick == null) return null;
				X[l] = pick;
			}
			return X;
		}
	}

	/** Incremental exact independence test. */
	static final class Echelon {
		final int dim;
		final List<Rational[]> rows = new ArrayList<>();
		final List<Integer> piv = new ArrayList<>();

		Echelon(int dim) {
			this.dim = dim;
		}

		boolean add(Rational[] v0) {
			Rational[] v = v0.clone();
			for (int e = 0; e < rows.size(); e++) {
				int p = piv.get(e);
				if (v[p].isZero()) continue;
				Rational f = v[p].multiply(SharedFactorMerge.inverse(rows.get(e)[p]));
				for (int q = 0; q < dim; q++) if (!rows.get(e)[q].isZero()) v[q] = v[q].subtract(f.multiply(rows.get(e)[q]));
			}
			for (int q = 0; q < dim; q++) {
				if (!v[q].isZero()) {
					rows.add(v);
					piv.add(q);
					return true;
				}
			}
			return false;
		}
	}

	/** Integer basis of {@code {x : g·x = 0 ∀ g ∈ rows}}. */
	static List<Rational[]> nullspace(List<Rational[]> rows, int dim) {
		List<Rational[]> R = new ArrayList<>();
		for (Rational[] r : rows) R.add(r.clone());
		int[] pivCol = new int[R.size()];
		int rank = 0;
		for (int c = 0; c < dim && rank < R.size(); c++) {
			int pr = -1;
			for (int r = rank; r < R.size(); r++) if (!R.get(r)[c].isZero()) { pr = r; break; }
			if (pr < 0) continue;
			Collections.swap(R, rank, pr);
			Rational inv = SharedFactorMerge.inverse(R.get(rank)[c]);
			Rational[] prow = R.get(rank);
			for (int q = 0; q < dim; q++) prow[q] = prow[q].multiply(inv);
			for (int r = 0; r < R.size(); r++) {
				if (r == rank || R.get(r)[c].isZero()) continue;
				Rational f = R.get(r)[c];
				Rational[] row = R.get(r);
				for (int q = 0; q < dim; q++) if (!prow[q].isZero()) row[q] = row[q].subtract(f.multiply(prow[q]));
			}
			pivCol[rank++] = c;
		}
		boolean[] isPiv = new boolean[dim];
		for (int r = 0; r < rank; r++) isPiv[pivCol[r]] = true;
		List<Rational[]> out = new ArrayList<>();
		for (int f = 0; f < dim; f++) {
			if (isPiv[f]) continue;
			Rational[] x = zeros(dim);
			x[f] = Rational.ONE;
			for (int r = 0; r < rank; r++) x[pivCol[r]] = R.get(r)[f].negate();
			out.add(integral(x));
		}
		return out;
	}

	// ── candidates and the greedy ───────────────────────────────────────────────────────────────

	/** A product of a leaf, its rank-one factors ({@code null} where not rank one). */
	record LeafProduct(int t, Outer u, Outer v, Outer w) {}


	public static Plan plan(Recomb rc, int restarts, long seed) {
		NonCubicBilinearAlgorithm base = rc.base();
		int[][] sizes = Recombination.recombineWithAllocation(base, (x, y, z) -> 0, rc.allocA(), rc.allocB(),
				rc.allocC()).smallMatrixSizes;
		String[][][] forms = forms(base, rc.allocA(), rc.allocB(), rc.allocC(), sizes);
		Map<String, List<Integer>> usersOf = new LinkedHashMap<>();
		for (int k = 0; k < base.r; k++) {
			if (sizes[k][0] == 0 || sizes[k][1] == 0 || sizes[k][2] == 0) continue;
			usersOf.computeIfAbsent(sizes[k][0] + "x" + sizes[k][1] + "x" + sizes[k][2], x -> new ArrayList<>()).add(k);
		}
		Map<String, List<LeafProduct>> prods = new HashMap<>();
		for (String key : usersOf.keySet()) {
			NonCubicBilinearAlgorithm L = rc.leaves().get(key);
			if (L == null) throw new IllegalArgumentException("no leaf for sub-block " + key);
			List<LeafProduct> lp = new ArrayList<>();
			for (int t = 0; t < L.r; t++) {
				lp.add(new LeafProduct(t, rankOne(SharedFactorMerge.column(L.u(), t), L.n, L.m),
						rankOne(SharedFactorMerge.column(L.v(), t), L.m, L.p),
						rankOne(SharedFactorMerge.column(L.w(), t), L.n, L.p)));
			}
			prods.put(key, lp);
		}
		// kill candidates: (k, t, f) with a rank-one factor and a dead cell of k on that factor
		List<int[]> kills = new ArrayList<>();
		List<String> killLeaf = new ArrayList<>();
		// merge slots: (k1, k2, f1, f2) whose agreement cells are non-empty on both factors
		List<int[]> slots = new ArrayList<>();
		Map<Long, List<int[]>> agree = new HashMap<>();
		List<Integer> live = new ArrayList<>();
		for (List<Integer> ks : usersOf.values()) live.addAll(ks);
		Collections.sort(live);
		for (int k : live) {
			String key = shapeKey(sizes[k]);
			for (LeafProduct lp : prods.get(key)) {
				Outer[] fs = { lp.u(), lp.v(), lp.w() };
				for (int f = 0; f < 3; f++)
					if (fs[f] != null && !dead(forms[k][f], sizes[k], f).isEmpty()) {
						kills.add(new int[] { k, lp.t(), f });
						killLeaf.add(key);
					}
			}
		}
		for (int x = 0; x < live.size(); x++) {
			for (int y = x + 1; y < live.size(); y++) {
				int k1 = live.get(x), k2 = live.get(y);
				List<int[]>[] ag = new List[3];
				for (int f = 0; f < 3; f++) {
					ag[f] = agreeCells(forms[k1][f], sizes[k1], forms[k2][f], sizes[k2], f);
					agree.put(((long) k1 * 1000 + k2) * 3 + f, ag[f]);
				}
				for (int f1 = 0; f1 < 3; f1++)
					for (int f2 = f1 + 1; f2 < 3; f2++)
						if (!ag[f1].isEmpty() && !ag[f2].isEmpty()) slots.add(new int[] { k1, k2, f1, f2 });
			}
		}
		if (DEBUG) {
			for (Map.Entry<String, List<Integer>> e : usersOf.entrySet()) {
				int[] r1 = new int[3];
				for (LeafProduct lp : prods.get(e.getKey())) {
					if (lp.u() != null) r1[0]++;
					if (lp.v() != null) r1[1]++;
					if (lp.w() != null) r1[2]++;
				}
				System.out.println("leaf " + e.getKey() + " users " + e.getValue() + " r=" + prods.get(e.getKey()).size()
						+ " rank1 U/V/W " + Arrays.toString(r1));
			}
			for (int[] s : slots) System.out.println("slot k" + s[0] + "/k" + s[1] + " f" + s[2] + s[3] + " agree "
					+ agree.get(((long) s[0] * 1000 + s[1]) * 3 + s[2]).size() + "/" + agree.get(((long) s[0] * 1000 + s[1]) * 3 + s[3]).size());
			System.out.println("kills=" + kills.size() + " slots=" + slots.size());
		}
		Map<String, NonCubicBilinearAlgorithm> plainLeaves = rc.leaves();
		NonCubicBilinearAlgorithm plainAlg = Recombination.constructWithAllocation(base,
				(n, m, p) -> java.util.Optional.ofNullable(plainLeaves.get(n + "x" + m + "x" + p)), rc.allocA(), rc.allocB(),
				rc.allocC());
		SharedFactorMerge.Result plainRes = SharedFactorMerge.compressWithStats(plainAlg);
		int plainRank = plainAlg.r;
		// the plain build may already hold merges/dead products: keep its recorded steps
		Plan best = new Plan(Map.of(), plainRank, plainRes.alg().r, 0, 0, plainRes.alg(), plainRes.steps());
		if (slots.isEmpty() && kills.isEmpty()) return best;
		Random rnd = new Random(seed);
		for (int it = 0; it <= restarts; it++) {
			Map<String, Space[]> spaces = new HashMap<>();
			for (String key : usersOf.keySet()) {
				NonCubicBilinearAlgorithm L = rc.leaves().get(key);
				spaces.put(key, new Space[] { new Space(L.n), new Space(L.m), new Space(L.p) });
			}
			java.util.Set<Long> used = new java.util.HashSet<>();
			int[] nm = { 0 }, nk = { 0 };
			List<Integer> ko = new ArrayList<>();
			for (int i = 0; i < kills.size(); i++) ko.add(i);
			List<int[]> so = new ArrayList<>(slots);
			Collections.shuffle(ko, rnd);
			Collections.shuffle(so, rnd);
			Runnable doKills = () -> {
				for (int i : ko) {
					int[] c = kills.get(i);
					long id = inst(c[0], c[1]);
					if (used.contains(id)) continue;
					String key = killLeaf.get(i);
					LeafProduct lp = prods.get(key).get(c[1]);
					List<int[]> cs = dead(forms[c[0]][c[2]], sizes[c[0]], c[2]);
					Collections.shuffle(cs, rnd);
					for (int[] cell : cs) {
						Space[] s = copy(spaces.get(key));
						if (constrain(s, lp, c[2], cell) && solvable(s)) {
							spaces.put(key, s);
							used.add(id);
							nk[0]++;
							break;
						}
					}
				}
			};
			Runnable doMerges = () -> {
				for (int[] slot : so) {
					int k1 = slot[0], k2 = slot[1], f1 = slot[2], f2 = slot[3];
					String l1 = shapeKey(sizes[k1]), l2 = shapeKey(sizes[k2]);
					List<int[]> c1 = agree.get(((long) k1 * 1000 + k2) * 3 + f1), c2 = agree.get(((long) k1 * 1000 + k2) * 3 + f2);
					List<LeafProduct> p1 = eligible(prods.get(l1), f1, f2, k1, used, rnd);
					List<LeafProduct> p2 = eligible(prods.get(l2), f1, f2, k2, used, rnd);
					int attempts = 0;
					outer: for (LeafProduct t : p1) {
						if (used.contains(inst(k1, t.t()))) continue;
						int perT = 0;
						for (LeafProduct s : p2) {
							if (used.contains(inst(k2, s.t())) || used.contains(inst(k1, t.t()))) continue;
							if (k1 == k2 && t.t() == s.t()) continue;
							if (invariant(t, f1, f2) != invariant(s, f1, f2)) continue;
							if (++attempts > MAX_ATTEMPTS_PER_SLOT) break outer;
							if (++perT > 12) break;
							if (placePair(spaces, l1, t, l2, s, f1, f2, c1, c2, invariant(t, f1, f2), rnd)) {
								used.add(inst(k1, t.t()));
								used.add(inst(k2, s.t()));
								nm[0]++;
								break;
							}
						}
					}
				}
			};
			if (it % 2 == 0) { doKills.run(); doMerges.run(); } else { doMerges.run(); doKills.run(); }
			Map<String, LeafIso> isos = new LinkedHashMap<>();
			Map<String, NonCubicBilinearAlgorithm> leaves = new HashMap<>();
			for (String key : usersOf.keySet()) {
				LeafIso iso = toIso(spaces.get(key));
				isos.put(key, iso);
				NonCubicBilinearAlgorithm L = rc.leaves().get(key);
				leaves.put(key, iso.identity() ? L : RecombinationDce.isotropy(L, iso.p(), iso.q(), iso.r()));
			}
			NonCubicBilinearAlgorithm built = Recombination.constructWithAllocation(base,
					(n, m, p) -> java.util.Optional.ofNullable(leaves.get(n + "x" + m + "x" + p)), rc.allocA(), rc.allocB(),
					rc.allocC());
			SharedFactorMerge.Result cr = SharedFactorMerge.compressWithStats(built);
			NonCubicBilinearAlgorithm comp = cr.alg();
			if (DEBUG) System.out.println("restart " + it + ": merges " + nm[0] + " kills " + nk[0] + " → " + comp.r);
			if (comp.r < best.rank()) best = new Plan(isos, plainRank, comp.r, nm[0], nk[0], comp, cr.steps());
		}
		return best;
	}

	static final boolean DEBUG = Boolean.getBoolean("mergePlanner.debug");
	static final int MAX_ATTEMPTS_PER_SLOT = Integer.getInteger("mergePlanner.attempts", 400);

	private static String shapeKey(int[] s) {
		return s[0] + "x" + s[1] + "x" + s[2];
	}

	/** Leaf products whose factors f1, f2 are rank one, shuffled. */
	private static List<LeafProduct> eligible(List<LeafProduct> all, int f1, int f2, int k, java.util.Set<Long> used,
			Random rnd) {
		List<LeafProduct> out = new ArrayList<>();
		for (LeafProduct lp : all) {
			Outer[] fs = { lp.u(), lp.v(), lp.w() };
			if (fs[f1] != null && fs[f2] != null && !used.contains(inst(k, lp.t()))) out.add(lp);
		}
		Collections.shuffle(out, rnd);
		return out;
	}

	/**
	 * The change-of-basis invariant of two rank-one factors of one product: whether their vectors in the
	 * shared space pair to zero (UV: b·c in the inner space; UW: a·e in the row space; VW: d·f).
	 */
	static boolean invariant(LeafProduct lp, int f1, int f2) {
		if (f1 == 0 && f2 == 1) return dot(lp.u().right(), lp.v().left()).isZero();
		if (f1 == 0 && f2 == 2) return dot(lp.u().left(), lp.w().left()).isZero();
		return dot(lp.v().right(), lp.w().right()).isZero();
	}

	/** Place t (leaf l1) and s (leaf l2) on the same cells x ∈ c1 (factor f1), y ∈ c2 (factor f2). */
	private static boolean placePair(Map<String, Space[]> spaces, String l1, LeafProduct t, String l2, LeafProduct s,
			int f1, int f2, List<int[]> c1, List<int[]> c2, boolean zeroPairing, Random rnd) {
		List<int[]> a = new ArrayList<>(c1), b = new ArrayList<>(c2);
		Collections.shuffle(a, rnd);
		Collections.shuffle(b, rnd);
		int tries = 0;
		for (int[] x : a) {
			for (int[] y : b) {
				// the shared index of the two cells must match the pairing invariant
				int ix = f1 == 0 && f2 == 1 ? x[1] : f1 == 0 ? x[0] : x[1];
				int iy = f1 == 0 && f2 == 1 ? y[0] : f1 == 0 ? y[0] : y[1];
				if ((ix == iy) == zeroPairing) continue;
				if (++tries > 40) return false;
				Space[] s1 = copy(spaces.get(l1));
				if (!(constrain(s1, t, f1, x) && constrain(s1, t, f2, y))) continue;
				Space[] s2 = l1.equals(l2) ? s1 : copy(spaces.get(l2));
				if (!(constrain(s2, s, f1, x) && constrain(s2, s, f2, y))) continue;
				if (!solvable(s1) || (s2 != s1 && !solvable(s2))) continue;
				spaces.put(l1, s1);
				spaces.put(l2, s2);
				return true;
			}
		}
		return false;
	}

	/** Leaf-grid cells (row, col) of factor f where the forms of k1 and k2 agree (same global form). */
	static List<int[]> agreeCells(String[] a, int[] sa, String[] b, int[] sb, int f) {
		int ra = f == 1 ? sa[1] : sa[0], ca = f == 0 ? sa[1] : sa[2];
		int rb = f == 1 ? sb[1] : sb[0], cb = f == 0 ? sb[1] : sb[2];
		List<int[]> out = new ArrayList<>();
		for (int i = 0; i < Math.min(ra, rb); i++)
			for (int j = 0; j < Math.min(ca, cb); j++) {
				String x = a[i * ca + j], y = b[i * cb + j];
				if (x != null && x.equals(y)) out.add(new int[] { i, j });
			}
		return out;
	}

	/** Dead cells (row, col) of factor f of base product k. */
	static List<int[]> dead(String[] a, int[] sz, int f) {
		int cols = f == 0 ? sz[1] : sz[2];
		List<int[]> out = new ArrayList<>();
		for (int x = 0; x < a.length; x++) if (a[x] == null) out.add(new int[] { x / cols, x % cols });
		return out;
	}

	private static long inst(int k, int t) {

		return ((long) k << 32) | t;
	}






	/** Constraints putting factor f of lp on the single cell (row, col) of its grid. */
	private static boolean constrain(Space[] s, LeafProduct lp, int f, int[] cell) {
		int i = cell[0], j = cell[1];
		return switch (f) {
			case 0 -> s[0].addCol(i, lp.u().left()) && s[1].addCol(j, lp.u().right());
			case 1 -> s[1].addDual(i, lp.v().left()) && s[2].addCol(j, lp.v().right());
			default -> s[0].addDual(i, lp.w().left()) && s[2].addDual(j, lp.w().right());
		};
	}

	private static boolean solvable(Space[] s) {
		for (Space x : s) if (x.solve() == null) return false;
		return true;
	}

	private static Space[] copy(Space[] sp) {
		return new Space[] { sp[0].copy(), sp[1].copy(), sp[2].copy() };
	}

	/**
	 * The isotropy of a leaf from its solved spaces: {@code P = X_n^{-T}}, {@code Q = X_m}, {@code R = X_p},
	 * each scaled to integers (a scalar on P, Q or R cancels between the factors).
	 */
	static LeafIso toIso(Space[] s) {
		long[][] p = null, q = null, r = null;
		if (!s[0].empty()) {
			Rational[][] X = columnsToMatrix(s[0].solve());
			Rational[][] Xi = RecombinationDce.inverse(X);
			Rational[][] P = new Rational[X.length][X.length];
			for (int i = 0; i < X.length; i++) for (int j = 0; j < X.length; j++) P[i][j] = Xi[j][i];
			p = toLong(P);
		}
		if (!s[1].empty()) q = toLong(columnsToMatrix(s[1].solve()));
		if (!s[2].empty()) r = toLong(columnsToMatrix(s[2].solve()));
		return new LeafIso(p, q, r);
	}

	private static Rational[][] columnsToMatrix(Rational[][] cols) {
		int d = cols.length;
		Rational[][] m = new Rational[d][d];
		for (int i = 0; i < d; i++) for (int j = 0; j < d; j++) m[i][j] = cols[j][i];
		return m;
	}

	private static long[][] toLong(Rational[][] m) {
		java.math.BigInteger l = java.math.BigInteger.ONE;
		for (Rational[] row : m) for (Rational x : row) l = lcm(l, x.den());
		long[][] out = new long[m.length][m.length];
		for (int i = 0; i < m.length; i++)
			for (int j = 0; j < m.length; j++) out[i][j] = m[i][j].num().multiply(l.divide(m[i][j].den())).longValueExact();
		return out;
	}

	private static java.math.BigInteger lcm(java.math.BigInteger a, java.math.BigInteger b) {
		return a.divide(a.gcd(b)).multiply(b);
	}

	// ── small exact helpers ─────────────────────────────────────────────────────────────────────

	static Rational[] zeros(int n) {
		Rational[] z = new Rational[n];
		Arrays.fill(z, Rational.ZERO);
		return z;
	}

	static Rational dot(Rational[] a, Rational[] b) {
		Rational s = Rational.ZERO;
		for (int i = 0; i < a.length; i++) if (!a[i].isZero() && !b[i].isZero()) s = s.add(a[i].multiply(b[i]));
		return s;
	}

	static boolean isZero(Rational[] a) {
		for (Rational x : a) if (!x.isZero()) return false;
		return true;
	}

	static boolean parallel(Rational[] a, Rational[] b) {
		int p = -1;
		for (int i = 0; i < a.length; i++) if (!a[i].isZero()) { p = i; break; }
		if (p < 0 || b[p].isZero()) return false;
		Rational f = b[p].multiply(SharedFactorMerge.inverse(a[p]));
		for (int i = 0; i < a.length; i++) if (!a[i].multiply(f).equals(b[i])) return false;
		return true;
	}

	/** Scale a rational vector to coprime integers. */
	static Rational[] integral(Rational[] x) {
		java.math.BigInteger l = java.math.BigInteger.ONE, g = java.math.BigInteger.ZERO;
		for (Rational q : x) l = lcm(l, q.den());
		Rational[] y = new Rational[x.length];
		for (int i = 0; i < x.length; i++) {
			y[i] = new Rational(x[i].num().multiply(l.divide(x[i].den())), java.math.BigInteger.ONE);
			g = g.gcd(y[i].num());
		}
		if (g.signum() != 0 && !g.equals(java.math.BigInteger.ONE))
			for (int i = 0; i < x.length; i++) y[i] = new Rational(y[i].num().divide(g), java.math.BigInteger.ONE);
		return y;
	}
}
