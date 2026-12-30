package eu.solven.matmul.catalog;

import java.util.ArrayList;
import java.util.List;

import eu.solven.matmul.ExactColumnsBuilder;
import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.Rational;

/**
 * Projection by <em>substitution</em> — FMM-Lille's {@code ProjOfAlongMode}
 * ({@code https://fmm.univ-lille.fr/projalongmode.html}, Lemma 1): from a decomposition of
 * {@code ⟨n,m,p+1⟩} of rank {@code r} one constructs {@code ⟨n,m,p⟩} of rank {@code ≤ r − m};
 * likewise {@code ⟨n,m+1,p⟩ → ⟨n,m,p⟩} at {@code r − n} and {@code ⟨n+1,m,p⟩ → ⟨n,m,p⟩} at
 * {@code r − p}. It is the constructive face of the substitution method.
 *
 * <p>Coordinate projection ({@link Compose#project}) sets the dropped slice's variables to
 * zero and removes only the products whose factor lived on that slice alone — for a Kronecker
 * product of generic factors that is usually none ({@code ⟨9,18,18⟩ = ⟨3,3,6⟩ ⊗ ⟨3,6,3⟩}: 0
 * on every axis, in every representative we hold and in FMM's own artifact). Substitution
 * sets them to <em>linear forms in the kept variables</em> instead. For the p-case: write
 * {@code B̃ = [B' | λ(B')]} with {@code λ : R^{m×p} → R^m} linear; since the scheme computes
 * {@code A·B̃} for every {@code B̃}, its first {@code p} output columns are {@code A·B'} for
 * every {@code B'}. Each product's B-form becomes {@code ṽ_l = v_l|_{B'} + Σ_j c_l[j]·λ_j}
 * where {@code c_l[j]} is the coefficient of the dropped variable {@code b_{j,p+1}} in
 * {@code v_l}. Pick {@code m} products whose vectors {@code c_l} are linearly independent and
 * solve the {@code m×m} system so that exactly those {@code ṽ_l} vanish: {@code λ = −C⁻¹·V_rest}.
 * The scheme on the remaining products, with the dropped output column removed, is an exact
 * {@code ⟨n,m,p⟩} decomposition. Products that vanish incidentally are removed too.</p>
 *
 * <p>The m- and n-cases are the same lemma on a cyclic orientation of the tensor
 * ({@link NonCubicBilinearAlgorithm#orientByPerm}), so one implementation serves all three.
 * The result is <b>exact by construction</b> and is re-verified by every writer; its rank is a
 * <b>bound</b> (which {@code m} products are killed is the deterministic greedy choice below —
 * the first {@code m} independent ones — so a lineage node {@code SubstProject(child, axis,
 * index)} replays bit-for-bit). Dropping the axes in a different order can give a different
 * rank: {@code ⟨9,18,18⟩:1600 → ⟨9,17,17⟩} is {@code 1600−9−17 = 1574} (FMM's order) or
 * {@code 1600−18−9 = 1573}.</p>
 *
 * <p>2026-11-09: the 61 FMM index moves of issue #23 were all this lemma applied to products
 * we already held; the catalog's projection machinery, being coordinate-only, could not see
 * them (research/DISCOVERIES_PENDING_ANALYSIS.md).</p>
 */
public final class SubstitutionProjection {
	private SubstitutionProjection() {}

	/** Perms (target-axis ← source-axis) that send source axis {@code a} into the p slot. */
	private static final int[][] TO_P = {
			{ 1, 2, 0 }, // n → p   (target n ← source m, target m ← source p, target p ← source n)
			{ 2, 0, 1 }, // m → p   (target n ← source p, target m ← source n, target p ← source m)
			{ 0, 1, 2 }, // p → p
	};

	/** How many products the lemma removes for a drop on {@code axis}: p-drop {@code m}, m-drop {@code n}, n-drop {@code p}. */
	public static int guaranteedKills(NonCubicBilinearAlgorithm a, int axis) {
		return switch (axis) {
			case 0 -> a.p;
			case 1 -> a.n;
			default -> a.m;
		};
	}

	/**
	 * Drop index {@code index} of {@code axis} ({@code 0 = n, 1 = m, 2 = p}) by substitution.
	 * Returns an exact scheme for the format with that axis one shorter, of rank
	 * {@code ≤ r − guaranteedKills}. Callers re-verify ({@code Verifier.isExactNonCubic}).
	 */
	public static NonCubicBilinearAlgorithm drop(NonCubicBilinearAlgorithm a, int axis, int index) {
		if (axis < 0 || axis > 2) {
			throw new IllegalArgumentException("axis must be 0 (n), 1 (m) or 2 (p): " + axis);
		}
		int dim = switch (axis) {
			case 0 -> a.n;
			case 1 -> a.m;
			default -> a.p;
		};
		if (index < 0 || index >= dim) {
			throw new IllegalArgumentException("index " + index + " out of [0," + dim + ") on axis " + axis);
		}
		if (dim < 2) {
			throw new IllegalArgumentException("cannot drop the only index of axis " + axis);
		}
		if (axis == 2) {
			return dropP(a, index);
		}
		int[] perm = TO_P[axis];
		NonCubicBilinearAlgorithm oriented = a.orientByPerm(perm);
		NonCubicBilinearAlgorithm dropped = dropP(oriented, index);
		return dropped.orientByPerm(inverse(perm));
	}

	/** The index on {@code axis} whose drop leaves the fewest products (ties → lowest index). */
	public static int bestIndex(NonCubicBilinearAlgorithm a, int axis) {
		int dim = switch (axis) {
			case 0 -> a.n;
			case 1 -> a.m;
			default -> a.p;
		};
		int best = 0, bestRank = Integer.MAX_VALUE;
		for (int i = 0; i < dim; i++) {
			int r = drop(a, axis, i).r;
			if (r < bestRank) {
				bestRank = r;
				best = i;
			}
		}
		return best;
	}

	private static int[] inverse(int[] perm) {
		int[] inv = new int[perm.length];
		for (int t = 0; t < perm.length; t++) {
			inv[perm[t]] = t;
		}
		return inv;
	}

	/**
	 * The p-case proper: drop column {@code k} of B and of C, in EXACT rational arithmetic.
	 *
	 * <p>Until 2026-12-30 this ran in {@code double} (greedy echelon, Gauss–Jordan, then a snap to
	 * multiples of 1/4096): a λ with a denominator that is not a power of two (⅓, 1/7, …) came out as
	 * a rounded double, the replay held raw binary expansions, and no exact field could be proven on
	 * the stub (4 {@code SubstProject} stubs at ⟨25..28⟩, fields-at-write #123). Exact arithmetic
	 * makes the same choices as the double version whenever the latter was right: the greedy picks
	 * the first {@code m} products whose {@code c_l} are independent (a non-zero test, not an
	 * {@code EPS} test), and the reduced row echelon form of {@code [C | −R]} — hence {@code Λ} —
	 * does not depend on the row pivoting.</p>
	 */
	static NonCubicBilinearAlgorithm dropP(NonCubicBilinearAlgorithm a, int k) {
		int n = a.n, m = a.m, p = a.p, r = a.r, p2 = p - 1, w = m * p2;
		// c_l[j] = coefficient of b_{j,k} in v_l (null: none) ; vRest_l = v_l without column k (sparse, m × p2 row-major)
		Rational[][] c = new Rational[r][];
		int[][] restRows = new int[r][];
		Rational[][] restVals = new Rational[r][];
		for (int l = 0; l < r; l++) {
			Rational[] cl = new Rational[m];
			List<Integer> rr = new ArrayList<>();
			List<Rational> rv = new ArrayList<>();
			boolean[] any = { false };
			ExactColumnsBuilder.forEachExact(a.v(), l, (row, q) -> {
				int j = row / p, col = row % p;
				if (col == k) {
					cl[j] = q;
					any[0] = true;
				} else {
					rr.add(j * p2 + (col < k ? col : col - 1));
					rv.add(q);
				}
			});
			c[l] = any[0] ? cl : null;
			restRows[l] = rr.stream().mapToInt(Integer::intValue).toArray();
			restVals[l] = rv.toArray(new Rational[0]);
		}
		// Greedy: the first m products whose c_l are linearly independent (deterministic → replayable).
		List<Integer> chosen = new ArrayList<>();
		List<Rational[]> echelon = new ArrayList<>();
		List<Integer> pivots = new ArrayList<>();
		for (int l = 0; l < r && chosen.size() < m; l++) {
			if (c[l] == null) continue;
			Rational[] v = new Rational[m];
			for (int j = 0; j < m; j++) v[j] = c[l][j] == null ? Rational.ZERO : c[l][j];
			for (int e = 0; e < echelon.size(); e++) {
				Rational[] ev = echelon.get(e);
				int piv = pivots.get(e);
				if (v[piv].isZero()) continue;
				Rational f = v[piv].divide(ev[piv]);
				for (int j = 0; j < m; j++) {
					if (!ev[j].isZero()) v[j] = v[j].subtract(f.multiply(ev[j]));
				}
			}
			int piv = firstNonZero(v);
			if (piv >= 0) {
				echelon.add(v);
				pivots.add(piv);
				chosen.add(l);
			}
		}
		int q = chosen.size(); // = m unless the decomposition is degenerate on this slice
		// Solve C·Λ = −V_rest over the chosen rows: Λ (m × m·p2) with Λ_j the form for b_{j,k}.
		// When q < m the unchosen directions get λ = 0 (plain coordinate drop on them).
		Rational[][] aug = new Rational[q][m + w];
		for (int i = 0; i < q; i++) {
			int l = chosen.get(i);
			java.util.Arrays.fill(aug[i], Rational.ZERO);
			for (int j = 0; j < m; j++) if (c[l][j] != null) aug[i][j] = c[l][j];
			for (int t = 0; t < restRows[l].length; t++) aug[i][m + restRows[l][t]] = restVals[l][t].negate();
		}
		Rational[][] lambda = solveLambda(aug, m, w); // m rows; null for an unchosen direction
		// Λ_j as sparse (index, value) lists: a product touches one or two of them.
		int[][] lamIdx = new int[m][];
		Rational[][] lamVal = new Rational[m][];
		for (int j = 0; j < m; j++) {
			List<Integer> ii = new ArrayList<>();
			List<Rational> vv = new ArrayList<>();
			if (lambda[j] != null) {
				for (int t = 0; t < w; t++) {
					if (!lambda[j][t].isZero()) {
						ii.add(t);
						vv.add(lambda[j][t]);
					}
				}
			}
			lamIdx[j] = ii.stream().mapToInt(Integer::intValue).toArray();
			lamVal[j] = vv.toArray(new Rational[0]);
		}
		// ṽ_l = vRest_l + Σ_j c_l[j] λ_j ; drop products whose ṽ vanishes (the chosen ones by construction).
		List<Integer> alive = new ArrayList<>();
		int[][] vRows = new int[r][];
		Rational[][] vVals = new Rational[r][];
		for (int l = 0; l < r; l++) {
			if (c[l] == null) {
				vRows[l] = restRows[l];
				vVals[l] = restVals[l];
			} else {
				Rational[] v = new Rational[w];
				for (int t = 0; t < restRows[l].length; t++) v[restRows[l][t]] = restVals[l][t];
				for (int j = 0; j < m; j++) {
					Rational cj = c[l][j];
					if (cj == null) continue;
					for (int t = 0; t < lamIdx[j].length; t++) {
						int idx = lamIdx[j][t];
						Rational add = cj.multiply(lamVal[j][t]);
						v[idx] = v[idx] == null ? add : v[idx].add(add);
					}
				}
				List<Integer> ii = new ArrayList<>();
				List<Rational> vv = new ArrayList<>();
				for (int t = 0; t < w; t++) {
					if (v[t] != null && !v[t].isZero()) {
						ii.add(t);
						vv.add(v[t]);
					}
				}
				vRows[l] = ii.stream().mapToInt(Integer::intValue).toArray();
				vVals[l] = vv.toArray(new Rational[0]);
			}
			if (vRows[l].length > 0) alive.add(l);
		}
		int r2 = alive.size();
		ExactColumnsBuilder u2 = new ExactColumnsBuilder(n * m, r2), v2 = new ExactColumnsBuilder(m * p2, r2),
				w2 = new ExactColumnsBuilder(n * p2, r2);
		for (int col = 0; col < r2; col++) {
			int l = alive.get(col);
			u2.copy(col, a.u(), l, row -> row);
			v2.exact(col, vRows[l], vVals[l]);
			w2.copy(col, a.w(), l, row -> {
				int i = row / p, colP = row % p;
				return colP == k ? -1 : i * p2 + (colP < k ? colP : colP - 1);
			});
		}
		return NonCubicBilinearAlgorithm.fromFactors(n, m, p2, u2.build(), v2.build(), w2.build());
	}

	/**
	 * Reduced row echelon form of {@code aug = [C | −R]} (C is q×m of rank q), exact: the solution
	 * expressed in the pivot columns; other λ rows stay {@code null}. The pivot row is the first
	 * non-zero one (the RREF, hence Λ, does not depend on the choice).
	 */
	private static Rational[][] solveLambda(Rational[][] aug, int m, int w) {
		int q = aug.length;
		int[] pivotCol = new int[q];
		int row = 0;
		for (int col = 0; col < m && row < q; col++) {
			int piv = -1;
			for (int i = row; i < q; i++) {
				if (!aug[i][col].isZero()) {
					piv = i;
					break;
				}
			}
			if (piv < 0) continue;
			Rational[] tmp = aug[row];
			aug[row] = aug[piv];
			aug[piv] = tmp;
			Rational d = aug[row][col];
			for (int t = 0; t < m + w; t++) {
				if (!aug[row][t].isZero()) aug[row][t] = aug[row][t].divide(d);
			}
			for (int i = 0; i < q; i++) {
				if (i == row) continue;
				Rational f = aug[i][col];
				if (f.isZero()) continue;
				for (int t = 0; t < m + w; t++) {
					if (!aug[row][t].isZero()) aug[i][t] = aug[i][t].subtract(f.multiply(aug[row][t]));
				}
			}
			pivotCol[row] = col;
			row++;
		}
		Rational[][] lambda = new Rational[m][];
		for (int i = 0; i < row; i++) lambda[pivotCol[i]] = java.util.Arrays.copyOfRange(aug[i], m, m + w);
		return lambda;
	}

	private static int firstNonZero(Rational[] v) {
		for (int j = 0; j < v.length; j++) if (!v[j].isZero()) return j;
		return -1;
	}
}
