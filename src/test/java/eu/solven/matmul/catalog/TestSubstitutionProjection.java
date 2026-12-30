package eu.solven.matmul.catalog;

import static org.assertj.core.api.Assertions.assertThat;

import java.io.File;

import org.junit.jupiter.api.Tag;
import org.junit.jupiter.api.Test;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.Rational;
import eu.solven.matmul.SparseFactorMatrix;
import eu.solven.matmul.verifiers.Verifier;

/**
 * {@link SubstitutionProjection} — FMM-Lille's {@code ProjOfAlongMode} lemma: dropping one
 * index of the p / m / n axis removes at least m / n / p products, from ANY representative.
 * Guards the 2026-11 finding behind issue #23's 44 FMM rows (all re-pricings by this lemma of
 * products we held) and the ranks it reaches, SOTA-or-better.
 */
public class TestSubstitutionProjection {

	private static final File STRASSEN = new File("src/main/resources/catalog/schemes/known/section2/2x2x2-r7-strassen-db11bcc.json");
	private static final File SMIRNOV_336 = new File("src/main/resources/catalog/schemes/known/section6/3x3x6-r40-smirnov13-d246191.json");

	@Test
	public void each_axis_drop_is_exact_and_removes_the_guaranteed_count() throws Exception {
		NonCubicBilinearAlgorithm s = SchemeIO.readBilinear(SMIRNOV_336); // ⟨3,3,6⟩ = 40
		int[][] expectShape = { { 2, 3, 6 }, { 3, 2, 6 }, { 3, 3, 5 } };
		int[] kills = { 6, 3, 3 }; // n-drop: p ; m-drop: n ; p-drop: m
		for (int axis = 0; axis < 3; axis++) {
			for (int idx = 0; idx < (axis == 2 ? 6 : 3); idx++) {
				NonCubicBilinearAlgorithm d = SubstitutionProjection.drop(s, axis, idx);
				assertThat(new int[] { d.n, d.m, d.p }).as("axis " + axis + " idx " + idx).containsExactly(expectShape[axis]);
				assertThat(d.r).as("axis " + axis + " idx " + idx).isLessThanOrEqualTo(40 - kills[axis]);
				assertThat(Verifier.isExactNonCubic(d)).as("axis " + axis + " idx " + idx).isTrue();
			}
			assertThat(SubstitutionProjection.guaranteedKills(s, axis)).isEqualTo(kills[axis]);
		}
	}

	@Test
	public void strassen_drops_to_an_exact_2x2x1_at_most_5() throws Exception {
		NonCubicBilinearAlgorithm s = SchemeIO.readBilinear(STRASSEN);
		NonCubicBilinearAlgorithm d = SubstitutionProjection.drop(s, 2, 1);
		assertThat(d.p).isEqualTo(1);
		assertThat(d.r).isLessThanOrEqualTo(5);
		assertThat(Verifier.isExactNonCubic(d)).isTrue();
	}

	/**
	 * The issue-#23 family, from the product we already held (coordinate projection: 0 saved on
	 * every axis). FMM's order m-then-p gives 1591 then 1574; p-then-m gives 1573. SOTA-or-better.
	 * Tagged {@code slow}: three exact checks of rank-~1590 9x17x18 / 9x17x17 schemes (~5 min on CI);
	 * run with {@code -Pslow-tests}.
	 */
	@Test
	@Tag("slow")
	public void kronecker_9x18x18_projects_to_fmm_ranks_or_better() throws Exception {
		NonCubicBilinearAlgorithm a = SchemeIO.readBilinear(SMIRNOV_336);
		NonCubicBilinearAlgorithm k = Compose.kroneckerGeneral(a, a.orientAs(3, 6, 3).orElseThrow());
		assertThat(k.r).isEqualTo(1600);
		assertThat(ProjectionSearch.projectedRank(k, 9, 17, 18, 1)).as("coordinate projection sees nothing").isEqualTo(1600);

		NonCubicBilinearAlgorithm m17 = SubstitutionProjection.drop(k, 1, 17); // ⟨9,17,18⟩
		assertThat(m17.r).isLessThanOrEqualTo(1591);
		assertThat(Verifier.isExactNonCubic(m17)).isTrue();
		NonCubicBilinearAlgorithm fmmOrder = SubstitutionProjection.drop(m17, 2, 17); // ⟨9,17,17⟩
		assertThat(fmmOrder.r).isLessThanOrEqualTo(1574);
		assertThat(Verifier.isExactNonCubic(fmmOrder)).isTrue();

		NonCubicBilinearAlgorithm pFirst = SubstitutionProjection.drop(SubstitutionProjection.drop(k, 2, 17), 1, 17);
		assertThat(pFirst.r).as("p-then-m beats FMM's order").isLessThanOrEqualTo(1573);
		assertThat(Verifier.isExactNonCubic(pFirst)).isTrue();
	}

	/**
	 * Silent-bug guard (2026-12-30): the lemma ran in {@code double} (Gauss–Jordan, then a snap to multiples of
	 * 1/4096), so a λ whose denominator is neither small nor a power of two came out as a rounded double. The
	 * replay was still "exact" to {@code 1e-9}, the content hash still matched, but the coefficients were raw binary
	 * expansions: {@code FieldRefutation} saw a numerical scheme and no field could be proven (3 {@code SubstProject}
	 * stubs at ⟨25..28⟩ stayed {@code [Q,R,C]} without {@code fields_not}). Strassen with B re-coordinatised by a
	 * rational {@code Y} (large primes in the entries) makes every λ carry such denominators.
	 */
	@Test
	public void drop_is_exact_on_rational_coefficients() throws Exception {
		NonCubicBilinearAlgorithm s = SchemeIO.readBilinear(STRASSEN);
		Rational[][] y = { { Rational.of(1009, 1013), Rational.of(1, 1019) }, { Rational.of(7, 1021), Rational.of(1031, 1033) } };
		NonCubicBilinearAlgorithm t = recoordinatiseB(s, y);
		assertThat(Verifier.isExactNonCubic(t)).as("the re-coordinatised Strassen").isTrue();
		for (int axis = 0; axis < 3; axis++) {
			for (int idx = 0; idx < 2; idx++) {
				NonCubicBilinearAlgorithm d = SubstitutionProjection.drop(t, axis, idx);
				assertThat(FieldRefutation.denominators(d).numerical()).as("axis " + axis + " idx " + idx).isFalse();
				assertThat(Verifier.isExactNonCubic(d)).as("axis " + axis + " idx " + idx).isTrue();
				assertThat(d.r).isLessThanOrEqualTo(7 - SubstitutionProjection.guaranteedKills(t, axis));
			}
		}
	}

	/** {@code A·B = (A·Y⁻¹)·(Y·B)}: the same products on re-coordinatised A and B, exact (Y is 2×2). */
	private static NonCubicBilinearAlgorithm recoordinatiseB(NonCubicBilinearAlgorithm s, Rational[][] y) {
		int n = s.n, m = s.m, p = s.p, r = s.r;
		Rational det = y[0][0].multiply(y[1][1]).subtract(y[0][1].multiply(y[1][0]));
		Rational[][] yi = { { y[1][1].divide(det), y[0][1].negate().divide(det) },
				{ y[1][0].negate().divide(det), y[0][0].divide(det) } };
		Rational[][] u = new Rational[n * m][r], v = new Rational[m * p][r], w = new Rational[n * p][r];
		SparseFactorMatrix su = (SparseFactorMatrix) s.u(), sv = (SparseFactorMatrix) s.v(), sw = (SparseFactorMatrix) s.w();
		for (int l = 0; l < r; l++) {
			// u'[row, j] = Σ_i u[row, i] · Y⁻¹[j][i] ;  v'[j, col] = Σ_i v[i, col] · Y[i][j]
			for (int row = 0; row < n; row++) {
				for (int j = 0; j < m; j++) {
					Rational acc = Rational.ZERO;
					for (int i = 0; i < m; i++) acc = acc.add(su.exact(row * m + i, l).multiply(yi[j][i]));
					u[row * m + j][l] = acc;
				}
			}
			for (int j = 0; j < m; j++) {
				for (int col = 0; col < p; col++) {
					Rational acc = Rational.ZERO;
					for (int i = 0; i < m; i++) acc = acc.add(sv.exact(i * p + col, l).multiply(y[i][j]));
					v[j * p + col][l] = acc;
				}
			}
			for (int k = 0; k < n * p; k++) w[k][l] = sw.exact(k, l);
		}
		return NonCubicBilinearAlgorithm.fromExactDense(n, m, p, u, v, w);
	}
}
