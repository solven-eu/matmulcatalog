package eu.solven.matmul.search;

import static org.assertj.core.api.Assertions.assertThat;

import java.io.File;
import java.util.Optional;
import java.util.Random;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.FactorMatrix;
import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.Rational;
import eu.solven.matmul.SparseFactorMatrix;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.verifiers.Verifier;

/** Snap and solve recovers an exact scheme from a numerically perturbed copy, and refuses a wrong one. */
public class TestSnapAndSolve {

	private static final String KNOWN = "src/main/resources/catalog/schemes/known/";

	private static Rational[][] exactDense(FactorMatrix f) {
		Rational[][] out = new Rational[f.rows()][f.cols()];
		for (Rational[] row : out) java.util.Arrays.fill(row, Rational.ZERO);
		SparseFactorMatrix s = (SparseFactorMatrix) f;
		for (int k = 0; k < f.cols(); k++) {
			int col = k;
			s.forEachExactInColumn(k, (row, q) -> out[row][col] = q);
		}
		return out;
	}

	private static double[][] perturbed(Rational[][] g, Random rnd, double noise) {
		double[][] out = new double[g.length][];
		for (int i = 0; i < g.length; i++) {
			out[i] = new double[g[i].length];
			for (int j = 0; j < g[i].length; j++) out[i][j] = g[i][j].doubleValue() + noise * (rnd.nextDouble() - 0.5);
		}
		return out;
	}

	@Test
	public void snap_picks_the_small_denominator_rational_and_refuses_an_irrational() {
		assertThat(SnapAndSolve.snap(0.33333334, 16, 1e-6)).contains(Rational.of(1, 3));
		assertThat(SnapAndSolve.snap(-0.2500000001, 16, 1e-6)).contains(Rational.of(-1, 4));
		assertThat(SnapAndSolve.snap(3.0, 16, 1e-6)).contains(Rational.of(3));
		assertThat(SnapAndSolve.snap(Math.sqrt(2) / 2, 64, 1e-9)).isEmpty();
	}

	@Test
	public void recovers_dps_444_r48_from_a_perturbed_copy() throws Exception {
		// DPS 2025 ⟨4,4,4⟩=48 over Q, dyadic coefficients. Perturb U and V by 1e-10 noise (what a
		// numerical solver hands over), snap them, and solve W exactly: the result must be exact.
		NonCubicBilinearAlgorithm dps = SchemeIO.readBilinear(
				new File(KNOWN, "section4/4x4x4-r48-dumas_pernet_sedoglavic_2025-929db4e.json"));
		Rational[][] u = exactDense(dps.u()), v = exactDense(dps.v());
		Random rnd = new Random(42);
		Optional<NonCubicBilinearAlgorithm> got = SnapAndSolve.snapAndSolve(4, 4, 4, perturbed(u, rnd, 1e-10),
				perturbed(v, rnd, 1e-10), 64, 1e-6);
		assertThat(got).isPresent();
		assertThat(Verifier.isExactNonCubic(got.get())).isTrue();
		assertThat(got.get().u().cols()).isEqualTo(48);
	}

	@Test
	public void refuses_a_u_v_pair_no_w_can_complete() throws Exception {
		NonCubicBilinearAlgorithm strassen = SchemeIO.readBilinear(new File(KNOWN, "section2/2x2x2-r7-strassen-db11bcc.json"));
		Rational[][] u = exactDense(strassen.u()), v = exactDense(strassen.v());
		assertThat(SnapAndSolve.complete(2, 2, 2, u, v)).isPresent()
				.hasValueSatisfying(alg -> assertThat(Verifier.isExactNonCubic(alg)).isTrue());
		// Break one U coefficient: the linear system for W becomes inconsistent.
		u[0][0] = u[0][0].add(Rational.ONE);
		assertThat(SnapAndSolve.complete(2, 2, 2, u, v)).isEmpty();
	}
}
