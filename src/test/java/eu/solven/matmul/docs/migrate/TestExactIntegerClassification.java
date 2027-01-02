package eu.solven.matmul.docs.migrate;

import static org.assertj.core.api.Assertions.assertThat;

import java.math.BigInteger;
import java.util.Arrays;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.FactorMatrix;
import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.Rational;
import eu.solven.matmul.SparseFactorMatrix;
import eu.solven.matmul.papers.strassen1969.Strassen7;
import eu.solven.matmul.verifiers.Verifier;

/**
 * The writers that classify a scheme Z vs Q decide on its EXACT coefficients (exact-only decisions, 2027-01-02).
 * {@code ScanExactDecisions} found 162 catalog schemes (160 Aviv Orly pins, one Paprzycki, one MetaFlip) that the old
 * 1e-9 double test called integer: a re-run of {@code PinCopies} or {@code RestampStubFields} would have pinned them as
 * class Z / stamped Z. Here: a VALID rational scheme whose double view is all integers.
 */
class TestExactIntegerClassification {

	/** Strassen with product 0 rescaled: its U column × (1 + 1/d), its W column × d/(d+1). Valid over Q, not over Z. */
	static NonCubicBilinearAlgorithm rescaledStrassen(BigInteger d) {
		NonCubicBilinearAlgorithm s = NonCubicBilinearAlgorithm.fromCubic(Strassen7.get());
		Rational up = Rational.ONE.add(new Rational(BigInteger.ONE, d));
		Rational down = new Rational(d, d.add(BigInteger.ONE));
		Rational[][] u = grid(s.u()), v = grid(s.v()), w = grid(s.w());
		for (Rational[] row : u) row[0] = row[0].multiply(up);
		for (Rational[] row : w) row[0] = row[0].multiply(down);
		return NonCubicBilinearAlgorithm.fromExactDense(s.n, s.m, s.p, u, v, w);
	}

	private static Rational[][] grid(FactorMatrix f) {
		Rational[][] g = new Rational[f.rows()][f.cols()];
		for (Rational[] row : g) Arrays.fill(row, Rational.ZERO);
		for (int k = 0; k < f.cols(); k++) {
			final int col = k;
			((SparseFactorMatrix) f).forEachExactInColumn(k, (row, q) -> g[row][col] = q);
		}
		return g;
	}

	@Test
	void a_rational_scheme_whose_double_view_is_integral_is_classified_q() {
		NonCubicBilinearAlgorithm alg = rescaledStrassen(BigInteger.TEN.pow(30));
		assertThat(Verifier.isExactNonCubic(alg)).as("precondition: valid over Q").isTrue();
		assertThat(Arrays.stream(alg.denseU()).flatMapToDouble(Arrays::stream).allMatch(x -> x == Math.rint(x)))
				.as("precondition: the double view shows only integers").isTrue();

		assertThat(alg.isIntegral()).isFalse();
		assertThat(PinCopies.coefficientClass(alg)).isEqualTo("Q");
		assertThat(RestampStubFields.coefficientFields(alg)).contains("Q").doesNotContain("Z");
	}

	@Test
	void an_integer_scheme_is_still_classified_z() {
		NonCubicBilinearAlgorithm alg = NonCubicBilinearAlgorithm.fromCubic(Strassen7.get());
		assertThat(PinCopies.coefficientClass(alg)).isEqualTo("ZT");
		assertThat(RestampStubFields.coefficientFields(alg)).contains("Z", "Q", "F2", "F3");
	}
}
