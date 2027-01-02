package eu.solven.matmul.verifiers;

import static org.assertj.core.api.Assertions.assertThat;

import java.math.BigInteger;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.Rational;

/**
 * {@link Verifier#residualNonCubicF2} / {@code F3} read the exact coefficients (2027-01-02). They used to round the
 * double view per cell in a dense {@code dimU·dimV·dimW·r} loop: slow (97% of a whole-catalog VerifyAllSchemes),
 * blind to an integer beyond 2^53 (its double loses the parity) and wrong on a fraction (rounded).
 */
class TestVerifierFiniteFieldResidual {

	private static final java.nio.file.Path STRASSEN = java.nio.file.Path
			.of("src/main/resources/catalog/schemes/known/section2/2x2x2-r7-strassen-db11bcc.json");

	private static final NonCubicBilinearAlgorithm BASE = read();

	private static NonCubicBilinearAlgorithm read() {
		try {
			return eu.solven.matmul.catalog.SchemeIO.read(java.nio.file.Files.readString(STRASSEN));
		} catch (java.io.IOException e) {
			throw new java.io.UncheckedIOException(e);
		}
	}

	/** The exact dense copy of a factor ({@code [row][product]}). */
	private static Rational[][] exact(eu.solven.matmul.FactorMatrix f) {
		Rational[][] out = new Rational[f.rows()][f.cols()];
		for (Rational[] row : out) java.util.Arrays.fill(row, Rational.ZERO);
		eu.solven.matmul.SparseFactorMatrix s = (eu.solven.matmul.SparseFactorMatrix) f;
		for (int k = 0; k < f.cols(); k++) {
			final int col = k;
			s.forEachExactInColumn(k, (row, q) -> out[row][col] = q);
		}
		return out;
	}

	private static NonCubicBilinearAlgorithm strassen(Rational[][] u) {
		return NonCubicBilinearAlgorithm.fromExactDense(2, 2, 2, u, exact(BASE.v()), exact(BASE.w()));
	}

	/** U[row][product] with a non-zero entry, so changing it changes the scheme. */
	private static int[] someNonZero(Rational[][] u) {
		for (int i = 0; i < u.length; i++) {
			for (int k = 0; k < u[0].length; k++) if (u[i][k].equals(Rational.ONE)) return new int[] { i, k };
		}
		throw new IllegalStateException("no unit coefficient");
	}

	@Test
	void strassen_verifies_mod_2_and_mod_3() {
		NonCubicBilinearAlgorithm s = strassen(exact(BASE.u()));
		assertThat(Verifier.isExactNonCubic(s)).as("sanity: valid over Z").isTrue();
		assertThat(Verifier.residualNonCubicF2(s)).isZero();
		assertThat(Verifier.residualNonCubicF3(s)).isZero();
	}

	@Test
	void an_odd_integer_beyond_2_pow_53_keeps_its_parity() {
		// A coefficient 1 becomes 2^60 + 1: still ≡ 1 mod 2, so the scheme stays F2-valid. Its double is 2^60 (even),
		// which the rounded loop read as 0 and rejected.
		Rational[][] u = exact(BASE.u());
		int[] at = someNonZero(u);
		u[at[0]][at[1]] = new Rational(BigInteger.ONE.shiftLeft(60).add(BigInteger.ONE), BigInteger.ONE);
		NonCubicBilinearAlgorithm s = strassen(u);
		assertThat((double) (1L << 60) == u[at[0]][at[1]].doubleValue()).as("premise: the double view is even").isTrue();
		assertThat(Verifier.isExactNonCubicF2(s)).isTrue();
	}

	@Test
	void a_fraction_reduces_exactly_or_not_at_all() {
		// A coefficient 1 becomes 4: ≡ 1 mod 3, so the scheme stays F3-valid; as 1/2 ≡ 2 mod 3 it must fail (one cell
		// or more), and 1/2 does not reduce mod 2 at all.
		Rational[][] u = exact(BASE.u());
		int[] at = someNonZero(u);
		u[at[0]][at[1]] = Rational.ofInt(4);
		assertThat(Verifier.isExactNonCubicF3(strassen(u))).isTrue();
		u[at[0]][at[1]] = Rational.of(1, 2);
		NonCubicBilinearAlgorithm half = strassen(u);
		assertThat(Verifier.residualNonCubicF3(half)).isPositive().isLessThan(Integer.MAX_VALUE);
		assertThat(Verifier.residualNonCubicF2(half)).isEqualTo(Integer.MAX_VALUE);
	}

	@Test
	void a_wrong_coefficient_counts_the_same_cells_as_the_dense_reference() {
		Rational[][] u = exact(BASE.u());
		int[] at = someNonZero(u);
		u[at[0]][at[1]] = Rational.ZERO; // drop one coefficient: some cells go wrong
		NonCubicBilinearAlgorithm s = strassen(u);
		assertThat(Verifier.residualNonCubicF2(s)).isPositive()
				.isEqualTo(Verifier.residualNonCubicFpDense(s, 2).wrong());
		assertThat(Verifier.residualNonCubicF3(s)).isPositive()
				.isEqualTo(Verifier.residualNonCubicFpDense(s, 3).wrong());
	}
}
