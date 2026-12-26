package eu.solven.matmul.verifiers;

import static org.assertj.core.api.Assertions.assertThat;

import java.math.BigInteger;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.Rational;
import eu.solven.matmul.SparseFactorMatrix;

/**
 * The residual mod p must reduce the EXACT coefficients. It used to reduce the double view by
 * continued fractions (denominator cap 10⁶), so a coefficient like {@code 1/21080201555818456956521378710114334761061}
 * (MetaFlip's Q⟨2,22,29⟩=899 carries it) was "not representable" mod 2 and mod 3: the scheme was
 * imported with fields {@code [Q,R,C]} although it is valid over F₂ (2026-12-26). Silent: nothing
 * failed, the F₂ validity just never reached {@code fields[]}.
 */
public class TestVerifierFpHugeDenominators {

	/** 41 digits, odd, ≡ 2 mod 3: one of the denominators of MetaFlip's ⟨2,22,29⟩=899. */
	static final BigInteger D = new BigInteger("21080201555818456956521378710114334761061");

	/** Strassen with product 0 scaled by {@link #D} in U and by {@code 1/D} in W: exact over Q, F2 and F3. */
	public static NonCubicBilinearAlgorithm scaledByHuge() {
		return scaled(D);
	}

	private static NonCubicBilinearAlgorithm scaled(BigInteger d) {
		NonCubicBilinearAlgorithm s = TestExactHugeDenominators.strassen();
		return NonCubicBilinearAlgorithm.fromFactors(2, 2, 2,
				TestExactHugeDenominators.scaleColumn((SparseFactorMatrix) s.u(), 0, new Rational(d, BigInteger.ONE)),
				s.v(),
				TestExactHugeDenominators.scaleColumn((SparseFactorMatrix) s.w(), 0, new Rational(BigInteger.ONE, d)));
	}

	@Test
	public void a_41_digit_odd_denominator_reduces_mod_2_and_mod_3() {
		NonCubicBilinearAlgorithm alg = scaled(D);
		assertThat(Verifier.exactDiscrepancyNonCubic(alg, 0)).isNull();
		for (int p : new int[] { 2, 3, 5 }) {
			assertThat(Verifier.residualNonCubicFp(alg, p)).as("p=%d", p).isEqualTo(new Verifier.FpReduction(true, 0));
			assertThat(Verifier.residualNonCubicFpDense(alg, p)).as("dense p=%d", p)
					.isEqualTo(new Verifier.FpReduction(true, 0));
			assertThat(Verifier.passesRandomMatmulSpotCheckFp(alg, p, 5)).as("spot-check p=%d", p).isTrue();
		}
	}

	@Test
	public void a_huge_denominator_divisible_by_p_is_still_refused() {
		NonCubicBilinearAlgorithm alg = scaled(D.multiply(BigInteger.valueOf(3)));
		assertThat(Verifier.residualNonCubicFp(alg, 3).representable()).isFalse();
		assertThat(Verifier.residualNonCubicFp(alg, 2).exact()).isTrue();
	}

	@Test
	public void a_wrong_huge_coefficient_leaves_a_residual_mod_p() {
		// u scaled by D, w by 1/(D+5): mod 3, D ≡ 2 and D+5 ≡ 1, so the product's scale is 2 ≠ 1.
		NonCubicBilinearAlgorithm s = TestExactHugeDenominators.strassen();
		NonCubicBilinearAlgorithm wrong = NonCubicBilinearAlgorithm.fromFactors(2, 2, 2,
				TestExactHugeDenominators.scaleColumn((SparseFactorMatrix) s.u(), 0, new Rational(D, BigInteger.ONE)),
				s.v(), TestExactHugeDenominators.scaleColumn((SparseFactorMatrix) s.w(), 0,
						new Rational(BigInteger.ONE, D.add(BigInteger.valueOf(5)))));
		Verifier.FpReduction red = Verifier.residualNonCubicFp(wrong, 3);
		assertThat(red.representable()).isTrue();
		assertThat(red.wrong()).isPositive();
		assertThat(Verifier.residualNonCubicFpDense(wrong, 3)).isEqualTo(red);
	}

	/**
	 * The coefficient gate (VerifySchemes' pinned-bytes check, the materialiser's write-time narrowing)
	 * read denominators off the double view too: He's Q⟨17,20,20⟩=3779 lives in Z[1/2,1/7,1/29], yet a
	 * coefficient like 29/2^21 re-rationalised under a 10⁶ cap came back with a denominator divisible
	 * by 3, so a proven F3 claim was flagged as an over-claim and narrowing would have dropped it.
	 */
	@Test
	public void coefficient_gate_reads_exact_denominators() {
		NonCubicBilinearAlgorithm s = TestExactHugeDenominators.strassen();
		Rational up = new Rational(BigInteger.valueOf(29), BigInteger.ONE.shiftLeft(21));
		NonCubicBilinearAlgorithm alg = NonCubicBilinearAlgorithm.fromFactors(2, 2, 2,
				TestExactHugeDenominators.scaleColumn((SparseFactorMatrix) s.u(), 0, up), s.v(),
				TestExactHugeDenominators.scaleColumn((SparseFactorMatrix) s.w(), 0,
						new Rational(up.den(), up.num())));
		java.util.List<String> claim = java.util.List.of("F3", "Q", "R", "C");
		assertThat(Verifier.residualNonCubicFp(alg, 3).exact()).isTrue();
		assertThat(eu.solven.matmul.catalog.SchemeIO.fieldsContradictedByCoefficients(alg, claim)).isEmpty();
		assertThat(eu.solven.matmul.catalog.SchemeIO.narrowFieldsToCoefficients(alg, claim)).isEqualTo(claim);
		// And the same gate still refuses what the exact denominators refute.
		assertThat(eu.solven.matmul.catalog.SchemeIO.narrowFieldsToCoefficients(alg,
				java.util.List.of("F2", "F3", "Z", "Q"))).containsExactly("F3", "Q");
		assertThat(eu.solven.matmul.catalog.SchemeIO.narrowFieldsToCoefficients(scaled(D.multiply(BigInteger.valueOf(3))),
				java.util.List.of("F2", "F3", "Q"))).containsExactly("F2", "Q");
	}
}
