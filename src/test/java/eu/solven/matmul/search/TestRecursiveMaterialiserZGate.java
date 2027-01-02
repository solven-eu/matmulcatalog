package eu.solven.matmul.search;

import static org.assertj.core.api.Assertions.assertThat;

import java.math.BigInteger;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.Rational;
import eu.solven.matmul.SparseFactorMatrix;
import eu.solven.matmul.algebra.Field;
import eu.solven.matmul.papers.dis2009.PanTrilinearAggregation;
import eu.solven.matmul.verifiers.Verifier;

/**
 * A {@code --field=Z} materialise sweep must never accept a scheme with a non-integer coefficient.
 *
 * <p>Silent regression of 2026-12-31: {@code SchemeSweep --mode=materialize --field=Z} offered the DIS09 / Pan-TA
 * cube (it divides by n+1 and by 2) for ⟨18..32⟩ cubes, the char-0 spot-check accepted it, and the sweep wrote
 * ten "WIN"s over the Z catalog whose stamped fields were {@code [F3,Q,R,C]}, {@code fields_not [F2,Z]}: no Z
 * scheme at all, dominated over Q, re-offered on every pass. Guards: {@code verifiesOver(Z, …)} requires integer
 * coefficients, and {@code writeToDisk} refuses a stamp without the sweep's field for characteristic 0 too.</p>
 */
public class TestRecursiveMaterialiserZGate {

	@Test
	public void z_sweep_refuses_the_rational_pan_cube() {
		NonCubicBilinearAlgorithm cube = PanTrilinearAggregation.build(6);
		assertThat(RecursiveMaterialiser.integral(cube)).as("Pan-TA cube has denominators").isFalse();
		assertThat(RecursiveMaterialiser.verifiesOver(Field.Q, cube)).as("valid over Q").isTrue();
		assertThat(RecursiveMaterialiser.verifiesOver(Field.Z, cube)).as("never a Z scheme").isFalse();
	}

	/**
	 * Silent regression of 2027-01-01: the char-0 gate ran the {@code double} spot-check, whose tolerance is relative
	 * to the size of the terms. With huge coefficients it is wrong in both directions. In the closure it REJECTED the
	 * valid ⟨22,24,26⟩ = ⟨22,24,2⟩ ⊕ ⟨22,24,24⟩ concat (7696 < 7708) on every pass ("FAILED spot-check"): the
	 * ⟨2,22,24⟩:759 stub carries integer coefficients up to 3.8·10⁵³, both parts and the sum pass the exact check.
	 * Here it ACCEPTS a wrong scheme: {@code c = ((λ+2)·a)·b − (λ·a)·b = 2ab} with {@code λ = 10⁵³}, a residual of
	 * {@code ab} lost in a tolerance of about {@code 10⁻⁹·λ}. The Z / Q gate now uses exact residues.
	 */
	@Test
	public void char0_gate_is_exact_on_huge_integer_coefficients() {
		BigInteger lambda = BigInteger.TEN.pow(53);
		Rational[][] u = { { new Rational(lambda.add(BigInteger.ONE), BigInteger.ONE), new Rational(lambda, BigInteger.ONE) } };
		NonCubicBilinearAlgorithm alg = NonCubicBilinearAlgorithm.fromFactors(1, 1, 1,
				SparseFactorMatrix.fromExactDense(u, 2),
				SparseFactorMatrix.fromExactDense(new Rational[][] { { Rational.ONE, Rational.ONE } }, 2),
				SparseFactorMatrix.fromExactDense(new Rational[][] { { Rational.ONE, Rational.of(-1) } }, 2));
		assertThat(RecursiveMaterialiser.integral(alg)).isTrue();
		assertThat(RecursiveMaterialiser.verifiesOver(Field.Z, alg)).as("valid over Z").isTrue();
		assertThat(RecursiveMaterialiser.verifiesOver(Field.Q, alg)).as("valid over Q").isTrue();

		Rational[][] bad = { { new Rational(lambda.add(BigInteger.TWO), BigInteger.ONE), new Rational(lambda, BigInteger.ONE) } };
		NonCubicBilinearAlgorithm wrong = NonCubicBilinearAlgorithm.fromFactors(1, 1, 1,
				SparseFactorMatrix.fromExactDense(bad, 2),
				SparseFactorMatrix.fromExactDense(new Rational[][] { { Rational.ONE, Rational.ONE } }, 2),
				SparseFactorMatrix.fromExactDense(new Rational[][] { { Rational.ONE, Rational.of(-1) } }, 2));
		assertThat(Verifier.passesRandomMatmulSpotCheck(wrong)).as("the default check is exact (TestExactOnlyDecisions)").isFalse();
		assertThat(RecursiveMaterialiser.verifiesOver(Field.Q, wrong)).as("computes 2ab, not ab").isFalse();
	}

	@Test
	public void z_sweep_accepts_an_integer_scheme() {
		NonCubicBilinearAlgorithm naive = NonCubicBilinearAlgorithm.naive(3, 4, 5);
		assertThat(RecursiveMaterialiser.integral(naive)).isTrue();
		assertThat(RecursiveMaterialiser.verifiesOver(Field.Z, naive)).isTrue();
	}
}
