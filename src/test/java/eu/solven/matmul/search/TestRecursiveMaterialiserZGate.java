package eu.solven.matmul.search;

import static org.assertj.core.api.Assertions.assertThat;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.algebra.Field;
import eu.solven.matmul.papers.dis2009.PanTrilinearAggregation;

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

	@Test
	public void z_sweep_accepts_an_integer_scheme() {
		NonCubicBilinearAlgorithm naive = NonCubicBilinearAlgorithm.naive(3, 4, 5);
		assertThat(RecursiveMaterialiser.integral(naive)).isTrue();
		assertThat(RecursiveMaterialiser.verifiesOver(Field.Z, naive)).isTrue();
	}
}
