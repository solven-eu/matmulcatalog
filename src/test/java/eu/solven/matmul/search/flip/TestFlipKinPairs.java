package eu.solven.matmul.search.flip;

import static org.assertj.core.api.Assertions.assertThat;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.algebra.Field;
import eu.solven.matmul.catalog.FieldAwareLookup;

/**
 * {@link FlipObjectives#kinPairs}: the kin-row merge-room proxy a bud-scored flip walk maximizes
 * ({@code research/BUD_SCORED_FLIPS_2027-01.md}).
 */
public class TestFlipKinPairs {

	/** A cell reads a PREFIX of the blocks sorted by size, so which block comes first matters. */
	@Test
	public void agreement_depends_on_which_blocks_a_prefix_covers() {
		// 2×2 factors, row-major: x = e00 + e01, y = e00
		int[] x = { 1, 1, 0, 0 };
		int[] y = { 1, 0, 0, 0 };
		// block (0,0) first: the 1×1 prefix reads x=1, y=1 → proportional
		assertThat(FlipObjectives.agreesOnSomePrefix(x, y, 2, new int[] { 0, 1 }, new int[] { 0, 1 })).isTrue();
		// column 1 first: every prefix containing a nonzero reads x ≠ 0 where y = 0
		assertThat(FlipObjectives.agreesOnSomePrefix(x, y, 2, new int[] { 0, 1 }, new int[] { 1, 0 })).isFalse();
	}

	/** Two products that share U and V exactly agree on two slots: at least one kin pair. */
	@Test
	public void products_sharing_two_factors_count() {
		double[][] u = { { 1, 1 }, { 0, 0 }, { 0, 0 }, { 0, 0 } };
		double[][] v = { { 1, 1 }, { 0, 0 }, { 0, 0 }, { 0, 0 } };
		double[][] w = { { 1, 0 }, { 0, 1 }, { 0, 0 }, { 0, 0 } };
		FlipScheme s = FlipScheme.of(new NonCubicBilinearAlgorithm(2, 2, 2, u, v, w));
		assertThat(FlipObjectives.kinPairs(s)).isGreaterThanOrEqualTo(1);
	}

	/** The score is a property of the product SET: reordering products must not change it. */
	@Test
	public void invariant_under_product_order() {
		NonCubicBilinearAlgorithm a = new FieldAwareLookup(Field.Z).find(2, 2, 3).orElseThrow();
		FlipScheme s = FlipScheme.of(a);
		int r = a.r;
		double[][] du = a.denseU(), dv = a.denseV(), dw = a.denseW();
		double[][] ru = new double[du.length][r], rv = new double[dv.length][r], rw = new double[dw.length][r];
		for (int l = 0; l < r; l++) {
			int src = r - 1 - l;
			for (int i = 0; i < du.length; i++) ru[i][l] = du[i][src];
			for (int i = 0; i < dv.length; i++) rv[i][l] = dv[i][src];
			for (int i = 0; i < dw.length; i++) rw[i][l] = dw[i][src];
		}
		FlipScheme reversed = FlipScheme.of(new NonCubicBilinearAlgorithm(a.n, a.m, a.p, ru, rv, rw));
		assertThat(FlipObjectives.kinPairs(reversed)).isEqualTo(FlipObjectives.kinPairs(s)).isPositive();
	}

	/** Rank stays the leading key: a lower rank always wins whatever the kin structure. */
	@Test
	public void rank_dominates_kin_pairs() {
		NonCubicBilinearAlgorithm a = new FieldAwareLookup(Field.Z).find(2, 2, 3).orElseThrow();
		FlipScheme s = FlipScheme.of(a);
		FlipScheme bigger = s.copy();
		bigger.split(new java.util.Random(1));
		assertThat(bigger.rank()).isEqualTo(s.rank() + 1);
		FlipObjective o = FlipObjectives.maxKinPairs();
		assertThat(o.cost(s)).isLessThan(o.cost(bigger));
	}
}
