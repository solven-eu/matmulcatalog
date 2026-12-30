package eu.solven.matmul.search;

import static org.assertj.core.api.Assertions.assertThat;

import java.io.File;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.recombination.KinRowReduction;
import eu.solven.matmul.verifiers.Verifier;
import org.junit.jupiter.api.Test;

/**
 * The bridge from a recombination stub to {@link KinRowReduction} and back must describe the SAME
 * scheme. Silent bug it guards (2026-12-30): {@code unwrap} oriented a sorted-shape leaf with
 * {@code orientAs} (first shape match) while the lineage it wrote used the explicit axis map of
 * {@code orientPermForShapes}; on a leaf whose dims repeat the two differ, and the written lineage replayed
 * to a scheme that does not compute the product. Also: savings already present in the plain build (no
 * planner action) must be recorded, not lost (the same stub: 24 coincidental merges, 9376 → 9352).
 */
public class TestRecombMerges {

	@Test
	public void plan_lineage_replays_to_the_planned_exact_scheme() throws Exception {
		File stub = new File(
				"src/main/resources/catalog/schemes/derived/section29/21x28x29-r9376-derived-a6b15cf.json");
		org.junit.jupiter.api.Assumptions.assumeTrue(stub.exists(), "stub renamed or retired");
		LineageReplayer replayer = LineageReplayer.withDefaultPool(new FieldAwareLookup("Q"));
		var u = RecombMerges.unwrap(SchemeIO.readLineage(stub).orElseThrow(), replayer).orElseThrow();
		KinRowReduction.Plan plan = KinRowReduction.plan(u.recomb(), 0, 1L);
		assertThat(plan.rank()).isLessThanOrEqualTo(9352);
		Lineage.Node lin = RecombMerges.lineage(u, plan);
		assertThat(Lineage.mergeSharedSavings(lin)).isEqualTo(plan.plainRank() - plan.rank());
		NonCubicBilinearAlgorithm alg = replayer.replay(lin);
		assertThat(alg.r).isEqualTo(plan.rank());
		assertThat(Verifier.isExactNonCubic(alg)).isTrue();
	}
}
