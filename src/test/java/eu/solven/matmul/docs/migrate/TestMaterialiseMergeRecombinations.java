package eu.solven.matmul.docs.migrate;

import static org.assertj.core.api.Assertions.assertThat;

import java.util.HashMap;
import java.util.List;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.search.LineageReplayer;
import eu.solven.matmul.verifiers.Verifier;
import org.junit.jupiter.api.AfterAll;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;

/**
 * Regression guard for the merge-priced recombination ({@code KinRowReduction}, {@code Lineage.MergeShared}):
 * Q⟨7,13,13⟩ ≤ 793 (issue #33, Aviv Orly's row the closure and the dead-product recombination stopped at
 * 794). The Winograd ⟨2,2,2⟩:7 tiling on 3+4 | 7+6 | 6+7 prices 797 plain; changes of basis of its
 * leaves kill two products and make two instances of leaf products of different base products read the
 * same forms, which then merge: 793. The guard needs the merge (no row here is reachable by kills
 * alone, which TestMaterialiseDceRecombinations covers). ≤, never =.
 */
public class TestMaterialiseMergeRecombinations {

	@AfterAll
	static void tearDown() {
		MaterialiseDceRecombinations.useField("Q");
	}

	@ParameterizedTest(name = "Q⟨{0}⟩ ≤ {1}")
	@CsvSource({ "7x13x13, 793" })
	public void merges_reach_orly_row(String shape, int bound) {
		MaterialiseDceRecombinations.useField("Q");
		FieldAwareLookup lookup = MaterialiseDceRecombinations.CAT.resolver();
		LineageReplayer replayer = LineageReplayer.withDefaultPool(lookup);
		int[] d = MaterialiseDceRecombinations.parse(shape);
		List<MaterialiseDceRecombinations.Base> pool = MaterialiseDceRecombinations.loadBases(lookup, replayer, "2x2x2");
		MaterialiseMergeRecombinations.Found f = MaterialiseMergeRecombinations.search(replayer, pool, new HashMap<>(), d,
				60, 8);
		assertThat(f).isNotNull();
		assertThat(f.rank()).as("planned rank of ⟨%s⟩", shape).isLessThanOrEqualTo(bound);
		assertThat(f.merges()).as("the mechanism under guard").isPositive();
		assertThat(f.lineage()).isInstanceOf(Lineage.MergeShared.class);
		NonCubicBilinearAlgorithm alg = replayer.replay(f.lineage());
		assertThat(new int[] { alg.n, alg.m, alg.p }).containsExactly(d);
		assertThat(alg.r).isLessThanOrEqualTo(bound);
		assertThat(Verifier.isExactNonCubic(alg)).isTrue();
	}

	/**
	 * Q⟨17,22,28⟩ ≤ 5872 (issue #33: Orly posted 5887, our closure 5894). The plain tiling (the
	 * perminov_cr15_cn24 ⟨2,2,2⟩:7 rep on 8+9 | 10+12 | 12+16) prices 5904; the planner, started from the
	 * leaves WITHOUT their recorded changes of basis, must find ≥ 17 savings again (kills + merges). Fast:
	 * one allocation, not the allocation search.
	 */
	@org.junit.jupiter.api.Test
	public void replans_17x22x28_below_orly() throws Exception {
		MaterialiseDceRecombinations.useField("Q");
		FieldAwareLookup lookup = MaterialiseDceRecombinations.CAT.resolver();
		LineageReplayer replayer = LineageReplayer.withDefaultPool(lookup);
		java.io.File stub = java.nio.file.Files.list(java.nio.file.Path.of("src/main/resources/catalog/schemes/derived/section28"))
				.filter(f -> f.getFileName().toString().startsWith("17x22x28-r5872-derived_merge-")).findFirst().orElseThrow()
				.toFile();
		Lineage.Node node = eu.solven.matmul.catalog.SchemeIO.readLineage(stub).orElseThrow();
		assertThat(Lineage.mergeSharedSavings(node)).isPositive();
		while (node instanceof Lineage.MergeShared ms) node = ms.child();
		Lineage.RecombinationN r = (Lineage.RecombinationN) node;
		List<Lineage.Node> bare = new java.util.ArrayList<>();
		for (Lineage.Node lf : r.leaves()) bare.add(lf instanceof Lineage.Isotropy iso ? iso.child() : lf);
		Lineage.Node plain = new Lineage.RecombinationN(r.base(), r.allocA(), r.allocB(), r.allocC(), bare);
		var u = eu.solven.matmul.search.RecombMerges.unwrap(plain, replayer).orElseThrow();
		eu.solven.matmul.recombination.KinRowReduction.Plan plan = eu.solven.matmul.recombination.KinRowReduction
				.plan(u.recomb(), 6, 1L);
		assertThat(plan.plainRank()).isEqualTo(5904);
		assertThat(plan.rank()).as("re-planned Q⟨17,22,28⟩").isLessThanOrEqualTo(5887);
		assertThat(plan.merges()).isPositive();
		NonCubicBilinearAlgorithm alg = replayer.replay(eu.solven.matmul.search.RecombMerges.lineage(u, plan));
		assertThat(alg.r).isEqualTo(plan.rank());
		assertThat(Verifier.isExactNonCubic(alg)).isTrue();
	}
}
