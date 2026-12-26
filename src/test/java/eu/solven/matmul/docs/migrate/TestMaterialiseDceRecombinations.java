package eu.solven.matmul.docs.migrate;

import static org.assertj.core.api.Assertions.assertThat;

import java.util.HashMap;
import java.util.List;

import org.junit.jupiter.api.AfterAll;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.search.LineageReplayer;
import eu.solven.matmul.verifiers.Verifier;

/**
 * Regression guards for the uneven block recombination with dead products removed, on rows Aviv Orly
 * posted (issues #32–#47) that the closure could not reach (2026-12-26):
 * <ul>
 * <li>⟨11,11,20⟩ ≤ 1510 (issue #32): Strassen on 6+5 | 5+6 | 12+8 prices 1511, and one leaf product
 * lands, after a change of basis, on the operand cell no block reaches: dead. The sweep priced it 1529
 * (it never removed a dead product, and its default 2×2×2 reps never offered the 1511 tiling).</li>
 * <li>⟨5,8,11⟩ ≤ 311 (issue #34): the same mechanism on a small shape (312 → 311).</li>
 * <li>⟨6,9,23⟩ ≤ 780 (issue #46): a plain uneven recombination over the Perminov ⟨2,3,4⟩:20 rep
 * (no dead product) — the representative of the outer base is the variable.</li>
 * <li>F₃⟨13,19,26⟩ ≤ 3832 (issue #35, a field-only gap): {@code FieldAwareLookup("F3")} indexes a file
 * under its narrowest characteristic-0 tag, so it sees only F₃-only files and priced this format at the
 * naive 6422; the driver's prime-field view ({@code FieldCatalog}) admits every file whose
 * {@code fields[]} holds F₃.</li>
 * </ul>
 * Each row prices with today's catalog-best kernels, builds the lineage, and verifies the built scheme
 * exactly; ≤, never =.
 */
public class TestMaterialiseDceRecombinations {

	@AfterAll
	static void tearDown() {
		MaterialiseDceRecombinations.useField("Q");
	}

	@ParameterizedTest(name = "{3}⟨{0}⟩ ≤ {1} over {2}")
	@CsvSource({ "11x11x20, 1510, 2x2x2, Q", "5x8x11, 311, 2x2x2, Q", "6x9x23, 780, 2x3x4, Q",
			"13x19x26, 3832, 2x2x2, F3" })
	public void rebuilds_orly_row(String shape, int bound, String bases, String field) {
		MaterialiseDceRecombinations.useField(field);
		FieldAwareLookup lookup = MaterialiseDceRecombinations.CAT.resolver();
		LineageReplayer replayer = LineageReplayer.withDefaultPool(lookup);
		int[] d = MaterialiseDceRecombinations.parse(shape);
		List<MaterialiseDceRecombinations.Base> pool = MaterialiseDceRecombinations.loadBases(lookup, replayer, bases);
		MaterialiseDceRecombinations.Candidate best = MaterialiseDceRecombinations.search(lookup, replayer, pool,
				new int[40][40][40], new HashMap<>(), d, 12);
		assertThat(best).isNotNull();
		assertThat(best.price).as("predicted rank of ⟨%s⟩", shape).isLessThanOrEqualTo(bound);
		NonCubicBilinearAlgorithm alg = replayer.replay(best.lineage());
		assertThat(new int[] { alg.n, alg.m, alg.p }).containsExactly(d);
		assertThat(alg.r).as("built rank of ⟨%s⟩", shape).isLessThanOrEqualTo(best.price);
		assertThat(Verifier.isExactNonCubic(alg)).isTrue();
		if (field.startsWith("F")) {
			assertThat(eu.solven.matmul.catalog.SchemeIO.withCoefficientProvenFields(alg, List.of("Q")))
					.as("the build holds over %s", field).contains(field);
		}
	}
}
