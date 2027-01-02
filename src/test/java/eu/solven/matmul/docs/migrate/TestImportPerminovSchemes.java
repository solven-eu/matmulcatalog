package eu.solven.matmul.docs.migrate;

import static org.assertj.core.api.Assertions.assertThat;

import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.List;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.verifiers.Verifier;

/**
 * The Perminov importer only pulls {@code schemes/results/*}. A third-party source he
 * starts mirroring under {@code schemes/known/<new-sub>/} is therefore invisible to it
 * — which is how {@code MerlijnW70_fmm_schemes} (a new best over every ring at
 * ⟨11,13,15⟩) and {@code lita} sat upstream, un-imported, behind a green sync job
 * (2026-09-29/30). The importer must name every sub-folder it has no mapping for.
 */
public class TestImportPerminovSchemes {

	@Test
	public void an_unmapped_known_subtree_is_reported_with_its_file_count() {
		List<String> upstream = List.of(
				"README.md",
				"schemes/status.json",
				"schemes/results/ZT/2x2x2_m7_ZT.json",
				"schemes/known/tensor/2x4x9_tensor.mpl",
				"schemes/known/meta_flip_graph/277/k36da0c1bbdd8fb9.m",
				"schemes/known/MerlijnW70_fmm_schemes/11x13x15_m1364_ZT.json",
				"schemes/known/lita/13x13x13_m1379_Q.json",
				"schemes/known/someone_new_2027/3x3x3_m23_ZT.json",
				"schemes/known/someone_new_2027/4x4x4_m48_Q.json");

		assertThat(ImportPerminovSchemes.unmappedKnownSubtrees(upstream))
				.containsExactly(java.util.Map.entry("someone_new_2027", 2));
	}

	@Test
	public void the_current_upstream_layout_has_no_unmapped_subtree() {
		// Every sub-folder present upstream on 2026-11-02 (mizopl since 2026-10-19).
		List<String> upstream = List.of("MerlijnW70_fmm_schemes", "a_60_addition", "alpha_evolve", "alpha_tensor", "classic",
				"fmm_add_reduction", "jakobmoosbauer_flips", "jakobmoosbauer_symmetric_flips", "lita", "matmulcatalog",
				"meta_flip_graph", "tensor", "cloudroom-math", "mizopl").stream().map(sub -> "schemes/known/" + sub + "/x.json").toList();

		assertThat(ImportPerminovSchemes.unmappedKnownSubtrees(upstream)).isEmpty();
	}

	/**
	 * Perminov's {@code schemes/results/} layout since 2026-12-29: {@code dimension}, {@code rank} and one
	 * dense row per product in {@code u} / {@code v} / {@code w}, {@code w} indexing {@code Cᵀ}, coefficients
	 * integers or string fractions. The importer read only {@code n} / {@code m}, so all 22 files posted
	 * that day (⟨12,16,16⟩ Q 1800, ⟨6,8,15⟩ Q 477, ⟨7,7,13⟩ ZT 436, …) failed with "expected array at key
	 * 'n'" on every 3-hourly run while the step reported success. Fixture: the naive ⟨1,2,3⟩ in that
	 * layout, scaled by 2 on u and 1/2 on w so a fraction string is read too.
	 */
	static String perminovDimensionRankLayout() {
		int n = 1, m = 2, p = 3;
		List<String> u = new ArrayList<>(), v = new ArrayList<>(), w = new ArrayList<>();
		for (int i = 0; i < n; i++) {
			for (int j = 0; j < m; j++) {
				for (int k = 0; k < p; k++) {
					u.add(unit(n * m, i * m + j, "2"));
					v.add(unit(m * p, j * p + k, "1"));
					w.add(unit(n * p, k * n + i, "\"1/2\""));
				}
			}
		}
		return "{\"dimension\": [1, 2, 3], \"rank\": 6, \"nnz\": 18, \"u\": " + u + ", \"v\": " + v + ", \"w\": " + w
				+ ", \"type\": \"x\"}";
	}

	private static String unit(int size, int at, String value) {
		List<String> row = new ArrayList<>();
		for (int i = 0; i < size; i++) row.add(i == at ? value : "0");
		return row.toString();
	}

	@Test
	public void the_importer_decodes_the_dimension_rank_layout() throws Exception {
		NonCubicBilinearAlgorithm alg = ImportPerminovSchemes.decode(
				perminovDimensionRankLayout().getBytes(StandardCharsets.UTF_8), "schemes/results/Q/1x2x3_m6_Q.json");

		assertThat(new int[] { alg.n, alg.m, alg.p, alg.r }).containsExactly(1, 2, 3, 6);
		assertThat(Verifier.isExactNonCubic(alg)).isTrue();
	}

	@Test
	public void scheme_io_reads_the_dimension_rank_layout() throws Exception {
		NonCubicBilinearAlgorithm alg = SchemeIO.read(perminovDimensionRankLayout());

		assertThat(alg.r).isEqualTo(6);
		assertThat(Verifier.isExactNonCubic(alg)).isTrue();
	}

	/**
	 * Perminov's {@code known/tensor} (FMM-Lille's Maple dumps) has no rank in its filenames and was never
	 * listed: the ternary ⟨4,8,12⟩=272 and ⟨6,8,9⟩=296 sat there while we held those ranks only as
	 * non-ternary compositions. A file is a candidate at the best rank of a class, with its finest class.
	 */
	@Test
	public void tensor_candidates_take_the_finest_class_at_the_class_best_rank() throws Exception {
		String status = """
				{"4x8x12": {"ranks": {"ZT": 272, "Z": 272, "Q": 272}, "schemes": {
				   "ZT": [{"rank": 272, "source": "schemes/known/tensor/4x8x12_tensor.mpl"}],
				   "Z":  [{"rank": 272, "source": "schemes/known/tensor/4x8x12_tensor.mpl"}],
				   "Q":  [{"rank": 272, "source": "schemes/known/tensor/4x8x12_tensor.mpl"}]}},
				 "3x3x6": {"ranks": {"ZT": 40, "Q": 40}, "schemes": {
				   "ZT": [{"rank": 41, "source": "schemes/known/tensor/3x3x6_tensor.mpl"},
				          {"rank": 40, "source": "schemes/results/ZT/3x3x6_m40_ZT.json"}],
				   "Q":  [{"rank": 40, "source": "schemes/known/tensor/3x3x6_tensor.mpl"}]}}}
				""";

		assertThat(ImportPerminovSchemes.tensorCandidates(new tools.jackson.databind.ObjectMapper().readTree(status)))
				.containsExactlyInAnyOrder(
						new ImportPerminovSchemes.TensorCandidate("schemes/known/tensor/4x8x12_tensor.mpl", 4, 8, 12, 272, "ZT"),
						new ImportPerminovSchemes.TensorCandidate("schemes/known/tensor/3x3x6_tensor.mpl", 3, 3, 6, 40, "Q"));
	}

	@Test
	public void a_non_ternary_scheme_at_the_rank_does_not_hold_a_ternary_candidate() {
		java.util.Set<String> keys = new java.util.HashSet<>();
		KnownSchemeKeys.add(keys, 12, 8, 4, 272, KnownSchemeKeys.Z);

		assertThat(ImportPerminovSchemes.heldAtOrBelow(keys, 4, 8, 12, 272, "ZT")).isFalse();
		assertThat(ImportPerminovSchemes.heldAtOrBelow(keys, 4, 8, 12, 272, "Z")).isTrue();
		assertThat(ImportPerminovSchemes.heldAtOrBelow(keys, 4, 8, 12, 273, "Q")).isTrue();
		assertThat(ImportPerminovSchemes.heldAtOrBelow(keys, 4, 8, 12, 271, "Q")).isFalse();
	}
}
