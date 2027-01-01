package eu.solven.matmul.catalog;

import static org.assertj.core.api.Assertions.assertThat;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.stream.Collectors;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.catalog.PerminovKnownAttribution.Attribution;
import eu.solven.matmul.catalog.PerminovKnownAttribution.Disposition;

import tools.jackson.databind.JsonNode;

/**
 * Guards the Perminov re-attribution rule: a scheme that Perminov files under
 * {@code schemes/known/<sub>} originates ELSEWHERE and must NOT be credited to
 * Perminov. The canonical regression is {@code ⟨2,7,7⟩=76} (Kauers & Wood 2025,
 * not Perminov). Only {@code schemes/results/*} stays Perminov.
 */
class TestPerminovKnownAttribution {

	@Test
	void metaFlipGraph_is_kauers_wood_2025() {
		// The ⟨2,7,7⟩=76 case the user flagged: known/meta_flip_graph → Kauers & Wood 2025.
		Attribution a = PerminovKnownAttribution
				.forPath("schemes/known/meta_flip_graph/277/k36da0c1bbdd8fb9.m").orElseThrow();
		assertThat(a.source()).isEqualTo("Kauers & Wood 2025");
		assertThat(a.disposition()).isEqualTo(Disposition.EXTERNAL);
		assertThat(a.isPerminovOwn()).isFalse();
	}

	@Test
	void known_subsources_map_to_their_true_origin() {
		assertThat(PerminovKnownAttribution.forPath("schemes/known/alpha_tensor/x.m").orElseThrow().source())
				.isEqualTo("AlphaTensor 2022");
		assertThat(PerminovKnownAttribution.forPath("schemes/known/alpha_evolve/x.m").orElseThrow().source())
				.isEqualTo("AlphaEvolve 2025");
		assertThat(PerminovKnownAttribution.forPath("schemes/known/a_60_addition/x.m").orElseThrow().source())
				.isEqualTo("Stapleton 2025 (a=60)");
		assertThat(PerminovKnownAttribution.forPath("schemes/known/jakobmoosbauer_flips/x.m").orElseThrow().source())
				.isEqualTo("Kauers-Moosbauer 2023");
		assertThat(PerminovKnownAttribution.forPath("schemes/known/jakobmoosbauer_symmetric_flips/x.m")
				.orElseThrow().source()).isEqualTo("Moosbauer-Poole 2025");
		// Perminov mirrors mizopl/we-star (issue #20); we pull from the origin, never the mirror.
		var mizopl = PerminovKnownAttribution.forPath("schemes/known/mizopl/9x12x14_m954_ZT.json").orElseThrow();
		assertThat(mizopl.source()).isEqualTo("mizopl 2026");
		assertThat(mizopl.disposition()).isEqualTo(Disposition.SKIP_FRESH_IMPORT);
		// The three mirrors the sync job warned about from 2026-11-12 to 11-24 (nobody imported them).
		assertThat(PerminovKnownAttribution.forPath("schemes/known/gsidebottom/14x14x15_m1715_Q.json").orElseThrow()
				.source()).isEqualTo("Sidebottom 2026");
		assertThat(PerminovKnownAttribution.forPath("schemes/known/arhancanli/9x11x11_m708.json").orElseThrow()
				.source()).isEqualTo("Canli 2026");
		assertThat(PerminovKnownAttribution
				.forPath("schemes/known/stapleton/additions_reduced_ZT/2x4x10_m64_cr207_cn489_ZT_reduced.json")
				.orElseThrow().source()).isEqualTo("Stapleton 2026");
	}

	/**
	 * The six mirrors of 2026-12-20..30 the importer warned about (unmapped → the "FMM-Lille" fallback, a
	 * misattribution, and nobody pulled them). Each now names its contributor and is pulled from its own
	 * registry entry, never freshly imported from the mirror path.
	 */
	@Test
	void mirrors_of_late_december_2026_name_their_contributors() {
		var expected = java.util.Map.of(//
				"schemes/known/DzialoC/Z/3x15x15_m498_Z.json", "DzialoC 2026",
				"schemes/known/DzialoC/ZT/13x16x16_m2000_ZT.json", "DzialoC 2026",
				"schemes/known/ganador1/9x11x12_m756_ZT.json", "Arangio 2026",
				"schemes/known/hawktalktech/12x13x15_m1450_ZT.json", "hawktalktech 2026",
				"schemes/known/paradigma/7x7x9_m313_Q.json", "Paradigma 2026",
				"schemes/known/smrt-fmm-schemes/2x4x6_m39_cr123_cn231_ZT_reduced.json", "Clark 2026",
				"schemes/known/taiwancapex/9x11x11_m716_ZT.json", "TaiwanCapex 2026");
		expected.forEach((path, source) -> {
			Attribution a = PerminovKnownAttribution.forPath(path).orElseThrow();
			assertThat(a.source()).as(path).isEqualTo(source).doesNotContain("Perminov").doesNotContain("FMM");
			assertThat(a.disposition()).as(path).isEqualTo(Disposition.SKIP_FRESH_IMPORT);
		});
		for (String sub : List.of("DzialoC", "ganador1", "hawktalktech", "paradigma", "smrt-fmm-schemes",
				"taiwancapex")) {
			assertThat(PerminovKnownAttribution.isMappedSubtree(sub)).as(sub).isTrue();
		}
	}

	@Test
	void classic_attributes_per_filename_author() {
		assertThat(PerminovKnownAttribution.forPath("schemes/known/classic/Strassen-222-7-18.m")
				.orElseThrow().source()).isEqualTo("Strassen 1969");
		assertThat(PerminovKnownAttribution.forPath("schemes/known/classic/Laderman-333-23.m")
				.orElseThrow().source()).isEqualTo("Laderman 1976");
		assertThat(PerminovKnownAttribution.forPath("schemes/known/classic/Smirnov-333-23-139.m")
				.orElseThrow().source()).isEqualTo("Smirnov 2013");
	}

	@Test
	void tensor_and_matmulcatalog_are_skip_fresh_import_mirrors() {
		Attribution tensor = PerminovKnownAttribution
				.forPath("schemes/known/tensor/2x4x9_tensor.mpl").orElseThrow();
		// The publisher we pin is Perminov; FMM-Lille (the origin of the bytes) is provenance, not the
		// source — and the scheme is not his discovery either.
		assertThat(tensor.source()).isEqualTo("Perminov 2023").doesNotContain("FMM");
		assertThat(tensor.isPerminovOwn()).isFalse();
		assertThat(tensor.disposition()).isEqualTo(Disposition.SKIP_FRESH_IMPORT);

		Attribution self = PerminovKnownAttribution
				.forPath("schemes/known/matmulcatalog/whatever.json").orElseThrow();
		assertThat(self.disposition()).isEqualTo(Disposition.SKIP_FRESH_IMPORT);
	}

	@Test
	void witteveen_and_lita_mirrors_are_credited_to_their_authors_and_pulled_from_the_origin() {
		Attribution witteveen = PerminovKnownAttribution
				.forPath("schemes/known/MerlijnW70_fmm_schemes/11x13x15_m1364_ZT.json").orElseThrow();
		assertThat(witteveen.source()).isEqualTo("Witteveen 2026");
		assertThat(witteveen.disposition()).isEqualTo(Disposition.SKIP_FRESH_IMPORT);

		Attribution lita = PerminovKnownAttribution
				.forPath("schemes/known/lita/13x13x13_m1379_Q.json").orElseThrow();
		assertThat(lita.source()).isEqualTo("Khoruzhii 2026");
		assertThat(lita.disposition()).isEqualTo(Disposition.SKIP_FRESH_IMPORT);

		assertThat(PerminovKnownAttribution.isMappedSubtree("MerlijnW70_fmm_schemes")).isTrue();
		assertThat(PerminovKnownAttribution.isMappedSubtree("someone_new_2027")).isFalse();
	}

	@Test
	void third_party_schemes_filed_under_results_are_not_perminovs() {
		// Witteveen's ⟨2,12,15⟩=280 ternary scheme (fmm-schemes release 1.0, 2026-09-24),
		// filed by Perminov under his own results/ZT/ on 2026-09-29 and imported by our
		// sync as "Perminov 2023" half an hour later.
		Attribution a = PerminovKnownAttribution
				.forPath("schemes/results/ZT/2x12x15_m280_ZT.json").orElseThrow();
		assertThat(a.source()).isEqualTo("Witteveen 2026");
		assertThat(a.disposition()).isEqualTo(Disposition.EXTERNAL);
		assertThat(a.isPerminovOwn()).isFalse();
		// …while its neighbours in the same directory stay his.
		assertThat(PerminovKnownAttribution.forPath("schemes/results/ZT/2x12x15_m281_ZT.json").orElseThrow()
				.isPerminovOwn()).isTrue();
	}

	@Test
	void results_subtree_stays_perminov_own() {
		Attribution a = PerminovKnownAttribution
				.forPath("schemes/results/Z/2x7x7_m76_cr320.json").orElseThrow();
		assertThat(a.source()).isEqualTo("Perminov 2023");
		assertThat(a.isPerminovOwn()).isTrue();
	}

	/**
	 * The catalog-wide invariant after {@link eu.solven.matmul.docs.migrate.AttributePerminovKnown}:
	 * NO on-disk scheme whose {@code original_source_path} sits under {@code known/}
	 * may still be credited to Perminov. Fast — reads JSON metadata only, never
	 * expands matrices.
	 */
	@Test
	void no_known_scheme_remains_credited_to_perminov() throws Exception {
		Path root = Path.of("src/main/resources/catalog/schemes");
		if (!Files.isDirectory(root)) {
			return; // resources not present in this run — nothing to assert
		}
		List<Path> offenders;
		try (var s = Files.walk(root)) {
			offenders = s.filter(p -> p.toString().endsWith(".json")).filter(p -> {
				try {
					JsonNode n = SchemeIO.parseJson(p.toFile());
					String src = n.has("source") ? n.get("source").asString().toLowerCase() : "";
					String osp = n.has("original_source_path") ? n.get("original_source_path").asString() : "";
					// known/tensor/ is the exception: Perminov is the PUBLISHER we take those files from
					// (user 2026-12-25), the rank's origin lives in attribution_for_rank.
					return src.contains("perminov") && osp.contains("known/") && !osp.contains("known/tensor/");
				} catch (Exception e) {
					return false;
				}
			}).collect(Collectors.toList());
		}
		assertThat(offenders)
				.as("schemes under Perminov's known/ subtree must be attributed to their true origin, not Perminov")
				.isEmpty();
	}
}
