package eu.solven.matmul.docs.migrate;

import static org.assertj.core.api.Assertions.assertThat;

import java.util.List;

import org.junit.jupiter.api.Test;

import tools.jackson.databind.json.JsonMapper;
import tools.jackson.databind.node.ObjectNode;

/** The explicit → stub edit keeps every non-matrix key; the lineage retirement keeps the matrices. */
class TestStubExplicitLineages {
	private static final JsonMapper MAPPER = JsonMapper.builder().build();

	static final String EXPLICIT = """
			{"lineage_str": "KronProduct(2x2x2, 1x1x2)", "lineage_compact": "2x2x2 ⊗ 1x1x2",
			 "lineage": {"op": "KronProduct", "outer": {"op": "Atom", "ref": "2x2x2@18678ba"},
			             "inner": {"op": "Atom", "ref": "naive-1x1x2"}},
			 "n": [2, 2, 4], "m": 14,
			 "u_sparse": {"0": {"i": [0], "c": [1]}}, "v_sparse": {}, "w_sparse": {},
			 "fields": ["F2", "Z"], "fields_not": ["F3"], "verified": true, "additions": 36, "zt": true}
			""";

	@Test
	void stub_keeps_every_non_matrix_key_in_order() throws Exception {
		ObjectNode in = (ObjectNode) MAPPER.readTree(EXPLICIT);
		ObjectNode out = StubExplicitLineages.stubOf(in, "ab".repeat(32), "2026-06-16");
		assertThat(List.copyOf(out.propertyNames())).containsExactly("lineage_str", "lineage_compact", "lineage", "n",
				"m", "hash", "fields", "fields_not", "contribution", "scheme_type", "verified", "additions", "zt");
		assertThat(out.get("lineage")).isEqualTo(in.get("lineage"));
		assertThat(out.get("fields")).isEqualTo(in.get("fields"));
		assertThat(out.get("fields_not")).isEqualTo(in.get("fields_not"));
		assertThat(out.path("contribution").path("found").asString()).isEqualTo("2026-06-16");
		assertThat(out.path("scheme_type").asString()).isEqualTo("stub");
	}

	@Test
	void stub_keeps_an_existing_contribution_date() throws Exception {
		ObjectNode in = (ObjectNode) MAPPER.readTree(EXPLICIT);
		in.putObject("contribution").put("found", "2026-07-01");
		ObjectNode out = StubExplicitLineages.stubOf(in, "ab".repeat(32), "2026-06-16");
		assertThat(out.path("contribution").path("found").asString()).isEqualTo("2026-07-01");
	}

	@Test
	void retired_lineage_keeps_the_matrices_and_no_ref() throws Exception {
		ObjectNode in = (ObjectNode) MAPPER.readTree(EXPLICIT);
		ObjectNode out = StubExplicitLineages.retireLineage(in, "SAME_RANK: replays to r14", "2026-12-26");
		assertThat(out.has("lineage")).isFalse();
		assertThat(out.has("lineage_str")).isFalse();
		assertThat(out.has("lineage_compact")).isFalse();
		assertThat(List.copyOf(out.propertyNames()).get(0)).isEqualTo("lineage_unreproducible");
		assertThat(out.get("lineage_unreproducible").path("lineage_compact").asString()).isEqualTo("2x2x2 ⊗ 1x1x2");
		assertThat(out.get("lineage_unreproducible").toString()).doesNotContain("\"ref\"");
		for (String k : List.of("u_sparse", "v_sparse", "w_sparse", "fields", "fields_not", "additions")) {
			assertThat(out.get(k)).as(k).isEqualTo(in.get(k));
		}
		assertThat(StubExplicitLineages.isExplicitWithLineage(out)).isFalse();
	}

	/** The way back (--rebuild-unreproducible): a found lineage takes the marker's place, the file reads as before. */
	@Test
	void restored_lineage_undoes_the_retirement() throws Exception {
		ObjectNode in = (ObjectNode) MAPPER.readTree(EXPLICIT);
		ObjectNode retired = StubExplicitLineages.retireLineage(in, "SAME_RANK: replays to r14", "2026-12-26");
		ObjectNode out = StubExplicitLineages.restoreLineage(retired, in.get("lineage"));
		assertThat(out.has("lineage_unreproducible")).isFalse();
		assertThat(List.copyOf(out.propertyNames())).isEqualTo(List.copyOf(in.propertyNames()));
		assertThat(out.get("lineage")).isEqualTo(in.get("lineage"));
		assertThat(StubExplicitLineages.isExplicitWithLineage(out)).isTrue();
	}
}
