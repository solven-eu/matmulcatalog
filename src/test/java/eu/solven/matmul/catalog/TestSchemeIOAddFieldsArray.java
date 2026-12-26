package eu.solven.matmul.catalog;

import static org.assertj.core.api.Assertions.assertThat;

import java.io.File;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import tools.jackson.databind.JsonNode;

/**
 * Regression guard for a SILENT metadata bug (2026-06-11): {@code addFields}
 * stringified List values, so a stamped {@code fields: ["F2",…]} landed as the
 * single string {@code "[F2, F3, …]"} — and the content-driven index treated
 * the scheme as field-less (invisible to every field-chain lookup). Lists must
 * round-trip as JSON ARRAYS.
 */
public class TestSchemeIOAddFieldsArray {

	@TempDir
	Path tmp;

	@Test
	public void list_values_become_json_arrays() throws Exception {
		File f = tmp.resolve("naive-1x1x1.json").toFile();
		SchemeIO.write(NonCubicBilinearAlgorithm.naive(1, 1, 1), f);
		SchemeIO.addFields(f, Map.of(
				"fields", List.of("F2", "Z"),
				"self_serendipity_savings", List.of(18L, 12L, 12L),
				"source", "metaflip"), true);
		JsonNode root = SchemeIO.parseJson(f);
		assertThat(root.get("fields").isArray())
				.as("fields must be a JSON array, not a stringified list").isTrue();
		assertThat(root.get("fields").get(0).asString()).isEqualTo("F2");
		assertThat(root.get("self_serendipity_savings").isArray()).isTrue();
		assertThat(root.get("self_serendipity_savings").get(0).asLong()).isEqualTo(18);
		assertThat(root.get("source").asString()).isEqualTo("metaflip");
		assertThat(SchemeIO.fieldTags(root)).contains("F2", "Z");
	}

	/**
	 * Same bug, for maps: every pin stub of 2026-12 carries {@code "upstream_seen": "{no_later_than=…}"},
	 * a string where {@code StampReproductions} reads {@code upstream_seen.no_later_than}.
	 */
	@Test
	public void map_values_become_json_objects() throws Exception {
		File f = tmp.resolve("naive-1x1x2.json").toFile();
		SchemeIO.write(NonCubicBilinearAlgorithm.naive(1, 1, 2), f);
		Map<String, Object> seen = new java.util.LinkedHashMap<>();
		seen.put("no_later_than", "2026-12-13");
		seen.put("commit", "4c7404ca79fab43ea9176ea944e75ccab6023093");
		SchemeIO.addFields(f, Map.of("upstream_seen", seen), true);
		JsonNode root = SchemeIO.parseJson(f);
		assertThat(root.get("upstream_seen").isObject()).as("a map must be a JSON object, not a stringified map").isTrue();
		assertThat(root.path("upstream_seen").path("no_later_than").asString()).isEqualTo("2026-12-13");
	}
}
