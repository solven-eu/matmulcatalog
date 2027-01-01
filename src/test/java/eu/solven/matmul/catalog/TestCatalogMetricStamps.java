package eu.solven.matmul.catalog;

import static org.assertj.core.api.Assertions.assertThat;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.stream.Stream;

import org.junit.jupiter.api.Test;

import tools.jackson.databind.JsonNode;

/**
 * Every pin, every explicit file and every derived stub up to dimension 16 carries the write-time metric stamps
 * ({@link ProvenMetrics}: {@code additions}, {@code has_buds}/{@code buds}, {@code bud_classes},
 * {@code projection_margin}, and {@code zt} when {@code Z} is among its fields). The writers stamp them
 * ({@code SchemeIO.writeStub}, the materialisers); {@code docs.migrate.StampProvenMetrics} backfills.
 *
 * <p>Why a catalog-wide guard (2026-12-31): three stubs lost their stamps in a rebase that kept the other side's
 * file, 61 more ≤ 16 stubs and 55 Lyle pins had none, and nothing noticed — an unstamped pin costs every manifest
 * run a download and a decode, an unstamped stub hides its buds from {@code LineageBudInference}.
 * {@code mergeable_products} is not required: the census may legitimately not run (absent = not computed).</p>
 *
 * <p>Metadata only (no matrix is decoded): a few seconds over the whole catalog.</p>
 */
class TestCatalogMetricStamps {
	static final Path ROOT = Path.of("src/main/resources/catalog/schemes");
	static final List<String> REQUIRED = List.of("additions", "has_buds", "buds", "bud_classes", "projection_margin");

	/** The stamps {@code root} lacks, or an empty list when it is out of scope or complete. */
	static List<String> missingStamps(JsonNode root) {
		JsonNode n = root.get("n");
		if (n == null || !n.isArray() || n.size() != 3 || !root.path("m").isInt()) return List.of();
		if (SchemeIO.isNonBilinear(root) || SchemeIO.isComplex(root) || root.path("commutative").asBoolean(false)) {
			return List.of();
		}
		if (SchemeIO.isStub(root)) {
			JsonNode lin = root.path("lineage");
			boolean pin = "Atom".equals(lin.path("op").asString("")) && lin.path("ref").asString("").startsWith("Upstream(");
			int maxDim = Math.max(n.get(0).asInt(), Math.max(n.get(1).asInt(), n.get(2).asInt()));
			if (!pin && (SchemeIO.isCorrupted(root) || maxDim > 16)) return List.of();
		}
		List<String> missing = new ArrayList<>();
		for (String k : REQUIRED) if (!root.has(k)) missing.add(k);
		if (SchemeIO.fieldTags(root).contains("Z") && !root.has("zt")) missing.add("zt");
		return missing;
	}

	@Test
	void every_pin_explicit_file_and_small_stub_carries_its_metric_stamps() throws Exception {
		if (!Files.isDirectory(ROOT)) return; // resources not present in this run (submodule not initialised)
		List<String> offenders = new ArrayList<>();
		List<Path> files;
		try (Stream<Path> w = Files.walk(ROOT)) {
			files = w.filter(p -> p.getFileName().toString().endsWith(".json")).toList();
		}
		for (Path p : files) {
			JsonNode root;
			try {
				root = SchemeIO.parseJson(p.toFile());
			} catch (Exception e) {
				continue;
			}
			if (FieldAwareLookup.isKnownBroken(p.getFileName().toString())) continue;
			List<String> missing = missingStamps(root);
			if (!missing.isEmpty()) offenders.add(ROOT.relativize(p) + " " + missing);
		}
		assertThat(offenders).as("files without their write-time metric stamps: run docs.migrate.StampProvenMetrics"
				+ " --execute --files=<names>").isEmpty();
	}

	@Test
	void scope_is_pins_explicit_files_and_stubs_up_to_16() throws Exception {
		var mapper = tools.jackson.databind.json.JsonMapper.builder().build();
		JsonNode bareExplicit = mapper.readTree("{\"n\":[2,2,2],\"m\":7,\"fields\":[\"Z\",\"Q\"]}");
		assertThat(missingStamps(bareExplicit)).containsExactly("additions", "has_buds", "buds", "bud_classes",
				"projection_margin", "zt");
		JsonNode bigStub = mapper.readTree("{\"n\":[2,2,17],\"m\":60,\"scheme_type\":\"stub\",\"fields\":[\"Q\"],"
				+ "\"lineage\":{\"op\":\"ConcatCols\"}}");
		assertThat(missingStamps(bigStub)).isEmpty();
		JsonNode bigPin = mapper.readTree("{\"n\":[2,2,17],\"m\":60,\"scheme_type\":\"stub\",\"fields\":[\"Q\"],"
				+ "\"lineage\":{\"op\":\"Atom\",\"ref\":\"Upstream(repo=a/b,class=Q,commit=x,path=y,sha256=z)\"}}");
		assertThat(missingStamps(bigPin)).contains("additions").doesNotContain("zt");
	}
}
