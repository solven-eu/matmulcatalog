package eu.solven.matmul.docs.migrate;

import static org.assertj.core.api.Assertions.assertThat;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.stream.Collectors;

import org.junit.jupiter.api.AfterEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.Compose;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.MatrixJsonFormatter;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.catalog.SchemeResolver;
import eu.solven.matmul.search.LineageReplayer;
import tools.jackson.databind.JsonNode;
import tools.jackson.databind.json.JsonMapper;
import tools.jackson.databind.node.ObjectNode;

/**
 * An import whose rank FMM-Lille states as a construction is credited to it ({@code discovery:false},
 * {@code attribution_for_rank}, {@code rank_construction}); a Kronecker construction's exact factors are
 * recovered when the catalog holds them, and the lineage written must replay to the file's own content hash
 * (or, flagged, to its rank-one terms in another product order). Temp catalog: Strassen ⟨2,2,2⟩:7 and the
 * import ⟨4,4,4⟩:49 = Strassen ⊗ Strassen, the shape of the ⟨10,10,10⟩=651 = ⟨2,2,2⟩:7 ⊗ ⟨5,5,5⟩:93 case.
 */
class TestStampImportRankAttribution {
	private static final JsonMapper MAPPER = JsonMapper.builder().build();

	@TempDir
	Path root;
	@TempDir
	Path pages;

	@AfterEach
	void invalidate() {
		FieldAwareLookup.invalidateCache();
	}

	static NonCubicBilinearAlgorithm strassen() throws Exception {
		return SchemeIO.read(SchemeResolver
				.byHint("src/main/resources/catalog/schemes/known/section2/strassen-2x2x2_m7_a18.json"));
	}

	Path write(NonCubicBilinearAlgorithm alg, String section, String note, Map<String, Object> meta) throws Exception {
		Path dir = Files.createDirectories(root.resolve("known").resolve(section));
		Path f = dir.resolve(SchemeIO.canonicalName(alg, note));
		SchemeIO.write(alg, f.toFile());
		ObjectNode o = (ObjectNode) MAPPER.readTree(f.toFile());
		o.putArray("fields").add("F2").add("F3").add("Z").add("Q").add("R").add("C");
		o.put("commutative", false);
		meta.forEach((k, v) -> {
			if (v instanceof Boolean b) o.put(k, b);
			else o.put(k, String.valueOf(v));
		});
		Files.writeString(f, MatrixJsonFormatter.format(o));
		return f;
	}

	/** The import with its products reordered (outer blocks swapped): same terms, another content hash. */
	static NonCubicBilinearAlgorithm reorderOuter(NonCubicBilinearAlgorithm k, int inner) {
		double[][] u = k.denseU(), v = k.denseV(), w = k.denseW();
		for (double[][] mat : List.of(u, v, w)) {
			for (double[] row : mat) {
				for (int c = 0; c < inner; c++) {
					double t = row[c];
					row[c] = row[inner + c];
					row[inner + c] = t;
				}
			}
		}
		return new NonCubicBilinearAlgorithm(k.n, k.m, k.p, u, v, w);
	}

	StampImportRankAttribution.Pages kroneckerPage() throws Exception {
		Files.writeString(pages.resolve("4x4x4.html"), "<section><h1>Algorithm definition</h1><p>The algorithm "
				+ "<a href=\"4x4x4.html\">&lang;4&times;4&times;4:49&rang;</a> is the (Kronecker) tensor product of "
				+ "<a href=\"2x2x2.html\">&lang;2&times;2&times;2:7&rang;</a> with "
				+ "<a href=\"2x2x2.html\">&lang;2&times;2&times;2:7&rang;</a>.</p></section>");
		return new StampImportRankAttribution.Pages(pages, true);
	}

	StampImportRankAttribution.Row decide(Path imp, List<String> changed) throws Exception {
		FieldAwareLookup.invalidateCache();
		List<StampImportRankAttribution.Meta> all = StampImportRankAttribution.index(root);
		Map<String, List<StampImportRankAttribution.Meta>> bySorted = all.stream()
				.collect(Collectors.groupingBy(StampImportRankAttribution.Meta::sortedKey));
		LineageReplayer replayer = LineageReplayer.withDefaultPool(new FieldAwareLookup("Q", root));
		Map<String, StampImportRankAttribution.FmmRow> digest = Map.of("4x4x4",
				new StampImportRankAttribution.FmmRow(49, List.of(), "⟨2×2×2:7⟩ ⊗ ⟨2×2×2:7⟩"), "2x2x2",
				new StampImportRankAttribution.FmmRow(7, List.of("strassen:1969"), "Strassen 1969 [DOI]"));
		return StampImportRankAttribution.decide(StampImportRankAttribution.metaOf(imp.toFile()), root, digest,
				kroneckerPage(), bySorted, replayer, false, true, "2026-12-25", changed);
	}

	/** The lineage in rank_construction, replayed through the catalog the test built. */
	NonCubicBilinearAlgorithm replayRecorded(Path imp) throws Exception {
		JsonNode rc = SchemeIO.parseJson(imp.toFile()).get("rank_construction");
		ObjectNode holder = MAPPER.createObjectNode();
		holder.set("lineage", rc.get("lineage"));
		FieldAwareLookup.invalidateCache();
		return LineageReplayer.withDefaultPool(new FieldAwareLookup("Q", root))
				.replay(SchemeIO.readLineage(holder).orElseThrow());
	}

	@Test
	void a_kronecker_import_gets_its_exact_lineage_which_replays_to_its_hash() throws Exception {
		NonCubicBilinearAlgorithm s = strassen();
		write(s, "section2", "strassen", Map.of("source", "Strassen 1969"));
		NonCubicBilinearAlgorithm k = Compose.kroneckerGeneral(s, s);
		Path imp = write(k, "section4", "perminov_ZT", Map.of("source", "Perminov 2023", "discovery", "TBD"));
		List<String> changed = new ArrayList<>();

		StampImportRankAttribution.Row row = decide(imp, changed);

		assertThat(row.status()).isEqualTo(StampImportRankAttribution.Status.STAMPED);
		assertThat(row.lineageMatch()).isEqualTo("content-hash");
		assertThat(changed).hasSize(1);
		JsonNode out = SchemeIO.parseJson(imp.toFile());
		assertThat(out.get("discovery").asBoolean(true)).isFalse();
		assertThat(out.get("attribution_for_rank").asString()).contains("Kronecker product ⟨2,2,2⟩:7 ⊗ ⟨2,2,2⟩:7");
		JsonNode rc = out.get("rank_construction");
		assertThat(rc.get("kind").asString()).isEqualTo("kronecker");
		assertThat(rc.get("field").asString()).isEqualTo("Z");
		assertThat(rc.get("factors").get(0).get("origin").asString()).contains("Strassen 1969");
		assertThat(rc.get("lineage").get("op").asString()).isEqualTo("KronProduct");
		assertThat(rc.toString()).contains("2x2x2@" + SchemeIO.contentHash(s).substring(0, 7) + "\"")
				.as("pinned refs are shape@hash7").doesNotContainPattern("@[0-9a-f]{8,}");
		// The import keeps its matrices and has no top-level lineage: it stays an import.
		assertThat(out.has("lineage")).isFalse();
		assertThat(SchemeIO.contentHash(SchemeIO.read(imp.toFile()))).isEqualTo(SchemeIO.contentHash(k));
		// The guard: the recorded lineage replays to the file's own content hash.
		assertThat(SchemeIO.contentHash(replayRecorded(imp))).isEqualTo(SchemeIO.contentHash(k));

		// Idempotent.
		assertThat(decide(imp, new ArrayList<>()).status()).isEqualTo(StampImportRankAttribution.Status.ALREADY);
	}

	@Test
	void another_product_order_is_recorded_as_such_not_as_the_hash() throws Exception {
		NonCubicBilinearAlgorithm s = strassen();
		write(s, "section2", "strassen", Map.of("source", "Strassen 1969"));
		NonCubicBilinearAlgorithm k = reorderOuter(Compose.kroneckerGeneral(s, s), 7);
		Path imp = write(k, "section4", "perminov_ZT", Map.of("source", "Perminov 2023"));

		StampImportRankAttribution.Row row = decide(imp, new ArrayList<>());

		assertThat(row.status()).isEqualTo(StampImportRankAttribution.Status.STAMPED);
		assertThat(row.lineageMatch()).isEqualTo("rank-one-terms");
		NonCubicBilinearAlgorithm replayed = replayRecorded(imp);
		assertThat(SchemeIO.contentHash(replayed)).isNotEqualTo(SchemeIO.contentHash(k));
		assertThat(StampImportRankAttribution.termSet(replayed, false))
				.isEqualTo(StampImportRankAttribution.termSet(k, false));
	}

	@Test
	void no_factor_no_lineage_and_conflicts_are_not_overwritten() throws Exception {
		NonCubicBilinearAlgorithm s = strassen();
		NonCubicBilinearAlgorithm k = Compose.kroneckerGeneral(s, s);
		// No ⟨2,2,2⟩ in the catalog: the factor is unconfirmed, nothing is stamped.
		Path imp = write(k, "section4", "perminov_ZT", Map.of("source", "Perminov 2023"));
		String before = Files.readString(imp);
		assertThat(decide(imp, new ArrayList<>()).status())
				.isEqualTo(StampImportRankAttribution.Status.FIELD_UNCONFIRMED);
		assertThat(Files.readString(imp)).isEqualTo(before);

		write(s, "section2", "strassen", Map.of("source", "Strassen 1969"));
		ObjectNode o = (ObjectNode) MAPPER.readTree(imp.toFile());
		o.put("attribution_for_rank", "someone else");
		Files.writeString(imp, MatrixJsonFormatter.format(o));
		before = Files.readString(imp);
		assertThat(decide(imp, new ArrayList<>()).status())
				.isEqualTo(StampImportRankAttribution.Status.CONFLICT_ATTRIBUTION);
		assertThat(Files.readString(imp)).isEqualTo(before);

		o.remove("attribution_for_rank");
		o.put("discovery", true);
		Files.writeString(imp, MatrixJsonFormatter.format(o));
		assertThat(decide(imp, new ArrayList<>()).status())
				.isEqualTo(StampImportRankAttribution.Status.CONFLICT_DISCOVERY_TRUE);
	}
}
