package eu.solven.matmul.search;

import static org.assertj.core.api.Assertions.assertThat;

import java.io.File;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.MatrixJsonFormatter;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.docs.migrate.FreezeLineageLeaves;
import tools.jackson.databind.JsonNode;

/**
 * A {@code SerendipitousProduct} replays its inner blocks (the second factor and the enlarged fusion
 * targets) from the catalog-best of the day: they are named nowhere in the lineage, so the replay of a
 * fixed lineage changed whenever a better scheme landed at an inner shape — silently (2,126 stubs and
 * 106 explicit files, 2026-12-25). {@code innerPins} records the blocks the build used as exact pins.
 *
 * <p>Fixture: a temp catalog holding only the naive ⟨2,2,2⟩ (rank 8); the product
 * {@code naive⟨1,1,2⟩ ⊗ˢ ⟨2,2,1⟩} fuses its U-bud into one ⟨2,2,2⟩ block. Adding Strassen (rank 7)
 * to the catalog moves the legacy node and must not move the pinned one.</p>
 */
public class TestSerendipitousInnerPins {
	private static final tools.jackson.databind.json.JsonMapper MAPPER = tools.jackson.databind.json.JsonMapper.builder().build();
	private static final Lineage.SerendipitousProduct LEGACY =
			new Lineage.SerendipitousProduct(new Lineage.Atom("naive-1x1x2"), 2, 2, 1);

	private static void put(Path root, NonCubicBilinearAlgorithm alg, String source) throws Exception {
		Path dir = Files.createDirectories(root.resolve("known").resolve("section2"));
		File f = dir.resolve(SchemeIO.canonicalName(alg, source)).toFile();
		SchemeIO.write(alg, f);
		SchemeIO.updateFields(f, Map.of("fields", List.of("F2", "F3", "Z", "Q", "R", "C"), "source", source), List.of(),
				true);
	}

	private static NonCubicBilinearAlgorithm strassen() {
		return LineageReplayer.withDefaultPool(new FieldAwareLookup("Q")).replay(new Lineage.Atom("2x2x2"));
	}

	@Test
	public void pinned_inner_blocks_replay_the_same_scheme_after_a_better_inner_scheme_lands(@TempDir Path tmp)
			throws Exception {
		Path before = tmp.resolve("before"), later = tmp.resolve("later");
		put(before, NonCubicBilinearAlgorithm.naive(2, 2, 2), "naive");
		put(later, NonCubicBilinearAlgorithm.naive(2, 2, 2), "naive");
		NonCubicBilinearAlgorithm s = strassen();
		assertThat(s.r).isEqualTo(7);
		put(later, s, "strassen");

		LineageReplayer r1 = LineageReplayer.withDefaultPool(new FieldAwareLookup("Q", before));
		NonCubicBilinearAlgorithm built = r1.replay(LEGACY);
		assertThat(built.r).isEqualTo(8);

		Lineage.SerendipitousProduct frozen = r1.freezeSerendipitousInners(LEGACY);
		assertThat(frozen.innerPins()).containsOnlyKeys("2x2x2");
		// Round trip through the JSON form, as a stub on disk would.
		Lineage.Node parsed = SchemeIO.readLineage(MAPPER.readTree(
				MatrixJsonFormatter.format("{\"lineage\":" + Lineage.toJson(frozen) + "}"))).orElseThrow();
		assertThat(parsed).isEqualTo(frozen);
		assertThat(SchemeIO.contentHash(r1.replay(parsed))).isEqualTo(SchemeIO.contentHash(built));

		LineageReplayer r2 = LineageReplayer.withDefaultPool(new FieldAwareLookup("Q", later));
		assertThat(r2.replay(LEGACY).r).as("the drift being guarded: the legacy node follows the catalog-best")
				.isEqualTo(7);
		assertThat(SchemeIO.contentHash(r2.replay(parsed))).as("the pinned node does not move")
				.isEqualTo(SchemeIO.contentHash(built));
	}

	@Test
	public void a_node_without_inner_pins_keeps_resolving_to_the_catalog_best(@TempDir Path tmp) throws Exception {
		put(tmp, NonCubicBilinearAlgorithm.naive(2, 2, 2), "naive");
		String json = "{\"lineage\": {\"op\": \"SerendipitousProduct\", \"n2\": 2, \"m2\": 2, \"p2\": 1,"
				+ " \"base\": {\"op\": \"Atom\", \"ref\": \"naive-1x1x2\"}}}";
		Lineage.Node parsed = SchemeIO.readLineage(MAPPER.readTree(json)).orElseThrow();
		assertThat(((Lineage.SerendipitousProduct) parsed).innerPins()).isNull();
		assertThat(Lineage.toJson(parsed)).doesNotContain("innerPins");
		assertThat(LineageReplayer.withDefaultPool(new FieldAwareLookup("Q", tmp)).replay(parsed).r).isEqualTo(8);
	}

	/** FreezeLineageLeaves records the inner blocks of a legacy node in a stub, replay unchanged. */
	@Test
	public void freeze_records_the_inner_blocks_of_a_stub(@TempDir Path tmp) throws Exception {
		put(tmp, NonCubicBilinearAlgorithm.naive(2, 2, 2), "naive");
		FieldAwareLookup lookup = new FieldAwareLookup("Q", tmp);
		LineageReplayer replayer = LineageReplayer.withDefaultPool(lookup);
		NonCubicBilinearAlgorithm alg = replayer.replay(LEGACY);
		Path stub = Files.createDirectories(tmp.resolve("derived").resolve("section2"))
				.resolve(SchemeIO.canonicalName(alg, "derived"));
		SchemeIO.writeStub(alg, stub.toFile(), LEGACY, List.of("Z", "Q", "R", "C"));

		FreezeLineageLeaves.Result r = FreezeLineageLeaves.freeze(stub, lookup, replayer, true);
		assertThat(r.outcome()).isEqualTo(FreezeLineageLeaves.Outcome.FROZEN);
		assertThat(r.serendipitous()).isEqualTo(1);
		String written = Files.readString(stub);
		assertThat(MatrixJsonFormatter.format(written)).as("canonical format (innerPins last)").isEqualTo(written);
		JsonNode root = SchemeIO.parseJson(stub.toFile());
		assertThat(root.get("lineage").has("innerPins")).isTrue();
		List<String> refs = new ArrayList<>();
		LineageGraph.collectAtomRefs(root.get("lineage").get("innerPins"), refs);
		assertThat(refs).singleElement().satisfies(ref -> assertThat(replayer.classifyLeaf(ref).cls())
				.isEqualTo(LineageReplayer.LeafClass.PINNED));
		assertThat(SchemeIO.contentHash(replayer.replay(SchemeIO.readLineage(root).orElseThrow())))
				.isEqualTo(SchemeIO.contentHash(alg));
		assertThat(FreezeLineageLeaves.freeze(stub, lookup, replayer, true).outcome()).as("idempotent")
				.isEqualTo(FreezeLineageLeaves.Outcome.ALREADY_FROZEN);
	}

	/**
	 * A content pin with two same-content twins, an import and a derived copy carrying a lineage, resolves
	 * to the import: the replay is identical either way, but the derived twin's lineage can lead back to
	 * the pinning file (the ⟨3,3,7⟩ ↔ ⟨3,3,6⟩ provenance loop through the Smirnov twin).
	 */
	@Test
	public void a_content_pin_prefers_the_lineage_free_twin(@TempDir Path tmp) throws Exception {
		NonCubicBilinearAlgorithm naive = NonCubicBilinearAlgorithm.naive(2, 2, 2);
		Path dir = Files.createDirectories(tmp.resolve("known").resolve("section2"));
		// The derived twin sorts first by name.
		File derived = dir.resolve("2x2x2-r8-aaa_derived-" + SchemeIO.contentHash(naive).substring(0, 7) + ".json").toFile();
		SchemeIO.write(naive, derived, new Lineage.Atom("naive-2x2x2"));
		SchemeIO.updateFields(derived, Map.of("fields", List.of("Z", "Q", "R", "C"), "source", "derived"), List.of(), true);
		put(tmp, naive, "zzz_import");
		FieldAwareLookup lookup = new FieldAwareLookup("Q", tmp);
		var hit = lookup.findByHash(2, 2, 2, SchemeIO.contentHash(naive).substring(0, 7)).orElseThrow();
		assertThat(hit.path().getFileName().toString()).contains("zzz_import");
	}
}
