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
 * A {@code Recombination} node replayed every sub-block from the catalog-best of the day and ignored its
 * recorded {@code leaves}: pinning them did nothing, a fixed lineage replayed other matrices whenever a better
 * scheme landed at a sub-block shape, and 515 stubs held a {@code SerendipitousProduct} leaf that was never
 * built (2026-12-25). The replay now honours leaves that describe the blocks; a legacy node (no leaves, or
 * leaves that do not cover the blocks) resolves as before.
 *
 * <p>Fixture: temp catalogs holding the naive ⟨2,2,2⟩ (rank 8), {@code later} also Strassen (rank 7). The
 * node tiles a naive ⟨2,2,2⟩ base over a 2+2 grid on every axis: eight ⟨2,2,2⟩ blocks.</p>
 */
public class TestRecombinationLeaves {
	private static final tools.jackson.databind.json.JsonMapper MAPPER = tools.jackson.databind.json.JsonMapper.builder().build();
	private static final int[] TWO_TWO = { 2, 2 };

	private static Lineage.RecombinationN node(List<Lineage.Node> leaves) {
		return new Lineage.RecombinationN(new Lineage.Atom("naive-2x2x2"), TWO_TWO.clone(), TWO_TWO.clone(),
				TWO_TWO.clone(), leaves);
	}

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

	/** {@code before}: naive ⟨2,2,2⟩ only; {@code later}: the same plus Strassen. */
	private static LineageReplayer[] catalogs(Path tmp) throws Exception {
		Path before = tmp.resolve("before"), later = tmp.resolve("later");
		put(before, NonCubicBilinearAlgorithm.naive(2, 2, 2), "naive");
		put(later, NonCubicBilinearAlgorithm.naive(2, 2, 2), "naive");
		NonCubicBilinearAlgorithm s = strassen();
		assertThat(s.r).isEqualTo(7);
		put(later, s, "strassen");
		return new LineageReplayer[] { LineageReplayer.withDefaultPool(new FieldAwareLookup("Q", before)),
				LineageReplayer.withDefaultPool(new FieldAwareLookup("Q", later)) };
	}

	private static Lineage.Node roundTrip(Lineage.Node n) throws Exception {
		return SchemeIO.readLineage(MAPPER.readTree(MatrixJsonFormatter.format("{\"lineage\":" + Lineage.toJson(n) + "}")))
				.orElseThrow();
	}

	@Test
	public void pinned_leaves_keep_the_replay_after_a_better_sub_block_scheme_lands(@TempDir Path tmp) throws Exception {
		LineageReplayer[] r = catalogs(tmp);
		NonCubicBilinearAlgorithm naive = NonCubicBilinearAlgorithm.naive(2, 2, 2);
		Lineage.Node pinned = roundTrip(node(List.of(new Lineage.Atom("2x2x2@" + SchemeIO.contentHash(naive)))));
		NonCubicBilinearAlgorithm built = r[0].replay(pinned);
		assertThat(built.r).isEqualTo(64);

		assertThat(r[1].replay(node(List.of())).r).as("the drift being guarded: a leaf-less node follows the catalog-best")
				.isEqualTo(56);
		assertThat(SchemeIO.contentHash(r[1].replay(pinned))).as("the pinned node does not move")
				.isEqualTo(SchemeIO.contentHash(built));
	}

	/** Legacy nodes: no leaves, or leaves that cover no sub-block, resolve every block to the catalog-best. */
	@Test
	public void a_node_whose_leaves_do_not_describe_the_blocks_resolves_as_before(@TempDir Path tmp) throws Exception {
		LineageReplayer[] r = catalogs(tmp);
		assertThat(r[0].replay(node(List.of())).r).isEqualTo(64);
		assertThat(r[1].replay(node(List.of())).r).isEqualTo(56);
		Lineage.Node offShape = roundTrip(node(List.of(new Lineage.Atom("naive-3x3x3"))));
		assertThat(r[0].replay(offShape).r).isEqualTo(64);
		assertThat(r[1].replay(offShape).r).as("a leaf that covers no block: legacy resolution").isEqualTo(56);
	}

	/**
	 * The freeze rewrites the leaves of a stub whose recombination holds a SerendipitousProduct leaf (the 515
	 * stubs) into exact pins of what the legacy replay built; the stub then replays the same after a better
	 * sub-block scheme lands.
	 */
	@Test
	public void freeze_pins_the_blocks_of_a_recombination_with_a_serendipitous_leaf(@TempDir Path tmp) throws Exception {
		LineageReplayer[] r = catalogs(tmp);
		Path before = tmp.resolve("before");
		FieldAwareLookup lookup = new FieldAwareLookup("Q", before);
		LineageReplayer replayer = LineageReplayer.withDefaultPool(lookup);
		Lineage.RecombinationN legacy = node(List.of(new Lineage.SerendipitousProduct(new Lineage.Atom("naive-1x1x2"), 2, 2,
				1)));
		// What the stub was stamped with: the legacy replay (leaves ignored).
		NonCubicBilinearAlgorithm stamped = replayer.replayRecordingLegacy(legacy, new java.util.IdentityHashMap<>(),
				new java.util.IdentityHashMap<>());
		assertThat(stamped.r).isEqualTo(64);
		Path stub = Files.createDirectories(before.resolve("derived").resolve("section4"))
				.resolve(SchemeIO.canonicalName(stamped, "derived"));
		SchemeIO.writeStub(stamped, stub.toFile(), legacy, List.of("Z", "Q", "R", "C"));

		FreezeLineageLeaves.Result res = FreezeLineageLeaves.freeze(stub, lookup, replayer, true);
		assertThat(res.outcome()).isEqualTo(FreezeLineageLeaves.Outcome.FROZEN);
		assertThat(res.recombinations()).isEqualTo(1);
		String written = Files.readString(stub);
		assertThat(MatrixJsonFormatter.format(written)).as("canonical format").isEqualTo(written);
		JsonNode root = SchemeIO.parseJson(stub.toFile());
		assertThat(root.get("lineage").toString()).doesNotContain("SerendipitousProduct");
		List<String> refs = new ArrayList<>();
		LineageGraph.collectAtomRefs(root.get("lineage").get("leaves"), refs);
		assertThat(refs).singleElement().satisfies(ref -> assertThat(replayer.classifyLeaf(ref).cls())
				.isEqualTo(LineageReplayer.LeafClass.PINNED));
		Lineage.Node frozen = SchemeIO.readLineage(root).orElseThrow();
		assertThat(SchemeIO.contentHash(replayer.replay(frozen))).isEqualTo(SchemeIO.contentHash(stamped));
		assertThat(SchemeIO.contentHash(r[1].replay(frozen))).as("frozen: no drift in the later catalog")
				.isEqualTo(SchemeIO.contentHash(stamped));
		assertThat(FreezeLineageLeaves.freeze(stub, lookup, replayer, true).outcome()).as("idempotent")
				.isEqualTo(FreezeLineageLeaves.Outcome.ALREADY_FROZEN);
	}

	/**
	 * A stub whose RECORDED leaves rebuild its stamped hash while the legacy replay (best-of-the-day blocks) does
	 * not keeps its leaves: freezing the legacy build would replace the stamped scheme by another one (the ⟨27,28,32⟩
	 * parent of ⟨26,28,32⟩=12219, 2026-12-26).
	 */
	@Test
	public void freeze_keeps_recorded_leaves_that_rebuild_the_stamped_hash(@TempDir Path tmp) throws Exception {
		LineageReplayer[] r = catalogs(tmp);
		Path later = tmp.resolve("later");
		FieldAwareLookup lookup = new FieldAwareLookup("Q", later);
		LineageReplayer replayer = LineageReplayer.withDefaultPool(lookup);
		NonCubicBilinearAlgorithm naive = NonCubicBilinearAlgorithm.naive(2, 2, 2);
		Lineage.Node lineage = node(List.of(new Lineage.Atom("2x2x2@" + SchemeIO.contentHash(naive))));
		NonCubicBilinearAlgorithm stamped = replayer.replay(lineage);
		assertThat(stamped.r).isEqualTo(64);
		assertThat(replayer.replayRecordingLegacy(lineage, new java.util.IdentityHashMap<>(), new java.util.IdentityHashMap<>()).r)
				.as("the legacy build differs (Strassen blocks)").isEqualTo(56);
		Path stub = Files.createDirectories(later.resolve("derived").resolve("section4"))
				.resolve(SchemeIO.canonicalName(stamped, "derived"));
		SchemeIO.writeStub(stamped, stub.toFile(), lineage, List.of("Z", "Q", "R", "C"));
		String untouched = Files.readString(stub);

		FreezeLineageLeaves.Result res = FreezeLineageLeaves.freeze(stub, lookup, replayer, true);
		assertThat(res.outcome()).isEqualTo(FreezeLineageLeaves.Outcome.ALREADY_FROZEN);
		assertThat(res.detail()).contains("rebuild the stamped hash");
		assertThat(Files.readString(stub)).isEqualTo(untouched);
		assertThat(SchemeIO.contentHash(r[1].replay(SchemeIO.readLineage(SchemeIO.parseJson(stub.toFile())).orElseThrow())))
				.isEqualTo(SchemeIO.contentHash(stamped));
	}
}
