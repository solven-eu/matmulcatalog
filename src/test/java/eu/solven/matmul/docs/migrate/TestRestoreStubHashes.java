package eu.solven.matmul.docs.migrate;

import static org.assertj.core.api.Assertions.assertThat;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;

import org.junit.jupiter.api.BeforeAll;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.search.LineageReplayer;
import tools.jackson.databind.JsonNode;
import tools.jackson.databind.json.JsonMapper;

/**
 * {@link RestoreStubHashes} brings a stub whose lineage no longer rebuilds its stamped {@code hash} back to the
 * recorded content, without touching {@code m}, {@code hash} or {@code fields}. The drift it repairs (1,112 stubs
 * above dim 16 on 2026-12-26) came from freezes that pinned each moving part to what it resolved to on the freeze
 * day: a same-rank sibling instead of the file the stub was built on, or the catalog-best instead of the file a
 * legacy stem names.
 */
public class TestRestoreStubHashes {
	private static final Path KNOWN2 = Path.of("src/main/resources/catalog/schemes/known/section2");
	private static LineageReplayer replayer;

	@BeforeAll
	static void setup() {
		replayer = LineageReplayer.withDefaultPool(new FieldAwareLookup("Q"));
	}

	private static String pin(String file) throws Exception {
		NonCubicBilinearAlgorithm a = SchemeIO.read(SchemeIO.parseJson(KNOWN2.resolve(file).toFile()));
		return "2x2x2@" + SchemeIO.contentHash(a);
	}

	/** Strassen ⊗ naive⟨1,1,2⟩ stamped, but its leaf frozen on the same-rank Winograd: a substitution restores it. */
	@Test
	public void a_leaf_frozen_on_a_same_rank_sibling_is_swapped_back(@TempDir Path dir) throws Exception {
		Lineage.Node built = new Lineage.KronProduct(new Lineage.Atom(pin("2x2x2-r7-strassen-db11bcc.json")),
				new Lineage.Atom("naive-1x1x2"));
		NonCubicBilinearAlgorithm alg = replayer.replay(built);
		Path stub = dir.resolve("2x2x4-r14-derived-0000000.json");
		SchemeIO.writeStub(alg, stub.toFile(), built, List.of("Z", "Q", "R", "C"));
		String stamp = SchemeIO.readHash(SchemeIO.parseJson(stub.toFile()));
		String winograd = pin("2x2x2-r7-winograd_1971-511df05.json");
		Files.writeString(stub, Files.readString(stub).replace(pin("2x2x2-r7-strassen-db11bcc.json"), winograd));
		assertThat(SchemeIO.contentHash(replayer.replayFromFile(stub.toFile()))).as("drifted").isNotEqualTo(stamp);

		RestoreStubHashes.Result r = RestoreStubHashes.restore(stub, replayer, dir, true, true);
		assertThat(r.how()).isEqualTo(RestoreStubHashes.How.SUBSTITUTION);
		JsonNode root = SchemeIO.parseJson(stub.toFile());
		assertThat(SchemeIO.readHash(root)).isEqualTo(stamp);
		assertThat(SchemeIO.contentHash(replayer.replayFromFile(stub.toFile()))).as("rebuilds its stamp").isEqualTo(stamp);
		assertThat(RestoreStubHashes.restore(stub, replayer, dir, true, true).how()).as("idempotent")
				.isEqualTo(RestoreStubHashes.How.ALREADY);
	}

	/** A legacy stem names the file the materialiser read: pinning it to its own hash7, not the catalog-best. */
	@Test
	public void a_legacy_stem_is_pinned_to_the_file_it_names() throws Exception {
		JsonNode lineage = JsonMapper.builder().build()
				.readTree("{\"op\":\"KronProduct\",\"outer\":{\"op\":\"Atom\",\"ref\":\"2x2x2-r7-strassen-db11bcc\"},"
						+ "\"inner\":{\"op\":\"Atom\",\"ref\":\"naive-1x1x2\"}}");
		JsonNode pinned = RestoreStubHashes.pinStems(lineage, replayer);
		assertThat(pinned.get("outer").get("ref").asString()).isEqualTo("2x2x2@db11bcc");
		assertThat(pinned.get("inner").get("ref").asString()).isEqualTo("naive-1x1x2");
	}

	/**
	 * The restored content is in hand: its proven fields are stamped (ProvenFields). A drifted stub is skipped by
	 * every widening pass, so the claim carried through the restore was never checked: 24x24x28-r8434-943d627 kept
	 * [Q,R,C] over integer coefficients (2026-12-27).
	 */
	@Test
	public void a_restored_stub_gets_the_fields_its_content_proves(@TempDir Path dir) throws Exception {
		Lineage.Node built = new Lineage.KronProduct(new Lineage.Atom(pin("2x2x2-r7-strassen-db11bcc.json")),
				new Lineage.Atom("naive-1x1x2"));
		NonCubicBilinearAlgorithm alg = replayer.replay(built);
		Path stub = dir.resolve("2x2x4-r14-derived-0000000.json");
		SchemeIO.writeStub(alg, stub.toFile(), built, List.of("Z", "Q", "R", "C"));
		underStamp(stub);
		String winograd = pin("2x2x2-r7-winograd_1971-511df05.json");
		Files.writeString(stub, Files.readString(stub).replace(pin("2x2x2-r7-strassen-db11bcc.json"), winograd));

		RestoreStubHashes.Result r = RestoreStubHashes.restore(stub, replayer, dir, true, true);
		assertThat(r.how()).isEqualTo(RestoreStubHashes.How.SUBSTITUTION);
		JsonNode root = SchemeIO.parseJson(stub.toFile());
		assertThat(SchemeIO.fieldTags(root)).containsExactly("F2", "F3", "Z", "Q", "R", "C");
		assertThat(root.get("fields_not").toString()).isEqualTo("[]");
	}

	/** Simulate a stub born before the funnel: fields cut to [Q,R,C], no fields_not. */
	static void underStamp(Path stub) throws Exception {
		tools.jackson.databind.node.ObjectNode root = (tools.jackson.databind.node.ObjectNode) SchemeIO
				.parseJson(stub.toFile());
		tools.jackson.databind.node.ArrayNode a = root.putArray("fields");
		a.add("Q").add("R").add("C");
		root.remove("fields_not");
		Files.writeString(stub, eu.solven.matmul.catalog.MatrixJsonFormatter.format(root));
	}
}
