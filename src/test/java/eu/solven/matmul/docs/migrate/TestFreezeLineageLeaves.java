package eu.solven.matmul.docs.migrate;

import static org.assertj.core.api.Assertions.assertThat;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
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

/**
 * {@link FreezeLineageLeaves} rewrites a stub's moving leaves (bare shapes, which follow the
 * catalog-best) into exact pins without changing what the stub replays to. The silent bug it guards
 * against: a stub pinned on another stub inherits that stub's moving leaves, so its matrices (and
 * rank) changed under a fixed lineage — ⟨16,25,27⟩ 6048 → 6062 on 2026-12-20.
 */
public class TestFreezeLineageLeaves {
	private static FieldAwareLookup lookup;
	private static LineageReplayer replayer;

	@BeforeAll
	static void setup() {
		lookup = new FieldAwareLookup("Q");
		replayer = LineageReplayer.withDefaultPool(lookup);
	}

	/** Strassen squared over bare leaves, the second one in an orientation no file need be stored in. */
	private static Lineage.Node movingLineage() {
		return new Lineage.KronProduct(new Lineage.Atom("2x2x2"), new Lineage.Atom("3x2x2"));
	}

	private static Path writeStub(Path dir, Lineage.Node lineage, int recordedRank) throws Exception {
		NonCubicBilinearAlgorithm alg = replayer.replay(lineage);
		Path stub = dir.resolve(alg.n + "x" + alg.m + "x" + alg.p + "-r" + alg.r + "-derived-0000000.json");
		SchemeIO.writeStub(alg, stub.toFile(), lineage, List.of("Z", "Q", "R", "C"));
		if (recordedRank != alg.r) {
			Files.writeString(stub, Files.readString(stub).replace("\"m\": " + alg.r + ",", "\"m\": " + recordedRank + ","));
		}
		return stub;
	}

	@Test
	public void bare_leaves_become_exact_pins_and_the_replay_is_unchanged(@TempDir Path dir) throws Exception {
		Lineage.Node lineage = movingLineage();
		Path stub = writeStub(dir, lineage, replayer.replay(lineage).r);
		String before = SchemeIO.contentHash(replayer.replay(lineage));

		assertThat(FreezeLineageLeaves.freeze(stub, lookup, replayer, false).outcome())
				.isEqualTo(FreezeLineageLeaves.Outcome.FROZEN);
		String untouched = Files.readString(stub);
		FreezeLineageLeaves.Result r = FreezeLineageLeaves.freeze(stub, lookup, replayer, true);
		assertThat(r.outcome()).isEqualTo(FreezeLineageLeaves.Outcome.FROZEN);
		assertThat(r.leaves()).isEqualTo(2);
		assertThat(Files.readString(stub)).isNotEqualTo(untouched);

		JsonNode root = SchemeIO.parseJson(stub.toFile());
		List<String> refs = new ArrayList<>();
		FreezeLineageLeaves.collectAtomRefs(root.get("lineage"), refs);
		assertThat(refs).hasSize(2).allSatisfy(ref -> assertThat(replayer.classifyLeaf(ref).cls())
				.as(ref).isIn(LineageReplayer.LeafClass.PINNED, LineageReplayer.LeafClass.PINNED_STUB));
		assertThat(SchemeIO.contentHash(replayer.replay(SchemeIO.readLineage(root).orElseThrow())))
				.as("bit-exact replay after the freeze").isEqualTo(before);
		// Integer coefficients: the writer proves F2 and F3 too (reduction mod p, #114).
		assertThat(SchemeIO.fieldTags(root)).containsExactly("F2", "F3", "Z", "Q", "R", "C");

		assertThat(FreezeLineageLeaves.freeze(stub, lookup, replayer, true).outcome()).as("idempotent")
				.isEqualTo(FreezeLineageLeaves.Outcome.ALREADY_FROZEN);
	}

	@Test
	public void a_stub_recorded_off_its_replay_is_not_frozen(@TempDir Path dir) throws Exception {
		Lineage.Node lineage = movingLineage();
		Path stub = writeStub(dir, lineage, replayer.replay(lineage).r - 1);
		String untouched = Files.readString(stub);
		assertThat(FreezeLineageLeaves.freeze(stub, lookup, replayer, true).outcome())
				.as("freezing would lock in an unverified state: restamp first")
				.isEqualTo(FreezeLineageLeaves.Outcome.RANK_DRIFT);
		assertThat(Files.readString(stub)).isEqualTo(untouched);
	}

	/**
	 * A stub replaying at its recorded rank but to other matrices than its stamped {@code hash} is NOT frozen: the
	 * before/after guard alone (replay unchanged by the freeze) locked 1,112 such stubs in at the drifted content
	 * on the #100/#109 passes, making the wrong matrices permanent under a stamp that names others (2026-12-26).
	 */
	@Test
	public void a_stub_whose_replay_is_not_its_stamped_hash_is_not_frozen(@TempDir Path dir) throws Exception {
		Lineage.Node lineage = movingLineage();
		Path stub = writeStub(dir, lineage, replayer.replay(lineage).r);
		String stamped = SchemeIO.readHash(SchemeIO.parseJson(stub.toFile()));
		String other = (stamped.charAt(0) == '0' ? "1" : "0") + stamped.substring(1);
		Files.writeString(stub, Files.readString(stub).replace(stamped, other));
		String untouched = Files.readString(stub);
		FreezeLineageLeaves.Result r = FreezeLineageLeaves.freeze(stub, lookup, replayer, true);
		assertThat(r.outcome()).isEqualTo(FreezeLineageLeaves.Outcome.HASH_DRIFT);
		assertThat(r.detail()).contains(other.substring(0, 7));
		assertThat(Files.readString(stub)).isEqualTo(untouched);
	}

	/**
	 * A stub replaying BELOW its recorded rank (loose) is frozen as it replays today: left unfrozen, its
	 * recombinations would honour stale leaves, which replayed ABOVE the record for 19 stubs (2026-12-25).
	 */
	@Test
	public void a_loose_stub_is_frozen_as_it_replays(@TempDir Path dir) throws Exception {
		Lineage.Node lineage = movingLineage();
		NonCubicBilinearAlgorithm alg = replayer.replay(lineage);
		Path stub = writeStub(dir, lineage, alg.r + 1);
		FreezeLineageLeaves.Result r = FreezeLineageLeaves.freeze(stub, lookup, replayer, true);
		assertThat(r.outcome()).isEqualTo(FreezeLineageLeaves.Outcome.FROZEN_LOOSE);
		assertThat(r.detail()).contains("loose");
		JsonNode root = SchemeIO.parseJson(stub.toFile());
		assertThat(root.get("m").asInt()).as("the record is not touched (RestampStubRanks tightens it)").isEqualTo(alg.r + 1);
		assertThat(SchemeIO.contentHash(replayer.replay(SchemeIO.readLineage(root).orElseThrow())))
				.isEqualTo(SchemeIO.contentHash(alg));
	}

	/**
	 * An explicit file (matrices AND a lineage) with moving leaves: the lineage is frozen, the matrices
	 * are not touched, and the frozen lineage replays to the file's own matrices. (Before 2026-12-25 only
	 * stubs were frozen; ~1,270 explicit files kept refs that follow the catalog-best, one of them into a
	 * provenance loop ⟨3,3,7⟩ → ⟨3,3,6⟩ → ⟨3,3,7⟩.)
	 */
	@Test
	public void an_explicit_files_moving_leaves_are_frozen_and_its_matrices_kept(@TempDir Path dir) throws Exception {
		Lineage.Node lineage = movingLineage();
		NonCubicBilinearAlgorithm alg = replayer.replay(lineage);
		Path f = dir.resolve(SchemeIO.canonicalName(alg, "derived"));
		SchemeIO.write(alg, f.toFile(), lineage);
		String own = SchemeIO.contentHash(SchemeIO.read(f.toFile()));
		JsonNode before = SchemeIO.parseJson(f.toFile());

		FreezeLineageLeaves.Result r = FreezeLineageLeaves.freeze(f, lookup, replayer, true);
		assertThat(r.outcome()).isEqualTo(FreezeLineageLeaves.Outcome.FROZEN);
		assertThat(r.explicit()).isTrue();
		assertThat(r.leaves()).isEqualTo(2);

		JsonNode after = SchemeIO.parseJson(f.toFile());
		assertThat(SchemeIO.isStub(after)).isFalse();
		for (String k : List.of("u", "v", "w")) {
			assertThat(after.get(k)).as("matrices untouched: " + k).isEqualTo(before.get(k));
		}
		List<String> refs = new ArrayList<>();
		FreezeLineageLeaves.collectAtomRefs(after.get("lineage"), refs);
		assertThat(refs).hasSize(2).allSatisfy(ref -> assertThat(replayer.classifyLeaf(ref).cls().precise()).as(ref).isTrue());
		assertThat(SchemeIO.contentHash(replayer.replay(SchemeIO.readLineage(after).orElseThrow())))
				.as("the frozen lineage replays to the file's own matrices").isEqualTo(own);
		assertThat(FreezeLineageLeaves.freeze(f, lookup, replayer, true).outcome()).as("idempotent")
				.isEqualTo(FreezeLineageLeaves.Outcome.ALREADY_FROZEN);
	}

	/** An explicit file whose lineage does not replay to its matrices is reported, never rewritten. */
	@Test
	public void an_explicit_file_whose_lineage_misses_its_matrices_is_left_alone(@TempDir Path dir) throws Exception {
		Lineage.Node lineage = movingLineage();
		// Matrices of a DIFFERENT ⟨6,4,4⟩ scheme (naive ⟨2,2,2⟩ ⊗ the same ⟨3,2,2⟩), lineage of Strassen ⊗ ⟨3,2,2⟩.
		NonCubicBilinearAlgorithm other = replayer.replay(new Lineage.KronProduct(new Lineage.Atom("naive-2x2x2"),
				new Lineage.Atom("3x2x2")));
		Path f = dir.resolve(SchemeIO.canonicalName(other, "derived"));
		SchemeIO.write(other, f.toFile(), lineage);
		String untouched = Files.readString(f);
		assertThat(FreezeLineageLeaves.freeze(f, lookup, replayer, true).outcome())
				.isEqualTo(FreezeLineageLeaves.Outcome.NOT_REPRODUCIBLE);
		assertThat(Files.readString(f)).isEqualTo(untouched);
	}

	/**
	 * A shared node defined inside recombination leaves that the freeze replaces by pins, and referenced
	 * elsewhere ({@code @ref}), is put back at the reference — otherwise the reference replays as the
	 * unresolvable {@code @ref?:L0} (⟨9,23,23⟩ derived-be10f6b in the 2026-12-25 dry run).
	 */
	@Test
	public void a_shared_definition_dropped_with_replaced_leaves_is_restored_at_its_reference() throws Exception {
		tools.jackson.databind.json.JsonMapper m = tools.jackson.databind.json.JsonMapper.builder().build();
		JsonNode original = m.readTree("{\"op\":\"ConcatCols\",\"left\":{\"op\":\"Recombination\",\"leaves\":["
				+ "{\"op\":\"Atom\",\"ref\":\"2x2x2\",\"id\":\"L0\"}]},\"right\":{\"op\":\"@ref\",\"id\":\"L0\"}}");
		java.util.IdentityHashMap<JsonNode, JsonNode> leaves = new java.util.IdentityHashMap<>();
		leaves.put(original.get("left"), m.readTree("[{\"op\":\"Atom\",\"ref\":\"naive-2x2x2\"}]"));
		JsonNode rewritten = FreezeLineageLeaves.restoreDroppedDefs(original,
				FreezeLineageLeaves.replace(original, java.util.Map.of(), new java.util.IdentityHashMap<>(), leaves));
		assertThat(rewritten.get("left").get("leaves").get(0).get("ref").asString()).isEqualTo("naive-2x2x2");
		assertThat(rewritten.get("right").get("op").asString()).isEqualTo("Atom");
		assertThat(rewritten.get("right").get("ref").asString()).isEqualTo("2x2x2");
		assertThat(rewritten.toString()).doesNotContain("@ref");
	}

	/** Freezing rewrites the file with the replay in hand: the fields it proves are stamped (ProvenFields). */
	@Test
	public void a_frozen_stub_gets_the_fields_its_content_proves(@TempDir Path dir) throws Exception {
		Lineage.Node lineage = movingLineage();
		Path stub = writeStub(dir, lineage, replayer.replay(lineage).r);
		TestRestoreStubHashes.underStamp(stub);
		assertThat(FreezeLineageLeaves.freeze(stub, lookup, replayer, true).outcome())
				.isEqualTo(FreezeLineageLeaves.Outcome.FROZEN);
		JsonNode root = SchemeIO.parseJson(stub.toFile());
		assertThat(SchemeIO.fieldTags(root)).containsExactly("F2", "F3", "Z", "Q", "R", "C");
		assertThat(root.get("fields_not").toString()).isEqualTo("[]");
	}

	/**
	 * An F2-only stub over a bare ⟨4,4,4⟩ leaf: over F2 it is AlphaTensor's 47, over Q another scheme. Frozen
	 * under one Q lookup it replayed to other content than its stamp and was skipped (HASH_DRIFT), so no F2-only
	 * stub was ever frozen (2026-12-31). Under the lookup of its own fields it is pinned to the F2 leaf.
	 */
	@Test
	public void an_f2_only_stub_is_frozen_under_the_f2_lookup(@TempDir Path dir) throws Exception {
		FieldAwareLookup f2 = new FieldAwareLookup("F2");
		LineageReplayer f2Replayer = LineageReplayer.withDefaultPool(f2);
		Lineage.Node lineage = new Lineage.Project(new Lineage.Atom("4x4x4"), new int[] { 0, 1, 2, 3 },
				new int[] { 0, 1, 2, 3 }, new int[] { 0, 1, 2 });
		NonCubicBilinearAlgorithm alg = f2Replayer.replay(lineage);
		assertThat(alg.r).as("F2⟨4,4,3⟩ from AlphaTensor's F2⟨4,4,4⟩:47").isLessThanOrEqualTo(47);
		Path stub = dir.resolve("4x4x3-r" + alg.r + "-derived-0000000.json");
		SchemeIO.writeStub(alg, stub.toFile(), lineage, List.of("F2"));

		FreezeLineageLeaves.Result r = FreezeLineageLeaves.freezeUnderOwnLookup(stub, lookup, replayer, true);

		assertThat(r.outcome()).isEqualTo(FreezeLineageLeaves.Outcome.FROZEN);
		JsonNode root = SchemeIO.parseJson(stub.toFile());
		List<String> refs = new ArrayList<>();
		FreezeLineageLeaves.collectAtomRefs(root.get("lineage"), refs);
		assertThat(refs).hasSize(1).allSatisfy(ref -> assertThat(ref).startsWith("4x4x4@"));
		assertThat(SchemeIO.contentHash(f2Replayer.replay(SchemeIO.readLineage(root).orElseThrow())))
				.as("bit-exact replay over F2 after the freeze").isEqualTo(SchemeIO.contentHash(alg));
	}
}
