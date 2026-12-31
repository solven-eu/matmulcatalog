package eu.solven.matmul.docs.migrate;

import static org.assertj.core.api.Assertions.assertThat;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Optional;

import org.junit.jupiter.api.BeforeAll;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.MatrixJsonFormatter;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.search.LineageReplayer;
import tools.jackson.databind.JsonNode;

/**
 * {@link RestampStubRanks} repairs a stub whose recorded rank drifted from its replay:
 * the rewritten stub records the replayed rank, keeps the lineage, fields and
 * provenance keys, is renamed to the new rank/hash, and the stale file is gone.
 */
public class TestRestampStubRanks {
	private static FieldAwareLookup lookup;
	private static LineageReplayer replayer;

	@BeforeAll
	static void setup() {
		lookup = new FieldAwareLookup("Q");
		replayer = LineageReplayer.withDefaultPool(lookup);
	}

	private static Lineage.Node projectionOfStrassen() throws Exception {
		// A hash-stamped explicit rank-7 ⟨2,2,2⟩ (the lookup's first file may be a legacy
		// record without a `hash`).
		Path strassen = lookup.findFiles(2, 2, 2).stream().filter(p -> {
			try {
				JsonNode r = SchemeIO.parseJson(p.toFile());
				return r.has("hash") && r.path("m").asInt() == 7 && !SchemeIO.isStub(r) && !SchemeIO.isNonBilinear(r)
						&& !SchemeIO.isComplex(r);
			} catch (Exception e) {
				return false;
			}
		}).findFirst().orElseThrow();
		String hash = SchemeIO.parseJson(strassen.toFile()).get("hash").asString();
		return new Lineage.Project(new Lineage.Atom("2x2x2@" + hash), new int[] { 0, 1 }, new int[] { 0, 1 },
				new int[] { 0 });
	}

	@Test
	public void an_over_claiming_stub_is_rewritten_at_its_replayed_rank(@TempDir Path dir) throws Exception {
		Lineage.Node lineage = projectionOfStrassen();
		NonCubicBilinearAlgorithm honest = replayer.replay(lineage);
		Path stub = dir.resolve("2x2x1-r" + (honest.r - 1) + "-derived-0000000.json");
		SchemeIO.writeStub(honest, stub.toFile(), lineage, List.of("Z", "Q", "R", "C"));
		String overClaimed = Files.readString(stub).replace("\"m\": " + honest.r + ",", "\"m\": " + (honest.r - 1) + ",");
		Files.writeString(stub, overClaimed);
		SchemeIO.addFields(stub.toFile(), java.util.Map.of("source", "test-provenance", "year", 2026), true);

		Optional<RestampStubRanks.Drift> drift = RestampStubRanks.driftOf(stub, replayer);
		assertThat(drift).isPresent();
		assertThat(drift.get().overClaim()).isTrue();
		assertThat(drift.get().replayed()).isEqualTo(honest.r);

		Path out = RestampStubRanks.restamp(stub, replayer);

		assertThat(Files.exists(stub)).as("the stale file is deleted").isFalse();
		assertThat(out.getFileName().toString()).startsWith("2x2x1-r" + honest.r + "-derived-");
		JsonNode fixed = SchemeIO.parseJson(out.toFile());
		assertThat(fixed.get("m").asInt()).isEqualTo(honest.r);
		assertThat(SchemeIO.isStub(fixed)).isTrue();
		// Integer coefficients (a projection of Strassen): since #114 the writer also claims what they
		// prove, F2 and F3, beyond the Z/Q/R/C the lineage gave.
		assertThat(SchemeIO.fieldTags(fixed)).containsExactly("F2", "F3", "Z", "Q", "R", "C");
		assertThat(fixed.get("source").asString()).as("provenance keys carried over").isEqualTo("test-provenance");
		assertThat(fixed.get("year").asInt()).isEqualTo(2026);
		assertThat(RestampStubRanks.driftOf(out, replayer)).as("honest after the rewrite").isEmpty();
	}

	/**
	 * A loose stub whose honest version already exists (a sibling replaying to the same
	 * content at the same rank) is a pure duplicate: the stale copy goes, the existing
	 * file — lineage, provenance, computed metrics — is not touched, and the result points
	 * at the existing file so phase 2 re-points the duplicate's pins to its hash. (The
	 * 2026-10-18 bulk run overwrote 162 such files before this rule existed.)
	 */
	@Test
	public void a_loose_duplicate_of_an_existing_honest_stub_is_removed_not_overwritten(@TempDir Path dir)
			throws Exception {
		Lineage.Node lineage = projectionOfStrassen();
		NonCubicBilinearAlgorithm honest = replayer.replay(lineage);
		Path existing = dir.resolve(SchemeIO.canonicalName(honest, "derived"));
		SchemeIO.writeStub(honest, existing.toFile(), lineage, List.of("Z", "Q", "R", "C"));
		SchemeIO.addFields(existing.toFile(), java.util.Map.of("source", "the-honest-one", "additions", 12), true);
		String before = Files.readString(existing);

		Path loose = dir.resolve("2x2x1-r" + (honest.r + 3) + "-derived-1234567.json");
		SchemeIO.writeStub(honest, loose.toFile(), lineage, List.of("Z", "Q", "R", "C"));
		Files.writeString(loose,
				Files.readString(loose).replace("\"m\": " + honest.r + ",", "\"m\": " + (honest.r + 3) + ","));
		assertThat(RestampStubRanks.driftOf(loose, replayer)).isPresent();

		RestampStubRanks.Restamped r = RestampStubRanks.restamp(loose, replayer, null, true);

		assertThat(Files.exists(loose)).as("the stale duplicate is gone").isFalse();
		assertThat(r.newFile()).isEqualTo(existing);
		assertThat(Files.readString(existing)).as("the honest file is untouched").isEqualTo(before);
		assertThat(r.newHash()).isEqualTo(SchemeIO.readHash(SchemeIO.parseJson(existing.toFile())));
	}

	/**
	 * A restamped stub gets a new stamped hash, so every lineage that pinned the OLD hash
	 * ({@code shape@hash7} or the full hash) would dangle — the bulk run re-points those
	 * pins (exact by construction: the stub's lineage is unchanged, so the pinning file
	 * already replayed through it to the same matrices). Other pins are untouched and
	 * the rewritten file stays canonically formatted.
	 */
	@Test
	public void pins_to_a_restamped_stubs_old_hash_are_rewritten(@TempDir Path dir) throws Exception {
		String oldHash = "a".repeat(64);
		String newHash = "b".repeat(64);
		Path child = dir.resolve("section3").resolve("2x2x3-r11-derived-0000000.json");
		Files.createDirectories(child.getParent());
		String json = "{\n  \"n\": [2, 2, 3],\n  \"m\": 11,\n  \"scheme_type\": \"stub\",\n"
				+ "  \"lineage\": {\"op\": \"ConcatCols\", \"children\": ["
				+ "{\"op\": \"Atom\", \"ref\": \"2x2x1@" + oldHash.substring(0, 7) + "\"}, "
				+ "{\"op\": \"Atom\", \"ref\": \"2x2x2@" + oldHash + "\"}, "
				+ "{\"op\": \"Atom\", \"ref\": \"2x2x2@db11bcc\"}]}\n}";
		Files.writeString(child, MatrixJsonFormatter.format(json));
		Path untouched = dir.resolve("section3").resolve("3x3x3-r23-derived-1111111.json");
		Files.writeString(untouched, MatrixJsonFormatter.format("{\n  \"n\": [3, 3, 3],\n  \"m\": 23,\n"
				+ "  \"lineage\": {\"op\": \"Atom\", \"ref\": \"3x3x3@db11bcc\"}\n}"));
		String untouchedBefore = Files.readString(untouched);

		// Transitive: the stub was a duplicate of a twin (old → twin's hash) and the twin
		// itself was restamped in the same run (twin's hash → newHash); pins must land on the
		// final hash, not on an intermediate one that no file carries any more.
		String twinHash = "c".repeat(64);
		int rewritten = RestampStubRanks.rewritePins(dir, List.of(
				new RestampStubRanks.Restamped(dir.resolve("old.json"), dir.resolve("twin.json"), oldHash, twinHash),
				new RestampStubRanks.Restamped(dir.resolve("twin.json"), dir.resolve("new.json"), twinHash, newHash)));

		assertThat(rewritten).isEqualTo(1);
		String after = Files.readString(child);
		assertThat(after).contains("2x2x1@" + newHash.substring(0, 7)).contains("2x2x2@" + newHash)
				.contains("2x2x2@db11bcc").doesNotContain(oldHash.substring(0, 7)).doesNotContain(twinHash.substring(0, 7));
		assertThat(after).as("still canonically formatted")
				.isEqualTo(MatrixJsonFormatter.format(SchemeIO.parseJson(child.toFile())));
		assertThat(Files.readString(untouched)).isEqualTo(untouchedBefore);
	}

	@Test
	public void note_token_is_taken_from_the_old_name() {
		assertThat(RestampStubRanks.noteOf("13x13x17-r1876-derived-81d3a84.json")).isEqualTo("derived");
		assertThat(RestampStubRanks.noteOf("16x20x28-r4960-derived_serendip-818b551.json")).isEqualTo("derived_serendip");
		assertThat(RestampStubRanks.noteOf("legacy-name.json")).isEqualTo("derived");
	}

	/**
	 * The restamped stub keeps the old {@code fields[]} claim only where the replayed coefficients can carry
	 * it: ⟨3,22,24⟩ 1160 → 1158 (2026-12-25) kept {@code F2} over even denominators, and the replay
	 * looked like an F₂ record. Lineage here: the Dumas–Pernet–Sedoglavic ⟨4,4,4⟩:48, whose coefficients
	 * hold ½ (valid over F₃, Q, R, C, not F₂ nor Z).
	 */
	@Test
	public void a_field_claim_the_replayed_coefficients_cannot_carry_is_dropped(@TempDir Path dir) throws Exception {
		Lineage.Node lineage = new Lineage.Atom("4x4x4@929db4e");
		NonCubicBilinearAlgorithm rep = replayer.replay(lineage);
		assertThat(rep.r).isEqualTo(48);
		Path stub = dir.resolve("4x4x4-r49-derived-0000000.json");
		SchemeIO.writeStub(rep, stub.toFile(), lineage, List.of("F2", "F3", "Q", "R", "C"));
		Files.writeString(stub, Files.readString(stub).replace("\"m\": 48,", "\"m\": 49,"));

		Path out = RestampStubRanks.restamp(stub, replayer);
		JsonNode fixed = SchemeIO.parseJson(out.toFile());
		assertThat(fixed.get("m").asInt()).isEqualTo(48);
		assertThat(SchemeIO.fieldTags(fixed)).containsExactly("F3", "Q", "R", "C");
	}

	/** An under-stamped stub ([Q,R,C] over integers) is restamped with every field its replay proves. */
	@Test
	public void an_under_stamped_stub_is_restamped_with_its_proven_fields(@TempDir Path dir) throws Exception {
		Lineage.Node lineage = projectionOfStrassen();
		NonCubicBilinearAlgorithm honest = replayer.replay(lineage);
		Path stub = dir.resolve("2x2x1-r" + (honest.r - 1) + "-derived-0000000.json");
		SchemeIO.writeStub(honest, stub.toFile(), lineage, List.of("Q", "R", "C"));
		TestRestoreStubHashes.underStamp(stub);
		Files.writeString(stub, Files.readString(stub).replace("\"m\": " + honest.r + ",", "\"m\": " + (honest.r - 1) + ","));
		Path out = RestampStubRanks.restamp(stub, replayer);
		JsonNode fixed = SchemeIO.parseJson(out.toFile());
		assertThat(SchemeIO.fieldTags(fixed)).containsExactly("F2", "F3", "Z", "Q", "R", "C");
		assertThat(fixed.get("fields_not").toString()).isEqualTo("[]");
	}

	/**
	 * An F2-only stub stands on an atom the Q lookup does not index (AlphaTensor's F2⟨4,4,4⟩:47). Replayed under
	 * one Q replayer it "did not replay" and the drift scan skipped it with a warning, so an F2 stub could never be
	 * restamped (2026-12-31). Each stub now replays under the lookup of its own fields.
	 */
	@Test
	public void an_f2_only_stub_is_replayed_under_the_f2_lookup(@TempDir Path dir) throws Exception {
		FieldAwareLookup f2 = new FieldAwareLookup("F2");
		Path ae47 = f2.findFiles(4, 4, 4).stream().filter(p -> {
			try {
				JsonNode r = SchemeIO.parseJson(p.toFile());
				return r.path("m").asInt() == 47 && !SchemeIO.isStub(r);
			} catch (Exception e) {
				return false;
			}
		}).findFirst().orElseThrow();
		// Explicit imports carry their content hash7 in the name (no stamped "hash" key).
		String name = ae47.getFileName().toString();
		String hash = name.substring(name.lastIndexOf('-') + 1, name.length() - ".json".length());
		Lineage.Node lineage = new Lineage.Project(new Lineage.Atom("4x4x4@" + hash), new int[] { 0, 1, 2, 3 },
				new int[] { 0, 1, 2, 3 }, new int[] { 0, 1, 2 });
		NonCubicBilinearAlgorithm honest = LineageReplayer.withDefaultPool(f2).replay(lineage);
		Path stub = dir.resolve("4x4x3-r" + (honest.r + 1) + "-derived-0000000.json");
		SchemeIO.writeStub(honest, stub.toFile(), lineage, List.of("F2"));
		Files.writeString(stub, Files.readString(stub).replace("\"m\": " + honest.r + ",", "\"m\": " + (honest.r + 1) + ","));

		List<RestampStubRanks.Drift> drifts = RestampStubRanks.drifts(List.of(stub), lookup, false);

		assertThat(drifts).as("the F2 stub is replayed, not skipped").hasSize(1);
		assertThat(drifts.get(0).replayed()).isEqualTo(honest.r);
		assertThat(drifts.get(0).overClaim()).isFalse();
	}
}
