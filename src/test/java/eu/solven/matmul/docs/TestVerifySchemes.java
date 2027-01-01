package eu.solven.matmul.docs;

import static org.assertj.core.api.Assertions.assertThat;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.EnumSet;
import java.util.List;
import java.util.Optional;

import org.junit.jupiter.api.BeforeAll;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.docs.verify.VerifyLineageFieldCompat;

import tools.jackson.databind.JsonNode;
import tools.jackson.databind.node.ArrayNode;
import tools.jackson.databind.node.ObjectNode;

/**
 * Regression guard for the derived ⟨3,3,8⟩=55 field over-claim: the scheme was
 * reported over <b>Z</b> even though it concatenates a Q-only {@code smirnov13}
 * ⟨3,3,6⟩ leaf (which carries {@code 1/8} coefficients), so it lives in Q, not Z.
 *
 * <p>The bug had two faces, both guarded here: (1) the on-disk {@code fields[]}
 * must not name a char-0 field narrower than the lineage supports, and (2) the
 * {@code VerifyLineageFieldCompat} check that backstops it must actually have
 * teeth — a fabricated Z claim over the same lineage must be flagged.</p>
 */
public class TestVerifySchemes {

	private static FieldAwareLookup lookup;

	// The fixed ⟨3,3,8⟩=55 scheme (fields [F3,Q,R,C], additions 920) — resolved by
	// shape+token so the 2026 filename migration ('derived_recursive-3x3x8_m55_a920_b0'
	// → '3x3x8-r55-derived-{hash7}') and future re-hashes cannot orphan this test.
	private static final Path DERIVED_338 = eu.solven.matmul.catalog.SchemeResolver
			.byHint("src/main/resources/catalog/schemes/derived/section8/derived-3x3x8_m55.json").toPath();

	@BeforeAll
	static void setup() {
		lookup = new FieldAwareLookup("Q");
	}

	@Test
	void derived_3x3x8_does_not_overclaim_Z() throws Exception {
		JsonNode root = SchemeIO.parseJson(DERIVED_338.toFile());
		List<String> declared = SchemeIO.fieldTags(root);
		// It depends on the Q-only smirnov13 ⟨3,3,6⟩ leaf and holds 1/8 coefficients:
		// its true field set is [F3,Q,R,C] — emphatically NOT Z.
		assertThat(declared).doesNotContain("Z");
		assertThat(declared).contains("Q", "R", "C");
	}

	@Test
	void lineage_check_passes_for_the_fixed_scheme() throws Exception {
		JsonNode root = SchemeIO.parseJson(DERIVED_338.toFile());
		Optional<VerifyLineageFieldCompat.Violation> v =
				VerifyLineageFieldCompat.check(DERIVED_338, root, lookup);
		assertThat(v).as("fixed ⟨3,3,8⟩ must not trip the char-0 floor check").isEmpty();
	}

	@Test
	void full_check_pipeline_passes_for_the_fixed_scheme() throws Exception {
		JsonNode root = SchemeIO.parseJson(DERIVED_338.toFile());
		List<String> declared = SchemeIO.fieldTags(root);
		// Run the real three checks (lineage + coefficients + full identity).
		List<String> failures = VerifySchemes.checkOne(DERIVED_338, root, declared,
				EnumSet.allOf(VerifySchemes.Check.class), lookup);
		assertThat(failures).as("all VerifySchemes checks must pass on the fixed ⟨3,3,8⟩").isEmpty();
	}

	/**
	 * 2026-10-14: two projection stubs recorded a rank 3–4 BELOW what their lineage
	 * replays today (the parent's leaves had moved since the stub was written) — false
	 * rank claims that the daily verification never looked at. The {@code rank} check
	 * must flag a stub whose recorded {@code m} is below its replay, accept an honest
	 * one, and accept a merely loose one (recorded above the replay).
	 */
	@Test
	void rank_check_flags_a_stub_recorded_below_its_replay(@TempDir Path dir) throws Exception {
		// A real Project lineage on the catalog's pinned ⟨2,2,2⟩: keep both A-rows and
		// inner indices, one B-column → ⟨2,2,1⟩, DCE'ing the products that only touch
		// the dropped column (5 of Strassen's 7).
		// A hash-stamped explicit rank-7 ⟨2,2,2⟩ (the lookup's first file may be a legacy
		// record without a `hash`, e.g. the Waksman commutative one).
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
		Lineage.Node lineage = new Lineage.Project(new Lineage.Atom("2x2x2@" + hash), new int[] { 0, 1 },
				new int[] { 0, 1 }, new int[] { 0 });
		NonCubicBilinearAlgorithm honest = VerifySchemes.replayerFor(lookup).replay(lineage);
		assertThat(honest.n).isEqualTo(2);
		assertThat(honest.p).isEqualTo(1);

		Path stub = dir.resolve("2x2x1-stub.json");
		SchemeIO.writeStub(honest, stub.toFile(), lineage, List.of("Z", "Q", "R", "C"));
		assertThat(VerifySchemes.rankViolation(stub, SchemeIO.parseJson(stub.toFile()), lookup))
				.as("an honest stub passes").isNull();

		Path loose = dir.resolve("2x2x1-loose.json");
		Files.writeString(loose, Files.readString(stub).replace("\"m\": " + honest.r + ",", "\"m\": " + (honest.r + 1) + ","));
		assertThat(VerifySchemes.rankViolation(loose, SchemeIO.parseJson(loose.toFile()), lookup))
				.as("a recorded rank ABOVE the replay is loose, not false").isNull();

		Path over = dir.resolve("2x2x1-over.json");
		Files.writeString(over, Files.readString(stub).replace("\"m\": " + honest.r + ",", "\"m\": " + (honest.r - 1) + ","));
		assertThat(VerifySchemes.rankViolation(over, SchemeIO.parseJson(over.toFile()), lookup))
				.as("a recorded rank BELOW the replay is a false claim").contains("false rank claim");
		assertThat(VerifySchemes.checkOne(over, SchemeIO.parseJson(over.toFile()), List.of("Q"),
				EnumSet.of(VerifySchemes.Check.RANK), lookup)).hasSize(1);
	}

	/**
	 * 2026-12-26: 1,118 stubs above dim 16 replayed matrices whose content hash differs from their stamped
	 * {@code hash}, 1,112 of them at the SAME rank — invisible to a rank-only check, though every
	 * {@code shape@hash} pin, deep link and field proof assumes hash = what the stub builds. A stub whose leaf
	 * content changes under it (here: the catalog-best ⟨2,2,2⟩ of a temp catalog swapped from Strassen to
	 * Winograd, both rank 7) must be reported as hash drift; the same stub over the unchanged leaf passes.
	 */
	@Test
	void rank_check_flags_a_stub_whose_leaf_content_changed_under_it(@TempDir Path dir) throws Exception {
		Path known = Path.of("src/main/resources/catalog/schemes/known/section2");
		Path root = dir.resolve("schemes");
		Path section = Files.createDirectories(root.resolve("known/section2"));
		Files.copy(known.resolve("2x2x2-r7-strassen-db11bcc.json"), section.resolve("2x2x2-r7-strassen-db11bcc.json"));
		FieldAwareLookup before = new FieldAwareLookup("Q", root);
		// A Kron product, not a projection: it keeps every product, so the moved leaf moves its content, not its rank.
		Lineage.Node lineage = new Lineage.KronProduct(new Lineage.Atom("2x2x2"), new Lineage.Atom("naive-1x1x2"));
		NonCubicBilinearAlgorithm built = VerifySchemes.replayerFor(before).replay(lineage);
		Path stub = dir.resolve("2x2x4-stub.json");
		SchemeIO.writeStub(built, stub.toFile(), lineage, List.of("Z", "Q", "R", "C"));
		JsonNode stubRoot = SchemeIO.parseJson(stub.toFile());
		assertThat(VerifySchemes.checkOne(stub, stubRoot, SchemeIO.fieldTags(stubRoot),
				EnumSet.of(VerifySchemes.Check.RANK), before)).as("the stub over its own leaf rebuilds its hash").isEmpty();

		// The leaf moves: same shape, same rank, other matrices. (A second root: the lookup index is cached per root.)
		Path rootAfter = dir.resolve("schemes-after");
		Files.copy(known.resolve("2x2x2-r7-winograd_1971-511df05.json"),
				Files.createDirectories(rootAfter.resolve("known/section2")).resolve("2x2x2-r7-winograd_1971-511df05.json"));
		FieldAwareLookup after = new FieldAwareLookup("Q", rootAfter);
		List<String> failures = VerifySchemes.checkOne(stub, stubRoot, SchemeIO.fieldTags(stubRoot),
				EnumSet.of(VerifySchemes.Check.RANK), after);
		assertThat(failures).singleElement().asString().contains("hash drift")
				.contains(SchemeIO.readHash(stubRoot).substring(0, 7)).doesNotContain("false rank claim");
	}

	/**
	 * 2026-12-22: 43 derived stubs claimed F2/F3 (most of them Z too) that their replayed
	 * coefficients' denominators refuse (#88's cold replay); {@code --check=coefficients} reads raw
	 * tokens only, and a stub has none. The rank check, which replays every stub anyway, must
	 * flag the fields the replay contradicts and pass the honest ones.
	 */
	@Test
	void rank_check_flags_fields_a_stub_replay_contradicts(@TempDir Path dir) throws Exception {
		NonCubicBilinearAlgorithm rational = eu.solven.matmul.catalog.FieldAwareLookup.readSchemeFile(DERIVED_338.toFile()).orElseThrow(); // 1/8 coefficients (a stub since 2026-12-26: replayed)
		Lineage.Node lineage = new Lineage.Atom("3x3x8@" + SchemeIO.contentHash(rational).substring(0, 7));

		Path over = dir.resolve("3x3x8-over.json");
		SchemeIO.writeStub(rational, over.toFile(), lineage, List.of("F3", "Q", "R", "C"));
		// Writers stamp what the coefficients prove (ProvenFields, 2026-12-27) and drop a refuted claim, so
		// the over-claim this check must catch is put on the file afterwards, as a legacy file carries it.
		SchemeIO.updateFields(over.toFile(), java.util.Map.of("fields", List.of("F2", "F3", "Z", "Q", "R", "C")),
				List.of("fields", "fields_not"), true);
		JsonNode overRoot = SchemeIO.parseJson(over.toFile());
		List<String> failures = VerifySchemes.checkOne(over, overRoot, SchemeIO.fieldTags(overRoot),
				EnumSet.of(VerifySchemes.Check.RANK), lookup);
		assertThat(failures).anySatisfy(f -> assertThat(f).contains("replayed coefficients").contains("F2"))
				.anySatisfy(f -> assertThat(f).contains("replayed coefficients").contains("Z"));

		Path honest = dir.resolve("3x3x8-honest.json");
		SchemeIO.writeStub(rational, honest.toFile(), lineage, List.of("F3", "Q", "R", "C"));
		JsonNode honestRoot = SchemeIO.parseJson(honest.toFile());
		assertThat(VerifySchemes.checkOne(honest, honestRoot, SchemeIO.fieldTags(honestRoot),
				EnumSet.of(VerifySchemes.Check.RANK), lookup)).isEmpty();
	}

	@Test
	void lineage_check_has_teeth_against_a_fabricated_Z_claim() throws Exception {
		// Take the real (Q-floor) lineage but FABRICATE a Z over-claim in fields[].
		ObjectNode root = (ObjectNode) SchemeIO.parseJson(DERIVED_338.toFile());
		ArrayNode fields = root.arrayNode();
		fields.add("Z");
		fields.add("Q");
		fields.add("R");
		fields.add("C");
		root.set("fields", fields);

		Optional<VerifyLineageFieldCompat.Violation> v =
				VerifyLineageFieldCompat.check(DERIVED_338, root, lookup);
		assertThat(v).as("a fabricated Z over a Q-floor lineage MUST be flagged").isPresent();
		assertThat(v.get().declaredNarrowest()).isEqualTo("Z");
		assertThat(v.get().floor()).isEqualTo("Q");
	}

	/**
	 * 2026-12-21: the lineage floor read a PINNED leaf ({@code shape@hash}) as its shape's
	 * catalog-best — {@code LEAF_SHAPE_REF} matched the hash and dropped it. Once Aviv Orly's
	 * rational ⟨2,7,9⟩:96 became best, every stub pinned on Hopcroft–Kerr's integer ⟨2,7,9⟩:99
	 * read as "Q floor" (38 of the 47 refusals on PR #79's first run were this, not real).
	 */
	@Test
	void a_pinned_leaf_floors_at_its_own_file_not_at_the_shape_best() {
		Lineage.Node pinnedOnInteger = new Lineage.Project(new Lineage.Atom("2x7x9@07c7ab4"),
				new int[] { 0, 1 }, new int[] { 0, 1, 2, 3, 4, 5, 6 }, new int[] { 0, 1, 2, 3, 4, 5, 6, 7 });
		org.junit.jupiter.api.Assumptions.assumeTrue(
				lookup.inferFieldFromLineage(new Lineage.Atom("2x7x9")).field().isPresent(), "no ⟨2,7,9⟩ in catalog");
		assertThat(lookup.inferFieldFromLineage(pinnedOnInteger).field())
				.as("pinned on the integer hk71 ⟨2,7,9⟩:99 → Z floor, whatever ⟨2,7,9⟩'s best is today")
				.contains(eu.solven.matmul.algebra.Field.Z);
	}

	/**
	 * 2026-12-20: ⟨2,7,8⟩:91 carries INTEGER matrices and a lineage cut from a bare {@code 2x7x9},
	 * which now resolves to a Q-only scheme imported later. Its Z claim is proven by its own
	 * coefficients, so the lineage check must not refuse it (it failed PRs #75/#76 while
	 * {@code RestampLineageOverclaims}, which trusts content, left it unchanged).
	 */
	@Test
	void integer_matrices_prove_Z_whatever_the_bare_leaf_resolves_to_today() throws Exception {
		Path f = eu.solven.matmul.catalog.SchemeResolver
				.byHint("src/main/resources/catalog/schemes/derived/section8/2x7x8-r91-derived-2dcfcdd.json").toPath();
		org.junit.jupiter.api.Assumptions.assumeTrue(Files.exists(f), "fixture renamed");
		JsonNode root = SchemeIO.parseJson(f.toFile());
		assertThat(SchemeIO.fieldTags(root)).contains("Z");
		assertThat(VerifyLineageFieldCompat.check(f, root, lookup))
				.as("integer coefficients prove Z; the lineage's current floor does not refute them").isEmpty();
	}

	/**
	 * The {@code slp} check (issue #20): a stored object-layout program must replay to the
	 * file's own matrices and cost what it claims. Fixture: the greedy 15-addition program
	 * stamped on AlphaTensor's F₂ ⟨2,2,2⟩=7; one corrupted operand or one inflated count
	 * must be flagged, the committed file must pass.
	 */
	@Test
	void slp_check_flags_a_program_that_does_not_replay_or_miscounts(@TempDir Path dir) throws Exception {
		Path committed = Path.of("src/main/resources/catalog/schemes/known/section2/2x2x2-r7-alphatensor_F2-89207d8.json");
		JsonNode clean = SchemeIO.parseJson(committed.toFile());
		assertThat(VerifySchemes.checkOne(committed, clean, SchemeIO.fieldTags(clean),
				EnumSet.of(VerifySchemes.Check.SLP), lookup)).isEmpty();

		// (a) corrupt one operand of the first A-side op: the program no longer reconstructs U.
		ObjectNode broken = (ObjectNode) SchemeIO.parseJson(committed.toFile());
		ArrayNode op0 = (ArrayNode) broken.get("slp").get("a").get("ops").get(0);
		op0.set(3, op0.get(2)); // t = x + x instead of x + y
		Path brokenFile = dir.resolve("broken.json");
		java.nio.file.Files.writeString(brokenFile, broken.toString());
		assertThat(VerifySchemes.checkOne(brokenFile, broken, SchemeIO.fieldTags(broken),
				EnumSet.of(VerifySchemes.Check.SLP), lookup)).hasSize(1).first().asString().contains("does not replay");

		// (b) a count the program does not back.
		ObjectNode inflated = (ObjectNode) SchemeIO.parseJson(committed.toFile());
		inflated.put("min_additions", inflated.get("min_additions").asInt() - 1);
		assertThat(VerifySchemes.checkOne(committed, inflated, SchemeIO.fieldTags(inflated),
				EnumSet.of(VerifySchemes.Check.SLP), lookup)).hasSize(1).first().asString().contains("unbacked claim");
	}
	/**
	 * 2026-12-21: the third-party copies became pin stubs (docs.migrate.PinCopies). The coefficients
	 * check read raw tokens only, so ~3k converted schemes silently left its scope. It now decodes a pin
	 * stub from the local cache: a stub declaring Z over pinned bytes holding 1/2 must be flagged.
	 */
	@Test
	void coefficients_check_reads_a_pin_stub_from_the_cache(@TempDir Path dir) throws Exception {
		Path cache = Files.createDirectories(dir.resolve("cache"));
		String previousCache = System.getProperty("matmul.upstream.cache");
		System.setProperty("matmul.upstream.cache", cache.toString());
		try {
			NonCubicBilinearAlgorithm s = SchemeIO.read(eu.solven.matmul.catalog.SchemeResolver
					.byHint("src/main/resources/catalog/schemes/known/section2/strassen-2x2x2_m7_a18.json"));
			double[][] u = s.denseU(), v = s.denseV(), w = s.denseW();
			for (double[] row : u) row[0] *= 2;
			for (double[] row : w) row[0] /= 2;
			NonCubicBilinearAlgorithm half = new NonCubicBilinearAlgorithm(2, 2, 2, u, v, w);
			Path up = dir.resolve("up.json");
			SchemeIO.write(half, up.toFile());
			byte[] raw = Files.readAllBytes(up);
			String sha = eu.solven.matmul.io.UpstreamPin.sha256(raw);
			Files.write(cache.resolve(sha), raw);
			eu.solven.matmul.io.UpstreamPin pin = new eu.solven.matmul.io.UpstreamPin("someone/repo", "Q",
					"0123456789abcdef0123456789abcdef01234567", "2x2x2_m7.json", sha);
			Path stub = dir.resolve("2x2x2-r7-pinned-0000000.json");
			SchemeIO.writeStub(half, stub.toFile(), new Lineage.Atom(pin.ref()), List.of("F3", "Q", "R", "C"));
			// The writer would drop the refuted Z (ProvenFields): the over-claim is put on afterwards.
			SchemeIO.updateFields(stub.toFile(), java.util.Map.of("fields", List.of("F2", "F3", "Z", "Q", "R", "C")),
					List.of("fields", "fields_not"), true);
			JsonNode root = SchemeIO.parseJson(stub.toFile());
			List<String> failures = VerifySchemes.checkOne(stub, root, SchemeIO.fieldTags(root),
					EnumSet.of(VerifySchemes.Check.COEFFICIENTS), lookup);
			assertThat(failures).anySatisfy(f -> assertThat(f).contains("pinned upstream bytes").contains("Z"));
		} finally {
			if (previousCache == null) System.clearProperty("matmul.upstream.cache");
			else System.setProperty("matmul.upstream.cache", previousCache);
		}
	}

	/** {@code --min-dim/--max-dim} keep a scheme by its largest dimension, whatever its orientation. */
	@Test
	public void dimension_filter_reads_the_largest_dimension() {
		ObjectNode root = tools.jackson.databind.json.JsonMapper.builder().build().createObjectNode();
		root.putArray("n").add(22).add(9).add(14);
		assertThat(VerifySchemes.matchesDims(root, 22, Integer.MAX_VALUE)).isTrue();
		assertThat(VerifySchemes.matchesDims(root, 23, Integer.MAX_VALUE)).isFalse();
		assertThat(VerifySchemes.matchesDims(root, 0, 21)).isFalse();
		assertThat(VerifySchemes.matchesDims(root, 0, Integer.MAX_VALUE)).isTrue();
	}
	@Test
	void rank_check_samples_only_derived_stubs_above_the_threshold() throws Exception {
		tools.jackson.databind.json.JsonMapper json = tools.jackson.databind.json.JsonMapper.builder().build();
		JsonNode stub40 = json.readTree("{\"n\":[40,40,40],\"m\":1,\"scheme_type\":\"stub\",\"lineage\":\"2x2x2\"}");
		JsonNode stub20 = json.readTree("{\"n\":[20,20,20],\"m\":1,\"scheme_type\":\"stub\",\"lineage\":\"2x2x2\"}");
		JsonNode explicit40 = json.readTree("{\"n\":[40,40,40],\"m\":1}");
		int inSample = 0;
		for (int i = 0; i < 70; i++) {
			Path f = Path.of("s" + i + ".json");
			assertThat(VerifySchemes.inRankSample(f, stub20, 32, 0, 7)).as("≤ 32: always").isTrue();
			assertThat(VerifySchemes.inRankSample(f, explicit40, 32, 0, 7)).as("explicit: always").isTrue();
			int slots = 0;
			for (int slot = 0; slot < 7; slot++) if (VerifySchemes.inRankSample(f, stub40, 32, slot, 7)) slots++;
			assertThat(slots).as("a stub above 32 is replayed in exactly one slot of the week").isEqualTo(1);
			if (VerifySchemes.inRankSample(f, stub40, 32, 0, 7)) inSample++;
		}
		assertThat(inSample).as("slot 0 takes a share, not all, of the stubs above 32").isBetween(1, 69);
	}
}
