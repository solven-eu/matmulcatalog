package eu.solven.matmul.docs.verify;

import static org.assertj.core.api.Assertions.assertThat;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Set;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.MatrixJsonFormatter;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.catalog.SchemeResolver;
import eu.solven.matmul.io.UpstreamPin;
import eu.solven.matmul.search.LineageReplayer;
import eu.solven.matmul.io.UpstreamRepositoryRegistry;
import org.junit.jupiter.api.Test;
import tools.jackson.databind.JsonNode;
import tools.jackson.databind.json.JsonMapper;
import tools.jackson.databind.node.ObjectNode;
import org.junit.jupiter.api.io.TempDir;

/**
 * Offline white-box guards of the monthly replay snapshot: what it selects, how it splits the work
 * between shards, and which replayed schemes it may redistribute. The licence rule is the one that
 * must never silently loosen: a scheme resting on an unlicensed repository is listed by hash only.
 */
class TestReplaySnapshot {
	private static final String COMMIT = "0123456789abcdef0123456789abcdef01234567";
	private static final String SHA = "0".repeat(64);

	@TempDir
	Path root;

	@Test
	void selects_the_best_per_format_and_axis_once_per_file() throws Exception {
		NonCubicBilinearAlgorithm strassen = SchemeIO.read(SchemeResolver
				.byHint("src/main/resources/catalog/schemes/known/section2/strassen-2x2x2_m7_a18.json"));
		Path dir = Files.createDirectories(root.resolve("known/section2"));
		SchemeIO.write(strassen, dir.resolve("a-strassen.json").toFile());
		SchemeIO.write(NonCubicBilinearAlgorithm.naive(2, 2, 2), dir.resolve("b-naive.json").toFile());
		for (String f : List.of("a-strassen.json", "b-naive.json")) {
			SchemeIO.addFields(dir.resolve(f).toFile(), java.util.Map.of("fields", List.of("F2", "F3", "Z", "Q", "R", "C")),
					true);
		}

		List<ReplaySnapshot.Selected> sel = ReplaySnapshot.selectAll(root);

		// Strassen (7) beats the naive scheme (8) on every axis it declares; the naive file is best nowhere.
		assertThat(sel).extracting(ReplaySnapshot.Selected::rel).containsExactly("known/section2/a-strassen.json");
		assertThat(sel.get(0).rank()).isEqualTo(7);
		assertThat(sel.get(0).axes()).containsExactly("F2", "F3", "Z", "ZT", "Q", "R", "C");
	}

	/**
	 * Rank-oriented export (2026-12-25): at equal rank the LINEAGE represents the format, not an
	 * explicit file that only wins on additions (⟨10,10,10⟩=651: Strassen ⊗ ⟨5,5,5⟩:93 over FMM's
	 * Kronecker product with a cheaper schedule). The explicit file sorts first by path, so only the
	 * storage tie-break can pick the stub.
	 */
	@Test
	void at_equal_rank_the_lineage_is_selected_over_explicit_matrices() throws Exception {
		List<String> fields = List.of("F2", "F3", "Z", "Q", "R", "C");
		NonCubicBilinearAlgorithm strassen = SchemeIO.read(SchemeResolver
				.byHint("src/main/resources/catalog/schemes/known/section2/strassen-2x2x2_m7_a18.json"));
		Path atom = Files.createDirectories(root.resolve("b-atoms/section2")).resolve("strassen.json");
		SchemeIO.write(strassen, atom.toFile());
		SchemeIO.addFields(atom.toFile(), java.util.Map.of("fields", fields), true);
		NonCubicBilinearAlgorithm kron = eu.solven.matmul.catalog.Compose.kroneckerGeneral(strassen, strassen);
		Path known = Files.createDirectories(root.resolve("a-known/section4"));
		Path explicit = known.resolve("4x4x4-r49-import.json");
		SchemeIO.write(kron, explicit.toFile());
		SchemeIO.addFields(explicit.toFile(), java.util.Map.of("fields", fields), true);
		JsonMapper mapper = JsonMapper.builder().build();
		String ref = "2x2x2@" + SchemeIO.shortHash(strassen);
		ObjectNode stub = (ObjectNode) mapper.readTree("{\"n\": [4, 4, 4], \"m\": 49, \"lineage\": {\"op\": \"KronProduct\","
				+ " \"outer\": {\"op\": \"Atom\", \"ref\": \"" + ref + "\"}, \"inner\": {\"op\": \"Atom\", \"ref\": \"" + ref + "\"}}}");
		stub.put("hash", SchemeIO.contentHash(kron));
		stub.set("fields", mapper.valueToTree(fields));
		stub.put("zt", true); // ternary, like the explicit twin: both compete on every axis
		stub.put("scheme_type", "stub");
		Path derived = Files.createDirectories(root.resolve("z-derived/section4"));
		Files.writeString(derived.resolve("4x4x4-r49-kron.json"), MatrixJsonFormatter.format(stub));

		List<ReplaySnapshot.Selected> sel = ReplaySnapshot.selectAll(root);

		assertThat(sel).extracting(ReplaySnapshot.Selected::rel).containsExactlyInAnyOrder(
				"z-derived/section4/4x4x4-r49-kron.json", "b-atoms/section2/strassen.json");
	}

	@Test
	void shards_partition_the_selection() throws Exception {
		List<ReplaySnapshot.Selected> all = new ArrayList<>();
		for (int i = 0; i < 40; i++) {
			int[] d = { 2 + i % 5, 3 + i % 7, 4 + i % 3 };
			all.add(new ReplaySnapshot.Selected(root.resolve("f" + i), "f" + i, d, 10 + i, List.of("Q"), List.of("Q")));
		}
		Set<String> seen = new HashSet<>();
		int total = 0;
		for (int k = 1; k <= 4; k++) {
			List<ReplaySnapshot.Selected> mine = ReplaySnapshot.shardOf(all, k, 4);
			assertThat(mine).as("shard %d/4", k).isNotEmpty();
			mine.forEach(s -> seen.add(s.rel()));
			total += mine.size();
		}
		assertThat(total).as("no file in two shards").isEqualTo(all.size());
		assertThat(seen).hasSize(all.size());
	}

	@Test
	void unlicensed_publishers_are_never_redistributed() {
		UpstreamRepositoryRegistry.Registry reg = UpstreamRepositoryRegistry.get();
		// No licence: Canli at its origin AND mirrored under Perminov's known/arhancanli/ (MIT is
		// Perminov's licence, not the author's); Shukla.
		assertThat(ReplaySnapshot.redistributable(reg,
				new UpstreamPin("arhancanli/quantavane-fmm-records", "Q", COMMIT, "records/x.mpl.bz2", SHA))).isFalse();
		assertThat(ReplaySnapshot.redistributable(reg, new UpstreamPin("dronperminov/FastMatrixMultiplication", "Q",
				COMMIT, "schemes/known/arhancanli/x.json", SHA))).isFalse();
		assertThat(ReplaySnapshot.redistributable(reg,
				new UpstreamPin("chandanshukla1989/fmm_decompositions", "Z", COMMIT, "x.json", SHA))).isFalse();
		// A licence added after the pinned commits, not reviewed yet.
		assertThat(ReplaySnapshot.redistributable(reg, new UpstreamPin(
				"ZortexHQ/fast-matrix-multiplication-certificates", "Z", COMMIT, "x.json.gz", SHA))).isFalse();
		// An unregistered repository: licence unknown.
		assertThat(ReplaySnapshot.redistributable(reg, new UpstreamPin("someone/unknown", "Z", COMMIT, "x.json", SHA)))
				.isFalse();
		// Licensed.
		assertThat(ReplaySnapshot.redistributable(reg,
				new UpstreamPin("avivorly/matmul-explicit-schemes", "Z", COMMIT, "r12/x.json", SHA))).isTrue();
		assertThat(ReplaySnapshot.redistributable(reg, new UpstreamPin("dronperminov/FastMatrixMultiplication", "ZT",
				COMMIT, "schemes/results/ZT/x.json", SHA))).isTrue();
	}

	/**
	 * The bundle holds what REBUILDS a scheme, not its expansion: a stub as its lineage, the atoms its
	 * replay reads, an explicit file carrying a lineage as that lineage (it replays to the same hash).
	 * And the bundle alone replays: a lookup rooted in it rebuilds the scheme to its stamped hash.
	 */
	@Test
	void bundle_holds_lineages_and_atoms_and_replays_from_itself() throws Exception {
		List<String> fields = List.of("F2", "F3", "Z", "Q", "R", "C");
		NonCubicBilinearAlgorithm strassen = SchemeIO.read(SchemeResolver
				.byHint("src/main/resources/catalog/schemes/known/section2/strassen-2x2x2_m7_a18.json"));
		Path atom = Files.createDirectories(root.resolve("known/section2")).resolve("strassen.json");
		SchemeIO.write(strassen, atom.toFile());
		SchemeIO.addFields(atom.toFile(), java.util.Map.of("fields", fields), true);
		String ref = "2x2x2@" + SchemeIO.shortHash(strassen);
		String lineage = "{\"op\": \"KronProduct\", \"outer\": {\"op\": \"Atom\", \"ref\": \"" + ref
				+ "\"}, \"inner\": {\"op\": \"Atom\", \"ref\": \"" + ref + "\"}}";

		FieldAwareLookup lookup = new FieldAwareLookup("Q", root);
		LineageReplayer replayer = LineageReplayer.withDefaultPool(lookup);
		JsonMapper mapper = JsonMapper.builder().build();
		ObjectNode stubJson = (ObjectNode) mapper.readTree("{\"n\": [4, 4, 4], \"m\": 49, \"lineage\": " + lineage + "}");
		NonCubicBilinearAlgorithm kron = replayer.replay(SchemeIO.readLineage(stubJson).orElseThrow());
		String kronHash = SchemeIO.contentHash(kron);
		stubJson.put("hash", kronHash);
		stubJson.set("fields", mapper.valueToTree(fields));
		stubJson.put("scheme_type", "stub");
		Path derived = Files.createDirectories(root.resolve("derived/section4"));
		Path stub = derived.resolve("4x4x4-r49-kron.json");
		Files.writeString(stub, MatrixJsonFormatter.format(stubJson));

		// An explicit file carrying a lineage that reproduces it: bundled as the lineage, matrices dropped.
		Path explicitWithLineage = derived.resolve("4x4x4-r49-explicit.json");
		SchemeIO.write(kron, explicitWithLineage.toFile());
		ObjectNode ex = (ObjectNode) SchemeIO.parseJson(explicitWithLineage.toFile());
		ex.set("lineage", mapper.readTree(lineage));
		Files.writeString(explicitWithLineage, MatrixJsonFormatter.format(ex));
		ReplaySnapshot.BundledFile asLineage = ReplaySnapshot.bundleForm(explicitWithLineage, lookup, replayer);
		assertThat(asLineage.form()).isEqualTo("explicit-as-lineage");
		JsonNode asBundled = mapper.readTree(asLineage.bytes());
		assertThat(SchemeIO.isStub(asBundled)).isTrue();
		assertThat(asBundled.has("u") || asBundled.has("u_sparse")).isFalse();
		assertThat(asBundled.path("hash").asString()).isEqualTo(kronHash);
		// The same explicit file over a MOVING leaf (a bare shape: the best of the day among the files
		// present) keeps its matrices: inside the bundle that leaf could resolve elsewhere.
		Path overMoving = derived.resolve("4x4x4-r49-explicit-moving.json");
		SchemeIO.write(kron, overMoving.toFile());
		ObjectNode mv = (ObjectNode) SchemeIO.parseJson(overMoving.toFile());
		mv.set("lineage", mapper.readTree(lineage.replace(ref, "2x2x2")));
		Files.writeString(overMoving, MatrixJsonFormatter.format(mv));
		assertThat(ReplaySnapshot.bundleForm(overMoving, lookup, replayer).bytes()).isEqualTo(Files.readAllBytes(overMoving));
		assertThat(ReplaySnapshot.bundleForm(overMoving, lookup, replayer).form()).isEqualTo("explicit-with-lineage-kept");
		// Stubs and atoms are bundled byte for byte.
		assertThat(ReplaySnapshot.bundleForm(stub, lookup, replayer).bytes()).isEqualTo(Files.readAllBytes(stub));
		assertThat(ReplaySnapshot.bundleForm(stub, lookup, replayer).form()).isEqualTo("lineage");
		assertThat(ReplaySnapshot.bundleForm(atom, lookup, replayer).bytes()).isEqualTo(Files.readAllBytes(atom));
		assertThat(ReplaySnapshot.bundleForm(atom, lookup, replayer).form()).isEqualTo("explicit");

		Path bundleDir = root.resolveSibling(root.getFileName() + "-bundle");
		ReplaySnapshot.Selected sel = new ReplaySnapshot.Selected(stub, "derived/section4/4x4x4-r49-kron.json",
				new int[] { 4, 4, 4 }, 49, List.of("Q"), fields);
		ReplaySnapshot.Bundle bundle = new ReplaySnapshot.Bundle(bundleDir, java.util.Set.of(sel.rel()));
		ObjectNode row = ReplaySnapshot.replayOne(sel, lookup, replayer, UpstreamRepositoryRegistry.get(), 16, bundle);
		assertThat(row.path("status").asString()).isEqualTo("ok");
		// Stats: the scheme (a lineage stub) and the atom it needs, not a best at its own format here.
		assertThat(bundle.stats()).containsOnlyKeys("scheme/lineage", "atom-not-best/explicit");
		assertThat(bundle.stats().get("atom-not-best/explicit")[1]).isEqualTo(Files.size(atom));
		assertThat(row.path("bundled").asString()).isEqualTo("schemes/derived/section4/4x4x4-r49-kron.json");
		assertThat(row.path("bundle_files").valueStream().map(JsonNode::asString).toList())
				.containsExactly("schemes/derived/section4/4x4x4-r49-kron.json", "schemes/known/section2/strassen.json");
		assertThat(row.path("lineage_files").valueStream().map(JsonNode::asString).toList())
				.containsExactly("known/section2/strassen.json");
		assertThat(mapper.readTree(bundleDir.resolve("schemes/derived/section4/4x4x4-r49-kron.json").toFile()).has("lineage"))
				.isTrue();

		// A second run in the same JVM starts from nothing: it writes its own bundle and counts its own
		// files (the state was static once: the second run skipped every path the first had written).
		Path secondDir = root.resolveSibling(root.getFileName() + "-bundle2");
		ReplaySnapshot.Bundle second = new ReplaySnapshot.Bundle(secondDir, java.util.Set.of(sel.rel()));
		ReplaySnapshot.replayOne(sel, lookup, replayer, UpstreamRepositoryRegistry.get(), 16, second);
		assertThat(secondDir.resolve("schemes/derived/section4/4x4x4-r49-kron.json")).exists();
		assertThat(secondDir.resolve("schemes/known/section2/strassen.json")).exists();
		assertThat(second.stats().get("scheme/lineage")[0]).isEqualTo(1);
		assertThat(bundle.stats().get("scheme/lineage")[0]).isEqualTo(1);

		// The bundle alone rebuilds the scheme to its stamped hash.
		Path bundled = bundleDir.resolve("schemes");
		FieldAwareLookup fromBundle = new FieldAwareLookup("Q", bundled);
		ReplaySnapshot.Selected again = new ReplaySnapshot.Selected(bundled.resolve(sel.rel()), sel.rel(),
				new int[] { 4, 4, 4 }, 49, List.of("Q"), fields);
		ObjectNode replayed = ReplaySnapshot.replayOne(again, fromBundle, LineageReplayer.withDefaultPool(fromBundle),
				UpstreamRepositoryRegistry.get(), 16, null);
		assertThat(replayed.path("status").asString()).isEqualTo("ok");
		assertThat(replayed.path("replayed_hash").asString()).isEqualTo(kronHash);
	}

	/**
	 * An F2-only stub over an F2-only atom replays: each scheme is replayed in its own field universe
	 * ({@link ReplaySnapshot.Engines}). Through the run's single Q lookup, the ⟨8,8,8⟩=329 and
	 * ⟨16,16,16⟩=2209 F2 stubs (over AlphaTensor's F2 ⟨2,2,2⟩ / ⟨4,4,4⟩=47) failed "pinned ref no longer
	 * resolves" (2026-12-26): a Q lookup never admits an F2-only leaf.
	 */
	@Test
	void an_f2_only_stub_replays_in_the_f2_universe() throws Exception {
		List<String> f2 = List.of("F2");
		NonCubicBilinearAlgorithm strassen = SchemeIO.read(SchemeResolver
				.byHint("src/main/resources/catalog/schemes/known/section2/strassen-2x2x2_m7_a18.json"));
		Path atom = Files.createDirectories(root.resolve("known/section2")).resolve("strassen-f2.json");
		SchemeIO.write(strassen, atom.toFile());
		// SchemeIO.write stamps the six fields Strassen's integers prove (ProvenFields); this fixture needs an
		// atom ONLY the F2 universe sees, so its claim is cut to [F2] afterwards (an under-claimed F2 leaf).
		SchemeIO.updateFields(atom.toFile(), java.util.Map.of("fields", f2), List.of("fields", "fields_not"), true);
		String ref = "2x2x2@" + SchemeIO.shortHash(strassen);
		JsonMapper mapper = JsonMapper.builder().build();
		ObjectNode stubJson = (ObjectNode) mapper.readTree("{\"n\": [4, 4, 4], \"m\": 49, \"lineage\": {\"op\": \"KronProduct\", "
				+ "\"outer\": {\"op\": \"Atom\", \"ref\": \"" + ref + "\"}, \"inner\": {\"op\": \"Atom\", \"ref\": \"" + ref + "\"}}}");

		ReplaySnapshot.Engine f2Engine = new ReplaySnapshot.Engines(root).forFields(f2);
		stubJson.put("hash", SchemeIO.contentHash(f2Engine.replayer().replay(SchemeIO.readLineage(stubJson).orElseThrow())));
		stubJson.set("fields", mapper.valueToTree(f2));
		stubJson.put("scheme_type", "stub");
		Path stub = Files.createDirectories(root.resolve("derived/section4")).resolve("4x4x4-r49-f2.json");
		Files.writeString(stub, MatrixJsonFormatter.format(stubJson));

		assertThat(ReplaySnapshot.Engines.universe(f2)).isEqualTo("F2");
		assertThat(ReplaySnapshot.Engines.universe(List.of("F2", "F3", "Z", "Q", "R", "C"))).isEqualTo("Q");
		ReplaySnapshot.Selected sel = new ReplaySnapshot.Selected(stub, "derived/section4/4x4x4-r49-f2.json",
				new int[] { 4, 4, 4 }, 49, List.of("F2"), f2);
		ReplaySnapshot.Engine e = new ReplaySnapshot.Engines(root).forFields(sel.fields());
		ObjectNode row = ReplaySnapshot.replayOne(sel, e.lookup(), e.replayer(), UpstreamRepositoryRegistry.get(), 16, null);
		assertThat(row.path("status").asString()).as(row.toString()).isEqualTo("ok");
		// The bug: a Q lookup cannot see the F2-only atom.
		FieldAwareLookup q = new FieldAwareLookup("Q", root);
		ObjectNode viaQ = ReplaySnapshot.replayOne(sel, q, LineageReplayer.withDefaultPool(q), UpstreamRepositoryRegistry.get(), 16, null);
		assertThat(viaQ.path("status").asString()).isEqualTo("replay-error");
	}
	@Test
	void rotation_samples_only_derived_stubs_above_the_threshold_and_every_slot_covers_them_once() {
		List<ReplaySnapshot.Selected> all = new ArrayList<>();
		for (int i = 0; i < 60; i++) {
			int d = i % 3 == 0 ? 20 : 40;
			int storage = i % 5 == 0 ? 1 : 0; // a pin every fifth file
			all.add(new ReplaySnapshot.Selected(root.resolve("f" + i), "s/f" + i, new int[] { d, d, d }, 10 + i,
					List.of("Q"), List.of("Q"), storage));
		}
		Set<String> sampledAcrossSlots = new HashSet<>();
		for (int slot = 0; slot < 4; slot++) {
			List<ReplaySnapshot.Selected> kept = ReplaySnapshot.sampleComposites(all, 32, slot, 4);
			for (ReplaySnapshot.Selected s : all) {
				boolean always = s.maxDim() <= 32 || s.storage() != 0;
				if (always) assertThat(kept).as("dim ≤ 32 and pins are always replayed").contains(s);
			}
			kept.stream().filter(s -> s.maxDim() > 32 && s.storage() == 0).forEach(s ->
					assertThat(sampledAcrossSlots.add(s.rel())).as("a stub falls in exactly one slot").isTrue());
		}
		long stubsAbove = all.stream().filter(s -> s.maxDim() > 32 && s.storage() == 0).count();
		assertThat(sampledAcrossSlots).as("the slots together cover every stub above 32").hasSize((int) stubsAbove);
		assertThat(ReplaySnapshot.sampleComposites(all, 32, 0, 1)).as("one bucket = full replay").isEqualTo(all);
	}

	@Test
	void rotation_defaults_to_the_calendar_quarter_and_parses_k_of_n() {
		int[] q1 = ReplaySnapshot.parseRotation(null, java.time.LocalDate.of(2027, 1, 15));
		int[] q2 = ReplaySnapshot.parseRotation(null, java.time.LocalDate.of(2027, 4, 1));
		assertThat(q1[1]).isEqualTo(12);
		assertThat(Math.floorMod(q2[0] - q1[0], 12)).as("consecutive quarters take consecutive slots").isEqualTo(1);
		assertThat(ReplaySnapshot.parseRotation("3/7", java.time.LocalDate.now())).containsExactly(2, 7);
		org.assertj.core.api.Assertions.assertThatThrownBy(() -> ReplaySnapshot.parseRotation("0/4", java.time.LocalDate.now()))
				.isInstanceOf(IllegalArgumentException.class);
	}
}
