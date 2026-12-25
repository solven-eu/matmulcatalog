package eu.solven.matmul.search;

import static org.assertj.core.api.Assertions.assertThat;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.stream.Collectors;

import org.junit.jupiter.api.AfterEach;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.SchemeIO;

/**
 * The catalog's lineage graph over files ({@link LineageGraph}) must be a DAG: a cycle between
 * stubs makes replay recurse forever, and the moving-leaf fallback then silently replays a worse
 * scheme. Until this test, acyclicity was only checked when the materialiser wrote a stub, at
 * replay time, and on the scheduled {@code --check=rank} run; a stub written by a migrator or by
 * hand could merge with a cycle, and the {@code DetectCyclicStubs} driver had silently gone blind
 * (it scanned a filename prefix retired in 2026-06).
 */
public class TestLineageDagAcyclic {

	private String pinsMode;

	@BeforeEach
	void noNetwork() {
		pinsMode = System.getProperty("matmul.lookup.pins");
		// Pins off: an upstream pin stub is then classified as a stub with no outgoing edge
		// instead of being decoded and hashed. It has no edge either way (its recipe is an
		// external file), so the cycle structure is the same — and the scan skips gunzipping
		// and hashing every big upstream file (that was 3/4 of a 200 s run).
		System.setProperty("matmul.lookup.pins", "off");
	}

	@AfterEach
	void restore() {
		if (pinsMode == null) System.clearProperty("matmul.lookup.pins");
		else System.setProperty("matmul.lookup.pins", pinsMode);
	}

	/**
	 * Provenance loops through an explicit file (matrices + lineage) known on 2026-12-25, keyed by
	 * {@link #cycleKey}. They replay today (the matrices end the descent) but their recorded
	 * derivation is circular. Both are SAME-CONTENT TWINS: the derived file carries the hash of an
	 * imported one ({@code 3x3x6-r40-smirnov13-d246191}, {@code 8x14x16-r1104-perminov_Q-a062784}),
	 * and the moving leaf (legacy stem / bare shape) resolves to the derived twin, whose lineage
	 * points back. {@code FreezeLineageLeaves} does NOT remove them: it rewrites stubs only, and
	 * freezing the stub's leaf pins the same loop. The repair is in the schemes repository: point the
	 * explicit file's lineage at the import (or retire the derived twin). This list may only shrink;
	 * an entry that no longer loops is reported so it gets deleted.
	 */
	static final Map<String, String> KNOWN_EXPLICIT_LOOPS = Map.of(
			"3x3x6-r40-derived-d246191.json | 3x3x7-r49-derived-00460b6.json",
			"explicit ⟨3,3,7⟩ = ConcatCols(naive, legacy stem 3x3x6-r40-smirnov13-d246191) → resolves to the derived"
					+ " twin d246191 (explicit), = Project(3x3x7@00460b6). Twin of Smirnov 2013's ⟨3,3,6⟩=40.",
			"8x14x16-r1104-derived-a062784.json | 8x14x17-r1216-derived-d91a546.json",
			"explicit ⟨8,14,16⟩ a062784 = Project(bare 8x14x17) → stub d91a546 = ConcatCols(naive, bare 8x14x16) →"
					+ " back to a062784. Twin of Perminov's Q ⟨8,14,16⟩=1104.");

	/** Walks every stub of the catalog: runs in CI's catalog-iterating job, not the fast one. */
	@Test
	@org.junit.jupiter.api.Tag("catalog-iterating")
	public void the_catalog_lineage_graph_is_acyclic() throws Exception {
		long t0 = System.currentTimeMillis();
		Path root = Path.of("src/main/resources/catalog/schemes");
		LineageReplayer replayer = LineageReplayer.withDefaultPool(new FieldAwareLookup("Q"));
		LineageGraph g = LineageGraph.scan(root, replayer);
		List<List<Path>> cycles = g.cycles();
		System.out.println("lineage DAG: " + g.stubs() + " stubs, " + g.leaves() + " leaves, " + g.edgeCount()
				+ " stub→stub edges, " + cycles.size() + " cycles, " + (System.currentTimeMillis() - t0) + " ms");
		assertThat(g.stubs()).as("the catalog has stubs (is the submodule checked out?)").isGreaterThan(1000);
		assertThat(cycles.stream().map(TestLineageDagAcyclic::names).toList()).isEmpty();

		// Provenance: explicit files with a lineage are nodes too, and every leaf is an edge to
		// the file it reads. Any cycle here passes through an explicit file (the replay graph
		// above has none), so a lineage-replaying consumer would loop.
		long t1 = System.currentTimeMillis();
		LineageGraph prov = LineageGraph.scanProvenance(root, replayer);
		List<List<Path>> loops = prov.cycles();
		System.out.println("lineage provenance: " + prov.stubs() + " nodes (" + prov.explicitNodes().size()
				+ " explicit), " + prov.edgeCount() + " edges, " + loops.size() + " cycles, "
				+ (System.currentTimeMillis() - t1) + " ms");
		loops.forEach(c -> System.out.println("  provenance cycle: " + names(c)));
		Set<String> found = loops.stream().map(TestLineageDagAcyclic::cycleKey).collect(Collectors.toSet());
		KNOWN_EXPLICIT_LOOPS.keySet().stream().filter(k -> !found.contains(k)).forEach(k -> System.out
				.println("  STALE allow-list entry (no longer loops, delete it from KNOWN_EXPLICIT_LOOPS): " + k));
		assertThat(found).as("new provenance loop(s) through an explicit file: repair the lineage,"
				+ " never extend KNOWN_EXPLICIT_LOOPS").isSubsetOf(KNOWN_EXPLICIT_LOOPS.keySet());
	}

	@Test
	public void a_pin_cycle_between_two_stubs_is_found(@TempDir Path tmp) throws Exception {
		Path dir = Files.createDirectories(tmp.resolve("schemes/derived/section3"));
		String a = "a".repeat(64), b = "b".repeat(64), c = "c".repeat(64), d = "d".repeat(64);
		stub(dir.resolve("2x2x3-r11-a.json"), a, "2x2x3@" + b.substring(0, 7));
		stub(dir.resolve("2x2x3-r11-b.json"), b, "2x2x3@" + a.substring(0, 7));
		stub(dir.resolve("2x2x3-r11-c.json"), c, "2x2x3@" + a.substring(0, 7)); // reaches the cycle
		stub(dir.resolve("2x2x3-r12-d.json"), d, "naive-2x2x3"); // built in code: a sink
		LineageGraph g = LineageGraph.scan(tmp.resolve("schemes"),
				LineageReplayer.withDefaultPool(new FieldAwareLookup("Q", tmp.resolve("schemes"))));
		assertThat(g.stubs()).isEqualTo(4);
		assertThat(g.cycles()).hasSize(1);
		assertThat(names(g.cycles().get(0))).contains("2x2x3-r11-a.json").contains("2x2x3-r11-b.json");
		assertThat(g.reachingCycles().stream().map(p -> p.getFileName().toString()))
				.containsExactlyInAnyOrder("2x2x3-r11-a.json", "2x2x3-r11-b.json", "2x2x3-r11-c.json");
	}

	@Test
	public void a_stub_pinned_to_itself_is_a_cycle(@TempDir Path tmp) throws Exception {
		Path dir = Files.createDirectories(tmp.resolve("schemes/derived/section3"));
		String a = "e".repeat(64);
		stub(dir.resolve("2x2x3-r11-e.json"), a, "2x2x3@" + a.substring(0, 7));
		LineageGraph g = LineageGraph.scan(tmp.resolve("schemes"),
				LineageReplayer.withDefaultPool(new FieldAwareLookup("Q", tmp.resolve("schemes"))));
		assertThat(g.cycles()).hasSize(1);
	}

	/**
	 * The 2026-12-25 gap: a loop through an EXPLICIT file (matrices + lineage) is invisible to the
	 * replay graph (the matrices end the descent) but is a cycle of provenance. Mirrors the real
	 * ⟨3,3,7⟩ 00460b6 ↔ ⟨3,3,6⟩ d246191 loop: the explicit file's lineage names a legacy stem
	 * (a moving leaf) that resolves to a stub whose lineage pins the explicit file back.
	 */
	@Test
	public void a_loop_through_an_explicit_file_is_a_provenance_cycle(@TempDir Path tmp) throws Exception {
		Path dir = Files.createDirectories(tmp.resolve("schemes/derived/section3"));
		NonCubicBilinearAlgorithm x = NonCubicBilinearAlgorithm.naive(2, 2, 3);
		String hashX = SchemeIO.contentHash(x);
		Path explicit = dir.resolve("2x2x3-r12-explicit.json");
		SchemeIO.write(x, explicit.toFile(), new Lineage.ConcatCols(new Lineage.Atom("naive-2x2x1"),
				new Lineage.Atom("2x2x2-r8-legacy-abcdef0")));
		// The lookup is content-driven: without fields[] the explicit file is invisible under Q.
		SchemeIO.updateFields(explicit.toFile(), Map.of("fields", List.of("Z", "Q", "R", "C")), List.of(), true);
		Path stub = dir.resolve("2x2x2-r8-stub.json");
		Files.writeString(stub, """
				{
				  "lineage": {
				    "op": "Project",
				    "keepN": [0, 1],
				    "keepM": [0, 1],
				    "keepP": [0, 1],
				    "child": {"op": "Atom", "ref": "2x2x3@%s"}
				  },
				  "n": [2, 2, 2],
				  "m": 8,
				  "fields": ["Q", "R", "C"],
				  "source": "test",
				  "scheme_type": "stub",
				  "hash": "%s"
				}
				""".formatted(hashX.substring(0, 7), "f".repeat(64)));
		LineageReplayer replayer = LineageReplayer.withDefaultPool(new FieldAwareLookup("Q", tmp.resolve("schemes")));

		// The replay graph does not see it: the stub's pin reads matrices, the explicit file is no node.
		assertThat(LineageGraph.scan(tmp.resolve("schemes"), replayer).cycles()).isEmpty();

		LineageGraph g = LineageGraph.scanProvenance(tmp.resolve("schemes"), replayer);
		assertThat(g.stubs()).isEqualTo(2);
		assertThat(g.explicitNodes()).containsExactly(explicit.toAbsolutePath().normalize());
		assertThat(g.cycles()).hasSize(1);
		assertThat(names(g.cycles().get(0))).contains("2x2x3-r12-explicit.json").contains("2x2x2-r8-stub.json");
		assertThat(cycleKey(g.cycles().get(0))).isEqualTo("2x2x2-r8-stub.json | 2x2x3-r12-explicit.json");
	}

	private static void stub(Path f, String hash, String leafRef) throws Exception {
		int m = f.getFileName().toString().contains("r12") ? 12 : 11;
		Files.writeString(f, """
				{
				  "lineage": {"op": "Atom", "ref": "%s"},
				  "n": [2, 2, 3],
				  "m": %d,
				  "fields": ["Q", "R", "C"],
				  "source": "test",
				  "scheme_type": "stub",
				  "hash": "%s"
				}
				""".formatted(leafRef, m, hash));
	}

	/** A cycle's identity independent of where the DFS entered it: its file names, sorted. */
	static String cycleKey(List<Path> cycle) {
		return cycle.stream().map(p -> p.getFileName().toString()).sorted().collect(Collectors.joining(" | "));
	}

	private static String names(List<Path> cycle) {
		return cycle.stream().map(p -> p.getFileName().toString()).collect(Collectors.joining(" → "));
	}
}
