package eu.solven.matmul.search;

import static org.assertj.core.api.Assertions.assertThat;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.stream.Collectors;

import org.junit.jupiter.api.AfterEach;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import eu.solven.matmul.catalog.FieldAwareLookup;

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

	/** Walks every stub of the catalog: runs in CI's catalog-iterating job, not the fast one. */
	@Test
	@org.junit.jupiter.api.Tag("catalog-iterating")
	public void the_catalog_lineage_graph_is_acyclic() throws Exception {
		long t0 = System.currentTimeMillis();
		LineageGraph g = LineageGraph.scan(Path.of("src/main/resources/catalog/schemes"),
				LineageReplayer.withDefaultPool(new FieldAwareLookup("Q")));
		List<List<Path>> cycles = g.cycles();
		System.out.println("lineage DAG: " + g.stubs() + " stubs, " + g.leaves() + " leaves, " + g.edgeCount()
				+ " stub→stub edges, " + cycles.size() + " cycles, " + (System.currentTimeMillis() - t0) + " ms");
		assertThat(g.stubs()).as("the catalog has stubs (is the submodule checked out?)").isGreaterThan(1000);
		assertThat(cycles.stream().map(TestLineageDagAcyclic::names).toList()).isEmpty();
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

	private static String names(List<Path> cycle) {
		return cycle.stream().map(p -> p.getFileName().toString()).collect(Collectors.joining(" → "));
	}
}
