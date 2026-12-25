package eu.solven.matmul.docs.verify;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Set;
import java.util.stream.Collectors;

import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.search.LineageGraph;
import eu.solven.matmul.search.LineageReplayer;

/**
 * Detect (and optionally delete) lineage CYCLES between stubs — the corruption that makes
 * {@code LineageReplayer} recurse forever (a catchable {@code IllegalStateException} thanks to
 * its cycle guard, previously a {@code StackOverflowError}), or, through the moving-leaf
 * fallback, silently replay a worse scheme.
 *
 * <p>The graph is {@link LineageGraph}: over FILES, with edges computed by the replayer's own
 * leaf grammar ({@link LineageReplayer#stubDescent}), so orientation aliases (the canonical
 * ⟨26,29,28⟩ corruption referenced ⟨26,28,29⟩, the same file) and pins to stubs are followed
 * exactly as a replay would. Until 2026-12-22 this driver kept its own grammar: it only scanned
 * files named {@code derived_recursive-*} (a naming retired in 2026-06) and read shapes out of
 * ref strings, ignoring {@code @hash} pins — so it scanned nothing and reported no cycle. The
 * guard is now {@code TestLineageDagAcyclic}; this driver is for diagnosis and repair.</p>
 *
 * <p>A stub is <b>bad</b> if it is on a cycle OR can transitively reach one — its replay would
 * throw. We report the cycles and the full bad set, and with {@code --delete} remove them (the
 * gap sweep then refills the shapes cleanly).</p>
 *
 * <pre>mvn -q -ntp exec:java -Dexec.mainClass=eu.solven.matmul.docs.verify.DetectCyclicStubs [-Dexec.args=--delete]</pre>
 */
public final class DetectCyclicStubs {
	private DetectCyclicStubs() {}

	public static void main(String[] args) throws Exception {
		boolean delete = List.of(args).contains("--delete");
		Path root = Path.of("src/main/resources/catalog/schemes");
		long t0 = System.currentTimeMillis();
		LineageGraph graph = LineageGraph.scan(root, LineageReplayer.withDefaultPool(new FieldAwareLookup("Q")));
		List<List<Path>> cycles = graph.cycles();
		Set<Path> bad = graph.reachingCycles();
		System.out.println("stubs " + graph.stubs() + ", leaves " + graph.leaves() + ", stub→stub edges "
				+ graph.edgeCount() + ", " + (System.currentTimeMillis() - t0) + " ms");
		System.out.println("cycles found: " + cycles.size());
		for (List<Path> c : cycles.subList(0, Math.min(15, cycles.size()))) {
			System.out.println("  " + c.stream().map(p -> p.getFileName().toString()).collect(Collectors.joining(" → ")));
		}
		System.out.println("stubs on or reaching a cycle (bad): " + bad.size());
		if (delete) {
			int deleted = 0;
			for (Path p : bad) {
				if (Files.deleteIfExists(p)) deleted++;
			}
			System.out.println("DELETED " + deleted + " stubs. Re-sweep by gap to refill.");
		} else if (!bad.isEmpty()) {
			System.out.println("(dry run — pass --delete to remove the " + bad.size() + " bad stubs)");
		}
	}
}
