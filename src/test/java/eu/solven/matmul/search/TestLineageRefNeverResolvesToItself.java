package eu.solven.matmul.search;

import static org.assertj.core.api.Assertions.assertThat;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;

import org.junit.jupiter.api.AfterEach;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.io.UpstreamPin;

/**
 * The 2026-12-26 self-loop: {@code PinCopies} turned Perminov's ⟨4,7,8⟩ copy {@code 281318d} into a pin
 * stub, and the derived explicit ⟨4,8,7⟩ {@code derived-39ff712} — an all-ones Recombination of that base,
 * i.e. the same content re-oriented — became the only EXPLICIT holder of hash {@code 281318d} while pins
 * are not decoded ({@code matmul.lookup.pins=off}, the lineage DAG scan). Its own lineage pins
 * {@code 4x7x8@281318d…}, which then resolved to the file itself: a provenance self-cycle. With pins
 * decoded the result depended on the order of the shape's files (both holders carry a lineage, so the
 * "prefer the lineage-free twin" rule of #100 did not apply).
 *
 * <p>Mirrors it on a temporary catalog: a pin stub at ⟨2,2,3⟩ and a derived explicit ⟨2,3,2⟩ holding the
 * same content, whose lineage pins the pin's hash. The ref must resolve to the pin, with pins off and on,
 * whatever the order of the files; and a ref that only its own file holds is still reported as a cycle.</p>
 */
public class TestLineageRefNeverResolvesToItself {

	private static final String COMMIT = "0123456789abcdef0123456789abcdef01234567";

	@TempDir
	Path tmp;
	@TempDir
	Path cache;

	private String pinsMode;
	private String cacheDir;

	@BeforeEach
	void saveProperties() {
		pinsMode = System.getProperty("matmul.lookup.pins");
		cacheDir = System.getProperty("matmul.upstream.cache");
		System.setProperty("matmul.upstream.cache", cache.toString());
		FieldAwareLookup.invalidateCache();
	}

	@AfterEach
	void restoreProperties() {
		restore("matmul.lookup.pins", pinsMode);
		restore("matmul.upstream.cache", cacheDir);
		FieldAwareLookup.invalidateCache();
	}

	private static void restore(String key, String value) {
		if (value == null) System.clearProperty(key);
		else System.setProperty(key, value);
	}

	private Path schemes() {
		return tmp.resolve("schemes");
	}

	/** The source: an upstream pin stub of {@code x} at ⟨2,2,3⟩, its bytes seeded in the pin cache. */
	private Path writePin(NonCubicBilinearAlgorithm x) throws Exception {
		Path up = Files.createTempFile(tmp, "upstream", ".json");
		SchemeIO.write(x, up.toFile());
		byte[] raw = Files.readAllBytes(up);
		UpstreamPin pin = new UpstreamPin("dronperminov/FastMatrixMultiplication", "ZT", COMMIT,
				"schemes/results/ZT/2x2x3_m12_ZT.json", UpstreamPin.sha256(raw));
		Files.write(cache.resolve(pin.sha256()), raw);
		// "known/" sorts AFTER "derived/": the derived twin is met first, as the old rule had it win.
		Path f = Files.createDirectories(schemes().resolve("known/section3")).resolve("2x2x3-r12-perminov_ZT.json");
		SchemeIO.writeStub(x, f.toFile(), new Lineage.Atom(pin.ref()), List.of("Z", "Q", "R", "C"));
		return f;
	}

	/** The derived explicit twin: {@code x} re-oriented to ⟨2,3,2⟩, its lineage pinning {@code ref}. */
	private Path writeDerivedTwin(NonCubicBilinearAlgorithm x, String ref) throws Exception {
		Path f = Files.createDirectories(schemes().resolve("derived/section3")).resolve("2x3x2-r12-derived.json");
		SchemeIO.write(x.orientAs(2, 3, 2).orElseThrow(), f.toFile(), new Lineage.Dce(new Lineage.Atom(ref)));
		SchemeIO.updateFields(f.toFile(), Map.of("fields", List.of("Z", "Q", "R", "C")), List.of(), true);
		return f;
	}

	private static NonCubicBilinearAlgorithm scheme() {
		return NonCubicBilinearAlgorithm.naive(2, 2, 3);
	}

	@Test
	public void a_derived_twin_of_a_pin_resolves_its_own_ref_to_the_pin_with_pins_off() throws Exception {
		System.setProperty("matmul.lookup.pins", "off");
		NonCubicBilinearAlgorithm x = scheme();
		String h = SchemeIO.contentHash(x);
		Path pin = writePin(x);
		Path twin = writeDerivedTwin(x, "2x2x3@" + h);
		assertThat(SchemeIO.contentHash(SchemeIO.read(twin.toFile()).orientAs(2, 2, 3).orElseThrow()))
				.as("precondition: the twin holds the pin's content hash at ⟨2,2,3⟩").isEqualTo(h);

		LineageReplayer replayer = LineageReplayer.withDefaultPool(new FieldAwareLookup("Q", schemes()));
		for (String ref : List.of("2x2x3@" + h, "2x2x3@" + h.substring(0, 7))) {
			assertThat(replayer.leafFile(ref).map(TestLineageRefNeverResolvesToItself::abs)).as(ref)
					.contains(abs(pin));
			assertThat(replayer.leafFile(ref, twin).map(TestLineageRefNeverResolvesToItself::abs)).as(ref)
					.contains(abs(pin));
			LineageReplayer.LeafResolution leaf = replayer.classifyLeaf(ref, twin);
			assertThat(leaf.pinned() == null ? leaf.stubFile() : leaf.pinned().path()).as(ref)
					.satisfies(p -> assertThat(abs(p)).isNotEqualTo(abs(twin)));
		}

		LineageGraph g = LineageGraph.scanProvenance(schemes(), replayer);
		assertThat(g.cycles()).isEmpty();
		assertThat(g.edges().get(abs(twin))).containsExactly(abs(pin));
	}

	@Test
	public void a_decoded_pin_wins_over_its_derived_twin_whatever_the_file_order() throws Exception {
		System.setProperty("matmul.lookup.pins", "cached");
		NonCubicBilinearAlgorithm x = scheme();
		String h = SchemeIO.contentHash(x);
		Path pin = writePin(x);
		Path twin = writeDerivedTwin(x, "2x2x3@" + h);

		FieldAwareLookup lookup = new FieldAwareLookup("Q", schemes());
		assertThat(lookup.isSource(pin)).isTrue();
		assertThat(lookup.isSource(twin)).isFalse();
		assertThat(lookup.findByHash(2, 2, 3, h).map(ws -> abs(ws.path()))).contains(abs(pin));
		assertThat(lookup.findByHash(2, 2, 3, h.substring(0, 7)).map(ws -> abs(ws.path()))).contains(abs(pin));

		LineageReplayer replayer = LineageReplayer.withDefaultPool(lookup);
		assertThat(LineageGraph.scanProvenance(schemes(), replayer).cycles()).isEmpty();
	}

	/** No other holder: the exclusion leaves nothing, and the graph still reports the self-loop. */
	@Test
	public void a_ref_only_its_own_file_holds_is_still_a_reported_self_loop() throws Exception {
		System.setProperty("matmul.lookup.pins", "off");
		NonCubicBilinearAlgorithm x = scheme();
		String h232 = SchemeIO.contentHash(x.orientAs(2, 3, 2).orElseThrow());
		Path twin = writeDerivedTwin(x, "2x3x2@" + h232.substring(0, 7));

		LineageReplayer replayer = LineageReplayer.withDefaultPool(new FieldAwareLookup("Q", schemes()));
		assertThat(replayer.leafFile("2x3x2@" + h232.substring(0, 7)).map(TestLineageRefNeverResolvesToItself::abs))
				.contains(abs(twin));
		assertThat(replayer.classifyLeaf("2x3x2@" + h232.substring(0, 7), twin).cls())
				.isEqualTo(LineageReplayer.LeafClass.DANGLING_PIN);
		assertThat(LineageGraph.scanProvenance(schemes(), replayer).cycles()).hasSize(1);
	}

	private static Path abs(Path p) {
		return p.toAbsolutePath().normalize();
	}
}
