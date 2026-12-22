package eu.solven.matmul.recombination;

import static org.assertj.core.api.Assertions.assertThat;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;

import org.junit.jupiter.api.AfterEach;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.catalog.SchemeResolver;
import eu.solven.matmul.io.UpstreamPin;

/**
 * 2026-12-21: once ~2.7k third-party copies became pin stubs, {@code extendedPool(5)} read every file
 * above the cap to hash it against the proven-base list — i.e. downloaded every pin: one
 * {@code TestPoolFieldFilter} run fetched 3.9k files (3 GB, 27 min) into an empty cache. An unproven pin
 * stub above the cap must be skipped on its stamped shape and hash, without touching its bytes.
 */
class TestExtendedPoolSkipsUnprovenPins {
	@TempDir
	Path cache;
	@TempDir
	Path root;

	private String previousCache;

	@BeforeEach
	void emptyCacheNoFetch() {
		previousCache = System.getProperty("matmul.upstream.cache");
		System.setProperty("matmul.upstream.cache", cache.toString());
	}

	@AfterEach
	void restore() {
		if (previousCache == null) System.clearProperty("matmul.upstream.cache");
		else System.setProperty("matmul.upstream.cache", previousCache);
	}

	@Test
	void an_unproven_pin_stub_above_the_cap_is_skipped_without_its_bytes() throws Exception {
		NonCubicBilinearAlgorithm s = SchemeIO.read(SchemeResolver
				.byHint("src/main/resources/catalog/schemes/known/section2/strassen-2x2x2_m7_a18.json"));
		// The bytes are nowhere (not cached, the repository does not exist): any read would fail or hang.
		UpstreamPin pin = new UpstreamPin("nobody-xyz/no-such-repo", "ZT", "0123456789abcdef0123456789abcdef01234567",
				"2x2x2_m7.json", "0".repeat(64));
		Path section = Files.createDirectories(root.resolve("known/section2"));
		Path stub = section.resolve("2x2x2-r7-pinned-0000000.json");
		SchemeIO.writeStub(s, stub.toFile(), new Lineage.Atom(pin.ref()), List.of("F2", "F3", "Z", "Q", "R", "C"));

		assertThat(BlockSplitSearch.pinStubAboveCapNotProven(stub.toFile(), 1, null)).isTrue();
		assertThat(BlockSplitSearch.pinStubAboveCapNotProven(stub.toFile(), 2, null))
				.as("within the cap it is read as before").isFalse();

		long t0 = System.nanoTime();
		List<BlockSplitSearch.NamedBase> pool = BlockSplitSearch.extendedPool(1, "Q", root, null);
		assertThat((System.nanoTime() - t0) / 1_000_000L).as("no network attempt").isLessThan(10_000L);
		assertThat(pool).noneMatch(nb -> nb.label().contains("pinned"));
		try (var files = Files.list(cache)) {
			assertThat(files.count()).as("nothing fetched").isZero();
		}
	}
}
