package eu.solven.matmul.catalog;

import static org.assertj.core.api.Assertions.assertThat;

import java.nio.file.Files;
import java.nio.file.Path;

import org.junit.jupiter.api.AfterEach;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import eu.solven.matmul.NonCubicBilinearAlgorithm;

/**
 * The disk layer of the replay cache ({@link ReplayCache}): an entry round-trips to the same content
 * hash, and an entry whose bytes do not hash to its name (truncated, tampered, a different scheme
 * filed under the wrong key) is never served — it is dropped. Since 2026-12-25 derived schemes are
 * stored as stubs whatever their size, so this cache stands in for the explicit matrices the catalog
 * used to hold: serving a wrong entry would silently put a different scheme into every search.
 */
class TestReplayCache {
	@TempDir
	Path cache;

	private String previous;

	@BeforeEach
	void useTempCache() {
		previous = System.getProperty("matmul.replay.cache");
		System.setProperty("matmul.replay.cache", cache.toString());
	}

	@AfterEach
	void restore() {
		if (previous == null) System.clearProperty("matmul.replay.cache");
		else System.setProperty("matmul.replay.cache", previous);
	}

	private static NonCubicBilinearAlgorithm strassen() throws Exception {
		return SchemeIO.read(SchemeResolver
				.byHint("src/main/resources/catalog/schemes/known/section2/strassen-2x2x2_m7_a18.json"));
	}

	@Test
	void round_trips_by_content_hash() throws Exception {
		NonCubicBilinearAlgorithm s = strassen();
		String hash = SchemeIO.contentHash(s);
		assertThat(ReplayCache.get(hash)).isEmpty();
		assertThat(ReplayCache.put(hash, s)).isTrue();
		assertThat(cache.resolve(hash + ".json")).isRegularFile();
		assertThat(ReplayCache.get(hash)).hasValueSatisfying(back -> {
			assertThat(SchemeIO.contentHash(back)).isEqualTo(hash);
			assertThat(back.r).isEqualTo(7);
		});
		// No temp file left behind by the atomic write.
		try (var files = Files.list(cache)) {
			assertThat(files.map(p -> p.getFileName().toString())).containsExactly(hash + ".json");
		}
	}

	@Test
	void refuses_to_file_a_scheme_under_another_hash() throws Exception {
		NonCubicBilinearAlgorithm s = strassen();
		String wrong = "0".repeat(64);
		assertThat(ReplayCache.put(wrong, s)).isFalse();
		assertThat(cache.resolve(wrong + ".json")).doesNotExist();
		assertThat(ReplayCache.put("abc1234", s)).as("a short prefix cannot be verified").isFalse();
	}

	@Test
	void drops_a_tampered_entry() throws Exception {
		NonCubicBilinearAlgorithm s = strassen();
		String hash = SchemeIO.contentHash(s);
		assertThat(ReplayCache.put(hash, s)).isTrue();
		// Another scheme's bytes under Strassen's name: ⟨2,2,2⟩ naive (r=8).
		Path entry = cache.resolve(hash + ".json");
		Files.writeString(entry, MatrixJsonFormatter.format(SchemeIO.toJsonSparse(NonCubicBilinearAlgorithm.naive(2, 2, 2))));
		assertThat(ReplayCache.get(hash)).isEmpty();
		assertThat(entry).as("a mismatching entry is deleted").doesNotExist();

		// A truncated entry: same.
		assertThat(ReplayCache.put(hash, s)).isTrue();
		String full = Files.readString(entry);
		Files.writeString(entry, full.substring(0, full.length() / 2));
		assertThat(ReplayCache.get(hash)).isEmpty();
		assertThat(entry).doesNotExist();
	}

	@Test
	void an_empty_property_disables_the_disk_layer() throws Exception {
		System.setProperty("matmul.replay.cache", "");
		NonCubicBilinearAlgorithm s = strassen();
		String hash = SchemeIO.contentHash(s);
		assertThat(ReplayCache.dir()).isEmpty();
		assertThat(ReplayCache.put(hash, s)).isFalse();
		assertThat(ReplayCache.get(hash)).isEmpty();
	}
}
