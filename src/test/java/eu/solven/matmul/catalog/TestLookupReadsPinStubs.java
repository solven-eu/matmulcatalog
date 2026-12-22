package eu.solven.matmul.catalog;

import static org.assertj.core.api.Assertions.assertThat;

import java.io.ByteArrayOutputStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.zip.GZIPOutputStream;

import org.junit.jupiter.api.AfterEach;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.io.UpstreamPin;

/**
 * A pinned upstream scheme is explicit content stored elsewhere, so {@link FieldAwareLookup#find}
 * must return it. Until 2026-12-22 {@code parseCached} returned null for every stub, pins included:
 * turning a copy into a pin (the policy since 2026-12) silently replaced it, in every search's
 * sub-block resolver, by the next-best explicit file — or by nothing. Offline: the cache is seeded.
 */
class TestLookupReadsPinStubs {
	@TempDir
	Path cache;
	@TempDir
	Path root;

	/** The cache in force before this test (a suite run with -Dmatmul.upstream.cache must keep it). */
	private String previousCache;

	@BeforeEach
	void useTempCache() {
		previousCache = System.getProperty("matmul.upstream.cache");
		System.setProperty("matmul.upstream.cache", cache.toString());
	}

	@AfterEach
	void restoreCache() {
		if (previousCache == null) System.clearProperty("matmul.upstream.cache");
		else System.setProperty("matmul.upstream.cache", previousCache);
	}

	@Test
	void find_returns_the_scheme_a_pin_stub_names() throws Exception {
		NonCubicBilinearAlgorithm strassen = SchemeIO.read(SchemeResolver
				.byHint("src/main/resources/catalog/schemes/known/section2/strassen-2x2x2_m7_a18.json"));
		Path plain = root.resolve("plain.json");
		SchemeIO.write(strassen, plain.toFile());
		ByteArrayOutputStream bos = new ByteArrayOutputStream();
		try (GZIPOutputStream gz = new GZIPOutputStream(bos)) {
			gz.write(Files.readAllBytes(plain));
		}
		Files.delete(plain);
		byte[] raw = bos.toByteArray();
		String sha = UpstreamPin.sha256(raw);
		Files.write(cache.resolve(sha), raw);
		UpstreamPin pin = new UpstreamPin("someone/some_repo", "Z", "0123456789abcdef0123456789abcdef01234567",
				"large/2x2x2_m7_Z.json.gz", sha);

		Path section = Files.createDirectories(root.resolve("known/section2"));
		SchemeIO.writeStub(strassen, section.resolve("2x2x2-r7-pinned-0000000.json").toFile(),
				new Lineage.Atom(pin.ref()), List.of("F2", "F3", "Z", "Q", "R", "C"));

		// The pool / base loaders read files through SchemeIO.read: a pin stub must decode there too.
		NonCubicBilinearAlgorithm read = SchemeIO.read(section.resolve("2x2x2-r7-pinned-0000000.json").toFile());
		assertThat(SchemeIO.contentHash(read)).isEqualTo(SchemeIO.contentHash(strassen));

		FieldAwareLookup lookup = new FieldAwareLookup("Q", root);
		assertThat(lookup.find(2, 2, 2)).as("the pin stub is the only ⟨2,2,2⟩ in this catalog").isPresent();
		assertThat(lookup.find(2, 2, 2).get().r).isEqualTo(7);
		assertThat(SchemeIO.contentHash(lookup.find(2, 2, 2).get())).isEqualTo(SchemeIO.contentHash(strassen));
	}
}
