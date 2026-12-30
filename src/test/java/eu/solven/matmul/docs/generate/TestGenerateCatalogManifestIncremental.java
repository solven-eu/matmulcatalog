package eu.solven.matmul.docs.generate;

import static org.assertj.core.api.Assertions.assertThat;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;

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
 * The manifest's metrics cache ({@link ManifestIntrinsics.Cache}, {@code --metrics-cache}) must never change a
 * byte of the output: a run served from the cache writes what a full run writes, and a scheme file whose bytes
 * changed is decoded again, not served a stale row.
 *
 * <p>Why it exists: decoding ~6,000 pin stubs (8.9 GB of upstream JSON, downloaded one at a time on a cold CI
 * runner) was 97% of a regeneration — 55 min on CI, 2026-12-30. A warm cache decodes none. The silent failure
 * this guards against is the other direction: a cache that serves values for a file that changed.</p>
 *
 * <p>Offline: the upstream cache is a temp directory seeded with the pinned bytes.</p>
 */
class TestGenerateCatalogManifestIncremental {
	@TempDir
	Path upstream;
	@TempDir
	Path tmp;

	private String previousCache;

	@BeforeEach
	void useTempCache() {
		previousCache = System.getProperty("matmul.upstream.cache");
		System.setProperty("matmul.upstream.cache", upstream.toString());
	}

	@AfterEach
	void restoreCache() {
		if (previousCache == null) System.clearProperty("matmul.upstream.cache");
		else System.setProperty("matmul.upstream.cache", previousCache);
	}

	private static NonCubicBilinearAlgorithm strassen() throws Exception {
		return SchemeIO.read(SchemeResolver
				.byHint("src/main/resources/catalog/schemes/known/section2/strassen-2x2x2_m7_a18.json"));
	}

	/** Seed the upstream cache with {@code alg}'s bytes; the pin naming them. */
	private UpstreamPin seed(NonCubicBilinearAlgorithm alg, String path) throws Exception {
		Path plain = tmp.resolve("plain-" + path.replace('/', '_'));
		SchemeIO.write(alg, plain.toFile());
		byte[] raw = Files.readAllBytes(plain);
		Files.delete(plain);
		String sha = UpstreamPin.sha256(raw);
		Files.write(upstream.resolve(sha), raw);
		return new UpstreamPin("someone/some_repo", "Z", "0123456789abcdef0123456789abcdef01234567", path, sha);
	}

	private static void pinStub(NonCubicBilinearAlgorithm alg, UpstreamPin pin, Path file) throws Exception {
		Files.createDirectories(file.getParent());
		SchemeIO.writeStub(alg, file.toFile(), new Lineage.Atom(pin.ref()), List.of("Z", "Q", "R", "C"));
	}

	/** Every file the run wrote (index + shards), by path relative to the output dir. */
	private static Map<String, String> outputOf(Path dir) throws Exception {
		Map<String, String> out = new TreeMap<>();
		try (var s = Files.walk(dir)) {
			for (Path p : s.filter(Files::isRegularFile).toList()) {
				out.put(dir.relativize(p).toString(), Files.readString(p));
			}
		}
		return out;
	}

	private static GenerateCatalogManifest.Stats run(Path schemes, Path outDir, Path cache) throws Exception {
		Files.createDirectories(outDir);
		GenerateCatalogManifest.Options o = GenerateCatalogManifest.Options.full();
		if (cache != null) o = o.withMetricsCache(cache, false);
		return GenerateCatalogManifest.run(schemes, outDir.resolve("catalog.json"), o);
	}

	@Test
	void cached_runs_write_the_full_run_bytes_and_a_changed_file_is_recomputed() throws Exception {
		Path schemes = tmp.resolve("schemes");
		Path known = Files.createDirectories(schemes.resolve("known/section3"));
		Files.createDirectories(schemes.resolve("known/section2"));
		// An explicit file (computed inline, never cached) and two pin stubs without stamped additions.
		SchemeIO.write(strassen(), schemes.resolve("known/section2/2x2x2-r7-strassen-0000000.json").toFile());
		NonCubicBilinearAlgorithm naive223 = NonCubicBilinearAlgorithm.naive(2, 2, 3);
		pinStub(naive223, seed(naive223, "a/2x2x3_m12_Z.json"), known.resolve("2x2x3-r12-pinned-0000000.json"));
		NonCubicBilinearAlgorithm naive233 = NonCubicBilinearAlgorithm.naive(2, 3, 3);
		Path changing = known.resolve("2x3x3-r18-pinned-0000000.json");
		pinStub(naive233, seed(naive233, "a/2x3x3_m18_Z.json"), changing);
		Path cache = tmp.resolve("metrics.json.gz");

		GenerateCatalogManifest.Stats full = run(schemes, tmp.resolve("full"), null);
		assertThat(full.pins()).isEqualTo(2);
		assertThat(full.pinsDecoded()).isEqualTo(2);

		GenerateCatalogManifest.Stats cold = run(schemes, tmp.resolve("cold"), cache);
		assertThat(cold.pinsFromCache()).isZero();
		assertThat(cold.pinsDecoded()).isEqualTo(2);
		assertThat(outputOf(tmp.resolve("cold"))).isEqualTo(outputOf(tmp.resolve("full")));

		GenerateCatalogManifest.Stats warm = run(schemes, tmp.resolve("warm"), cache);
		assertThat(warm.pinsFromCache()).as("unchanged pins are never decoded again").isEqualTo(2);
		assertThat(warm.pinsDecoded()).isZero();
		assertThat(outputOf(tmp.resolve("warm"))).isEqualTo(outputOf(tmp.resolve("full")));

		// The file's bytes change (it now pins Strassen's ⟨2,2,2⟩, other upstream bytes): only it is decoded again.
		NonCubicBilinearAlgorithm other = strassen();
		pinStub(other, seed(other, "a/2x2x2_m7_Z.json"), changing);
		GenerateCatalogManifest.Stats changed = run(schemes, tmp.resolve("changed"), cache);
		assertThat(changed.pinsFromCache()).isEqualTo(1);
		assertThat(changed.pinsDecoded()).as("the changed file is decoded, not served from the cache").isEqualTo(1);
		run(schemes, tmp.resolve("full2"), null);
		assertThat(outputOf(tmp.resolve("changed"))).isEqualTo(outputOf(tmp.resolve("full2")));
		assertThat(outputOf(tmp.resolve("changed"))).isNotEqualTo(outputOf(tmp.resolve("full")));
	}

	@Test
	void a_cache_written_by_other_code_is_ignored() throws Exception {
		Path file = tmp.resolve("metrics.json.gz");
		ManifestIntrinsics.Cache c = ManifestIntrinsics.Cache.empty();
		c.put("k", new ManifestIntrinsics.Intrinsic(true, 18, "h", true, null, null, null, null));
		c.save(file, false);
		assertThat(ManifestIntrinsics.Cache.load(file).get("k")).isNotNull();

		// Same entries, another code fingerprint (as after a change to a decoder): nothing is served.
		String json = new String(new java.util.zip.GZIPInputStream(Files.newInputStream(file)).readAllBytes(),
				java.nio.charset.StandardCharsets.UTF_8);
		try (var out = new java.util.zip.GZIPOutputStream(Files.newOutputStream(file))) {
			out.write(json.replaceFirst("\"code\":\"[0-9a-f]+\"", "\"code\":\"other\"")
					.getBytes(java.nio.charset.StandardCharsets.UTF_8));
		}
		assertThat(ManifestIntrinsics.Cache.load(file).get("k")).isNull();
	}
}
