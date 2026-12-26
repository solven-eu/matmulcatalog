package eu.solven.matmul.search;

import static org.assertj.core.api.Assertions.assertThat;
import static org.assertj.core.api.Assertions.assertThatThrownBy;

import java.io.File;
import java.net.URI;
import java.net.http.HttpClient;
import java.net.http.HttpRequest;
import java.net.http.HttpResponse;
import java.nio.file.Files;
import java.nio.file.Path;
import java.time.Duration;
import java.util.stream.Stream;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.io.UpstreamPin;
import eu.solven.matmul.io.UpstreamPinStubs;
import eu.solven.matmul.verifiers.Verifier;
import org.junit.jupiter.api.AfterEach;
import org.junit.jupiter.api.Assumptions;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Tag;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;


/**
 * A scheme can be BUILT when the catalog holds a pin instead of a copy (the policy since
 * 2026-12-22): a derived stub whose lineage reaches an {@code Upstream(...)} leaf replays, from an
 * EMPTY pin cache, to the content hash it was stamped with. The fixture is
 * ⟨2,6,19⟩=177 = ConcatCols(⟨2,6,5⟩ AlphaEvolve, Recombination(⟨2,6,6⟩ pinned at mizopl/we-star),
 * ⟨2,6,8⟩ pinned at avivorly/matmul-explicit-schemes): two repositories, ~45 KB of downloads.
 *
 * <p>Network: these tests download from raw.githubusercontent.com. Offline they are SKIPPED, never
 * failed ({@link #assumeGithubReachable}). Tagged {@code network} so a run can exclude them
 * ({@code -Dsurefire.excludedGroups=...,network}); the default build keeps them, as CI has network.</p>
 */
@Tag("network")
class TestPinReplayColdCache {
	/** A derived stub with two pinned leaves, {@code 2x6x6@7fdebe7} and {@code 2x6x8@c299d3c}. */
	static final Path DERIVED = Path.of(
			"src/main/resources/catalog/schemes/derived/section19/2x6x19-r177-derived-ef12222.json");
	/** The pin stub {@code 2x6x8@c299d3c} resolves to: Aviv Orly's {@code r12/2x6x8-r74.json} at a pinned commit. */
	static final Path PIN_STUB = Path.of(
			"src/main/resources/catalog/schemes/known/section8/2x6x8-r74-orly_2026-c299d3c.json");

	@TempDir
	Path cache;

	private String previousCache;
	private String previousSources;

	@BeforeEach
	void coldCache() {
		Assumptions.assumeTrue(Files.isRegularFile(DERIVED) && Files.isRegularFile(PIN_STUB),
				"catalog submodule not checked out, or the fixtures were renamed");
		previousCache = System.getProperty("matmul.upstream.cache");
		previousSources = System.getProperty("matmul.upstream.sources");
		System.setProperty("matmul.upstream.cache", cache.toString());
		// The lookup's parse cache would otherwise hand back a pin decoded by an earlier test.
		FieldAwareLookup.invalidateCache();
	}

	@AfterEach
	void restore() {
		restore("matmul.upstream.cache", previousCache);
		restore("matmul.upstream.sources", previousSources);
		FieldAwareLookup.invalidateCache();
	}

	private static void restore(String key, String value) {
		if (value == null) System.clearProperty(key);
		else System.setProperty(key, value);
	}

	static void assumeGithubReachable() {
		try {
			HttpClient c = HttpClient.newBuilder().connectTimeout(Duration.ofSeconds(5)).build();
			HttpResponse<Void> r = c.send(HttpRequest.newBuilder(URI.create("https://raw.githubusercontent.com/"))
					.method("HEAD", HttpRequest.BodyPublishers.noBody()).timeout(Duration.ofSeconds(10)).build(),
					HttpResponse.BodyHandlers.discarding());
			Assumptions.assumeTrue(r.statusCode() < 500, "raw.githubusercontent.com answers " + r.statusCode());
		} catch (Exception e) {
			Assumptions.abort("offline: raw.githubusercontent.com unreachable (" + e + ")");
		}
	}

	private static UpstreamPin pin() throws Exception {
		return UpstreamPinStubs.pinOf(SchemeIO.parseJson(PIN_STUB.toFile())).orElseThrow();
	}

	private static String stampedHash(Path f) throws Exception {
		return SchemeIO.readHash(SchemeIO.parseJson(f.toFile()));
	}

	private long cacheEntries() throws Exception {
		try (Stream<Path> s = Files.list(cache)) {
			return s.count();
		}
	}

	@Test
	void derived_stub_replays_to_its_stamped_hash_from_a_cold_cache() throws Exception {
		assumeGithubReachable();
		assertThat(cacheEntries()).as("cold cache").isZero();

		LineageReplayer replayer = LineageReplayer.withDefaultPool(new FieldAwareLookup("Q"));
		NonCubicBilinearAlgorithm alg = replayer.replayFromFile(DERIVED.toFile());

		assertThat(SchemeIO.contentHash(alg)).isEqualTo(stampedHash(DERIVED));
		assertThat(alg.r).isEqualTo(177);
		assertThat(Verifier.passesRandomMatmulSpotCheck(alg)).isTrue();
		// The bytes really came through the network into the (empty) cache, sha256-named.
		assertThat(cache.resolve(pin().sha256())).isRegularFile();
	}

	@Test
	void pin_replays_from_the_mirror_fork_when_the_origin_is_unreachable() throws Exception {
		assumeGithubReachable();
		System.setProperty("matmul.upstream.sources", "mirror"); // the origin is gone (deleted / rewritten)
		UpstreamPin pin = pin();

		UpstreamPin.Fetched f = pin.fetch();
		assertThat(f.via()).isEqualTo(UpstreamPin.Via.MIRROR);
		assertThat(UpstreamPin.sha256(f.bytes())).isEqualTo(pin.sha256());
		assertThat(SchemeIO.contentHash(UpstreamPin.decode(f.bytes(), pin.path()))).isEqualTo(stampedHash(PIN_STUB));

		// And the derived stub above it builds, the origin still out of reach.
		Files.delete(cache.resolve(pin.sha256()));
		FieldAwareLookup.invalidateCache();
		NonCubicBilinearAlgorithm alg = LineageReplayer.withDefaultPool(new FieldAwareLookup("Q"))
				.replayFromFile(new File(DERIVED.toString()));
		assertThat(SchemeIO.contentHash(alg)).isEqualTo(stampedHash(DERIVED));
	}

	@Test
	void bytes_that_are_not_the_pinned_sha256_are_refused_from_every_source() throws Exception {
		assumeGithubReachable();
		UpstreamPin real = pin();
		// Same repository, commit and path: both hosts serve the file, but not the bytes this pin names.
		UpstreamPin wrong = new UpstreamPin(real.repo(), real.cls(), real.commit(), real.path(), "0".repeat(64));

		assertThatThrownBy(wrong::fetch).hasMessageContaining("unavailable from every source")
				.hasMessageContaining("sha256 " + real.sha256());
		assertThat(cacheEntries()).as("refused bytes never reach the cache").isZero();
	}
}
