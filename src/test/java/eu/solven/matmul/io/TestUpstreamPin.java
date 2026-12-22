package eu.solven.matmul.io;

import static org.assertj.core.api.Assertions.assertThat;
import static org.assertj.core.api.Assertions.assertThatThrownBy;

import java.io.ByteArrayOutputStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Map;
import java.util.zip.GZIPOutputStream;

import org.junit.jupiter.api.AfterEach;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.search.LineageReplayer;
import eu.solven.matmul.verifiers.Verifier;

/**
 * The {@code Upstream(...)} atom: a scheme held in an external repository, pinned by commit
 * and sha256. Offline — the cache is seeded, so no test touches the network.
 */
public class TestUpstreamPin {

	private static final Path FIXTURE = Path.of("src/main/resources/catalog/schemes/known/section2/2x2x2-r7-strassen-db11bcc.json");
	private static final String COMMIT = "0123456789abcdef0123456789abcdef01234567";

	@TempDir
	Path cache;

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

	private byte[] gzippedFixture() throws Exception {
		ByteArrayOutputStream bos = new ByteArrayOutputStream();
		try (GZIPOutputStream gz = new GZIPOutputStream(bos)) {
			gz.write(Files.readAllBytes(FIXTURE));
		}
		return bos.toByteArray();
	}

	private UpstreamPin seeded(byte[] raw) throws Exception {
		String sha = UpstreamPin.sha256(raw);
		Files.write(cache.resolve(sha), raw);
		return new UpstreamPin("someone/some_repo", "Z", COMMIT, "large/x/2x2x2_m7_Z.json.gz", sha);
	}

	@Test
	public void ref_round_trips_and_names_the_mirror() throws Exception {
		UpstreamPin pin = seeded(gzippedFixture());
		assertThat(UpstreamPin.isRef(pin.ref())).isTrue();
		assertThat(UpstreamPin.parse(pin.ref())).contains(pin);
		assertThat(pin.mirror()).isEqualTo("solven-eu/some_repo");
		assertThat(pin.sources()).containsExactly(
				"https://raw.githubusercontent.com/someone/some_repo/" + COMMIT + "/large/x/2x2x2_m7_Z.json.gz",
				"https://raw.githubusercontent.com/solven-eu/some_repo/" + COMMIT + "/large/x/2x2x2_m7_Z.json.gz");
	}

	@Test
	public void a_branch_name_is_not_a_pin() {
		// The point of the atom: "main" would follow force-pushes and re-uploads.
		assertThat(UpstreamPin.isRef("Upstream(repo=a/b,class=Q,commit=main,path=x.json.gz,sha256=" + "0".repeat(64)
				+ ")")).isFalse();
		assertThatThrownBy(() -> new UpstreamPin("a/b", "Q", "main", "x.json.gz", "0".repeat(64)))
				.isInstanceOf(IllegalArgumentException.class);
	}

	@Test
	public void fields_follow_the_class() {
		String sha = "0".repeat(64);
		assertThat(new UpstreamPin("a/b", "Q", COMMIT, "x", sha).fields()).containsExactly("Q", "R", "C");
		assertThat(new UpstreamPin("a/b", "Z", COMMIT, "x", sha).fields()).contains("F2", "F3", "Z", "Q");
		assertThat(new UpstreamPin("a/b", "ZT", COMMIT, "x", sha).fields()).contains("Z");
	}

	@Test
	public void builds_from_the_cache_and_replays_as_a_parametric_leaf() throws Exception {
		UpstreamPin pin = seeded(gzippedFixture());
		NonCubicBilinearAlgorithm alg = pin.build();
		assertThat(new int[] { alg.n, alg.m, alg.p, alg.r }).containsExactly(2, 2, 2, 7);
		assertThat(Verifier.isExactNonCubic(alg)).isTrue();

		assertThat(LineageReplayer.isParametricRef(pin.ref())).isTrue();
		NonCubicBilinearAlgorithm replayed = new LineageReplayer(null, Map.of()).replay(new Lineage.Atom(pin.ref()));
		assertThat(Verifier.isExactNonCubic(replayed)).isTrue();
		assertThat(replayed.r).isEqualTo(7);
	}

	@Test
	public void a_cache_entry_with_other_bytes_is_never_used() throws Exception {
		UpstreamPin pin = seeded(gzippedFixture());
		// Corrupt the cache entry: the pin must not decode it. The fallbacks then name a
		// repository that does not exist, so the fetch fails loudly instead of replaying.
		Files.write(cache.resolve(pin.sha256()), "not the pinned bytes".getBytes());
		UpstreamPin unreachable = new UpstreamPin("solven-eu-test-missing/none", "Z", COMMIT, pin.path(), pin.sha256());
		assertThatThrownBy(unreachable::bytes).hasMessageContaining("unavailable from every source");
		assertThat(cache.resolve(pin.sha256())).doesNotExist();
	}
}
