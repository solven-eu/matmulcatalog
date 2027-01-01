package eu.solven.matmul.io;

import static org.assertj.core.api.Assertions.assertThat;
import static org.assertj.core.api.Assertions.assertThatThrownBy;

import java.io.ByteArrayOutputStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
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

	/**
	 * A repository in git's SHA-256 object format (Lane Clark's smrt-fmm-schemes, 2026-12) has 64-hex commit
	 * ids. Until 2027-01 the grammar took 40 hex only, so such a repository could not be pinned at its origin.
	 */
	@Test
	public void a_sha256_commit_id_is_a_pin() throws Exception {
		String commit64 = "0123456789abcdef".repeat(4);
		UpstreamPin pin = new UpstreamPin("lclarko/smrt-fmm-schemes", "ZT", commit64,
				"schemes/1.4/2x5x10_m79_cr302_cn908_ZT_reduced.json", "0".repeat(64));
		assertThat(UpstreamPin.isRef(pin.ref())).isTrue();
		assertThat(UpstreamPin.parse(pin.ref())).contains(pin);
		assertThat(pin.sources()).first().asString().contains("/" + commit64 + "/");
		assertThat(UpstreamPin.isCommitId(commit64)).isTrue();
		assertThat(UpstreamPin.isCommitId(COMMIT)).isTrue();
		// Neither length: an abbreviated id or a typo is still refused.
		assertThat(UpstreamPin.isCommitId(COMMIT.substring(0, 12))).isFalse();
		assertThat(UpstreamPin.isCommitId(COMMIT + "0")).isFalse();
		assertThatThrownBy(() -> new UpstreamPin("a/b", "Q", commit64 + "0", "x", "0".repeat(64)))
				.isInstanceOf(IllegalArgumentException.class);
	}

	@Test
	public void fields_follow_the_class() {
		String sha = "0".repeat(64);
		assertThat(new UpstreamPin("a/b", "Q", COMMIT, "x", sha).fields()).containsExactly("Q", "R", "C");
		assertThat(new UpstreamPin("a/b", "Z", COMMIT, "x", sha).fields()).contains("F2", "F3", "Z", "Q");
		assertThat(new UpstreamPin("a/b", "ZT", COMMIT, "x", sha).fields()).contains("Z");
	}

	/**
	 * Strassen with product 0 rescaled (U column ×½, W column ×2): still exact, rational, its
	 * denominators powers of 2, so it reduces mod 3 but cannot be written mod 2.
	 */
	public static NonCubicBilinearAlgorithm halfScaledStrassen() throws Exception {
		NonCubicBilinearAlgorithm s = eu.solven.matmul.catalog.SchemeIO.readBilinear(FIXTURE.toFile());
		double[][] u = s.denseU(), v = s.denseV(), w = s.denseW();
		for (double[] row : u) row[0] *= 0.5;
		for (double[] row : w) row[0] *= 2;
		return new NonCubicBilinearAlgorithm(s.n, s.m, s.p, u, v, w);
	}

	/**
	 * Regression (schemes#8, 2026-12-22): a Q pin whose scheme reduces mod 3 must be stamped F3. The
	 * importer capped a stub's fields by its class ({@code Q → [Q,R,C]}), silently dropping the F3
	 * its own exact gate had verified.
	 */
	@Test
	public void a_q_pin_that_reduces_mod_3_keeps_f3() throws Exception {
		NonCubicBilinearAlgorithm alg = halfScaledStrassen();
		assertThat(Verifier.isExactNonCubic(alg)).isTrue();
		assertThat(UpstreamPin.modularFields(alg)).containsExactly("F3");

		UpstreamPin q = new UpstreamPin("a/b", "Q", COMMIT, "x", "0".repeat(64));
		assertThat(q.stubFields(List.of("F3", "Q", "R", "C"))).containsExactly("F3", "Q", "R", "C");
		// The class still caps the characteristic-0 side: a Q pin never claims Z.
		assertThat(q.stubFields(List.of("F2", "F3", "Z", "Q", "R", "C"))).containsExactly("F2", "F3", "Q", "R", "C");
		assertThat(q.stubFields(List.of("Q", "R", "C"))).containsExactly("Q", "R", "C");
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

	/**
	 * The offline archive (replay snapshot bundle, 2026-12-25): a pin converted to our own JSON rebuilds
	 * the same content with an EMPTY cache and no network source, exact rationals included, and a
	 * converted file that was altered, or that belongs to another pin, is refused rather than used.
	 */
	@Test
	public void a_converted_pin_rebuilds_offline_and_refuses_tampering(@TempDir Path archive) throws Exception {
		Path src = archive.resolve("src.json");
		eu.solven.matmul.catalog.SchemeIO.write(halfScaledStrassen(), src.toFile());
		ByteArrayOutputStream bos = new ByteArrayOutputStream();
		try (GZIPOutputStream gz = new GZIPOutputStream(bos)) {
			gz.write(Files.readAllBytes(src));
		}
		UpstreamPin pin = seeded(bos.toByteArray());
		String expected = eu.solven.matmul.catalog.SchemeIO.contentHash(pin.build());

		Path pins = Files.createDirectories(archive.resolve("pins"));
		Path converted = pins.resolve(pin.sha256() + ".json");
		Files.write(converted, pin.converted());
		String text = Files.readString(converted);
		assertThat(text).contains("\"upstream_sha256\"", pin.sha256(), "\"hash\"", expected);

		String previousSources = System.getProperty("matmul.upstream.sources");
		try (var s = Files.list(cache)) {
			for (Path f : s.toList()) Files.delete(f); // no upstream bytes left anywhere
		}
		System.setProperty("matmul.upstream.sources", "");
		System.setProperty(UpstreamPin.CONVERTED_PROPERTY, pins.toString());
		try {
			NonCubicBilinearAlgorithm offline = pin.build();
			assertThat(eu.solven.matmul.catalog.SchemeIO.contentHash(offline)).isEqualTo(expected);
			assertThat(Verifier.isExactNonCubic(offline)).isTrue();

			// Altered matrices: the recorded content hash no longer matches.
			Files.writeString(converted, text.replace(expected, "0".repeat(64)));
			assertThatThrownBy(pin::build).hasMessageContaining("decodes to content hash");
			// A converted file of another pin under this name.
			Files.writeString(converted, text.replace(pin.sha256(), "1".repeat(64)));
			assertThatThrownBy(pin::build).hasMessageContaining("is for upstream sha256");
			// No converted file and no source: unavailable, not silently something else.
			Files.delete(converted);
			assertThatThrownBy(pin::build).hasMessageContaining("unavailable");
		} finally {
			System.clearProperty(UpstreamPin.CONVERTED_PROPERTY);
			if (previousSources == null) System.clearProperty("matmul.upstream.sources");
			else System.setProperty("matmul.upstream.sources", previousSources);
		}
	}
}
