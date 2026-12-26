package eu.solven.matmul.io;

import static org.assertj.core.api.Assertions.assertThat;
import static org.assertj.core.api.Assertions.assertThatThrownBy;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;

import org.junit.jupiter.api.AfterEach;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.search.LineageReplayer;
import eu.solven.matmul.verifiers.Verifier;

/**
 * A pin of class {@code F2} (a GF(2) certificate, issue #70): parses, claims F₂ only, replays offline
 * from the sha256-keyed cache and never decodes other bytes. Offline — no test touches the network.
 */
public class TestUpstreamPinF2 {
	private static final String COMMIT = "0123456789abcdef0123456789abcdef01234567";

	@TempDir
	Path cache;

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

	private UpstreamPin seeded() throws Exception {
		byte[] raw = TestGf2MaskScheme.gzip(TestGf2MaskScheme.STRASSEN_MOD2);
		String sha = UpstreamPin.sha256(raw);
		Files.write(cache.resolve(sha), raw);
		return new UpstreamPin("solven-eu-test-missing/none", "F2", COMMIT, "coefficients/2x2x2.txt.gz", sha);
	}

	@Test
	public void an_f2_ref_parses_and_older_refs_are_unchanged() throws Exception {
		UpstreamPin pin = seeded();
		assertThat(pin.ref()).contains(",class=F2,");
		assertThat(UpstreamPin.parse(pin.ref())).contains(pin);
		String q = "Upstream(repo=a/b,class=Q,commit=" + COMMIT + ",path=x.json.gz,sha256=" + "0".repeat(64) + ")";
		assertThat(UpstreamPin.parse(q)).map(UpstreamPin::cls).contains("Q");
		assertThat(UpstreamPin.isRef(q.replace("class=Q", "class=F3"))).as("only declared classes").isFalse();
	}

	@Test
	public void an_f2_pin_claims_f2_only() throws Exception {
		UpstreamPin pin = seeded();
		assertThat(pin.fields()).containsExactly("F2");
		assertThat(pin.characteristicZero()).isFalse();
		assertThat(pin.stubFields(List.of("F2"))).containsExactly("F2");
		assertThat(pin.stubFields(List.of("F2", "Z", "Q", "R", "C"))).as("the class caps char 0").containsExactly("F2");
	}

	@Test
	public void an_f2_pin_replays_offline_from_the_cache() throws Exception {
		UpstreamPin pin = seeded();
		NonCubicBilinearAlgorithm alg = pin.build();
		assertThat(alg.r).isEqualTo(7);
		assertThat(Verifier.residualNonCubicFp(alg, 2).exact()).isTrue();
		NonCubicBilinearAlgorithm replayed = new LineageReplayer(null, Map.of()).replay(new Lineage.Atom(pin.ref()));
		assertThat(Verifier.residualNonCubicFp(replayed, 2).exact()).isTrue();
	}

	/**
	 * The replay snapshot's offline archive ({@code -Dmatmul.upstream.converted}): an F2 pin converted
	 * to our JSON rebuilds with an empty cache and no network source, to the same content, still exact
	 * over F₂. (No F2 publisher is licensed today, so no bundle holds one yet; the day one is, its
	 * offline proof must not be the first test of this path.)
	 */
	@Test
	public void an_f2_pin_rebuilds_from_its_converted_form_offline(@TempDir Path converted, @TempDir Path empty)
			throws Exception {
		UpstreamPin pin = seeded();
		String hash = eu.solven.matmul.catalog.SchemeIO.contentHash(pin.build());
		Files.write(converted.resolve(pin.sha256() + ".json"), pin.converted());
		String prevConverted = System.getProperty(UpstreamPin.CONVERTED_PROPERTY);
		String prevSources = System.getProperty("matmul.upstream.sources");
		System.setProperty("matmul.upstream.cache", empty.toString());
		System.setProperty(UpstreamPin.CONVERTED_PROPERTY, converted.toString());
		System.setProperty("matmul.upstream.sources", "");
		try {
			NonCubicBilinearAlgorithm alg = pin.build();
			assertThat(eu.solven.matmul.catalog.SchemeIO.contentHash(alg)).isEqualTo(hash);
			assertThat(Verifier.residualNonCubicFp(alg, 2).exact()).isTrue();
			assertThat(empty).isEmptyDirectory();
		} finally {
			if (prevConverted == null) System.clearProperty(UpstreamPin.CONVERTED_PROPERTY);
			else System.setProperty(UpstreamPin.CONVERTED_PROPERTY, prevConverted);
			if (prevSources == null) System.clearProperty("matmul.upstream.sources");
			else System.setProperty("matmul.upstream.sources", prevSources);
		}
	}

	@Test
	public void tampered_bytes_are_refused() throws Exception {
		UpstreamPin pin = seeded();
		// Same layout, one mask changed: a valid-looking file under the pinned hash is still other bytes.
		Files.write(cache.resolve(pin.sha256()),
				TestGf2MaskScheme.gzip(TestGf2MaskScheme.STRASSEN_MOD2.replace("a c 1\n", "a c 2\n")));
		assertThatThrownBy(pin::build).hasMessageContaining("unavailable from every source");
		assertThat(cache.resolve(pin.sha256())).doesNotExist();
	}
}
