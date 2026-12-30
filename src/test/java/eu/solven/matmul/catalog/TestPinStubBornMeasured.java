package eu.solven.matmul.catalog;

import static org.assertj.core.api.Assertions.assertThat;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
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
import eu.solven.matmul.verifiers.Verifier;
import tools.jackson.databind.JsonNode;

/**
 * A pin stub is born measured: {@link SchemeIO#writeStub} — the funnel every pin writer
 * ({@code ImportUpstreamSchemeRepos}, {@code PinCopies}) goes through — stamps {@code additions},
 * {@code zt} (only with {@code Z}), {@code has_buds}/{@code buds}, {@code bud_classes},
 * {@code projection_margin} and {@code mergeable_products} from the matrices in hand
 * ({@link ProvenMetrics}). Regression guard for 2026-12-30: ~5,200 pins carried none of these and the
 * catalog manifest decoded ~6,000 pinned files on every run to learn them (PR #125's profile).
 */
class TestPinStubBornMeasured {
	@TempDir
	Path cache;
	@TempDir
	Path root;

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

	/** Seed the pin cache with {@code alg}'s bytes and write its pin stub; returns the stub's JSON. */
	static JsonNode writePin(NonCubicBilinearAlgorithm alg, Path cache, Path root, String cls, List<String> fields)
			throws IOException {
		Path plain = root.resolve("plain.json");
		SchemeIO.write(alg, plain.toFile());
		ByteArrayOutputStream bos = new ByteArrayOutputStream();
		try (GZIPOutputStream gz = new GZIPOutputStream(bos)) {
			gz.write(Files.readAllBytes(plain));
		}
		Files.delete(plain);
		byte[] raw = bos.toByteArray();
		String sha = UpstreamPin.sha256(raw);
		Files.write(cache.resolve(sha), raw);
		UpstreamPin pin = new UpstreamPin("someone/some_repo", cls, "0123456789abcdef0123456789abcdef01234567",
				"large/scheme.json.gz", sha);
		Path section = Files.createDirectories(root.resolve("known/section" + Math.max(alg.n, Math.max(alg.m, alg.p))));
		Path out = section.resolve(alg.n + "x" + alg.m + "x" + alg.p + "-r" + alg.r + "-pinned-0000000.json");
		SchemeIO.writeStub(alg, out.toFile(), new Lineage.Atom(pin.ref()), fields);
		return SchemeIO.parseJson(out.toFile());
	}

	private static NonCubicBilinearAlgorithm strassen() throws IOException {
		return SchemeIO.read(SchemeResolver.byHint("src/main/resources/catalog/schemes/known/section2/strassen-2x2x2_m7_a18.json"));
	}

	@Test
	void an_integer_pin_carries_every_metric() throws IOException {
		NonCubicBilinearAlgorithm s = strassen();
		JsonNode stub = writePin(s, cache, root, "ZT", List.of("Z", "Q", "R", "C"));

		assertThat(stub.path("additions").asInt(-1)).isEqualTo(Verifier.additionCount(s));
		assertThat(stub.path("zt").isBoolean()).isTrue();
		assertThat(stub.path("zt").asBoolean()).isEqualTo(SchemeIO.isTernary(s)).isTrue();
		assertThat(stub.path("has_buds").isBoolean()).isTrue();
		assertThat(stub.path("buds").asString()).isEqualTo(SerendipitousBudProduct.summarise(s).summary());
		assertThat(stub.path("bud_classes").isObject()).isTrue();
		assertThat(stub.path("projection_margin").asInt(-1)).isEqualTo(ProjectionSearch.projectionMargin(s));
		assertThat(stub.path("mergeable_products").asInt(-1)).isZero();
		// The profile the lineage inference reads back from the stamp is the expanded one.
		LineageBudInference.Profile p = ProvenMetrics.profileOf(stub);
		assertThat(p.uClasses()).containsExactly(LineageBudInference.fromExpanded(s).uClasses());
	}

	@Test
	void a_naive_pin_stamps_its_buds() throws IOException {
		NonCubicBilinearAlgorithm naive = NonCubicBilinearAlgorithm.naive(2, 3, 4);
		JsonNode stub = writePin(naive, cache, root, "ZT", List.of("Z", "Q", "R", "C"));
		assertThat(stub.path("has_buds").asBoolean()).isTrue();
		assertThat(stub.path("buds").asString()).contains("U⟨1,1,");
	}

	/**
	 * ZT is a sub-class of ℤ: a scheme valid over F₂ only (Strassen plus a product added twice — zero mod 2,
	 * not over ℚ) gets no {@code zt}, and its census runs mod 2, where the doubled pair vanishes.
	 */
	@SuppressWarnings("deprecation")
	@Test
	void an_f2_only_pin_has_no_zt_and_a_mod_2_census() throws IOException {
		NonCubicBilinearAlgorithm s = strassen();
		double[][] u = s.denseU(), v = s.denseV(), w = s.denseW();
		int r = s.r + 2;
		double[][] U = new double[u.length][r], V = new double[v.length][r], W = new double[w.length][r];
		for (int k = 0; k < r; k++) {
			int src = k < s.r ? k : 1;
			for (int i = 0; i < u.length; i++) U[i][k] = u[i][src];
			for (int i = 0; i < v.length; i++) V[i][k] = v[i][src];
			for (int i = 0; i < w.length; i++) W[i][k] = w[i][src];
		}
		NonCubicBilinearAlgorithm f2only = new NonCubicBilinearAlgorithm(2, 2, 2, U, V, W);
		assertThat(Verifier.isExactNonCubic(f2only)).isFalse();
		assertThat(Verifier.isExactNonCubicF2(f2only)).isTrue();

		JsonNode stub = writePin(f2only, cache, root, "F2", List.of("F2"));
		assertThat(SchemeIO.fieldTags(stub)).doesNotContain("Z", "Q");
		assertThat(stub.has("zt")).isFalse();
		assertThat(stub.path("additions").asInt(-1)).isEqualTo(Verifier.additionCount(f2only));
		assertThat(stub.path("mergeable_products").asInt(-1)).isEqualTo(2);
	}
}
