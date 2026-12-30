package eu.solven.matmul.docs.generate;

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
import eu.solven.matmul.catalog.Compose;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.LineageBudInference;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.catalog.SchemeResolver;
import eu.solven.matmul.io.UpstreamPin;
import eu.solven.matmul.verifiers.Verifier;
import tools.jackson.databind.JsonNode;

/**
 * The manifest row reads the same whether a file's metrics were stamped at write time
 * ({@code ProvenMetrics}, a pin stub — never decoded) or computed from decoded matrices (an unstamped
 * explicit file). And a stamped pin above the human-form rank is not decoded at all
 * ({@link ManifestIntrinsics#needsDecode}, so it needs no {@link ManifestIntrinsics.Cache} entry either): the
 * 2026-12-30 fix for the ~6,000 pin decodes per run. The cache stays the fallback for unstamped files, and carries
 * the new computed values ({@code has_buds} of a bud-free scheme, {@code mergeable_products}) across runs.
 */
class TestManifestIntrinsics {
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

	/** Strassen ⊗ naive⟨2,2,3⟩ = ⟨4,4,6⟩ at rank 84 (> the human-form cap 80, dims ≤ 12): buds and all. */
	private static NonCubicBilinearAlgorithm scheme() throws IOException {
		NonCubicBilinearAlgorithm strassen = SchemeIO
				.read(SchemeResolver.byHint("src/main/resources/catalog/schemes/known/section2/strassen-2x2x2_m7_a18.json"));
		return Compose.kroneckerGeneral(strassen, NonCubicBilinearAlgorithm.naive(2, 2, 3));
	}

	private JsonNode pinStub(NonCubicBilinearAlgorithm alg, List<String> fields) throws IOException {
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
		UpstreamPin pin = new UpstreamPin("someone/some_repo", "ZT", "0123456789abcdef0123456789abcdef01234567",
				"x/scheme.json.gz", sha);
		Path out = root.resolve("pin.json");
		SchemeIO.writeStub(alg, out.toFile(), new Lineage.Atom(pin.ref()), fields);
		return SchemeIO.parseJson(out.toFile());
	}

	@Test
	void stamped_pin_and_computed_explicit_give_the_same_row() throws IOException {
		NonCubicBilinearAlgorithm alg = scheme();
		assertThat(Verifier.isExactNonCubic(alg)).isTrue();
		JsonNode pin = pinStub(alg, List.of("Z", "Q", "R", "C"));
		List<String> fields = SchemeIO.fieldTags(pin);
		int maxDim = 6;

		// The stamped pin: complete, above the human-form rank → never decoded (its bytes ARE in the cache dir,
		// so a decode would have succeeded: `decoded` false proves it was not attempted).
		assertThat(ManifestIntrinsics.needsDecode(pin, maxDim)).isFalse();
		ManifestIntrinsics.Intrinsic pinIn = ManifestIntrinsics.compute(pin, maxDim);
		assertThat(pinIn.decoded()).isFalse();
		ManifestIntrinsics.Row stamped = ManifestIntrinsics.row(pin, pinIn);

		// The same scheme as an unstamped explicit file, decoded by the manifest.
		Path explicit = root.resolve("explicit.json");
		SchemeIO.write(alg, explicit.toFile(), null, fields);
		tools.jackson.databind.node.ObjectNode ex = (tools.jackson.databind.node.ObjectNode) SchemeIO
				.parseJson(explicit.toFile());
		for (String k : List.of("additions", "zt", "has_buds", "buds", "bud_classes", "projection_margin",
				"mergeable_products")) {
			ex.remove(k);
		}
		assertThat(ManifestIntrinsics.needsDecode(ex, maxDim)).isTrue();
		NonCubicBilinearAlgorithm decoded = SchemeIO.read(ex);
		ManifestIntrinsics.Intrinsic exIn = ManifestIntrinsics.compute(ex, maxDim);
		assertThat(exIn.decoded()).isTrue();
		ManifestIntrinsics.Row computed = ManifestIntrinsics.row(ex, exIn);

		assertThat(stamped).isEqualTo(computed);
		assertThat(fields).contains("Z");

		// Through #125's metrics cache (the fallback for unstamped files): same row after a save/load round trip.
		ManifestIntrinsics.Cache c = ManifestIntrinsics.Cache.empty();
		c.put("k", exIn);
		Path file = root.resolve("metrics.json.gz");
		c.save(file, false);
		ManifestIntrinsics.Intrinsic reloaded = ManifestIntrinsics.Cache.load(file).get("k");
		assertThat(reloaded).isEqualTo(exIn);
		assertThat(ManifestIntrinsics.row(ex, reloaded)).isEqualTo(computed);
		assertThat(stamped.hasBuds()).isTrue();
		assertThat(stamped.zt()).isTrue();
		assertThat(stamped.mergeable()).isZero();
		assertThat(pin.get("additions").asInt()).isEqualTo(Verifier.additionCount(decoded));
	}

	/** A pin stub lacking the stamps (written before 2026-12-30) is still decoded: nothing goes missing. */
	@Test
	void an_unstamped_pin_is_still_decoded() throws IOException {
		NonCubicBilinearAlgorithm alg = scheme();
		tools.jackson.databind.node.ObjectNode pin = (tools.jackson.databind.node.ObjectNode) pinStub(alg,
				List.of("Z", "Q", "R", "C"));
		pin.remove("buds");
		pin.remove("has_buds");
		assertThat(ManifestIntrinsics.needsDecode(pin, 6)).isTrue();
		assertThat(ManifestIntrinsics.compute(pin, 6).decoded()).isTrue();
		pin.remove("additions");
		assertThat(ManifestIntrinsics.needsDecode(pin, 20)).isTrue();

		// Nothing stamped, nothing computed (an undecodable large stub): every value absent, none unboxed.
		pin.remove("projection_margin");
		pin.remove("mergeable_products");
		ManifestIntrinsics.Row none = ManifestIntrinsics.row(pin,
				new ManifestIntrinsics.Intrinsic(false, null, null, null, null, null, null, null));
		assertThat(none.mergeable()).isNull();
		assertThat(none.projectionMargin()).isNull();
		assertThat(none.hasBuds()).isNull();
	}

	/**
	 * Lineage inference resolves atoms the way lineages name them since 2026-06 ({@code shape@hash7}) from
	 * their stamped {@code bud_classes}, without decoding: a Kronecker of two pinned atoms is EXACT and
	 * equals the expanded product's profile.
	 */
	@Test
	void kron_of_hash_pinned_atoms_is_inferred_exactly_from_stamps() throws IOException {
		NonCubicBilinearAlgorithm strassen = SchemeIO
				.read(SchemeResolver.byHint("src/main/resources/catalog/schemes/known/section2/strassen-2x2x2_m7_a18.json"));
		NonCubicBilinearAlgorithm naive = NonCubicBilinearAlgorithm.naive(2, 2, 3);
		Path a = root.resolve("a.json"), b = root.resolve("b.json");
		SchemeIO.writeStub(strassen, a.toFile(), new Lineage.Atom("strassen-2x2x2"), List.of("Z", "Q", "R", "C"));
		SchemeIO.writeStub(naive, b.toFile(), new Lineage.Atom("naive-2x2x3"), List.of("Z", "Q", "R", "C"));
		String ha = SchemeIO.contentHash(strassen).substring(0, 7), hb = SchemeIO.contentHash(naive).substring(0, 7);
		ManifestBudResolver r = new ManifestBudResolver(List.of(a.toFile(), b.toFile()), ref -> null, sz -> null);
		Lineage.Node kron = new Lineage.KronProduct(new Lineage.Atom("2x2x2@" + ha), new Lineage.Atom("2x2x3@" + hb));
		LineageBudInference.Profile p = r.infer(kron);
		LineageBudInference.Profile expanded = LineageBudInference
				.fromExpanded(Compose.kroneckerGeneral(strassen, naive));
		assertThat(p.certainty()).isEqualTo(LineageBudInference.Certainty.EXACT);
		assertThat(p.uClasses()).containsExactly(expanded.uClasses());
		assertThat(p.vClasses()).containsExactly(expanded.vClasses());
		assertThat(p.wClasses()).containsExactly(expanded.wClasses());
		// A code-built naive leaf needs no file at all.
		assertThat(r.infer(new Lineage.Atom("naive-2x2x3")).uClasses()).containsExactly(
				LineageBudInference.fromExpanded(naive).uClasses());
	}
}
