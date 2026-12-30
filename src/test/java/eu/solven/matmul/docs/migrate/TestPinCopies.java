package eu.solven.matmul.docs.migrate;

import static org.assertj.core.api.Assertions.assertThat;
import static org.assertj.core.api.Assertions.assertThatThrownBy;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;

import org.junit.jupiter.api.AfterEach;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.catalog.SchemeResolver;
import eu.solven.matmul.io.UpstreamPin;
import eu.solven.matmul.io.UpstreamPinStubs;
import eu.solven.matmul.io.UpstreamRepositoryRegistry;
import eu.solven.matmul.search.LineageReplayer;
import tools.jackson.databind.JsonNode;
import tools.jackson.databind.json.JsonMapper;
import tools.jackson.databind.node.ObjectNode;

/**
 * Turning a third-party copy into a pin stub must change nothing a reader can see: the stub replays
 * (pin decode, from a seeded cache — offline) to the copy's content hash, keeps every metadata key of
 * the copy, and the {@code shape@hash7} refs other lineages hold still resolve to it, through the lookup
 * ({@code findByHash}) and the replayer's leaf grammar ({@code classifyLeaf}). Content that is not
 * exactly the copy is refused and the copy is left in place.
 */
class TestPinCopies {
	private static final JsonMapper MAPPER = JsonMapper.builder().build();
	private static final String COMMIT = "0123456789abcdef0123456789abcdef01234567";

	@TempDir
	Path cache;
	@TempDir
	Path root;
	@TempDir
	Path upstream;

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
		FieldAwareLookup.invalidateCache();
	}

	static NonCubicBilinearAlgorithm strassen() throws Exception {
		return SchemeIO.read(SchemeResolver
				.byHint("src/main/resources/catalog/schemes/known/section2/strassen-2x2x2_m7_a18.json"));
	}

	/** A Perminov results/ copy of {@code alg}, with the metadata an import stamps. */
	Path writeCopy(NonCubicBilinearAlgorithm alg, String recordedPath) throws Exception {
		Path section = Files.createDirectories(root.resolve("known/section2"));
		Path f = section.resolve(SchemeIO.canonicalName(alg, "perminov_results_ZT"));
		SchemeIO.write(alg, f.toFile());
		ObjectNode o = (ObjectNode) MAPPER.readTree(f.toFile());
		o.put("source", "Perminov 2026");
		o.put("discovery", false);
		o.put("attribution_for_rank", "Strassen 1969");
		o.put("original_source_path", recordedPath);
		o.put("source_scheme_url", "https://github.com/" + PinCopies.PERMINOV + "/blob/master/" + recordedPath);
		o.put("commutative", false);
		o.put("verified", true);
		// fields / fields_not: what SchemeIO.write proved from alg (ProvenFields). The fixture used to
		// hard-code all six, an over-claim for the Maple Strassen (it holds 1/2): the pin stub, born
		// through the same funnel, then refused to drop the refuted F2/Z.
		o.put("zt", true);
		o.put("additions", 18);
		o.put("buds", "7×⟨1,1,1⟩");
		o.putObject("upstream_seen").put("commit", COMMIT);
		Files.writeString(f, eu.solven.matmul.catalog.MatrixJsonFormatter.format(o));
		return f;
	}

	/** The upstream bytes: the plain (n, m, u, v, w) JSON of {@code alg}. */
	byte[] upstreamBytes(NonCubicBilinearAlgorithm alg) throws Exception {
		Path f = upstream.resolve("up-" + System.nanoTime() + ".json");
		SchemeIO.write(alg, f.toFile());
		return Files.readAllBytes(f);
	}

	@Test
	void a_converted_copy_replays_to_the_same_hash_keeps_its_fields_and_its_pins_resolve() throws Exception {
		NonCubicBilinearAlgorithm alg = strassen();
		String hash = SchemeIO.contentHash(alg);
		String path = "schemes/results/ZT/2x2x2_m7_ZT.json";
		Path copyFile = writeCopy(alg, path);
		JsonNode copy = SchemeIO.parseJson(copyFile.toFile());
		PinCopies.Copy c = PinCopies.classify(copyFile, copy, UpstreamRepositoryRegistry.get()).orElseThrow();
		assertThat(c.origin()).isEqualTo(PinCopies.PERMINOV_KEY);
		assertThat(c.repo()).isEqualTo(PinCopies.PERMINOV);
		assertThat(PinCopies.preStatus(c)).isNull();

		PinCopies.pinFromBytes(c, copy, path, upstreamBytes(alg), COMMIT);

		JsonNode stub = SchemeIO.parseJson(copyFile.toFile());
		assertThat(SchemeIO.isStub(stub)).isTrue();
		assertThat(stub.has("u") || stub.has("u_sparse")).as("no coefficient is left in the catalog").isFalse();
		UpstreamPin pin = UpstreamPinStubs.pinOf(stub).orElseThrow();
		assertThat(pin.repo()).isEqualTo(PinCopies.PERMINOV);
		assertThat(pin.commit()).isEqualTo(COMMIT);
		assertThat(pin.path()).isEqualTo(path);
		assertThat(pin.cls()).isEqualTo("ZT");
		assertThat(Files.isRegularFile(cache.resolve(pin.sha256()))).as("the cache is seeded").isTrue();
		assertThat(SchemeIO.readHash(stub)).isEqualTo(hash);
		assertThat(SchemeIO.contentHash(SchemeIO.read(copyFile.toFile()))).isEqualTo(hash);
		// Every metadata key of the copy, unchanged.
		copy.properties().forEach(e -> {
			if (PinCopies.MATRIX_KEYS.contains(e.getKey())) return;
			assertThat(stub.get(e.getKey())).as(e.getKey()).isEqualTo(e.getValue());
		});
		assertThat(SchemeIO.fieldTags(stub)).containsExactly("F2", "F3", "Z", "Q", "R", "C");

		// Lookups: find, findByHash on the pinned short hash, the replayer's leaf grammar.
		FieldAwareLookup.invalidateCache();
		FieldAwareLookup lookup = new FieldAwareLookup("Q", root);
		assertThat(SchemeIO.contentHash(lookup.find(2, 2, 2).orElseThrow())).isEqualTo(hash);
		assertThat(lookup.findByHash(2, 2, 2, hash.substring(0, 7))).hasValueSatisfying(
				ws -> assertThat(ws.path()).isEqualTo(copyFile));
		LineageReplayer.LeafResolution leaf = LineageReplayer.withDefaultPool(lookup)
				.classifyLeaf("2x2x2@" + hash.substring(0, 7));
		assertThat(leaf.cls()).isEqualTo(LineageReplayer.LeafClass.PINNED);
		assertThat(leaf.pinned().path()).isEqualTo(copyFile);
	}

	/**
	 * 2026-12-26: converting Perminov's ⟨4,7,8⟩ copy {@code 281318d} left the derived explicit ⟨4,8,7⟩
	 * {@code derived-39ff712} (the same content re-oriented, its lineage pinning {@code 4x7x8@281318d…}) as
	 * the only explicit holder of that hash with pins off: its lineage resolved to itself. After converting,
	 * every ref to a converted hash must resolve to a source holder (the pin stub), never a derived file.
	 */
	@Test
	void refs_to_a_converted_hash_resolve_to_the_pin_not_to_a_derived_twin() throws Exception {
		NonCubicBilinearAlgorithm alg = NonCubicBilinearAlgorithm.naive(2, 2, 3);
		String hash = SchemeIO.contentHash(alg);
		String path = "schemes/results/ZT/2x2x3_m12_ZT.json";
		Path copyFile = writeCopy(alg, path);
		JsonNode copy = SchemeIO.parseJson(copyFile.toFile());
		PinCopies.Copy c = PinCopies.classify(copyFile, copy, UpstreamRepositoryRegistry.get()).orElseThrow();
		// The derived twin: the same content at ⟨2,3,2⟩, its lineage pinning the copy's hash.
		Path twin = Files.createDirectories(root.resolve("derived/section3")).resolve("2x3x2-r12-derived.json");
		SchemeIO.write(alg.orientAs(2, 3, 2).orElseThrow(), twin.toFile(),
				new eu.solven.matmul.catalog.Lineage.Dce(new eu.solven.matmul.catalog.Lineage.Atom("2x2x3@" + hash)));
		SchemeIO.updateFields(twin.toFile(), java.util.Map.of("fields", List.of("Z", "Q", "R", "C")), List.of(), true);

		PinCopies.pinFromBytes(c, copy, path, upstreamBytes(alg), COMMIT);
		assertThat(PinCopies.checkConvertedRefsResolve(root, List.of(copyFile))).isEmpty();

		// Had the conversion left no source holder (here: the stub's lineage is no pin any more), the
		// ref would land on the derived twin: reported.
		JsonNode stub = SchemeIO.parseJson(copyFile.toFile());
		SchemeIO.writeStub(alg, copyFile.toFile(), new eu.solven.matmul.catalog.Lineage.Atom("naive-2x2x3"),
				SchemeIO.fieldTags(stub));
		assertThat(PinCopies.checkConvertedRefsResolve(root, List.of(copyFile)))
				.anySatisfy(p -> assertThat(p).contains("2x3x2-r12-derived.json"));
	}

	@Test
	void different_content_is_refused_and_the_copy_stays() throws Exception {
		NonCubicBilinearAlgorithm alg = strassen();
		Path copyFile = writeCopy(alg, "schemes/results/Z/2x2x2_m7_Z.json");
		String before = Files.readString(copyFile);
		JsonNode copy = SchemeIO.parseJson(copyFile.toFile());
		PinCopies.Copy c = PinCopies.classify(copyFile, copy, UpstreamRepositoryRegistry.get()).orElseThrow();
		// Same products, another order: a different scheme file (the hash is order-sensitive).
		double[][] u = alg.denseU(), v = alg.denseV(), w = alg.denseW();
		for (double[][] mat : List.of(u, v, w)) {
			for (double[] row : mat) {
				double t = row[0];
				row[0] = row[1];
				row[1] = t;
			}
		}
		NonCubicBilinearAlgorithm swapped = new NonCubicBilinearAlgorithm(alg.n, alg.m, alg.p, u, v, w);
		assertThat(SchemeIO.contentHash(swapped)).isNotEqualTo(SchemeIO.contentHash(alg));
		assertThatThrownBy(() -> PinCopies.pinFromBytes(c, copy, "schemes/results/Z/2x2x2_m7_Z.json",
				upstreamBytes(swapped), COMMIT)).hasMessageContaining("content differs");
		assertThat(Files.readString(copyFile)).isEqualTo(before);
	}

	/**
	 * Perminov's {@code schemes/known/tensor/*.mpl} (his mirror of FMM-Lille's Maple tensors): 395 copies
	 * stayed copies after the 2026-12-21 conversion because {@link PinCopies#READABLE} listed JSON only,
	 * although {@link UpstreamPin#decode} reads Maple. A Maple copy must convert like any other, and its
	 * stub must replay (Maple decode) to the copy's content hash.
	 */
	@Test
	void a_maple_tensor_copy_is_pinned_and_replays_to_its_hash() throws Exception {
		String maple = eu.solven.matmul.io.TestUpstreamPinMaple.strassen(eu.solven.matmul.io.TestUpstreamPinMaple.M2_W);
		NonCubicBilinearAlgorithm alg = eu.solven.matmul.io.MapleTensorParser.parse(maple);
		String hash = SchemeIO.contentHash(alg);
		String path = "schemes/known/tensor/2x2x2_tensor.mpl";
		Path copyFile = writeCopy(alg, path);
		JsonNode copy = SchemeIO.parseJson(copyFile.toFile());
		PinCopies.Copy c = PinCopies.classify(copyFile, copy, UpstreamRepositoryRegistry.get()).orElseThrow();
		assertThat(c.repo()).isEqualTo(PinCopies.PERMINOV);
		assertThat(PinCopies.preStatus(c)).isNull();

		PinCopies.pinFromBytes(c, copy, path, maple.getBytes(java.nio.charset.StandardCharsets.UTF_8), COMMIT);

		JsonNode stub = SchemeIO.parseJson(copyFile.toFile());
		assertThat(SchemeIO.isStub(stub)).isTrue();
		assertThat(UpstreamPinStubs.pinOf(stub).orElseThrow().path()).isEqualTo(path);
		assertThat(SchemeIO.readHash(stub)).isEqualTo(hash);
		assertThat(SchemeIO.contentHash(SchemeIO.read(copyFile.toFile()))).isEqualTo(hash);
	}

	/**
	 * A copy claiming a field its own coefficients refute is not converted: the pin stub is born through
	 * ProvenFields and would drop it, so PinCopies refuses ("fields lost") and leaves the copy alone. A field
	 * the copy under-claimed may be gained (proven from the same bytes); one it claimed may never vanish
	 * silently.
	 */
	@Test
	void a_copy_over_claiming_a_refuted_field_is_refused() throws Exception {
		String maple = eu.solven.matmul.io.TestUpstreamPinMaple.strassen(eu.solven.matmul.io.TestUpstreamPinMaple.M2_W);
		NonCubicBilinearAlgorithm alg = eu.solven.matmul.io.MapleTensorParser.parse(maple); // holds 1/2: not Z, not F2
		String path = "schemes/known/tensor/2x2x2_tensor.mpl";
		Path copyFile = writeCopy(alg, path);
		SchemeIO.updateFields(copyFile.toFile(), java.util.Map.of("fields", List.of("F2", "F3", "Z", "Q", "R", "C")),
				List.of("fields", "fields_not"), true);
		String before = Files.readString(copyFile);
		JsonNode copy = SchemeIO.parseJson(copyFile.toFile());
		PinCopies.Copy c = PinCopies.classify(copyFile, copy, UpstreamRepositoryRegistry.get()).orElseThrow();
		org.assertj.core.api.Assertions.assertThatThrownBy(() -> PinCopies.pinFromBytes(c, copy, path,
				maple.getBytes(java.nio.charset.StandardCharsets.UTF_8), COMMIT))
				.isInstanceOf(java.io.IOException.class).hasMessageContaining("fields lost");
		assertThat(Files.readString(copyFile)).as("the copy is left as it was").isEqualTo(before);
	}

	/**
	 * The 344 copies whose {@code original_source_path} named Perminov's {@code known/tensor/*.mpl} (FMM-Lille
	 * mirror) are byte-identical to his {@code results/} files (2026-12-25 dry run, e.g. ⟨10,10,10⟩=651 is
	 * {@code results/ZT/10x10x10_m651_ZT.json}). The provenance keys must then name the resolved file —
	 * attribution reads them — and keep the stale one in {@code pinned_copy.recorded_path}.
	 */
	@Test
	void a_stale_recorded_path_is_replaced_by_the_resolved_one() throws Exception {
		NonCubicBilinearAlgorithm alg = strassen();
		String recorded = "schemes/known/tensor/2x2x2_tensor.mpl";
		String resolved = "schemes/results/ZT/2x2x2_m7_ZT.json";
		Path copyFile = writeCopy(alg, recorded);
		JsonNode copy = SchemeIO.parseJson(copyFile.toFile());
		PinCopies.Copy c = PinCopies.classify(copyFile, copy, UpstreamRepositoryRegistry.get()).orElseThrow();

		PinCopies.pinFromBytes(c, copy, resolved, upstreamBytes(alg), COMMIT);

		JsonNode stub = SchemeIO.parseJson(copyFile.toFile());
		assertThat(UpstreamPinStubs.pinOf(stub).orElseThrow().path()).isEqualTo(resolved);
		assertThat(stub.path("original_source_path").asString()).isEqualTo(resolved);
		assertThat(stub.path("source_scheme_url").asString()).endsWith("/blob/" + COMMIT + "/" + resolved);
		assertThat(stub.path("pinned_copy").path("recorded_path").asString()).isEqualTo(recorded);
		assertThat(eu.solven.matmul.catalog.PerminovKnownAttribution
				.forPath(stub.path("original_source_path").asString()).orElseThrow().isPerminovOwn()).isTrue();
		assertThat(SchemeIO.contentHash(SchemeIO.read(copyFile.toFile()))).isEqualTo(SchemeIO.contentHash(alg));
	}

	@Test
	void what_is_not_a_convertible_copy() throws Exception {
		NonCubicBilinearAlgorithm alg = strassen();
		UpstreamRepositoryRegistry.Registry reg = UpstreamRepositoryRegistry.get();
		Path f = writeCopy(alg, "schemes/results/ZT/2x2x2_m7_ZT.json");
		ObjectNode o = (ObjectNode) MAPPER.readTree(f.toFile());

		ObjectNode own = o.deepCopy();
		own.put("lineage_str", "Strassen<2,2,2>=7");
		assertThat(PinCopies.classify(f, own, reg)).as("our construction").isEmpty();

		ObjectNode issue = o.deepCopy();
		issue.remove("source_scheme_url");
		issue.remove("original_source_path");
		issue.put("source", "Adriano 2026");
		issue.put("source_url", "https://github.com/solven-eu/matmulcatalog/issues/7");
		assertThat(PinCopies.classify(f, issue, reg)).as("an issue contribution").isEmpty();

		ObjectNode maple = o.deepCopy();
		maple.put("original_source_path", "schemes/known/tensor/2x2x2_tensor.mpl");
		assertThat(PinCopies.preStatus(PinCopies.classify(f, maple, reg).orElseThrow()))
				.as("a Maple tensor is decoded by UpstreamPin: it is pinned, not kept as a copy").isNull();

		ObjectNode gpl = o.deepCopy();
		gpl.put("original_source_path", "solutions/222-7-mod0.exp");
		gpl.put("source_scheme_url", "https://github.com/jakobmoosbauer/flips/blob/main/solutions/222-7-mod0.exp");
		assertThat(PinCopies.preStatus(PinCopies.classify(f, gpl, reg).orElseThrow()))
				.as("a GPL origin is not held back: its .exp format is").isEqualTo(PinCopies.Status.UNREADABLE_FORMAT);

		ObjectNode stapleton = o.deepCopy();
		stapleton.put("source", "Stapleton 2026");
		stapleton.put("original_source_path", "schemes/known/stapleton/additions_reduced_ZT/2x2x2_m7_cr15_cn24_ZT_reduced.json");
		assertThat(PinCopies.classify(f, stapleton, reg).orElseThrow().origin()).isEqualTo("stapleton");
	}

	@Test
	void a_stale_path_finds_its_same_shape_same_rank_siblings_nearest_first() throws Exception {
		Path f = writeCopy(strassen(), "schemes/results/Z/2x2x2_m7_aaaa_Z.json");
		PinCopies.Copy c = PinCopies.classify(f, SchemeIO.parseJson(f.toFile()), UpstreamRepositoryRegistry.get())
				.orElseThrow();
		List<String> tree = List.of("schemes/results/Z/2x2x2_m7_aaaa_Z.json", "schemes/results/ZT/2x2x2_m7_bbbb_ZT.json",
				"schemes/results/Z/2x2x2_m7_cccc_Z.json", "schemes/results/Z/2x2x2_m8_dddd_Z.json",
				"schemes/results/Z/2x2x3_m7_eeee_Z.json", "schemes/known/tensor/2x2x2_m7.mpl",
				"schemes/known/x/2x2x2_m7.exp", "other/2x2x2-r7.json");
		assertThat(PinCopies.siblings(c, tree)).containsExactly("schemes/results/Z/2x2x2_m7_cccc_Z.json",
				"schemes/known/tensor/2x2x2_m7.mpl", "schemes/results/ZT/2x2x2_m7_bbbb_ZT.json",
				"other/2x2x2-r7.json");
	}
}
