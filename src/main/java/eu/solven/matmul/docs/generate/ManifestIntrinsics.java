package eu.solven.matmul.docs.generate;

import java.io.IOException;
import java.io.InputStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.security.MessageDigest;
import java.util.ArrayList;
import java.util.HexFormat;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPInputStream;
import java.util.zip.GZIPOutputStream;

import eu.solven.matmul.ComplexNonCubicBilinearAlgorithm;
import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.HumanScheme;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.verifiers.Verifier;
import lombok.extern.slf4j.Slf4j;
import tools.jackson.databind.JsonNode;
import tools.jackson.databind.json.JsonMapper;
import tools.jackson.databind.node.ArrayNode;
import tools.jackson.databind.node.ObjectNode;

/**
 * The part of a {@code catalog.json} row that {@link GenerateCatalogManifest} derives from a scheme's MATRICES
 * (not from its JSON metadata, nor from other files): the flat addition count when none is stamped, the content
 * hash when none is stamped, the ZT flag when none is stamped, the human-readable products of small schemes, and
 * the bud / projection-margin fallbacks of small unstamped schemes.
 *
 * <p>Each value is a pure function of the scheme file's bytes — for a pin stub, of the stub plus the upstream bytes
 * its {@code sha256} names, which never change — and of this code. That is what makes it cacheable by the file's
 * sha256 ({@link Cache}): decoding the ~6,000 pin stubs that carry no stamped {@code additions} (8.9 GB of upstream
 * JSON, fetched over the network on a cold CI runner) was 97% of a regeneration (profile of 2026-12-30).</p>
 *
 * <p>{@link #compute} reproduces, statement for statement, what the generator's loop did inline before
 * 2026-12-30, so the cached, the parallel and the inline paths emit the same bytes.</p>
 */
@Slf4j
public final class ManifestIntrinsics {

	/** Caps shared with the generator: human-readable forms only for small schemes. */
	static final int HUMAN_MAX_RANK = 80;
	static final int HUMAN_MAX_DIM = 12;

	/**
	 * Manual part of {@link #codeFingerprint()}: bump when the computation of any value below changes in a way the
	 * bytecode fingerprint cannot see (e.g. a change in a class not listed in {@link #FINGERPRINTED}).
	 */
	static final int VERSION = 2; // 2: bud-free `buds`, mergeable_products, the stamped-pin decode rule (2026-12-30)

	/**
	 * Matrix-derived values of one scheme file.
	 *
	 * @param decoded whether the matrices were expanded (the generator then skips lineage bud inference)
	 * @param additions the row's {@code additions} (stamped, else counted on the matrices; null when neither)
	 * @param contentHash the stamped hash, else the matrices' content hash; null when neither
	 * @param zt the stamped ZT flag, else {@link SchemeIO#isTernary} for a decoded Z scheme; null when neither
	 * @param multiplications human-readable products (small decoded schemes only), else null
	 * @param elements human-readable output elements (small decoded schemes only), else null
	 * @param computedBuds the bud summary computed on the matrices of a small unstamped scheme (also when it has no
	 *        bud, e.g. {@code "23×⟨1,1,1⟩"}), else null
	 * @param computedMargin the projection margin computed on the matrices of a small unstamped scheme, else null
	 * @param computedHasBuds whether {@code computedBuds} has a bud (null with it)
	 * @param computedMergeable {@code mergeable_products} computed on the matrices of a decoded scheme that carries
	 *        none ({@link eu.solven.matmul.catalog.SharedProductCensus}), else null
	 */
	public record Intrinsic(boolean decoded, Integer additions, String contentHash, Boolean zt,
			List<String> multiplications, List<String> elements, String computedBuds, Integer computedMargin,
			Boolean computedHasBuds, Integer computedMergeable) {
		/** The pre-2026-12-30 shape (no bud flag, no merge count). */
		public Intrinsic(boolean decoded, Integer additions, String contentHash, Boolean zt,
				List<String> multiplications, List<String> elements, String computedBuds, Integer computedMargin) {
			this(decoded, additions, contentHash, zt, multiplications, elements, computedBuds, computedMargin,
					computedBuds == null ? null : Boolean.TRUE, null);
		}
	}

	/**
	 * The matrix-derived values a row EMITS: the stamped value first ({@code ProvenMetrics} at write time, or the
	 * Phase-2 enrich), else the one computed in {@code in}. One function, so a row reads the same whether its file
	 * was stamped or decoded ({@code TestManifestIntrinsics}). A null component is not emitted.
	 */
	public record Row(Integer additions, Boolean zt, Boolean hasBuds, String buds, Integer mergeable,
			Integer projectionMargin) {}

	public static Row row(JsonNode root, Intrinsic in) {
		Boolean hasBuds = null;
		String buds = null;
		if (root.has("buds") || root.has("has_buds")) {
			// `buds` is stamped on bud-free schemes too since 2026-12-30: `has_buds` decides when present.
			hasBuds = root.has("has_buds") ? root.path("has_buds").asBoolean(false) : root.has("buds");
			if (root.has("buds")) buds = root.get("buds").asString();
		} else if (in.computedBuds() != null) {
			hasBuds = in.computedHasBuds();
			buds = in.computedBuds();
		}
		Integer mergeable = root.path("mergeable_products").isInt() ? Integer.valueOf(root.get("mergeable_products").asInt())
				: in.computedMergeable();
		Integer margin = root.has("projection_margin") ? Integer.valueOf(root.get("projection_margin").asInt())
				: in.computedMargin(); // boxed on both sides: a null fallback must not unbox
		return new Row(in.additions(), in.zt(), hasBuds, buds, mergeable, margin);
	}

	private ManifestIntrinsics() {}

	/**
	 * Whether {@link #compute} expands the matrices of this file: for a missing {@code additions}, or, at
	 * {@code maxDim ≤ HUMAN_MAX_DIM}, for the human-readable forms and the small-scheme fallbacks. An upstream pin
	 * stub (a download away) is expanded only when a value it lacks is needed: with {@code additions}, {@code buds},
	 * {@code projection_margin} (and {@code zt} when it names {@code Z}) stamped — {@code ProvenMetrics} at write
	 * time, {@code StampProvenMetrics} for older files — and above the human-form rank, it never is, so the cache
	 * is only the fallback for unstamped pins. Explicit files are local: unchanged.
	 */
	static boolean needsDecode(JsonNode root, int maxDim) {
		if (stampedAdditions(root) == null) return true;
		if (maxDim > HUMAN_MAX_DIM) return false;
		if (!SchemeIO.isStub(root) || eu.solven.matmul.io.UpstreamPinStubs.pinOf(root).isEmpty()) return true;
		boolean stamped = root.has("buds") && root.has("projection_margin")
				&& (root.has("zt") || !SchemeIO.fieldTags(root).contains("Z"));
		int rank = root.path("m").asInt(Integer.MAX_VALUE);
		return !stamped || rank <= HUMAN_MAX_RANK;
	}

	static Integer stampedAdditions(JsonNode root) {
		return (root.has("additions") && root.get("additions").isInt()) ? root.get("additions").asInt() : null;
	}

	/**
	 * The matrix-derived values of the scheme {@code root} (max dimension {@code maxDim}). Expands the matrices only
	 * under the generator's rule ({@link #needsDecode}): a large scheme whose additions are stamped is never expanded.
	 */
	public static Intrinsic compute(JsonNode root, int maxDim) {
		boolean isComplex = SchemeIO.isComplex(root);
		Integer additions = stampedAdditions(root);

		// Expand the explicit scheme ONLY when a downstream projection needs the matrices: the human-friendly
		// render (small schemes, #188) or a still-missing additions count.
		NonCubicBilinearAlgorithm realAlg = null;
		if (needsDecode(root, maxDim)) {
			try {
				if (isComplex) {
					ComplexNonCubicBilinearAlgorithm alg = SchemeIO.readComplex(root);
					if (additions == null) additions = Verifier.additionCount(alg);
				} else if (SchemeIO.isReduced(root)) {
					// _reduced files have CSE-encoded structure; use the reduced reader.
					realAlg = SchemeIO.readReduced(root);
					if (additions == null) additions = Verifier.additionCount(realAlg);
				} else {
					realAlg = SchemeIO.read(root);
					if (additions == null) additions = Verifier.additionCount(realAlg);
				}
			} catch (Exception ignored) {
				// best-effort; large/stub schemes may not expand — additions then stays as sourced from JSON.
				realAlg = null;
			}
		}

		// Content hash: the stamped one, else computed from the matrices (an explicit file never stamped).
		String contentHash = SchemeIO.readHash(root);
		if (contentHash == null && !isComplex) {
			try {
				NonCubicBilinearAlgorithm a = realAlg != null ? realAlg
						: SchemeIO.isReduced(root) ? SchemeIO.readReduced(root) : SchemeIO.read(root);
				if (a != null) contentHash = SchemeIO.contentHash(a);
			} catch (Exception e) {
				contentHash = null; // a stub without matrices and without a stamped hash: no hash link
			}
		}

		// zt: the stamped value, else computed from the coefficients of a decoded integer scheme.
		Boolean zt = SchemeIO.readZT(root);
		if (zt == null && realAlg != null && SchemeIO.fieldTags(root).contains("Z")) {
			zt = SchemeIO.isTernary(realAlg);
		}

		List<String> mults = null;
		List<String> elems = null;
		if (realAlg != null && realAlg.r <= HUMAN_MAX_RANK && maxDim <= HUMAN_MAX_DIM) {
			HumanScheme.Readable hr = HumanScheme.of(realAlg);
			mults = List.copyOf(hr.multiplications());
			elems = List.copyOf(hr.elements());
		}

		String computedBuds = null;
		Boolean computedHasBuds = null;
		if (!(root.has("buds") || root.has("has_buds")) && realAlg != null && maxDim <= HUMAN_MAX_DIM) {
			var bs = eu.solven.matmul.catalog.SerendipitousBudProduct.summarise(realAlg);
			computedBuds = bs.summary();
			computedHasBuds = bs.hasBuds();
		}

		// Products one shared-factor merge layer would save, for a decoded scheme that carries no stamp.
		Integer computedMergeable = null;
		if (!root.path("mergeable_products").isInt() && realAlg != null) {
			int ch = eu.solven.matmul.catalog.ProvenMetrics.censusChar(SchemeIO.fieldTags(root));
			if (ch != 3) {
				try {
					computedMergeable = eu.solven.matmul.catalog.SharedProductCensus.of(realAlg, ch).mergeable();
				} catch (RuntimeException ignored) {
					// not computed: absent
				}
			}
		}

		Integer computedMargin = null;
		if (!root.has("projection_margin") && realAlg != null && maxDim <= HUMAN_MAX_DIM) {
			computedMargin = eu.solven.matmul.catalog.ProjectionSearch.projectionMargin(realAlg);
		}

		return new Intrinsic(realAlg != null, additions, contentHash, zt, mults, elems, computedBuds, computedMargin,
				computedHasBuds, computedMergeable);
	}

	// ── persistent cache ────────────────────────────────────────────────────────

	/**
	 * Classes whose bytecode decides the cached values: a change in any of them invalidates the whole cache. Not
	 * transitive (a change in a helper they call is not seen): {@link #VERSION} covers that by hand, and the
	 * regeneration workflow runs without the cache once a week.
	 */
	static final List<Class<?>> FINGERPRINTED = List.of(ManifestIntrinsics.class, SchemeIO.class, HumanScheme.class,
			Verifier.class, NonCubicBilinearAlgorithm.class, eu.solven.matmul.SparseFactorMatrix.class,
			eu.solven.matmul.Rational.class, eu.solven.matmul.catalog.SerendipitousBudProduct.class,
			eu.solven.matmul.catalog.ProjectionSearch.class, eu.solven.matmul.catalog.Lineage.class,
			eu.solven.matmul.io.UpstreamPin.class, eu.solven.matmul.io.UpstreamPinStubs.class,
			eu.solven.matmul.io.RankRowSchemeJson.class, eu.solven.matmul.io.MapleTensorParser.class,
			eu.solven.matmul.io.Gf2MaskScheme.class, eu.solven.matmul.catalog.SharedProductCensus.class,
			eu.solven.matmul.catalog.ProvenMetrics.class);

	/** sha256 over {@link #VERSION} and the bytecode of {@link #FINGERPRINTED}. */
	public static String codeFingerprint() {
		try {
			MessageDigest md = MessageDigest.getInstance("SHA-256");
			md.update(("v" + VERSION).getBytes(java.nio.charset.StandardCharsets.UTF_8));
			for (Class<?> c : FINGERPRINTED) {
				md.update(c.getName().getBytes(java.nio.charset.StandardCharsets.UTF_8));
				try (InputStream in = c.getResourceAsStream(c.getSimpleName() + ".class")) {
					if (in == null) throw new IllegalStateException("no bytecode for " + c.getName());
					md.update(in.readAllBytes());
				}
			}
			return HexFormat.of().formatHex(md.digest());
		} catch (IOException | java.security.NoSuchAlgorithmException e) {
			throw new IllegalStateException(e);
		}
	}

	public static String sha256(byte[] bytes) {
		return GenerateCatalogManifest.sha256(bytes);
	}

	/**
	 * {@link Intrinsic}s by sha256 of the scheme file's bytes, persisted as gzipped JSON. Loaded only when its code
	 * fingerprint matches; written back with exactly the entries the run used (so it never grows stale entries).
	 * Only decoded results are stored: a failed decode (e.g. a network failure on a pin) is retried next run.
	 */
	public static final class Cache {
		private static final JsonMapper M = JsonMapper.builder().build();

		private final Map<String, Intrinsic> loaded = new java.util.concurrent.ConcurrentHashMap<>();
		private final Map<String, Intrinsic> used = new java.util.concurrent.ConcurrentHashMap<>();
		private final String fingerprint;

		private Cache(String fingerprint) {
			this.fingerprint = fingerprint;
		}

		public static Cache empty() {
			return new Cache(codeFingerprint());
		}

		/** The cache at {@code file}; empty when absent, unreadable or written by other code. */
		public static Cache load(Path file) {
			Cache c = empty();
			if (file == null || !Files.isRegularFile(file)) {
				log.info("manifest metrics cache: none at {} — every pin is decoded", file);
				return c;
			}
			try (InputStream in = new GZIPInputStream(Files.newInputStream(file))) {
				JsonNode root = M.readTree(in);
				String fp = root.path("code").asString("");
				if (!fp.equals(c.fingerprint)) {
					log.info("manifest metrics cache {}: written by other code ({} ≠ {}) — ignored", file, fp, c.fingerprint);
					return c;
				}
				root.path("entries").properties().forEach(e -> c.loaded.put(e.getKey(), fromJson(e.getValue())));
				log.info("manifest metrics cache {}: {} entries loaded", file, c.loaded.size());
			} catch (IOException | RuntimeException e) {
				log.warn("manifest metrics cache {} unreadable ({}) — ignored", file, e.toString());
			}
			return c;
		}

		/** The cached values for a file of sha256 {@code key}, or null. */
		public Intrinsic get(String key) {
			Intrinsic i = loaded.get(key);
			if (i != null) used.put(key, i);
			return i;
		}

		public void put(String key, Intrinsic i) {
			if (i.decoded()) used.put(key, i);
		}

		public int size() {
			return used.size();
		}

		/**
		 * Write the entries this run used (sorted by key, so the file is reproducible) — plus, with
		 * {@code keepUnused} (a partial run, which looked at some files only), every entry loaded.
		 */
		public void save(Path file, boolean keepUnused) throws IOException {
			ObjectNode root = M.createObjectNode();
			root.put("code", fingerprint);
			ObjectNode entries = root.putObject("entries");
			java.util.TreeMap<String, Intrinsic> all = new java.util.TreeMap<>(used);
			if (keepUnused) loaded.forEach(all::putIfAbsent);
			all.forEach((k, v) -> entries.set(k, toJson(v)));
			if (file.toAbsolutePath().getParent() != null) Files.createDirectories(file.toAbsolutePath().getParent());
			Path tmp = Files.createTempFile(file.toAbsolutePath().getParent(), "manifest-metrics", ".part");
			try (var out = new GZIPOutputStream(Files.newOutputStream(tmp))) {
				M.writeValue(out, root);
			}
			Files.move(tmp, file, java.nio.file.StandardCopyOption.REPLACE_EXISTING,
					java.nio.file.StandardCopyOption.ATOMIC_MOVE);
			log.info("manifest metrics cache {}: {} entries written", file, all.size());
		}

		private static ObjectNode toJson(Intrinsic i) {
			ObjectNode o = M.createObjectNode();
			o.put("decoded", i.decoded());
			if (i.additions() != null) o.put("additions", i.additions());
			if (i.contentHash() != null) o.put("hash", i.contentHash());
			if (i.zt() != null) o.put("zt", i.zt());
			if (i.multiplications() != null) {
				ArrayNode a = o.putArray("multiplications");
				i.multiplications().forEach(a::add);
			}
			if (i.elements() != null) {
				ArrayNode a = o.putArray("elements");
				i.elements().forEach(a::add);
			}
			if (i.computedBuds() != null) o.put("buds", i.computedBuds());
			if (i.computedMargin() != null) o.put("projection_margin", i.computedMargin());
			if (i.computedHasBuds() != null) o.put("has_buds", i.computedHasBuds());
			if (i.computedMergeable() != null) o.put("mergeable_products", i.computedMergeable());
			return o;
		}

		private static Intrinsic fromJson(JsonNode o) {
			return new Intrinsic(o.path("decoded").asBoolean(false),
					o.has("additions") ? o.get("additions").asInt() : null,
					o.has("hash") ? o.get("hash").asString() : null,
					o.has("zt") ? o.get("zt").asBoolean() : null,
					strings(o.get("multiplications")), strings(o.get("elements")),
					o.has("buds") ? o.get("buds").asString() : null,
					o.has("projection_margin") ? o.get("projection_margin").asInt() : null,
					o.has("has_buds") ? o.get("has_buds").asBoolean() : null,
					o.has("mergeable_products") ? o.get("mergeable_products").asInt() : null);
		}

		private static List<String> strings(JsonNode a) {
			if (a == null || !a.isArray()) return null;
			List<String> out = new ArrayList<>(a.size());
			a.forEach(e -> out.add(e.asString()));
			return List.copyOf(out);
		}
	}
}
