package eu.solven.matmul.io;

import java.io.ByteArrayInputStream;
import java.io.IOException;
import java.net.URI;
import java.net.http.HttpClient;
import java.net.http.HttpRequest;
import java.net.http.HttpResponse;
import java.nio.file.Files;
import java.nio.file.Path;
import java.security.MessageDigest;
import java.security.NoSuchAlgorithmException;
import java.time.Duration;
import java.util.ArrayList;
import java.util.HexFormat;
import java.util.List;
import java.util.Optional;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import java.util.zip.GZIPInputStream;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.verifiers.Verifier;

import lombok.extern.slf4j.Slf4j;
import tools.jackson.databind.JsonNode;
import tools.jackson.databind.json.JsonMapper;

/**
 * A lineage atom backed by a scheme file that lives in <b>someone else's repository</b>,
 * pinned so that the reference never silently changes meaning:
 *
 * <pre>Upstream(repo=OWNER/NAME,class=ZT|Z|Q|F2,commit=&lt;40 or 64 hex&gt;,path=&lt;repo path&gt;,sha256=&lt;64 hex&gt;)</pre>
 *
 * <p>The commit is a SHA-1 id (40 hex) or, for a repository in git's SHA-256 object format
 * ({@code lclarko/smrt-fmm-schemes}, 2026-12), a SHA-256 id (64 hex): {@link #COMMIT_ID}. Until
 * 2027-01 only 40 hex parsed, so such a repository could be read only through someone's mirror.</p>
 *
 * <p>Why: schemes with a dimension above the importer's explicit cap (Sidebottom's and He's
 * ⟨17..32⟩ files, 2000–12000 products, several GB as canonical JSON) are too large to commit
 * here. The catalog holds a few-hundred-byte stub whose lineage is this atom; replay fetches
 * the bytes on demand. Durability is layered:
 *
 * <ol>
 *   <li>the <b>commit</b> pins the version (a branch name would follow force-pushes and
 *       re-uploads); the <b>sha256</b> of the raw file bytes is checked on every fetch, so a
 *       substituted file is refused, never replayed;</li>
 *   <li>bytes are read from the local cache, then the origin at that commit, then our mirror
 *       fork {@code solven-eu/NAME} at the same commit (kept by
 *       {@code scripts/sync-upstream-mirrors.sh}: fast-forward only, a {@code pin-*} tag per
 *       pinned commit so the commit stays reachable whatever the branches do);</li>
 *   <li>the origin is also submitted to Software Heritage by the same script — a third copy,
 *       outside GitHub.</li>
 * </ol>
 *
 * <p>The coefficient {@code class} is part of the ref (like {@code r=} in
 * {@code TA_lita_npz(n=N,r=R)}) so field inference never needs a download: it is a fact about
 * the pinned bytes, established by the exact gate at import. {@code ZT}, {@code Z} and {@code Q} are
 * characteristic-0 classes (gate: the exact identity over ℚ); {@code F2} is a scheme published as a
 * GF(2) certificate (gate: the exact identity mod 2 only, issue #70) — it claims nothing in
 * characteristic 0, so it never feeds a ℚ lookup. Refs written before {@code F2} existed parse
 * unchanged.</p>
 *
 * <p>A repository without a licence for its coefficients is pinned whatever the size (its
 * {@code explicitMaxDim} is 0). The pinned file is decoded by its own layout: Perminov's dense
 * JSON, the rank-row JSON, Lyle's dense-row JSON ({@link DenseRowSchemeJson}), FMM-Lille's Maple
 * tensor ({@code .mpl[.bz2|.gz]}, {@link #isMaple}) or the GF(2) hex-mask text ({@code {n}x{m}x{p}.txt[.gz]}, {@link Gf2MaskScheme}), gzip / bzip2 being undone
 * first.</p>
 */
@Slf4j
public record UpstreamPin(String repo, String cls, String commit, String path, String sha256) {

	/** Org holding the mirror forks; the mirror of {@code OWNER/NAME} is {@code MIRROR_ORG/NAME}. */
	public static final String MIRROR_ORG = "solven-eu";

	/**
	 * A full git commit id: SHA-1 (40 hex) or, in a SHA-256 object-format repository, SHA-256 (64 hex).
	 * Every place that checks a commit id of an upstream repository uses this, never a literal {@code {40}}.
	 */
	public static final String COMMIT_ID = "(?:[0-9a-f]{40}|[0-9a-f]{64})";

	private static final Pattern COMMIT_ID_PATTERN = Pattern.compile(COMMIT_ID);

	private static final Pattern REF = Pattern.compile("Upstream\\(repo=([A-Za-z0-9_.-]+/[A-Za-z0-9_.-]+),"
			+ "class=(ZT|Z|Q|F2),commit=(" + COMMIT_ID + "),path=([^,()]+),sha256=([0-9a-f]{64})\\)");

	/** Is {@code s} a full commit id ({@link #COMMIT_ID}): 40 hex (SHA-1) or 64 hex (SHA-256)? */
	public static boolean isCommitId(String s) {
		return s != null && COMMIT_ID_PATTERN.matcher(s).matches();
	}

	private static final JsonMapper MAPPER = JsonMapper.builder().build();

	public UpstreamPin {
		String ref = "Upstream(repo=" + repo + ",class=" + cls + ",commit=" + commit + ",path=" + path + ",sha256="
				+ sha256 + ")";
		if (!REF.matcher(ref).matches()) throw new IllegalArgumentException("not a valid upstream pin: " + ref);
	}

	public static boolean isRef(String ref) {
		return ref != null && REF.matcher(ref).matches();
	}

	public static Optional<UpstreamPin> parse(String ref) {
		if (ref == null) return Optional.empty();
		Matcher m = REF.matcher(ref);
		if (!m.matches()) return Optional.empty();
		return Optional.of(new UpstreamPin(m.group(1), m.group(2), m.group(3), m.group(4), m.group(5)));
	}

	/** The lineage-atom string; {@link #parse} of it gives this pin back. */
	public String ref() {
		return "Upstream(repo=" + repo + ",class=" + cls + ",commit=" + commit + ",path=" + path + ",sha256=" + sha256
				+ ")";
	}

	public String mirror() {
		return mirrorOf(repo);
	}

	/**
	 * The {@code solven-eu} mirror of an origin {@code OWNER/NAME}: the {@code mirror} of its entry in
	 * {@code references/catalogs/upstream-repositories.json} ({@link UpstreamRepositoryRegistry}), else
	 * {@code solven-eu/NAME}. The registry names a mirror explicitly where the default cannot work: two
	 * origins sharing a repository name ({@code avivorly/matmul-explicit-schemes} and
	 * {@code aviv-stack/matmul-explicit-schemes}, 2026-12-16) would map to one fork.
	 * {@code scripts/sync-upstream-mirrors.sh} reads the same file; {@code TestUpstreamMirrorNames}
	 * checks uniqueness.
	 */
	public static String mirrorOf(String repo) {
		return UpstreamRepositoryRegistry.get().byRepo(repo).map(UpstreamRepositoryRegistry.Entry::mirror)
				.orElseGet(() -> MIRROR_ORG + "/" + repo.substring(repo.indexOf('/') + 1));
	}

	/** Browsable, version-pinned URL of the file at the origin. */
	public String blobUrl() {
		return "https://github.com/" + repo + "/blob/" + commit + "/" + path;
	}

	/** Where the bytes are looked for, in order (after the local cache). */
	public List<String> sources() {
		return List.of(originUrl(), mirrorUrl());
	}

	private String originUrl() {
		return "https://raw.githubusercontent.com/" + repo + "/" + commit + "/" + path;
	}

	private String mirrorUrl() {
		return "https://raw.githubusercontent.com/" + mirror() + "/" + commit + "/" + path;
	}

	/** Where a pin's verified bytes came from. */
	public enum Via {
		/** The local cache ({@link #cacheDir()}), already sha256-checked. */
		CACHE,
		/** The origin repository at the pinned commit. */
		ORIGIN,
		/** Our {@code solven-eu} mirror fork at the pinned commit (the origin failed or was skipped). */
		MIRROR,
		/**
		 * An offline archive ({@code -Dmatmul.upstream.converted}): the pin already decoded into our
		 * own format, checked against the content hash it records. No upstream bytes, no network.
		 */
		CONVERTED
	}

	/** The verified raw bytes of a pin, and where they came from. */
	public record Fetched(byte[] bytes, Via via) {}

	/**
	 * How this JVM first obtained each pin's bytes (sha256 → via). Replay reaches a pin through
	 * several readers (the lookup's {@code parseCached}, a {@code PARAMETRIC} leaf, a direct
	 * {@link #build}); a caller that wants to know which source served a pin reads it here rather
	 * than threading a listener through all of them. The replay snapshot
	 * ({@code docs.verify.ReplaySnapshot}) starts from a cold cache, so this says origin or mirror.
	 */
	private static final java.util.concurrent.ConcurrentHashMap<String, Via> OBTAINED =
			new java.util.concurrent.ConcurrentHashMap<>();

	/** How this JVM first obtained the bytes with this sha256, if it did. */
	public static Optional<Via> obtainedVia(String sha256) {
		return Optional.ofNullable(OBTAINED.get(sha256));
	}

	/**
	 * Network sources tried after the cache, as {@code -Dmatmul.upstream.sources} names them
	 * ({@code origin}, {@code mirror}, comma-separated; default {@code origin,mirror}). Restricting it
	 * to {@code mirror} proves a pin replays from our fork alone, the case of a deleted or rewritten
	 * origin ({@code TestPinReplayColdCache}, the monthly replay snapshot's mirror pass).
	 */
	static List<Via> networkSources() {
		String spec = System.getProperty("matmul.upstream.sources", "origin,mirror");
		List<Via> out = new ArrayList<>();
		for (String tok : spec.split(",")) {
			switch (tok.trim().toLowerCase(java.util.Locale.ROOT)) {
				case "origin" -> out.add(Via.ORIGIN);
				case "mirror" -> out.add(Via.MIRROR);
				case "" -> { }
				default -> throw new IllegalArgumentException("matmul.upstream.sources: unknown source '" + tok + "'");
			}
		}
		return out;
	}

	/**
	 * Fields the class proves, as a formula leaf: an integer scheme reduces mod every prime
	 * (CLAUDE.md "Field discipline": Z ⇒ F₂, F₃), a rational one is claimed over Q, R, C only
	 * (a reduction mod 3 is a per-scheme property, stamped on the stub, not on the atom).
	 */
	public List<String> fields() {
		return switch (cls) {
			case "Q" -> List.of("Q", "R", "C");
			// A GF(2) certificate: valid mod 2 by its gate, nothing else is implied (CLAUDE.md "ZT is NOT a
			// field" / "Field discipline": characteristic 2 is its own universe).
			case "F2" -> List.of("F2");
			default -> List.of("F2", "F3", "Z", "Q", "R", "C");
		};
	}

	/** Is the class a characteristic-0 one (the pinned bytes compute matmul over ℚ)? {@code F2} is not. */
	public boolean characteristicZero() {
		return !cls.equals("F2");
	}

	/**
	 * Fields a pin STUB claims: the {@code verified} fields of the pinned bytes, capped on the
	 * characteristic-0 side by the class ({@link #fields()}), but keeping a verified F₂ / F₃. A
	 * rational scheme whose denominators are coprime to p reduces mod p (CLAUDE.md "Field
	 * discipline"), and that is a property of the scheme, not of its class: capping by
	 * {@link #fields()} alone dropped F₃ from Perminov's ⟨4,12,13⟩:422 and ⟨4,12,14⟩:452 (powers of
	 * 2 in the denominators; stamped by hand in schemes#8, 2026-12-22). Canonical order.
	 */
	public List<String> stubFields(List<String> verified) {
		List<String> out = new ArrayList<>();
		for (String t : List.of("F2", "F3", "Z", "Q", "R", "C")) {
			if (verified.contains(t) && (t.equals("F2") || t.equals("F3") || fields().contains(t))) out.add(t);
		}
		return out;
	}

	/**
	 * The modular fields (F₂, F₃) a decoded scheme computes matmul over, each by the exact residual
	 * mod p ({@link Verifier#residualNonCubicFp}): a denominator divisible by p is refused before
	 * any product is formed, so a rational scheme with even denominators costs one pass for F₂.
	 */
	public static List<String> modularFields(NonCubicBilinearAlgorithm alg) {
		List<String> out = new ArrayList<>();
		if (Verifier.residualNonCubicFp(alg, 2).exact()) out.add("F2");
		if (Verifier.residualNonCubicFp(alg, 3).exact()) out.add("F3");
		return out;
	}

	/** Cache directory: {@code -Dmatmul.upstream.cache}, else {@code ~/.cache/matmulcatalog/upstream}. */
	public static Path cacheDir() {
		String p = System.getProperty("matmul.upstream.cache");
		if (p != null && !p.isBlank()) return Path.of(p);
		return Path.of(System.getProperty("user.home"), ".cache", "matmulcatalog", "upstream");
	}

	/** Downloads this JVM made (cache misses), and their bytes: reported so a cold cache is never a silent stall. */
	private static final java.util.concurrent.atomic.AtomicLong DOWNLOADS = new java.util.concurrent.atomic.AtomicLong();
	private static final java.util.concurrent.atomic.AtomicLong DOWNLOADED_BYTES = new java.util.concurrent.atomic.AtomicLong();

	/** Number of pinned files this JVM fetched over the network (cache misses). */
	public static long downloads() {
		return DOWNLOADS.get();
	}

	/** Bytes this JVM fetched over the network (cache misses). */
	public static long downloadedBytes() {
		return DOWNLOADED_BYTES.get();
	}

	/** The raw file bytes (still compressed for a {@code .gz} / {@code .bz2}), sha256-verified. */
	public byte[] bytes() throws IOException {
		return fetch().bytes();
	}

	/** {@link #bytes()}, with the source that served them. */
	public Fetched fetch() throws IOException {
		Path cached = cacheDir().resolve(sha256);
		if (Files.isRegularFile(cached)) {
			byte[] b = Files.readAllBytes(cached);
			if (sha256(b).equals(sha256)) {
				OBTAINED.putIfAbsent(sha256, Via.CACHE);
				return new Fetched(b, Via.CACHE);
			}
			Files.delete(cached); // a corrupted cache entry is dropped, then re-fetched
		}
		List<String> failures = new ArrayList<>();
		HttpClient client = HttpClient.newBuilder().followRedirects(HttpClient.Redirect.NORMAL)
				.connectTimeout(Duration.ofSeconds(30)).build();
		for (Via via : networkSources()) {
			String url = via == Via.ORIGIN ? originUrl() : mirrorUrl();
			try {
				HttpRequest req = HttpRequest.newBuilder(URI.create(url))
						.header("User-Agent", "matmul-catalog/upstream-pin").timeout(Duration.ofMinutes(5)).GET().build();
				HttpResponse<byte[]> resp = client.send(req, HttpResponse.BodyHandlers.ofByteArray());
				if (resp.statusCode() / 100 != 2) {
					failures.add(url + " → HTTP " + resp.statusCode());
					continue;
				}
				byte[] b = resp.body();
				String got = sha256(b);
				if (!got.equals(sha256)) {
					// Never replay substituted content: the pin names exact bytes.
					failures.add(url + " → sha256 " + got + " (pinned " + sha256 + ")");
					continue;
				}
				Files.createDirectories(cacheDir());
				Path tmp = Files.createTempFile(cacheDir(), sha256, ".part");
				Files.write(tmp, b);
				Files.move(tmp, cached, java.nio.file.StandardCopyOption.REPLACE_EXISTING,
						java.nio.file.StandardCopyOption.ATOMIC_MOVE);
				OBTAINED.putIfAbsent(sha256, via);
				long n = DOWNLOADS.incrementAndGet();
				long total = DOWNLOADED_BYTES.addAndGet(b.length);
				// The first one says the cache is cold; then one line per 25 (a cold CI cache fetches thousands).
				if (n == 1 || n % 25 == 0) {
					log.info("[upstream-pin] cache miss #{}: fetched {} ({} MB so far) into {}", n, url, total >> 20, cacheDir());
				}
				return new Fetched(b, via);
			} catch (InterruptedException e) {
				Thread.currentThread().interrupt();
				throw new IOException("interrupted fetching " + url, e);
			} catch (IOException e) {
				failures.add(url + " → " + e);
			}
		}
		throw new IOException("upstream pin unavailable from every source: " + ref() + " — " + failures);
	}

	/**
	 * Replay: the converted archive when one is configured and holds this pin, else fetch, verify,
	 * decode (rank-row, dense-row, Perminov dense or Maple tensor layout, as the file says).
	 */
	public NonCubicBilinearAlgorithm build() throws IOException {
		Optional<Path> converted = convertedFile();
		if (converted.isPresent()) return readConverted(converted.get());
		return decode(bytes(), path);
	}

	/**
	 * {@link #build()}, memoised by sha256 for this JVM: what the lineage replay and the lookup's pin-stub decode
	 * call. {@link #build()} itself re-reads and re-verifies the bytes on every call.
	 */
	public NonCubicBilinearAlgorithm buildCached() throws IOException {
		NonCubicBilinearAlgorithm hit = DECODED.getIfPresent(sha256);
		if (hit != null) return hit;
		NonCubicBilinearAlgorithm built = build();
		DECODED.put(sha256, built);
		return built;
	}

	/**
	 * {@link #buildCached} by sha256 (the verified bytes fix the matrices), bounded by an eighth of the heap in estimated
	 * retained bytes. Shared by the lineage replay ({@code Upstream(…)} leaves) and the lookup's pin-stub decode.
	 * Without it a whole-catalog rank check decoded the same large rational pins once per stub standing on them,
	 * each decode GBs of transient {@code Rational}/JSON and a spot check (2026-12-31).
	 */
	private static final com.google.common.cache.Cache<String, NonCubicBilinearAlgorithm> DECODED =
			com.google.common.cache.CacheBuilder.newBuilder()
					.concurrencyLevel(1) // one segment: the whole budget for a few large entries
					// An eighth. Since 2027-01 the lookup no longer keeps a second copy of each decoded pin in its
					// parse cache (FieldAwareLookup.PIN_STUBS), so this is the only copy. A quarter, tried then,
					// filled a 10 GB sweep together with the other caches (each sized as a share of the heap).
					.maximumWeight(Math.max(64L << 20, Runtime.getRuntime().maxMemory() / 8))
					.weigher((String k, NonCubicBilinearAlgorithm a) -> (int) Math.min(Integer.MAX_VALUE,
							eu.solven.matmul.catalog.CompactScheme.approxBytes(a)))
					.build();

	/** Drop the decoded pins (tests that swap the pin cache directory under the same sha256). */
	public static void invalidateDecoded() {
		DECODED.invalidateAll();
	}

	/**
	 * Directory of pins already decoded into our format, one {@code <sha256>.json} per pin:
	 * {@code -Dmatmul.upstream.converted}, unset by default. The replay snapshot's bundle
	 * ({@code docs.verify.ReplaySnapshot}) ships one so the archive rebuilds with no network at all.
	 */
	public static final String CONVERTED_PROPERTY = "matmul.upstream.converted";

	/** This pin's converted file, when a converted archive is configured and holds it. */
	Optional<Path> convertedFile() {
		String dir = System.getProperty(CONVERTED_PROPERTY, "");
		if (dir.isBlank()) return Optional.empty();
		Path f = Path.of(dir).resolve(sha256 + ".json");
		return Files.isRegularFile(f) ? Optional.of(f) : Optional.empty();
	}

	/**
	 * A converted pin: our own JSON of the decoded scheme, naming the upstream file it came from
	 * ({@code upstream_sha256}) and the content hash it decodes to ({@code hash}). Refused, never
	 * silently skipped, when either does not match: the archive was built for another pin, or its
	 * matrices were altered. The bytes' sha256 cannot be checked (they are not the upstream bytes);
	 * the content hash takes its place, and every stub standing on the pin re-checks its own stamped
	 * hash after the rebuild.
	 */
	NonCubicBilinearAlgorithm readConverted(Path f) throws IOException {
		JsonNode root = SchemeIO.parseJson(f.toFile());
		String upstream = root.path("upstream_sha256").asText("");
		if (!upstream.equals(sha256)) {
			throw new IOException("converted pin " + f + " is for upstream sha256 '" + upstream + "', not " + ref());
		}
		String recorded = SchemeIO.readHash(root);
		NonCubicBilinearAlgorithm alg = SchemeIO.readBilinear(f.toFile());
		String got = SchemeIO.contentHash(alg);
		if (recorded == null || !recorded.equals(got)) {
			throw new IOException("converted pin " + f + " decodes to content hash " + got + ", it records " + recorded);
		}
		OBTAINED.putIfAbsent(sha256, Via.CONVERTED);
		return alg;
	}

	/**
	 * This pin in our own format, for an offline archive ({@link #CONVERTED_PROPERTY}): the decoded
	 * scheme as {@link SchemeIO#write} emits it (dense below the sparse threshold, sparse above, exact
	 * coefficients), preceded by {@code upstream} (the pin), {@code upstream_sha256} and {@code hash}
	 * (its content hash). Throws when our format does not reproduce the decoded content exactly.
	 */
	public byte[] converted() throws IOException {
		NonCubicBilinearAlgorithm alg = decode(bytes(), path);
		String hash = SchemeIO.contentHash(alg);
		Path tmp = Files.createTempFile("upstream-pin-converted-", ".json");
		try {
			SchemeIO.write(alg, tmp.toFile());
			String back = SchemeIO.contentHash(SchemeIO.readBilinear(tmp.toFile()));
			if (!back.equals(hash)) {
				throw new IOException("our format does not reproduce " + ref() + ": " + hash + " → " + back);
			}
			JsonNode body = SchemeIO.parseJson(tmp.toFile());
			tools.jackson.databind.node.ObjectNode out = MAPPER.createObjectNode();
			out.put("upstream", ref());
			out.put("upstream_sha256", sha256);
			out.put("hash", hash);
			body.properties().forEach(e -> {
				if (!out.has(e.getKey())) out.set(e.getKey(), e.getValue());
			});
			return eu.solven.matmul.catalog.MatrixJsonFormatter.format(out).getBytes(java.nio.charset.StandardCharsets.UTF_8);
		} finally {
			Files.deleteIfExists(tmp);
		}
	}

	/**
	 * Is {@code path} a Maple tensor file ({@code *.mpl}, {@code *.mpl.bz2}, {@code *.mpl.gz}): FMM-Lille's
	 * {@code Tensor:=TriadSet([Triad([U, V, Wᵀ]), …])} layout, read by {@link MapleTensorParser}?
	 * Canli's Quantavane records are published only in it (2026-11).
	 */
	public static boolean isMaple(String path) {
		return path.endsWith(".mpl") || path.endsWith(".mpl.bz2") || path.endsWith(".mpl.gz");
	}

	/** The file bytes once decompressed: gunzip for {@code .gz}, bunzip2 for {@code .bz2}, else as is. */
	public static byte[] decompress(byte[] raw, String path) throws IOException {
		if (path.endsWith(".gz")) return gunzip(raw);
		if (path.endsWith(".bz2")) return bunzip2(raw);
		return raw;
	}

	public static NonCubicBilinearAlgorithm decode(byte[] raw, String path) throws IOException {
		byte[] json = decompress(raw, path);
		if (Gf2MaskScheme.matchesPath(path)) {
			// GF(2) hex masks: the format is in the file name, the rank is the line count.
			return Gf2MaskScheme.read(json, path);
		}
		if (isMaple(path)) {
			// Same layout as FMM-Lille's _tensor.mpl artifacts: W is given p×n (transposed), the
			// parser re-orients it; the import gate's exact check refuses any misreading.
			return MapleTensorParser.parse(new String(json, java.nio.charset.StandardCharsets.UTF_8));
		}
		// Rank-row files (Sidebottom, He, Shukla) are the largest pins: streamed, never a tree (2027-01-01).
		java.util.Optional<NonCubicBilinearAlgorithm> streamed = RankRowSchemeJson.readStreaming(json);
		if (streamed.isPresent()) return streamed.get();
		JsonNode root = MAPPER.readTree(json);
		if (RankRowSchemeJson.matches(root)) return RankRowSchemeJson.read(root);
		// Wayde Lyle's dense rows (format / dimension, U V W, a declared trace / direct convention).
		if (DenseRowSchemeJson.matches(root)) return DenseRowSchemeJson.read(root);
		Path tmp = Files.createTempFile("upstream-pin-", ".json");
		try {
			Files.write(tmp, json);
			return SchemeIO.readBilinear(tmp.toFile());
		} finally {
			Files.deleteIfExists(tmp);
		}
	}

	public static String sha256(byte[] b) {
		try {
			return HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256").digest(b));
		} catch (NoSuchAlgorithmException e) {
			throw new IllegalStateException(e);
		}
	}

	static byte[] gunzip(byte[] gz) throws IOException {
		try (GZIPInputStream in = new GZIPInputStream(new ByteArrayInputStream(gz))) {
			return in.readAllBytes();
		}
	}

	static byte[] bunzip2(byte[] bz) throws IOException {
		try (var in = new org.apache.commons.compress.compressors.bzip2.BZip2CompressorInputStream(
				new ByteArrayInputStream(bz), /* decompressConcatenated */ true)) {
			return in.readAllBytes();
		}
	}
}
