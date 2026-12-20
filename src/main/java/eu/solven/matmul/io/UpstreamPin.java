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

import tools.jackson.databind.JsonNode;
import tools.jackson.databind.json.JsonMapper;

/**
 * A lineage atom backed by a scheme file that lives in <b>someone else's repository</b>,
 * pinned so that the reference never silently changes meaning:
 *
 * <pre>Upstream(repo=OWNER/NAME,class=ZT|Z|Q,commit=&lt;40 hex&gt;,path=&lt;repo path&gt;,sha256=&lt;64 hex&gt;)</pre>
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
 * the pinned bytes, established by the exact gate at import.</p>
 */
public record UpstreamPin(String repo, String cls, String commit, String path, String sha256) {

	/** Org holding the mirror forks; the mirror of {@code OWNER/NAME} is {@code MIRROR_ORG/NAME}. */
	public static final String MIRROR_ORG = "solven-eu";

	private static final Pattern REF = Pattern.compile("Upstream\\(repo=([A-Za-z0-9_.-]+/[A-Za-z0-9_.-]+),"
			+ "class=(ZT|Z|Q),commit=([0-9a-f]{40}),path=([^,()]+),sha256=([0-9a-f]{64})\\)");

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
	 * Mirror forks whose name cannot be the origin's: two origins sharing a repository name would
	 * map to the same fork, which belongs to only one fork network and cannot serve the other's
	 * commits. {@code avivorly/matmul-explicit-schemes} and {@code aviv-stack/matmul-explicit-schemes}
	 * (2026-12-16) are the case. Keep in sync with {@code MIRROR_OVERRIDES} in
	 * {@code scripts/sync-upstream-mirrors.sh}; {@code TestUpstreamMirrorNames} checks uniqueness.
	 */
	public static final java.util.Map<String, String> MIRROR_OVERRIDES = java.util.Map
			.of("aviv-stack/matmul-explicit-schemes", "aviv-stack-matmul-explicit-schemes");

	/** The {@code solven-eu} mirror of an origin {@code OWNER/NAME}: {@code solven-eu/NAME} unless overridden. */
	public static String mirrorOf(String repo) {
		String override = MIRROR_OVERRIDES.get(repo);
		return MIRROR_ORG + "/" + (override != null ? override : repo.substring(repo.indexOf('/') + 1));
	}

	/** Browsable, version-pinned URL of the file at the origin. */
	public String blobUrl() {
		return "https://github.com/" + repo + "/blob/" + commit + "/" + path;
	}

	/** Where the bytes are looked for, in order (after the local cache). */
	public List<String> sources() {
		return List.of("https://raw.githubusercontent.com/" + repo + "/" + commit + "/" + path,
				"https://raw.githubusercontent.com/" + mirror() + "/" + commit + "/" + path);
	}

	/**
	 * Fields the class proves, as a formula leaf: an integer scheme reduces mod every prime
	 * (CLAUDE.md "Field discipline": Z ⇒ F₂, F₃), a rational one is claimed over Q, R, C only
	 * (a reduction mod 3 is a per-scheme property, stamped on the stub, not on the atom).
	 */
	public List<String> fields() {
		return cls.equals("Q") ? List.of("Q", "R", "C") : List.of("F2", "F3", "Z", "Q", "R", "C");
	}

	/** Cache directory: {@code -Dmatmul.upstream.cache}, else {@code ~/.cache/matmulcatalog/upstream}. */
	public static Path cacheDir() {
		String p = System.getProperty("matmul.upstream.cache");
		if (p != null && !p.isBlank()) return Path.of(p);
		return Path.of(System.getProperty("user.home"), ".cache", "matmulcatalog", "upstream");
	}

	/** The raw file bytes (still gzipped for a {@code .gz}), sha256-verified. */
	public byte[] bytes() throws IOException {
		Path cached = cacheDir().resolve(sha256);
		if (Files.isRegularFile(cached)) {
			byte[] b = Files.readAllBytes(cached);
			if (sha256(b).equals(sha256)) return b;
			Files.delete(cached); // a corrupted cache entry is dropped, then re-fetched
		}
		List<String> failures = new ArrayList<>();
		HttpClient client = HttpClient.newBuilder().followRedirects(HttpClient.Redirect.NORMAL)
				.connectTimeout(Duration.ofSeconds(30)).build();
		for (String url : sources()) {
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
				return b;
			} catch (InterruptedException e) {
				Thread.currentThread().interrupt();
				throw new IOException("interrupted fetching " + url, e);
			} catch (IOException e) {
				failures.add(url + " → " + e);
			}
		}
		throw new IOException("upstream pin unavailable from every source: " + ref() + " — " + failures);
	}

	/** Replay: fetch, verify, decode (rank-row or Perminov dense layout, as the file says). */
	public NonCubicBilinearAlgorithm build() throws IOException {
		return decode(bytes(), path);
	}

	public static NonCubicBilinearAlgorithm decode(byte[] raw, String path) throws IOException {
		byte[] json = path.endsWith(".gz") ? gunzip(raw) : raw;
		JsonNode root = MAPPER.readTree(json);
		if (RankRowSchemeJson.matches(root)) return RankRowSchemeJson.read(root);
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
}
