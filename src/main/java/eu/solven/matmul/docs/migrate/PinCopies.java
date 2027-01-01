package eu.solven.matmul.docs.migrate;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.InputStream;
import java.io.OutputStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardCopyOption;
import java.time.LocalDate;
import java.time.LocalDateTime;
import java.time.ZoneOffset;
import java.time.format.DateTimeFormatter;
import java.util.ArrayList;
import java.util.Collections;
import java.util.Comparator;
import java.util.EnumMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Optional;
import java.util.Set;
import java.util.TreeMap;
import java.util.concurrent.ConcurrentHashMap;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.concurrent.atomic.AtomicLong;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import java.util.stream.Collectors;
import java.util.stream.Stream;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.MatrixJsonFormatter;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.io.UpstreamPin;
import eu.solven.matmul.io.UpstreamPinStubs;
import eu.solven.matmul.io.UpstreamRepositoryRegistry;
import lombok.extern.slf4j.Slf4j;
import tools.jackson.databind.JsonNode;
import tools.jackson.databind.json.JsonMapper;
import tools.jackson.databind.node.ObjectNode;

/**
 * Converts the third-party scheme <b>copies</b> already committed in the catalog into <b>pin stubs</b>
 * (policy since 2026-12: we never hard-copy an external scheme; its bytes stay upstream, pinned by
 * commit + sha256, see {@link UpstreamPin}) — without changing any scheme's content.
 *
 * <p>For every explicit file whose {@code source} is a third party with a git origin (never our own
 * constructions, transcribed classics, FMM-Lille pages, issue contributions, paper zips): the upstream
 * file is looked up at <b>one pinned commit per repository</b> (the origin's branch head, recorded in
 * {@code target/pin-copies/commits.json} on first use so a dry run and the execute run pin the same
 * commit) — the recorded path first, then siblings of the same shape and rank (≈10% of Perminov
 * {@code results/} copies record a stale path: the content is another upstream file, e.g.
 * {@code results/Z} vs {@code results/ZT}). The candidate is decoded with {@link UpstreamPin#decode}
 * and compared to the copy <b>exactly</b>: same products in the same order, same orientation, i.e.
 * the same {@link SchemeIO#contentHash}. Anything else is refused, never written.</p>
 *
 * <p>The stub is written with {@link SchemeIO#writeStub}, keeps every metadata key of the copy (except a stale
 * {@code original_source_path} / {@code source_scheme_url}, which then name the resolved file; the recorded
 * one stays in {@code pinned_copy.recorded_path})
 * ({@code discovery}, {@code attribution_for_rank}, {@code fields}, {@code zt}, {@code additions},
 * {@code slp}, {@code buds}, {@code upstream_*}, …) and the SAME {@code hash} (so {@code shape@hash7}
 * refs keep resolving), plus {@code upstream_mirror} and a {@code pinned_copy} record. The bytes seed the
 * local pin cache; the stub is re-read through {@link SchemeIO#read} (pin decode) and must give the
 * copy's hash and fields back before it replaces the copy (same path, same name).</p>
 *
 * <p>Left as copies, and reported: formats {@link UpstreamPin#decode} cannot read ({@code .m},
 * {@code .exp}, npz), copies in the reduced SLP form ({@code u_fresh}: a stub would hide the
 * stored program from the readers of that form), unregistered repositories. A licence is never a reason
 * to keep a copy: copyleft ({@code jakobmoosbauer/flips}, GPL-3.0) is pinned like the rest.</p>
 *
 * <pre>
 *   --execute              write (default: dry run, nothing in the catalog changes)
 *   --origin=KEY           a registry key (witteveen, aviv, …), 'perminov' (Perminov's own files and the
 *                          paper datasets he re-hosts), or 'all' (default)
 *   --min-dim=N            only copies whose largest dimension is ≥ N
 *   --limit=N              stop after N copies (in path order)
 *   --path-prefix=P        only copies whose recorded upstream path starts with P
 *                          (e.g. schemes/known/tensor/)
 *   --threads=N            parallel decoders (default 4)
 *   --schemes-root=PATH    default src/main/resources/catalog/schemes
 *   --work=PATH            git mirrors, commit record, reports (default target/pin-copies)
 *   --refresh-head         re-resolve the branch heads instead of reusing commits.json
 * </pre>
 */
@Slf4j
public final class PinCopies {
	private PinCopies() {}

	public static final String PERMINOV = "dronperminov/FastMatrixMultiplication";
	public static final String PERMINOV_KEY = "perminov";

	private static final JsonMapper MAPPER = JsonMapper.builder().build();

	/** Keys that hold matrices: dropped from the stub (the bytes are upstream). */
	static final Set<String> MATRIX_KEYS = Set.of("u", "v", "w", "u_sparse", "v_sparse", "w_sparse");
	/** Keys {@link SchemeIO#writeStub} owns. */
	static final Set<String> STUB_KEYS = Set.of("n", "m", "hash", "fields", "scheme_type", "lineage", "lineage_str",
			"lineage_compact");
	/**
	 * Formats {@link UpstreamPin#decode} reads: JSON, and FMM-Lille's Maple tensor ({@code .mpl[.bz2|.gz]},
	 * {@link UpstreamPin#isMaple}). Until 2026-12-25 the Maple form was missing here although the decoder
	 * read it, so the 395 copies of Perminov's {@code schemes/known/tensor/*.mpl} mirror stayed copies
	 * (reported UNREADABLE_FORMAT) when every other copy was pinned.
	 */
	static final List<String> READABLE = List.of(".json", ".json.gz", ".mpl", ".mpl.bz2", ".mpl.gz");

	/** Shape and rank in an upstream file name: {@code 2x10x10-r148}, {@code 9x11x11_m705_Q}, {@code 14x18x19_rank2829}. */
	static final Pattern NAME_SHAPE = Pattern
			.compile("(?:^|[^0-9])(\\d+)x(\\d+)x(\\d+)[_-](?:m|r|rank)?(\\d+)(?=[^0-9]|$)");
	private static final Pattern GITHUB = Pattern
			.compile("https?://(?:github\\.com|raw\\.githubusercontent\\.com)/([A-Za-z0-9_.-]+)/([A-Za-z0-9_.-]+)(/.*)?");
	private static final Pattern BLOB_PATH = Pattern.compile("/(?:blob|raw)/[^/]+/(.+)");

	public enum Status {
		/** Found at the recorded path, identical: converted (or would be). */
		CONVERTIBLE,
		/** The recorded path holds other content; a same-shape, same-rank sibling is identical. */
		STALE_PATH_MATCHED,
		/** No upstream file at the pinned commit is identical (recorded path absent, no sibling). */
		UNRESOLVED,
		/** The recorded path exists, decodes, and differs; no sibling is identical. */
		MISMATCHED,
		/** The upstream format cannot be decoded by {@link UpstreamPin#decode} (.m, .exp, npz). */
		UNREADABLE_FORMAT,
		/** The copy is in the reduced SLP form ({@code u_fresh}): kept. */
		SLP_FORM,
		/** A git origin absent from the registry. */
		UNREGISTERED,
		/** The copy's stored {@code hash} is not its content hash: a stub could not keep both. */
		STORED_HASH_STALE,
		/** Unexpected error (I/O, decode of the copy). */
		ERROR
	}

	/** A third-party copy: where it is, where it came from. */
	public record Copy(Path file, String origin, String repo, String branch, String recordedPath,
			String recordedSha256, int n, int m, int p, int r, long bytes, boolean reduced, String licence) {
		int maxDim() {
			return Math.max(n, Math.max(m, p));
		}
	}

	/** The outcome for one copy. */
	public record Result(Copy copy, Status status, String resolvedPath, String detail) {}

	// ── classification ──────────────────────────────────────────────────────────────────────────

	/**
	 * The copy a scheme file is, or empty when it is not a third-party copy with a git origin: a stub,
	 * a non-bilinear or complex scheme, our own construction (lineage), an issue contribution, a page
	 * or paper without a repository.
	 */
	public static Optional<Copy> classify(Path file, JsonNode root, UpstreamRepositoryRegistry.Registry registry) {
		if (SchemeIO.isStub(root) || SchemeIO.isNonBilinear(root) || SchemeIO.isComplex(root)) return Optional.empty();
		if (!(root.has("u") || root.has("u_sparse"))) return Optional.empty();
		if (root.has("lineage") || root.has("lineage_str")) return Optional.empty(); // our construction
		String repo = null;
		String urlPath = null;
		for (String k : List.of("source_scheme_url", "upstream_index", "source_url")) {
			Matcher g = GITHUB.matcher(root.path(k).asString(""));
			if (g.matches()) {
				repo = g.group(1) + "/" + stripGit(g.group(2));
				if (k.equals("source_scheme_url") && g.group(3) != null) {
					Matcher b = BLOB_PATH.matcher(g.group(3));
					if (b.matches()) urlPath = b.group(1);
				}
				break;
			}
		}
		String source = root.path("source").asString("");
		if (repo == null) {
			// No URL: a registry source by name (Witteveen's early imports), or Perminov's own.
			for (UpstreamRepositoryRegistry.Entry e : registry.repositories()) {
				if (e.source().equals(source)) {
					repo = e.repo();
					break;
				}
			}
			if (repo == null && source.startsWith("Perminov")) repo = PERMINOV;
		}
		if (repo == null) return Optional.empty(); // transcribed, FMM-Lille page, paper zip, …
		if (repo.startsWith(UpstreamPin.MIRROR_ORG + "/")) return Optional.empty(); // issue contribution / ours
		String path = root.path("original_source_path").asString(null);
		if (path == null || path.isBlank()) path = urlPath;
		if (path != null && path.startsWith("schemes/known/matmulcatalog/")) return Optional.empty(); // ours, re-hosted
		final String fRepo = repo;
		final String fPath = path;
		List<UpstreamRepositoryRegistry.Entry> entries = registry.repositories().stream()
				.filter(e -> e.repo().equals(fRepo)).toList();
		String origin;
		UpstreamRepositoryRegistry.Entry entry = null;
		if (entries.isEmpty()) {
			origin = repo.equals(PERMINOV) ? PERMINOV_KEY : "unregistered:" + repo;
		} else if (entries.size() == 1 && !repo.equals(PERMINOV)) {
			entry = entries.get(0);
			origin = entry.key();
		} else {
			// Several registry entries read Perminov's repository (his known/<sub> mirrors of others).
			entry = entries.stream().filter(e -> fPath != null && Pattern.compile(e.pathPattern()).matcher(fPath).find())
					.findFirst()
					.orElseGet(() -> entries.stream().filter(e -> e.source().equals(source)).findFirst().orElse(null));
			origin = entry == null ? PERMINOV_KEY : entry.key();
		}
		String branch = entry != null ? entry.branch() : repo.equals(PERMINOV) ? "master" : "main";
		String licence = entry != null ? entry.licence() : licenceOfUnregistered(repo);
		JsonNode nn = root.path("n");
		int n, m, p;
		if (nn.isArray() && nn.size() == 3) {
			n = nn.get(0).asInt();
			m = nn.get(1).asInt();
			p = nn.get(2).asInt();
		} else {
			n = m = p = nn.asInt();
		}
		long bytes;
		try {
			bytes = Files.size(file);
		} catch (IOException e) {
			bytes = 0;
		}
		boolean reduced = root.has("u_fresh") || root.has("v_fresh") || root.has("w_fresh") || SchemeIO.isReduced(root);
		return Optional.of(new Copy(file, origin, repo, branch, path, root.path("upstream_sha256").asString(null), n,
				m, p, root.path("m").asInt(-1), bytes, reduced, licence));
	}

	private static String stripGit(String name) {
		return name.endsWith(".git") ? name.substring(0, name.length() - 4) : name;
	}

	/** Licences we know for origins outside the registry (the copies predate it). */
	static String licenceOfUnregistered(String repo) {
		return switch (repo) {
		case "jakobmoosbauer/flips" -> "GPL-3.0";
		case PERMINOV -> "MIT";
		default -> "unknown";
		};
	}

	static boolean readableFormat(String path) {
		return READABLE.stream().anyMatch(path::endsWith);
	}

	/** The status a copy has before any download, or null when it is to be resolved upstream. */
	static Status preStatus(Copy c) {
		// Licence is no reason to keep a copy (user decision, 2026-12-21: copyleft included; the
		// solven-eu forks are the backup). Format first: it is what a reader would fix.
		if (c.recordedPath() != null && !readableFormat(c.recordedPath())) return Status.UNREADABLE_FORMAT;
		if (c.origin().startsWith("unregistered:")) return Status.UNREGISTERED;
		if (c.reduced()) return Status.SLP_FORM;
		return null;
	}

	/** Upstream paths of the same shape and rank as the copy, closest to the recorded path first. */
	static List<String> siblings(Copy c, Iterable<String> treePaths) {
		String dir = c.recordedPath() == null || c.recordedPath().lastIndexOf('/') < 0 ? ""
				: c.recordedPath().substring(0, c.recordedPath().lastIndexOf('/'));
		String top = dir.contains("/") ? dir.substring(0, dir.indexOf('/')) : dir;
		List<String> out = new ArrayList<>();
		for (String t : treePaths) {
			if (t.equals(c.recordedPath()) || !readableFormat(t)) continue;
			Matcher s = NAME_SHAPE.matcher(t.substring(t.lastIndexOf('/') + 1));
			if (!s.find()) continue;
			if (Integer.parseInt(s.group(1)) != c.n() || Integer.parseInt(s.group(2)) != c.m()
					|| Integer.parseInt(s.group(3)) != c.p() || Integer.parseInt(s.group(4)) != c.r()) {
				continue;
			}
			out.add(t);
		}
		out.sort(Comparator.<String>comparingInt(t -> t.startsWith(dir + "/") ? 0 : t.startsWith(top + "/") ? 1 : 2)
				.thenComparing(Comparator.naturalOrder()));
		return out;
	}

	/** The coefficient class the pin names: every entry in {-1,0,1} → ZT, integer → Z, else Q. */
	static String coefficientClass(NonCubicBilinearAlgorithm alg) {
		if (SchemeIO.isTernary(alg)) return "ZT";
		for (double[][] mat : List.of(alg.denseU(), alg.denseV(), alg.denseW())) {
			for (double[] row : mat) {
				for (double v : row) {
					if (Math.abs(v - Math.rint(v)) > 1e-9) return "Q";
				}
			}
		}
		return "Z";
	}

	// ── git, at one pinned commit per repository ────────────────────────────────────────────────

	/** A bare, blob-less, depth-1 mirror of one repository at one commit; blobs fetched in batches. */
	static final class GitAtCommit {
		final String repo;
		final String commit;
		final Path dir;
		/** path → blob id, at {@link #commit}. */
		final Map<String, String> tree = new LinkedHashMap<>();

		GitAtCommit(String repo, String commit, Path dir) {
			this.repo = repo;
			this.commit = commit;
			this.dir = dir;
		}

		static String url(String repo) {
			return "https://github.com/" + repo + ".git";
		}

		static String headOf(String repo, String branch) throws IOException {
			byte[] raw = null;
			for (int attempt = 0; raw == null; attempt++) {
				try {
					raw = git(null, null, "ls-remote", url(repo), "refs/heads/" + branch);
				} catch (IOException e) {
					if (attempt >= 4) throw e;
					log.warn("git ls-remote failed (attempt {}/5), retrying: {}", attempt + 1, e.getMessage());
					try {
						Thread.sleep(5_000L << attempt);
					} catch (InterruptedException ie) {
						Thread.currentThread().interrupt();
						throw new IOException("interrupted", ie);
					}
				}
			}
			String out = new String(raw, StandardCharsets.UTF_8).trim();
			String sha = out.isEmpty() ? "" : out.split("\\s+")[0];
			if (!UpstreamPin.isCommitId(sha)) throw new IOException("cannot resolve " + repo + "@" + branch + ": " + out);
			return sha;
		}

		static GitAtCommit open(Path work, String repo, String commit) throws IOException {
			Path dir = work.resolve("git").resolve(repo.replace('/', '_') + ".git");
			if (!Files.isDirectory(dir)) {
				Files.createDirectories(dir);
				git(dir, null, "init", "-q", "--bare");
				git(dir, null, "remote", "add", "origin", url(repo));
				git(dir, null, "config", "remote.origin.promisor", "true");
				git(dir, null, "config", "remote.origin.partialclonefilter", "blob:none");
			}
			GitAtCommit g = new GitAtCommit(repo, commit, dir);
			if (!g.has(commit)) {
				log.info("{}: fetching commit {} (depth 1, no blobs)", repo, commit);
				fetchWithRetry(dir, "fetch", "-q", "--depth", "1", "--filter=blob:none", "origin", commit);
			}
			for (String line : new String(git(dir, null, "ls-tree", "-r", "-z", commit), StandardCharsets.UTF_8)
					.split("\0")) {
				if (line.isEmpty()) continue;
				int tab = line.indexOf('\t');
				String[] meta = line.substring(0, tab).split(" ");
				if (meta[1].equals("blob")) g.tree.put(line.substring(tab + 1), meta[2]);
			}
			log.info("{}@{}: {} files", repo, commit.substring(0, 12), g.tree.size());
			return g;
		}

		boolean has(String oid) {
			try {
				String out = new String(git(dir, oid + "\n", "cat-file", "--batch-check"), StandardCharsets.UTF_8);
				return !out.contains("missing");
			} catch (IOException e) {
				return false;
			}
		}

		/** Fetch the blobs not held yet, in batches (one lazy fetch per blob would take an hour on Perminov's). */
		void prefetch(Iterable<String> paths) throws IOException {
			Set<String> oids = new java.util.LinkedHashSet<>();
			for (String p : paths) {
				String oid = tree.get(p);
				if (oid != null) oids.add(oid);
			}
			if (oids.isEmpty()) return;
			String check = new String(git(dir, String.join("\n", oids) + "\n", "cat-file", "--batch-check"),
					StandardCharsets.UTF_8);
			List<String> missing = check.lines().filter(l -> l.endsWith(" missing")).map(l -> l.split(" ")[0])
					.collect(Collectors.toList());
			for (int i = 0; i < missing.size(); i += 200) {
				List<String> chunk = missing.subList(i, Math.min(missing.size(), i + 200));
				List<String> cmd = new ArrayList<>(List.of("-c", "fetch.negotiationAlgorithm=noop", "fetch", "-q",
						"--no-tags", "--no-write-fetch-head", "--filter=blob:none", "origin"));
				cmd.addAll(chunk);
				fetchWithRetry(dir, cmd.toArray(String[]::new));
				log.info("{}: fetched blobs {}/{}", repo, Math.min(missing.size(), i + 200), missing.size());
			}
		}

		/** A network fetch, retried with a back-off: a dropped connection must not read as "unresolved". */
		static void fetchWithRetry(Path dir, String... args) throws IOException {
			IOException last = null;
			for (int attempt = 0; attempt < 5; attempt++) {
				try {
					git(dir, null, args);
					return;
				} catch (IOException e) {
					last = e;
					log.warn("git fetch failed (attempt {}/5), retrying: {}", attempt + 1, e.getMessage());
					try {
						Thread.sleep(5_000L << attempt);
					} catch (InterruptedException ie) {
						Thread.currentThread().interrupt();
						throw new IOException("interrupted", ie);
					}
				}
			}
			throw last;
		}

		/** The raw bytes of {@code path} at the pinned commit. */
		byte[] bytes(String path) throws IOException {
			String oid = tree.get(path);
			if (oid == null) throw new IOException(path + " not in " + repo + "@" + commit);
			return git(dir, null, "cat-file", "blob", oid);
		}

		private static byte[] git(Path dir, String stdin, String... args) throws IOException {
			List<String> cmd = new ArrayList<>();
			cmd.add("git");
			if (dir != null) {
				cmd.add("--git-dir=" + dir);
			}
			cmd.addAll(List.of(args));
			ProcessBuilder pb = new ProcessBuilder(cmd);
			// Never fetch a missing blob one by one behind our back: prefetch() batches them.
			if (!List.of(args).contains("fetch")) pb.environment().put("GIT_NO_LAZY_FETCH", "1");
			pb.redirectError(ProcessBuilder.Redirect.PIPE);
			Process proc = pb.start();
			if (stdin != null) {
				try (OutputStream os = proc.getOutputStream()) {
					os.write(stdin.getBytes(StandardCharsets.UTF_8));
				}
			} else {
				proc.getOutputStream().close();
			}
			ByteArrayOutputStream err = new ByteArrayOutputStream();
			Thread drain = new Thread(() -> {
				try (InputStream es = proc.getErrorStream()) {
					es.transferTo(err);
				} catch (IOException e) {
					// ignore
				}
			});
			drain.start();
			byte[] out;
			try (InputStream is = proc.getInputStream()) {
				out = is.readAllBytes();
			}
			try {
				int code = proc.waitFor();
				drain.join();
				if (code != 0) {
					throw new IOException("git " + String.join(" ", args).substring(0,
							Math.min(200, String.join(" ", args).length())) + " → exit " + code + ": "
							+ err.toString(StandardCharsets.UTF_8).trim());
				}
			} catch (InterruptedException e) {
				Thread.currentThread().interrupt();
				throw new IOException("interrupted", e);
			}
			return out;
		}
	}

	/** The commit pinned per repository: resolved once, then reused (dry run and execute pin the same). */
	static Map<String, String> loadCommits(Path file) throws IOException {
		Map<String, String> out = new TreeMap<>();
		if (Files.isRegularFile(file)) {
			MAPPER.readTree(file.toFile()).properties().forEach(e -> out.put(e.getKey(), e.getValue().asString()));
		}
		return out;
	}

	static void saveCommits(Path file, Map<String, String> commits) throws IOException {
		Files.createDirectories(file.getParent());
		Files.writeString(file, MAPPER.writerWithDefaultPrettyPrinter().writeValueAsString(new TreeMap<>(commits)));
	}

	// ── resolution + conversion ─────────────────────────────────────────────────────────────────

	/** blob id → content hash of its decoded scheme ("!" + reason when undecodable). Content-addressed: never stale. */
	static final class BlobHashes {
		final Path file;
		final Map<String, String> map = new ConcurrentHashMap<>();

		BlobHashes(Path file) throws IOException {
			this.file = file;
			if (Files.isRegularFile(file)) {
				for (String l : Files.readAllLines(file)) {
					int t = l.indexOf('\t');
					if (t > 0) map.put(l.substring(0, t), l.substring(t + 1));
				}
			}
		}

		synchronized void put(String oid, String hash) throws IOException {
			if (map.putIfAbsent(oid, hash) == null) {
				Files.writeString(file, oid + "\t" + hash.replace('\n', ' ').replace('\t', ' ') + "\n",
						StandardCharsets.UTF_8, java.nio.file.StandardOpenOption.CREATE,
						java.nio.file.StandardOpenOption.APPEND);
			}
		}
	}

	/** One upstream candidate, decoded. */
	record Candidate(String path, byte[] raw, NonCubicBilinearAlgorithm alg, String hash) {}

	/** Decode {@code path} at the pinned commit, or null (with the reason in {@code why[0]}). */
	static Candidate decode(GitAtCommit git, BlobHashes cache, String path, String wantHash, String[] why)
			throws IOException {
		String oid = git.tree.get(path);
		if (oid == null) {
			why[0] = "absent at the pinned commit";
			return null;
		}
		String known = cache.map.get(oid);
		if (known != null && !known.equals(wantHash)) {
			why[0] = known.startsWith("!") ? "undecodable: " + known.substring(1) : "content differs";
			return null;
		}
		byte[] raw = git.bytes(path);
		NonCubicBilinearAlgorithm alg;
		try {
			alg = UpstreamPin.decode(raw, path);
		} catch (IOException | RuntimeException e) {
			cache.put(oid, "!" + e);
			why[0] = "undecodable: " + e;
			return null;
		}
		String hash = SchemeIO.contentHash(alg);
		cache.put(oid, hash);
		if (!hash.equals(wantHash)) {
			why[0] = "content differs";
			return null;
		}
		return new Candidate(path, raw, alg, hash);
	}

	/** Resolve one copy upstream and, with {@code execute}, replace it by its pin stub. */
	static Result process(Copy c, GitAtCommit git, BlobHashes cache, boolean execute) {
		Status pre = preStatus(c);
		if (pre != null) return new Result(c, pre, null, preDetail(c, pre));
		try {
			JsonNode root = SchemeIO.parseJson(c.file().toFile());
			NonCubicBilinearAlgorithm copyAlg = SchemeIO.read(root);
			String copyHash = SchemeIO.contentHash(copyAlg);
			String stored = SchemeIO.readHash(root);
			if (stored != null && !stored.equals(copyHash)) {
				return new Result(c, Status.STORED_HASH_STALE, null, "stored hash " + stored.substring(0, 12)
						+ " ≠ content hash " + copyHash.substring(0, 12));
			}
			copyAlg = null;
			String[] why = new String[1];
			Candidate hit = null;
			String recordedWhy = null;
			boolean recordedPresent = c.recordedPath() != null && git.tree.containsKey(c.recordedPath());
			if (c.recordedPath() != null) {
				hit = decode(git, cache, c.recordedPath(), copyHash, why);
				recordedWhy = why[0];
			}
			Status ok = Status.CONVERTIBLE;
			if (hit == null) {
				List<String> sibs = siblings(c, git.tree.keySet());
				if (sibs.size() > 64) sibs = sibs.subList(0, 64);
				synchronized (git) {
					git.prefetch(sibs);
				}
				for (String s : sibs) {
					hit = decode(git, cache, s, copyHash, why);
					if (hit != null) break;
				}
				ok = Status.STALE_PATH_MATCHED;
				if (hit == null) {
					String rec = c.recordedPath() == null ? "no recorded path"
							: "recorded path " + (recordedWhy == null ? "?" : recordedWhy);
					return new Result(c, recordedPresent && recordedWhy != null && recordedWhy.equals("content differs")
							? Status.MISMATCHED : Status.UNRESOLVED, null, rec + "; " + sibs.size()
									+ " same-shape same-rank sibling(s), none identical");
				}
				if (c.recordedPath() == null) ok = Status.CONVERTIBLE; // nothing recorded to be stale
			}
			if (execute) writePin(c, root, hit, git.commit);
			return new Result(c, ok, hit.path(), ok == Status.STALE_PATH_MATCHED
					? "recorded path " + recordedWhy : c.recordedPath() == null ? "matched by shape and rank" : "");
		} catch (IOException | RuntimeException | OutOfMemoryError e) {
			return new Result(c, Status.ERROR, null, e.toString());
		}
	}

	static String preDetail(Copy c, Status s) {
		return switch (s) {
		case UNREGISTERED -> c.repo() + " is not in references/catalogs/upstream-repositories.json";
		case UNREADABLE_FORMAT -> "UpstreamPin.decode reads " + READABLE + " only: " + c.recordedPath();
		case SLP_FORM -> "reduced SLP form (u_fresh/v_fresh/w_fresh): kept";
		default -> "";
		};
	}

	/**
	 * Replace the copy by its pin stub: write it beside the copy, check it replays to the copy's hash
	 * and fields (from the seeded cache), then move it over the copy.
	 */
	static void writePin(Copy c, JsonNode copy, Candidate hit, String commit) throws IOException {
		UpstreamPin pin = new UpstreamPin(c.repo(), coefficientClass(hit.alg()), commit, hit.path(),
				UpstreamPin.sha256(hit.raw()));
		Path cached = UpstreamPin.cacheDir().resolve(pin.sha256());
		if (!Files.isRegularFile(cached)) {
			Files.createDirectories(UpstreamPin.cacheDir());
			Path tmp = Files.createTempFile(UpstreamPin.cacheDir(), pin.sha256(), ".part");
			Files.write(tmp, hit.raw());
			Files.move(tmp, cached, StandardCopyOption.REPLACE_EXISTING, StandardCopyOption.ATOMIC_MOVE);
		}
		List<String> fields = SchemeIO.fieldTags(copy);
		Path tmp = c.file().resolveSibling(c.file().getFileName() + ".pincopies.tmp");
		try {
			SchemeIO.writeStub(hit.alg(), tmp.toFile(), new Lineage.Atom(pin.ref()), fields.isEmpty() ? null : fields);
			ObjectNode stub = (ObjectNode) MAPPER.readTree(tmp.toFile());
			copy.properties().forEach(e -> {
				if (!MATRIX_KEYS.contains(e.getKey()) && !STUB_KEYS.contains(e.getKey()) && !stub.has(e.getKey())) {
					stub.set(e.getKey(), e.getValue());
				}
			});
			if (!stub.has("upstream_mirror")) stub.put("upstream_mirror", "https://github.com/" + pin.mirror());
			ObjectNode pc = stub.putObject("pinned_copy");
			pc.put("converted", LocalDate.now(ZoneOffset.UTC).toString());
			pc.put("by", "PinCopies");
			pc.put("note", "Was a copy of the upstream file; now pinned (commit + sha256), the content hash unchanged.");
			if (c.recordedPath() != null && !c.recordedPath().equals(hit.path())) {
				pc.put("recorded_path", c.recordedPath());
				pc.put("resolved_path", hit.path());
				// The recorded path was wrong (the bytes are another upstream file): the provenance keys
				// name the file the bytes ARE, since readers attribute from them (PerminovKnownAttribution
				// keys off original_source_path). The 344 copies recorded under Perminov's known/tensor/
				// (his FMM-Lille mirror) are his results/ files: crediting them "FMM-Lille" came from this.
				if (copy.has("original_source_path")) stub.put("original_source_path", hit.path());
				if (copy.has("source_scheme_url")) {
					stub.put("source_scheme_url", "https://github.com/" + c.repo() + "/blob/" + commit + "/" + hit.path());
				}
			}
			Files.writeString(tmp, MatrixJsonFormatter.format(stub));
			// The stub must give the copy back: same content hash through the pin decode, same fields.
			JsonNode back = SchemeIO.parseJson(tmp.toFile());
			if (UpstreamPinStubs.pinOf(back).isEmpty()) throw new IOException("written stub is not a pin stub");
			String replayed = SchemeIO.contentHash(SchemeIO.read(back));
			if (!replayed.equals(hit.hash()) || !hit.hash().equals(SchemeIO.readHash(back))) {
				throw new IOException("pin stub replays to " + replayed + ", copy is " + hit.hash());
			}
			// The stub is born through ProvenFields: it may gain a field the copy under-claimed (proven from the
			// same bytes), never lose one. A loss means the copy claimed a field its coefficients refute: refuse
			// and report, the copy stays as it is for a human to look at.
			if (!SchemeIO.fieldTags(back).containsAll(fields)) {
				throw new IOException("fields lost: copy claims " + fields + ", its coefficients prove "
						+ SchemeIO.fieldTags(back));
			}
			Files.move(tmp, c.file(), StandardCopyOption.REPLACE_EXISTING, StandardCopyOption.ATOMIC_MOVE);
			FieldAwareLookup.onSchemeWritten(c.file().toFile());
		} finally {
			Files.deleteIfExists(tmp);
		}
	}

	// ── driver ──────────────────────────────────────────────────────────────────────────────────

	public static void main(String[] args) throws Exception {
		List<String> argv = List.of(args);
		boolean execute = argv.contains("--execute");
		boolean refreshHead = argv.contains("--refresh-head");
		String originArg = arg(argv, "--origin", "all");
		int minDim = Integer.parseInt(arg(argv, "--min-dim", "0"));
		int limit = Integer.parseInt(arg(argv, "--limit", "0"));
		String pathPrefix = arg(argv, "--path-prefix", "");
		int threads = Integer.parseInt(arg(argv, "--threads", "4"));
		Path root = Path.of(arg(argv, "--schemes-root", "src/main/resources/catalog/schemes"));
		Path work = Path.of(arg(argv, "--work", "target/pin-copies"));
		Files.createDirectories(work);
		UpstreamRepositoryRegistry.Registry registry = UpstreamRepositoryRegistry.get();

		long t0 = System.nanoTime();
		List<Path> files;
		try (Stream<Path> s = Files.walk(root)) {
			files = s.filter(p -> p.toString().endsWith(".json")).sorted().collect(Collectors.toList());
		}
		log.info("PinCopies ({}): scanning {} files under {} for third-party copies", execute ? "EXECUTE" : "dry run",
				files.size(), root);
		List<Copy> copies = Collections.synchronizedList(new ArrayList<>());
		AtomicInteger scanned = new AtomicInteger();
		files.parallelStream().forEach(f -> {
			try {
				classify(f, SchemeIO.parseJson(f.toFile()), registry).ifPresent(copies::add);
			} catch (Exception e) {
				log.warn("unreadable {}: {}", f, e.toString());
			}
			if (scanned.incrementAndGet() % 2000 == 0) {
				log.info("[progress] scanned {}/{} ({} copies so far) {}ms", scanned.get(), files.size(), copies.size(),
						(System.nanoTime() - t0) / 1_000_000L);
			}
		});
		List<Copy> todo = copies.stream()
				.filter(c -> originArg.equals("all") || c.origin().equals(originArg))
				.filter(c -> c.maxDim() >= minDim)
				.filter(c -> pathPrefix.isEmpty() || (c.recordedPath() != null && c.recordedPath().startsWith(pathPrefix)))
				.sorted(Comparator.comparing(c -> c.file().toString()))
				.collect(Collectors.toList());
		if (limit > 0 && todo.size() > limit) todo = new ArrayList<>(todo.subList(0, limit));
		Map<String, Long> byOrigin = copies.stream().collect(Collectors.groupingBy(Copy::origin, TreeMap::new,
				Collectors.counting()));
		log.info("{} third-party copies by origin: {}; selected {} (origin={}, min-dim={}, limit={})", copies.size(),
				byOrigin, todo.size(), originArg, minDim, limit);

		Path commitsFile = work.resolve("commits.json");
		Map<String, String> commits = loadCommits(commitsFile);
		BlobHashes cache = new BlobHashes(work.resolve("blob-hashes.tsv"));
		List<Result> results = Collections.synchronizedList(new ArrayList<>());
		Map<String, List<Copy>> byRepo = todo.stream()
				.collect(Collectors.groupingBy(Copy::repo, LinkedHashMap::new, Collectors.toList()));
		long totalBytes = todo.stream().mapToLong(Copy::bytes).sum();
		AtomicLong doneBytes = new AtomicLong();
		AtomicInteger done = new AtomicInteger();
		long tStart = System.nanoTime();
		int total = todo.size();
		for (Map.Entry<String, List<Copy>> e : byRepo.entrySet()) {
			String repo = e.getKey();
			List<Copy> list = e.getValue();
			List<Copy> remote = list.stream().filter(c -> preStatus(c) == null).toList();
			for (Copy c : list) {
				if (preStatus(c) != null) {
					results.add(process(c, null, cache, false));
					done.incrementAndGet();
					doneBytes.addAndGet(c.bytes());
				}
			}
			if (remote.isEmpty()) continue;
			String commit = commits.get(repo);
			if (commit == null || refreshHead) {
				commit = GitAtCommit.headOf(repo, remote.get(0).branch());
				commits.put(repo, commit);
				saveCommits(commitsFile, commits);
			}
			log.info("=== {}: {} copies to resolve at {} ===", repo, remote.size(), commit);
			GitAtCommit git = GitAtCommit.open(work, repo, commit);
			git.prefetch(remote.stream().map(Copy::recordedPath).filter(p -> p != null).toList());
			ExecutorService pool = Executors.newFixedThreadPool(threads);
			List<Future<?>> fs = new ArrayList<>();
			for (Copy c : remote) {
				fs.add(pool.submit(() -> {
					Result r = process(c, git, cache, execute);
					results.add(r);
					if (r.status() == Status.ERROR || r.status() == Status.MISMATCHED || r.status() == Status.UNRESOLVED) {
						log.warn("[{}] {}: {}", r.status(), root.relativize(c.file()), r.detail());
					}
					int d = done.incrementAndGet();
					long b = doneBytes.addAndGet(c.bytes());
					if (d % 50 == 0 || d == total) {
						long el = (System.nanoTime() - tStart) / 1_000_000L;
						// Weighted by bytes: the big 11–16 copies dominate the time, not the count.
						long eta = b == 0 ? 0 : (long) (el * (double) (totalBytes - b) / b / 1000);
						log.info("[progress] {}/{} copies, {}/{} MB, ~{}s remaining ({}ms elapsed)", d, total,
								b >> 20, totalBytes >> 20, eta, el);
					}
				}));
			}
			for (Future<?> f : fs) f.get();
			pool.shutdown();
		}
		report(root, work, results, execute, originArg);
		if (execute) {
			List<Path> converted = results.stream()
					.filter(r -> r.status() == Status.CONVERTIBLE || r.status() == Status.STALE_PATH_MATCHED)
					.map(r -> r.copy().file()).sorted().toList();
			List<String> problems = checkConvertedRefsResolve(root, converted);
			problems.forEach(p -> log.error("[REF-CHECK] {}", p));
			if (!problems.isEmpty()) {
				log.error("{} ref(s) to converted hashes no longer resolve to a source: repair before committing",
						problems.size());
				System.exit(1);
			}
			log.info("[REF-CHECK] every ref to the {} converted hashes resolves to a source holder", converted.size());
		}
	}

	/**
	 * After converting copies into pin stubs: every hash ref to a converted scheme ({@code shape@hash}, full
	 * and 7-char) must still resolve, in the provenance sense ({@link eu.solven.matmul.search.LineageReplayer#leafFile}),
	 * to a SOURCE holder of that content ({@link FieldAwareLookup#isSource}: the pin stub itself, or another
	 * lineage-free copy) — checked with pins NOT decoded, the mode of the catalog-wide lineage scan, where the
	 * pin stub stops being an explicit holder. Before 2026-12-26 nothing checked it, and a derived explicit
	 * re-orientation of a converted copy (⟨4,8,7⟩ {@code derived-39ff712} over ⟨4,7,8⟩ {@code 281318d}) became
	 * the only explicit holder of the hash its own lineage pins: a provenance self-loop. Returns the problems
	 * (empty when every ref resolves to a source).
	 */
	public static List<String> checkConvertedRefsResolve(Path root, List<Path> converted) {
		String previous = System.getProperty("matmul.lookup.pins");
		System.setProperty("matmul.lookup.pins", "off");
		FieldAwareLookup.invalidateCache();
		List<String> problems = new ArrayList<>();
		Map<String, FieldAwareLookup> lookups = new TreeMap<>();
		Map<String, eu.solven.matmul.search.LineageReplayer> replayers = new TreeMap<>();
		try {
			for (Path f : converted) {
				JsonNode stub;
				try {
					stub = SchemeIO.parseJson(f.toFile());
				} catch (IOException | RuntimeException e) {
					problems.add(root.relativize(f) + ": unreadable after conversion: " + e);
					continue;
				}
				String hash = SchemeIO.readHash(stub);
				JsonNode nn = stub.path("n");
				if (hash == null || !nn.isArray() || nn.size() != 3) {
					problems.add(root.relativize(f) + ": no stamped hash / shape");
					continue;
				}
				List<String> fields = SchemeIO.fieldTags(stub);
				String field = fields.contains("Q") || fields.isEmpty() ? "Q" : fields.get(0);
				FieldAwareLookup lookup = lookups.computeIfAbsent(field, k -> new FieldAwareLookup(k, root));
				eu.solven.matmul.search.LineageReplayer replayer = replayers.computeIfAbsent(field,
						k -> eu.solven.matmul.search.LineageReplayer.withDefaultPool(lookup));
				String shape = nn.get(0).asInt() + "x" + nn.get(1).asInt() + "x" + nn.get(2).asInt();
				for (String ref : List.of(shape + "@" + hash, shape + "@" + hash.substring(0, 7))) {
					Optional<Path> target;
					try {
						target = replayer.leafFile(ref);
					} catch (RuntimeException e) {
						problems.add(ref + " (" + root.relativize(f) + "): resolution throws " + e);
						continue;
					}
					if (target.isEmpty()) {
						problems.add(ref + " (" + root.relativize(f) + "): resolves to nothing");
					} else if (!lookup.isSource(target.get())) {
						problems.add(ref + " (" + root.relativize(f) + "): resolves to the derived file "
								+ target.get().getFileName() + " instead of a source (the pin stub)");
					}
				}
			}
		} finally {
			if (previous == null) System.clearProperty("matmul.lookup.pins");
			else System.setProperty("matmul.lookup.pins", previous);
			FieldAwareLookup.invalidateCache();
		}
		return problems;
	}

	static void report(Path root, Path work, List<Result> results, boolean execute, String origin) throws IOException {
		List<Result> sorted = new ArrayList<>(results);
		sorted.sort(Comparator.comparing((Result r) -> r.status()).thenComparing(r -> r.copy().file().toString()));
		String stamp = LocalDateTime.now(ZoneOffset.UTC).format(DateTimeFormatter.ofPattern("yyyyMMdd-HHmmss"));
		Path tsv = work.resolve("report-" + origin.replace(':', '_').replace('/', '_') + "-"
				+ (execute ? "execute" : "dryrun") + "-" + stamp + ".tsv");
		StringBuilder sb = new StringBuilder("status\torigin\tfile\tbytes\trecorded_path\tresolved_path\tdetail\n");
		for (Result r : sorted) {
			sb.append(r.status()).append('\t').append(r.copy().origin()).append('\t')
					.append(root.relativize(r.copy().file())).append('\t').append(r.copy().bytes()).append('\t')
					.append(r.copy().recordedPath() == null ? "" : r.copy().recordedPath()).append('\t')
					.append(r.resolvedPath() == null ? "" : r.resolvedPath()).append('\t')
					.append(r.detail() == null ? "" : r.detail().replace('\t', ' ').replace('\n', ' ')).append('\n');
		}
		Files.writeString(tsv, sb);
		Map<String, Map<Status, long[]>> agg = new TreeMap<>();
		for (Result r : results) {
			long[] a = agg.computeIfAbsent(r.copy().origin(), k -> new EnumMap<>(Status.class))
					.computeIfAbsent(r.status(), k -> new long[2]);
			a[0]++;
			a[1] += r.copy().bytes();
		}
		log.info("=== PinCopies {} — report {} ===", execute ? "EXECUTE" : "dry run", tsv);
		long savedN = 0, savedB = 0;
		for (Map.Entry<String, Map<Status, long[]>> e : agg.entrySet()) {
			StringBuilder line = new StringBuilder(e.getKey()).append(':');
			for (Map.Entry<Status, long[]> s : e.getValue().entrySet()) {
				line.append(String.format(Locale.ROOT, " %s=%d (%.1f MB)", s.getKey(), s.getValue()[0],
						s.getValue()[1] / 1e6));
				if (s.getKey() == Status.CONVERTIBLE || s.getKey() == Status.STALE_PATH_MATCHED) {
					savedN += s.getValue()[0];
					savedB += s.getValue()[1];
				}
			}
			log.info("{}", line);
		}
		log.info("{} {} copies → pin stubs, {} MB of copied coefficients {}", execute ? "converted" : "would convert",
				savedN, String.format(Locale.ROOT, "%.1f", savedB / 1e6), execute ? "removed" : "saved");
	}

	private static String arg(List<String> argv, String name, String dflt) {
		return argv.stream().filter(a -> a.startsWith(name + "=")).map(a -> a.substring(name.length() + 1)).findFirst()
				.orElse(dflt);
	}

	/** For tests: write {@code copy}'s pin stub over it, from bytes already in hand. */
	static void pinFromBytes(Copy c, JsonNode copy, String path, byte[] raw, String commit) throws IOException {
		NonCubicBilinearAlgorithm alg = UpstreamPin.decode(raw, path);
		String hash = SchemeIO.contentHash(alg);
		String copyHash = SchemeIO.contentHash(SchemeIO.read(copy));
		if (!hash.equals(copyHash)) throw new IOException("content differs: " + hash + " vs " + copyHash);
		writePin(c, copy, new Candidate(path, raw, alg, hash), commit);
	}
}
