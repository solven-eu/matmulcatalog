package eu.solven.matmul.docs.migrate;

import java.io.ByteArrayInputStream;
import java.io.File;
import java.io.IOException;
import java.net.URI;
import java.net.http.HttpClient;
import java.net.http.HttpRequest;
import java.net.http.HttpResponse;
import java.nio.file.Files;
import java.nio.file.Path;
import java.time.Duration;
import java.time.LocalDate;
import java.time.ZoneOffset;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.function.Function;
import java.util.Optional;
import java.util.zip.GZIPInputStream;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.additions.SlpJson;
import eu.solven.matmul.additions.SlpJson.SchemeSlp;
import eu.solven.matmul.algebra.Field;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.MatrixJsonFormatter;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.docs.migrate.UpstreamSchemeRepos.UpstreamSchemeRepo;
import eu.solven.matmul.io.RankRowSchemeJson;
import eu.solven.matmul.io.SchemeRepositoryIndex;
import eu.solven.matmul.io.ShapeRankFieldTsvIndex;
import eu.solven.matmul.io.UpstreamPin;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.verifiers.Verifier;

import lombok.extern.slf4j.Slf4j;
import tools.jackson.databind.JsonNode;
import tools.jackson.databind.json.JsonMapper;
import tools.jackson.databind.node.ObjectNode;

/**
 * Pull new schemes from every repository in {@link UpstreamSchemeRepos} (or one of
 * them with {@code --repo=key}).
 *
 * <p>Per upstream scheme file: skipped without downloading when <b>the same source</b> already
 * holds that {@code (shape, rank, class)} ({@link KnownSchemeKeys#coversFrom}, content-driven).
 * The rule is per source since 2026-12-21: before, any source's scheme at the key hid the file, so
 * a distinct scheme by another author at the same key was never read (Quantavane's
 * {@code 9x10x11_640_second}), and a second author's copy of a scheme we held was credited to
 * whoever came first. A file at a key another source holds is downloaded and compared by content
 * hash with the files at that key ({@link KnownSchemeKeys#sameContent}): identical matrices are not
 * duplicated (logged {@code [same-content]} and ledgered, so the file is not fetched again until it
 * changes); different matrices are a new scheme and go on. Higher-rank schemes stay importable:
 * nothing compares with the catalog-best. A file to import is downloaded and put through the
 * contributed-scheme gate
 * ({@link ImportContributedSchemes#gate}: exact symbolic proof, random spot-check,
 * fields from coefficients incl. the mod-2 / mod-3 reductions) and writer (canonical
 * re-encoding, Phase-2 metrics, disk round-trip). A file that fails the gate is
 * logged and skipped — it never lands.</p>
 *
 * <p><b>Addition-reduced programs</b> ({@link UpstreamSchemeRepo#slpGroup}): an upstream
 * file in Perminov's {@code _reduced} layout carries a straight-line program, so the
 * "already held" test keys on the <em>program's source</em> instead
 * ({@link KnownSchemeKeys#scanSlpSources}). The program is read with
 * {@link SlpJson#fromFreshVars}, replayed against the gated matrices (a program that
 * does not reconstruct them is refused), then attached to the scheme file we hold when
 * the matrices are identical (same content hash, any label) or to the freshly written
 * file otherwise — as {@code min_additions} + our object-layout {@code slp}, tier
 * {@code bound}, {@code slp.source} = the repository. An existing program at a count
 * at most the contributor's is kept ({@code [slp-kept]}).</p>
 *
 * <p>{@code discovery} is stamped {@code "TBD"}: an automated import can see that a
 * rank beats <em>this catalog</em>, not that it is a record — the dataset's own table
 * (or FMM / Perminov) has to be read for that; {@link RestampContributedProvenance}
 * is the audit step. The verdict against the catalog at import time is recorded in
 * {@code discovery_note}.</p>
 *
 * <pre>mvn -q -ntp exec:java \
 *   -Dexec.mainClass=eu.solven.matmul.docs.migrate.ImportUpstreamSchemeRepos \
 *   [-Dexec.args="--repo=witteveen --dry-run --max-dim=64 --limit=0"]</pre>
 *
 * <p>Runs in {@code sync-reference-catalogs.yml} (every 3 h) after the Perminov
 * import; the job's manifest regeneration, field-claim gate and commit cover what it
 * writes.</p>
 */
@Slf4j
public final class ImportUpstreamSchemeRepos {
	private ImportUpstreamSchemeRepos() {}

	private static final Path SCHEMES_ROOT = Path.of("src/main/resources/catalog/schemes");
	private static final Path KNOWN = SCHEMES_ROOT.resolve("known");
	private static final JsonMapper MAPPER = JsonMapper.builder().build();

	/** An upstream scheme file the catalog does not hold yet ({@code reduced}: it carries an SLP). */
	public record Candidate(String path, int n, int m, int p, int rank, String cls, boolean reduced) {
		/** A plain rank-scheme candidate. */
		public Candidate(String path, int n, int m, int p, int rank, String cls) {
			this(path, n, m, p, rank, cls, false);
		}
	}

	/** The maximum heap, for logs and ledger reasons: "-Xmx 6144 MB". */
	static String heapDescription() {
		return "-Xmx " + (Runtime.getRuntime().maxMemory() >> 20) + " MB";
	}

	/**
	 * Default {@code --max-dim}: the catalog's coverage cap, not the FMM range. At 32 (until 2027-01-01) the
	 * 3-hourly sync skipped every published scheme above 32 in silence: 213 shapes of max dim 33-64 that an
	 * outside repository publishes (Cloudroom's compxed, Shukla) and we held nothing for.
	 */
	static final int DEFAULT_MAX_DIM = eu.solven.matmul.catalog.CatalogLimits.CATALOG_MAX_DIM;

	/** The ledger reason of a file that ran this JVM out of memory. */
	static String outOfMemoryReason() {
		return "out of memory with " + heapDescription() + ": retry with --retry-refused on a bigger heap";
	}

	public static void main(String[] args) throws Exception {
		int minDim = intArg(args, "--min-dim", 2);
		int maxDim = intArg(args, "--max-dim", DEFAULT_MAX_DIM);
		int limit = intArg(args, "--limit", 0);
		boolean dryRun = List.of(args).contains("--dry-run");
		// Above a repository's explicit-import cap: pin (commit + sha256) instead of committing
		// matrices — the catalog gets a stub on an Upstream(...) atom (UpstreamPin).
		boolean pinLarge = List.of(args).contains("--pin-large");
		String only = null;
		for (String a : args) if (a.startsWith("--repo=")) only = a.substring("--repo=".length());
		// Large contributions drain over several runs: stop starting candidates after the budget,
		// remember content refusals so no run gates them twice, and take likely records first.
		int budgetMinutes = intArg(args, "--budget-minutes", 0);
		boolean retryRefused = List.of(args).contains("--retry-refused");
		UpstreamRefusals ledger = UpstreamRefusals.load(UpstreamRefusals.FILE);
		long deadline = budgetMinutes > 0 ? System.nanoTime() + budgetMinutes * 60_000_000_000L : Long.MAX_VALUE;
		log.info("refusal ledger: {} entries{}; budget: {}", ledger.size(), retryRefused ? " (ignored: --retry-refused)" : "",
				budgetMinutes > 0 ? budgetMinutes + " min" : "none");

		KnownSchemeKeys.Held held = KnownSchemeKeys.scanHeld(KNOWN);
		Set<String> have = held.keys();
		Map<Path, String> hashes = new java.util.concurrent.ConcurrentHashMap<>();
		boolean dryRunContent = List.of(args).contains("--dry-run-content");
		Map<String, Set<String>> slpHave = KnownSchemeKeys.scanSlpSources(KNOWN);
		log.info("already carry {} (shape, rank, class) keys under known/, {} with a sourced SLP", have.size(),
				slpHave.size());
		FieldAwareLookup lookup = null;
		int totalWrote = 0, totalFail = 0;
		Map<UpstreamSchemeRepo, List<String>> digest = new LinkedHashMap<>();
		Map<UpstreamSchemeRepo, Function<String, Optional<Candidate>>> parsers = new LinkedHashMap<>();
		for (UpstreamSchemeRepo repo : only == null ? UpstreamSchemeRepos.ALL : List.of(UpstreamSchemeRepos.byKey(only))) {
			log.info("=== {} ({}) ===", repo.key(), repo.repo());
			List<String> paths = new ArrayList<>();
			Map<String, String> blobs = new LinkedHashMap<>();
			// --pin-large lists the tree AT the commit it pins, so a path never names a file
			// that changed between the listing and the download.
			String commit = pinLarge ? headCommit(repo) : null;
			String tree = commit == null ? repo.treeUrl()
					: "https://api.github.com/repos/" + repo.repo() + "/git/trees/" + commit + "?recursive=1";
			for (JsonNode t : MAPPER.readTree(ImportPerminovSchemes.fetch(tree)).get("tree")) {
				paths.add(t.path("path").asString());
				if (t.hasNonNull("sha")) blobs.put(t.path("path").asString(), t.path("sha").asString());
			}
			String ref = commit != null ? commit : repo.branch();
			String indexUrl = repo.index() == null ? null
					: "https://raw.githubusercontent.com/" + repo.repo() + "/" + ref + "/" + repo.index();
			SchemeRepositoryIndex idx = loadIndex(repo, indexUrl, paths);
			// Every further index the registry declares (MetaFlip's GF(2) index.tsv, issue #70): read
			// them all, or say loudly which one could not be.
			String rawAtRef = "https://raw.githubusercontent.com/" + repo.repo() + "/" + ref + "/";
			UpstreamExtraIndexes extras = UpstreamExtraIndexes.load(repo.repo(), UpstreamExtraIndexes.declared(repo.key()),
					path -> download(rawAtRef + path, false), paths);
			Function<String, Optional<Candidate>> parser = parser(repo, idx, extras);
			int cap = repo.explicitMaxDim(idx);
			if (cap != repo.explicitMaxDim()) {
				log.warn("{}: the index declares no licence - pinned only, no coefficient is copied", repo.key());
			}
			parsers.put(repo, parser);
			Run run = new Run(repo, ledger, blobs, deadline, retryRefused);
			List<Candidate> todo = plan(parser, cap, repo.source(), paths, have, slpHave, minDim, maxDim);
			long upstream = paths.stream().filter(p -> parser.apply(p).isPresent()).count();
			long listedOnly = paths.stream().map(parser).flatMap(Optional::stream)
					.filter(c -> Math.max(c.n(), Math.max(c.m(), c.p())) > cap).count();
			log.info("{}: {} upstream schemes, {} not held yet{}", repo.key(), upstream, todo.size(), listedOnly == 0 ? ""
					: ", " + listedOnly + " above the explicit-import cap of " + cap
							+ " (listed in " + UpstreamRepoRanks.FILE + ", not imported)");
			digest.put(repo, paths);
			List<String> unlisted = unlistedSchemeFiles(repo, parser, paths);
			if (!unlisted.isEmpty()) {
				log.warn("[layout] {}: {} files are named like its schemes but sit where the pattern does not look (e.g. {})"
						+ " - a new directory upstream? Extend the registry pattern", repo.key(), unlisted.size(),
						unlisted.subList(0, Math.min(3, unlisted.size())));
				System.out.println("::warning title=" + repo.repo() + " unlisted schemes::" + unlisted.size()
						+ " scheme files outside the registry pattern, e.g. " + unlisted.get(0));
			}
			if (upstream == 0) {
				// The layout moved (renamed directory / branch / naming): say so, do not read it as "nothing new".
				log.warn("[layout] no file under {} matches {} — the upstream layout changed; this importer is blind "
						+ "until the registry pattern is updated", repo.repo(), repo.name());
				System.out.println("::warning title=" + repo.repo() + " layout changed::ImportUpstreamSchemeRepos matched 0 files");
			}
			if (pinLarge) {
				List<Candidate> large = run.dropRefused(planLarge(parser, cap, repo.source(), paths, have, slpHave, minDim, maxDim));
				if (lookup == null && !large.isEmpty()) lookup = new FieldAwareLookup(Field.fromTag("Q"), SCHEMES_ROOT);
				large = prioritise(large, lookup);
				log.info("{}: {} schemes above the explicit cap not held yet, pinning at {}", repo.key(), large.size(),
						commit);
				if (dryRun) {
					FieldAwareLookup l = lookup;
					large.forEach(c -> log.info("[dry-run] {} would pin {}@{} (rank − catalog-best: {}{})", repo.key(),
							c.path(), commit, c.rank() - l.findRank(c.n(), c.m(), c.p()),
							heldByOtherSource(have, c) ? ", key held by another source" : ""));
					dryRunSummary(repo, "pin", large, have, held, hashes, dryRunContent ? rawAtRef(repo, commit) : null);
					continue;
				}
				int[] counts = pinAll(repo, commit, large, held, hashes, slpHave, lookup, limit, idx, indexUrl, extras, run);
				totalWrote += counts[0];
				totalFail += counts[1];
				continue;
			}
			todo = run.dropRefused(todo);
			if (todo.isEmpty()) continue;
			if (lookup == null) lookup = new FieldAwareLookup(Field.fromTag("Q"), SCHEMES_ROOT);
			todo = prioritise(todo, lookup);
			if (dryRun) {
				todo.forEach(c -> log.info("[dry-run] {} would import {} ({}{}{})", repo.key(), c.path(), c.cls(),
						c.reduced() ? ", SLP" : "", !c.reduced() && heldByOtherSource(have, c)
								? ", key held by another source" : ""));
				dryRunSummary(repo, "import", todo, have, held, hashes, dryRunContent ? repo.rawBase() : null);
				continue;
			}
			int[] counts = importAll(repo, todo, held, hashes, slpHave, lookup, limit, idx, indexUrl, run);
			totalWrote += counts[0];
			totalFail += counts[1];
		}
		if (!dryRun) {
			// What every repository publishes, at every dimension - the scan's view of the
			// schemes above an explicit-import cap, which nothing else in the catalog records.
			UpstreamRepoRanks.merge(UpstreamRepoRanks.FILE, digest, parsers);
		}
		log.info("ImportUpstreamSchemeRepos: {} imported, {} failed. Next: GenerateCatalogManifest.", totalWrote, totalFail);
	}

	/**
	 * How a path of {@code repo} reads as a candidate: a row of an extra index first (its class is the
	 * index's, e.g. {@code F2}), then the {@code matmulcatalog-index/1} entry, then the path pattern.
	 */
	static Function<String, Optional<Candidate>> parser(UpstreamSchemeRepo repo, SchemeRepositoryIndex idx,
			UpstreamExtraIndexes extras) {
		return p -> {
			Optional<Candidate> x = extras.candidate(p);
			return x.isPresent() ? x : repo.parse(p, idx);
		};
	}

	/**
	 * Files whose <b>name</b> matches the last path segment of the repository's pattern but whose path
	 * the parser does not read: schemes published in a directory the pattern does not list. Sidebottom
	 * added {@code oblique/} on 2026-11-29 (168 stored records, ⟨13,14,15⟩:1643 among them, cited by
	 * FMM-Lille); the pattern named {@code schemes|large|products} only, so for a month the importer saw
	 * nothing and said nothing. Pure.
	 */
	static List<String> unlistedSchemeFiles(UpstreamSchemeRepo repo, Function<String, Optional<Candidate>> parser,
			List<String> paths) {
		String pattern = repo.name().pattern();
		int slash = pattern.lastIndexOf('/');
		if (slash < 0) return List.of();
		java.util.regex.Pattern leaf;
		try {
			leaf = java.util.regex.Pattern.compile("^" + pattern.substring(slash + 1));
		} catch (java.util.regex.PatternSyntaxException e) {
			return List.of();
		}
		List<String> out = new ArrayList<>();
		for (String path : paths) {
			String name = path.substring(path.lastIndexOf('/') + 1);
			if (leaf.matcher(name).find() && parser.apply(path).isEmpty()) out.add(path);
		}
		return out;
	}

	/** Download, gate and write each candidate; returns {@code {written-or-attached, failed}}. */
	static int[] importAll(UpstreamSchemeRepo repo, List<Candidate> todo, KnownSchemeKeys.Held held,
			Map<Path, String> hashes, Map<String, Set<String>> slpHave, FieldAwareLookup lookup, int limit,
			SchemeRepositoryIndex idx, String indexUrl, Run run) throws IOException, InterruptedException {
		Set<String> have = held.keys();
		int wrote = 0, attached = 0, kept = 0, fail = 0, already = 0, sameContent = 0;
		long t0 = System.nanoTime();
		for (Candidate c : todo) {
			if (run.outOfTime()) {
				log.info("{}: --budget-minutes reached, stopping; the rest waits for the next run", repo.key());
				break;
			}
			if (KnownSchemeKeys.F2.equals(c.cls())) {
				// A GF(2) certificate is never copied (and the explicit gate is over Q): pinned only.
				log.warn("[SKIP] {} is a GF(2) certificate: pinned only (--pin-large)", c.path());
				continue;
			}
			if (!c.reduced() && KnownSchemeKeys.coversFrom(have, c.n(), c.m(), c.p(), c.rank(), c.cls(), repo.source())) {
				// Held since the plan was drawn: an earlier file of this run was the same (sorted
				// shape, rank, class, source) - Shukla publishes <14,18,19> and <14,19,18>, one scheme twice.
				already++;
				continue;
			}
			Path tmp = Files.createTempFile(repo.key() + "-", ".json");
			try {
				byte[] raw = download(repo.rawBase() + c.path(), false);
				byte[] json = UpstreamPin.decompress(raw, c.path());
				SchemeRepositoryIndex.Entry entry = idx == null ? null : idx.entry(c.path()).orElse(null);
				if (entry != null) SchemeRepositoryIndex.checkBytes(entry, raw, json);
				Files.write(tmp, json);
				// A rank-row repository may still publish some files in Perminov's dense layout
				// (Sidebottom: schemes/ is dense, large/ and products/ are rank rows) - the file's
				// own structure decides, and the exact gate below refuses a misread either way.
				// FMM-Lille's Maple tensor layout (Canli's Quantavane records) is decoded like a pin.
				JsonNode parsed = !UpstreamPin.isMaple(c.path()) && repo.rankRows() ? SchemeIO.parseJson(tmp.toFile()) : null;
				NonCubicBilinearAlgorithm decoded = UpstreamPin.isMaple(c.path()) ? UpstreamPin.decode(raw, c.path())
						: parsed != null && RankRowSchemeJson.matches(parsed)
						? RankRowSchemeJson.read(parsed)
						: SchemeIO.readBilinear(tmp.toFile());
				if (!c.reduced()) {
					Path twin = sameContentAsAnotherSource(repo, c, decoded, held, hashes);
					if (twin != null) {
						run.refuse(c, sameContentReason(twin));
						sameContent++;
						continue;
					}
				}
				ImportContributedSchemes.Gate g = ImportContributedSchemes.gate(decoded, lookup);
				NonCubicBilinearAlgorithm alg = g.alg();
				if (!KnownSchemeKeys.key(alg.n, alg.m, alg.p, alg.r, "").equals(KnownSchemeKeys.key(c.n(), c.m(), c.p(), c.rank(), ""))) {
					log.warn("[SKIP] {} content ⟨{},{},{}⟩ r{} != filename", c.path(), alg.n, alg.m, alg.p, alg.r);
					run.refuse(c, "content is ⟨" + alg.n + "," + alg.m + "," + alg.p + "⟩ r" + alg.r + ", not what the filename says");
					fail++;
					continue;
				}
				if (!g.passed()) {
					log.warn("[FAIL] {} did not pass the gate (exact={}, spot-check={})", c.path(), g.exactSymbolic(),
							g.spotCheck());
					run.refuse(c, "gate: exact=" + g.exactSymbolic() + ", spot-check=" + g.spotCheck());
					fail++;
					continue;
				}
				String actual = g.ternary() ? KnownSchemeKeys.ZT : g.integer() ? KnownSchemeKeys.Z : KnownSchemeKeys.Q;
				if (!actual.equals(c.cls()) && !KnownSchemeKeys.Q.equals(c.cls())) {
					log.warn("{}: filename says {} but the coefficients are {} — stamping from the coefficients", c.path(),
							c.cls(), actual);
				}
				SchemeSlp program = null;
				if (c.reduced()) {
					JsonNode root = SchemeIO.parseJson(tmp.toFile());
					if (!SlpJson.isFreshVarLayout(root)) {
						log.warn("[SKIP] {} is named as an addition-reduced file but carries no fresh variables", c.path());
						run.refuse(c, "named addition-reduced but carries no fresh variables");
						fail++;
						continue;
					}
					program = SlpJson.fromFreshVars(root);
					if (!program.reconstructs(alg)) {
						log.warn("[FAIL] {}: the program does not replay to its own matrices — refused", c.path());
						run.refuse(c, "the program does not replay to its own matrices");
						fail++;
						continue;
					}
					int declared = root.path("complexity").path("reduced").asInt(-1);
					if (declared >= 0 && declared != program.additions()) {
						log.warn("{}: declared complexity.reduced={} but the program costs {} additions — using the replay",
								c.path(), declared, program.additions());
					}
				}
				int maxd = Math.max(alg.n, Math.max(alg.m, alg.p));
				File out = KNOWN.resolve("section" + maxd).resolve(SchemeIO.canonicalName(alg, repo.note())).toFile();
				File holder = out.isFile() ? out : program == null ? null : heldWithSameContent(alg, maxd);
				if (holder != null) {
					if (program == null) {
						// Same content already imported (its class is finer than the filename said).
						already++;
						continue;
					}
					if (attachProgram(holder, alg, program, programMethod(repo), repo.source())) {
						attached++;
						slpHave.computeIfAbsent(KnownSchemeKeys.key(alg.n, alg.m, alg.p, alg.r, actual),
								k -> new java.util.HashSet<>()).add(repo.source());
						log.info("[progress] {} attached {} ({} additions, {}) to {} ({}ms elapsed)", repo.key(), c.path(),
								program.additions(), actual, holder.getName(), (System.nanoTime() - t0) / 1_000_000L);
					} else {
						kept++;
					}
					continue;
				}
				out = ImportContributedSchemes.write(g, options(repo, g));
				Map<String, Object> provenance = new LinkedHashMap<>();
				provenance.put("original_source_path", c.path());
				provenance.put("source_scheme_url", repo.blobBase() + c.path());
				if (entry != null) provenance.putAll(entry.stamp(idx, indexUrl));
				if (entry == null || entry.contribution() == null) provenance.putAll(seenStamp(repo, null));
				SchemeIO.addFields(out, provenance, /* apply */ true);
				if (program != null) {
					attachProgram(out, alg, program, programMethod(repo), repo.source());
					slpHave.computeIfAbsent(KnownSchemeKeys.key(alg.n, alg.m, alg.p, alg.r, actual),
							k -> new java.util.HashSet<>()).add(repo.source());
				}
				held.add(out.toPath(), alg.n, alg.m, alg.p, alg.r, actual, repo.source());
				wrote++;
				run.accepted(c);
				log.info("[progress] {} {}/{} imported — {} r={} {}{} catalog(Q): {} ({}ms elapsed)", repo.key(), wrote,
						todo.size(), out.getName(), alg.r, actual, program == null ? "" : " +" + program.additions() + " adds",
						g.vsCatalog(), (System.nanoTime() - t0) / 1_000_000L);
			} catch (RuntimeException e) {
				// Undecodable content or a hash the index contradicts: refused until the file changes.
				log.warn("[ERR] {}: {}", c.path(), e.toString());
				run.refuse(c, "error: " + e);
				fail++;
			} catch (OutOfMemoryError e) {
				// One file too large for this heap must not end the run: the error is not caught
				// anywhere else, so it used to abort the whole step, every repository included.
				// Its matrices are garbage now; ledger the file (retry with --retry-refused on a
				// bigger heap) and go on.
				log.warn("[OOM] {}: does not fit in {}", c.path(), heapDescription());
				run.refuse(c, outOfMemoryReason());
				fail++;
			} catch (IOException e) {
				// Network / disk: transient, retried next run, never recorded.
				log.warn("[ERR] {}: {}", c.path(), e.toString());
				fail++;
			} finally {
				Files.deleteIfExists(tmp);
			}
			if (limit > 0 && wrote + attached >= limit) break;
		}
		log.info("{}: {} imported, {} programs attached, {} programs not better than what we hold, "
				+ "{} already held by content, {} identical to another source's file, {} failed ({}ms)", repo.key(),
				wrote, attached, kept, already, sameContent, fail, (System.nanoTime() - t0) / 1_000_000L);
		return new int[] { wrote + attached, fail };
	}

	/** {@link #plan(UpstreamSchemeRepo, List, Set, Map, int, int)} without an SLP index (rank schemes only). */
	public static List<Candidate> plan(UpstreamSchemeRepo repo, List<String> upstreamPaths, Set<String> have, int minDim,
			int maxDim) {
		return plan(repo, upstreamPaths, have, Map.of(), minDim, maxDim);
	}

	/**
	 * Which upstream files to pull: those the repo's pattern names, within the
	 * dimension window, whose {@code (shape, rank, class)} is not already held <b>by this source</b>
	 * ({@link KnownSchemeKeys#coversFrom}; another source's scheme at the key is downloaded and
	 * compared by content, see the class doc) — or, for
	 * an addition-reduced file, whose program from this repository is not already attached
	 * to a held scheme at that key. Pure — the tests drive it with a literal listing.
	 */
	public static List<Candidate> plan(UpstreamSchemeRepo repo, List<String> upstreamPaths, Set<String> have,
			Map<String, Set<String>> slpHave, int minDim, int maxDim) {
		return plan(repo::parse, repo.explicitMaxDim(), repo.source(), upstreamPaths, have, slpHave, minDim, maxDim);
	}

	/** {@link #plan} with an explicit path parser (pattern and/or index) and explicit-import cap. */
	public static List<Candidate> plan(Function<String, Optional<Candidate>> parser, int cap, String source,
			List<String> upstreamPaths, Set<String> have, Map<String, Set<String>> slpHave, int minDim, int maxDim) {
		List<Candidate> out = new ArrayList<>();
		for (String path : upstreamPaths) {
			Candidate c = parser.apply(path).orElse(null);
			if (c == null) continue;
			int maxd = Math.max(c.n(), Math.max(c.m(), c.p()));
			if (maxd < minDim || maxd > maxDim || maxd > cap) continue;
			if (c.reduced()) {
				Set<String> sources = slpHave.get(KnownSchemeKeys.key(c.n(), c.m(), c.p(), c.rank(), c.cls()));
				if (sources != null && sources.contains(source)) continue;
			} else if (KnownSchemeKeys.coversFrom(have, c.n(), c.m(), c.p(), c.rank(), c.cls(), source)) {
				continue;
			}
			out.add(c);
		}
		return out;
	}

	/** Candidates above the repository's explicit-import cap, within {@code maxDim}, not held. */
	/** Per-repository run state: the refusal ledger, the tree's blob shas and the time budget. */
	record Run(UpstreamSchemeRepo repo, UpstreamRefusals ledger, Map<String, String> blobs, long deadlineNanos,
			boolean retryRefused) {
		List<Candidate> dropRefused(List<Candidate> cands) {
			if (retryRefused) return cands;
			List<Candidate> out = new ArrayList<>();
			int dropped = 0;
			for (Candidate c : cands) {
				if (ledger.isRefused(repo.repo(), c.path(), blobs.get(c.path()))) dropped++;
				else out.add(c);
			}
			if (dropped > 0) log.info("{}: {} candidates skipped, refused before at the same blob ({})", repo.key(),
					dropped, UpstreamRefusals.FILE);
			return out;
		}

		void refuse(Candidate c, String reason) {
			ledger.refuse(repo.repo(), c.path(), blobs.get(c.path()), reason);
			try {
				ledger.save(); // now, not at the end: a killed run keeps what it learned
			} catch (IOException e) {
				log.warn("could not write {}: {}", UpstreamRefusals.FILE, e.toString());
			}
		}

		/**
		 * The file passed the gate and landed: every refusal of its path is void (an older version's,
		 * or this one's from a gate that has since been fixed - the 668 Aviv Orly files ledgered for
		 * precision before the gate read exact coefficients). Until 2026-12-31 an accepted file kept
		 * its ledger entry, so {@code --retry-refused} resolved files the ledger still called refused.
		 */
		void accepted(Candidate c) {
			if (!ledger.clear(repo.repo(), c.path())) return;
			try {
				ledger.save();
			} catch (IOException e) {
				log.warn("could not write {}: {}", UpstreamRefusals.FILE, e.toString());
			}
		}

		boolean outOfTime() {
			return System.nanoTime() >= deadlineNanos;
		}
	}

	/**
	 * Likely records first: ascending {@code rank − catalog-best} (a shape we do not cover at all
	 * comes first of all), then the cheaper gate (smaller ⟨n·m·p⟩). A budgeted run thus spends its
	 * minutes where the catalog gains most; the filenames carry the rank, so no download is needed.
	 */
	static List<Candidate> prioritise(List<Candidate> cands, FieldAwareLookup lookup) {
		return prioritise(cands, c -> lookup.findRank(c.n(), c.m(), c.p()));
	}

	/** {@link #prioritise} against an explicit catalog-best oracle. */
	static List<Candidate> prioritise(List<Candidate> cands, java.util.function.ToIntFunction<Candidate> catalogBest) {
		Map<Candidate, Long> gain = new java.util.HashMap<>();
		for (Candidate c : cands) gain.put(c, (long) c.rank() - catalogBest.applyAsInt(c));
		List<Candidate> out = new ArrayList<>(cands);
		out.sort(java.util.Comparator.<Candidate>comparingLong(gain::get)
				.thenComparingLong(c -> (long) c.n() * c.m() * c.p())
				// Same key: the program with the fewest declared additions first (the rest are then kept out).
				.thenComparingInt(c -> c.reduced() ? declaredReducedAdditions(c.path()) : 0)
				.thenComparing(Candidate::path));
		return out;
	}

	public static List<Candidate> planLarge(UpstreamSchemeRepo repo, List<String> upstreamPaths, Set<String> have,
			int maxDim) {
		return planLarge(repo::parse, repo.explicitMaxDim(), repo.source(), upstreamPaths, have, null, maxDim);
	}

	/** {@link #planLarge}, addition-reduced files included ({@code slpHave}: see the full overload). */
	public static List<Candidate> planLarge(UpstreamSchemeRepo repo, List<String> upstreamPaths, Set<String> have,
			Map<String, Set<String>> slpHave, int maxDim) {
		return planLarge(repo::parse, repo.explicitMaxDim(), repo.source(), upstreamPaths, have, slpHave, maxDim);
	}

	/** {@link #planLarge} with an explicit path parser (pattern and/or index) and explicit-import cap. */
	public static List<Candidate> planLarge(Function<String, Optional<Candidate>> parser, int cap, String source,
			List<String> upstreamPaths, Set<String> have, int maxDim) {
		return planLarge(parser, cap, source, upstreamPaths, have, null, 2, maxDim);
	}

	/**
	 * {@link #planLarge} restricted to the largest dimension in {@code [minDim, maxDim]}. Until 2027-01-01
	 * {@code --pin-large} ignored {@code --min-dim} (only {@link #plan} honoured it), so a band run such as
	 * {@code --min-dim=33 --max-dim=64} silently pinned everything up to 64.
	 */
	public static List<Candidate> planLarge(Function<String, Optional<Candidate>> parser, int cap, String source,
			List<String> upstreamPaths, Set<String> have, int minDim, int maxDim) {
		return planLarge(parser, cap, source, upstreamPaths, have, null, minDim, maxDim);
	}

	/** {@link #planLarge(Function, int, String, List, Set, Map, int, int)} with no lower dimension bound. */
	public static List<Candidate> planLarge(Function<String, Optional<Candidate>> parser, int cap, String source,
			List<String> upstreamPaths, Set<String> have, Map<String, Set<String>> slpHave, int maxDim) {
		return planLarge(parser, cap, source, upstreamPaths, have, slpHave, 2, maxDim);
	}

	/**
	 * Candidates above the explicit-import cap, with the largest dimension in {@code [minDim, maxDim]}, not held.
	 * With {@code slpHave} (the (shape, rank, class) keys that already carry a program, by source:
	 * {@link KnownSchemeKeys#scanSlpSources}) an <b>addition-reduced</b> file is a candidate too, unless a program
	 * from this source is already attached at its key; same-key programs come fewest declared additions first
	 * ({@code _cr<N>}), so the best one is pinned and the rest are {@code [slp-kept]}. {@code null} leaves them out,
	 * as before 2027-01: at {@code explicitMaxDim = 0} no addition-reduced file was ever pulled (Stapleton,
	 * minimumnz, viftode4, weihaoyang, Clark's SMRT), because only the explicit path read them.
	 */
	public static List<Candidate> planLarge(Function<String, Optional<Candidate>> parser, int cap, String source,
			List<String> upstreamPaths, Set<String> have, Map<String, Set<String>> slpHave, int minDim, int maxDim) {
		List<Candidate> out = new ArrayList<>();
		for (String path : upstreamPaths) {
			Candidate c = parser.apply(path).orElse(null);
			if (c == null) continue;
			int maxd = Math.max(c.n(), Math.max(c.m(), c.p()));
			if (maxd <= cap || maxd < minDim || maxd > maxDim) continue;
			if (c.reduced()) {
				if (slpHave == null) continue;
				Set<String> sources = slpHave.get(KnownSchemeKeys.key(c.n(), c.m(), c.p(), c.rank(), c.cls()));
				if (sources != null && sources.contains(source)) continue;
			} else if (KnownSchemeKeys.coversFrom(have, c.n(), c.m(), c.p(), c.rank(), c.cls(), source)) {
				continue;
			}
			out.add(c);
		}
		return out;
	}

	private static final java.util.regex.Pattern DECLARED_REDUCED = java.util.regex.Pattern.compile("_cr(\\d+)");

	/** The addition count an addition-reduced file's name declares ({@code _cr<N>}), else {@code Integer.MAX_VALUE}. */
	static int declaredReducedAdditions(String path) {
		java.util.regex.Matcher m = DECLARED_REDUCED.matcher(path.substring(path.lastIndexOf('/') + 1));
		return m.find() ? Integer.parseInt(m.group(1)) : Integer.MAX_VALUE;
	}

	/**
	 * The repository's index at {@code url}, or null when it has none. A broken index is reported
	 * (and the pattern alone is used) rather than read as "nothing new": the annotation surfaces it
	 * in the sync job. Paths the index lists but the tree lacks are reported too.
	 */
	/**
	 * The nested indexes of a repository read through {@code rootIndex}: every other file of the tree
	 * named like it ({@code construction/balanced/matmulcatalog-index.json}), sorted, outside
	 * {@code archive/}. A new per-release index is read on the next sync, with no registry change. Pure.
	 */
	static List<String> nestedIndexPaths(String rootIndex, List<String> paths) {
		String leaf = rootIndex.substring(rootIndex.lastIndexOf('/') + 1);
		return paths.stream().filter(p -> !p.equals(rootIndex) && p.endsWith("/" + leaf))
				.filter(p -> !p.startsWith("archive/")).sorted().toList();
	}

	static SchemeRepositoryIndex loadIndex(UpstreamSchemeRepo repo, String url, List<String> paths)
			throws InterruptedException {
		if (url == null) return null;
		try {
			SchemeRepositoryIndex idx = SchemeRepositoryIndex.parse(MAPPER.readTree(download(url, false)));
			String base = url.substring(0, url.length() - repo.index().length());
			for (String nestedPath : nestedIndexPaths(repo.index(), paths)) {
				try {
					SchemeRepositoryIndex nested = SchemeRepositoryIndex.parse(MAPPER.readTree(download(base + nestedPath,
							false)));
					int before = idx.schemes().size();
					SchemeRepositoryIndex merged = idx.withNested(nested);
					if (merged == idx && !nested.schemes().isEmpty()) {
						log.warn("{}: nested index {} declares licence {} (root: {}) - not read", repo.key(), nestedPath,
								nested.licence(), idx.licence());
						System.out.println("::warning title=" + repo.repo() + " nested index::" + nestedPath
								+ " declares another licence; not read");
					}
					idx = merged;
					log.info("{}: nested index {} — {} schemes, {} not in the indexes read before", repo.key(), nestedPath,
							nested.schemes().size(), idx.schemes().size() - before);
				} catch (IOException | RuntimeException e) {
					log.warn("{}: unreadable nested index {}: {}", repo.key(), nestedPath, e.getMessage());
					System.out.println("::warning title=" + repo.repo() + " nested index unreadable::" + nestedPath
							+ ": " + e.getMessage());
				}
			}
			Set<String> listed = new java.util.HashSet<>(paths);
			List<String> missing = idx.schemes().keySet().stream().filter(p -> !listed.contains(p)).toList();
			if (!missing.isEmpty()) {
				log.warn("{}: the index lists {} file(s) absent from the tree, e.g. {}", repo.key(), missing.size(),
						missing.get(0));
				System.out.println("::warning title=" + repo.repo() + " index::" + missing.size()
						+ " listed file(s) absent from the repository");
			}
			log.info("{}: index {} — {} schemes, licence {}", repo.key(), url, idx.schemes().size(), idx.licence());
			return idx;
		} catch (IOException | RuntimeException e) {
			log.warn("{}: unreadable index {}: {} — using the path pattern only", repo.key(), url, e.getMessage());
			System.out.println("::warning title=" + repo.repo() + " index unreadable::" + e.getMessage());
			return null;
		}
	}

	private static final Map<String, Map<String, Object>> SEEN = new java.util.concurrent.ConcurrentHashMap<>();

	/**
	 * The weak date of an imported file (user decision, 2026-12-16): the commit date of the revision
	 * we read it at, under {@code upstream_seen}. The file was public no later than that date, and that
	 * is all it says. A committer date is self-declared and the revision may be much newer than the
	 * file, so it is never a discovery date: it is there so a scheme is not dateless, and so its author
	 * has a reason to declare one: stamped only when the index declares no {@code contribution}
	 * (PUBLISHING_SCHEMES.md, "Contribution dates").
	 * {@code commit == null}: the branch head.
	 */
	static Map<String, Object> seenStamp(UpstreamSchemeRepo repo, String commit) {
		String ref = commit != null ? commit : repo.branch();
		return SEEN.computeIfAbsent(repo.repo() + "@" + ref, k -> {
			Map<String, Object> out = new LinkedHashMap<>();
			try {
				JsonNode c = MAPPER.readTree(ImportPerminovSchemes
						.fetch("https://api.github.com/repos/" + repo.repo() + "/commits/" + ref));
				String sha = c.path("sha").asString("");
				String date = c.path("commit").path("committer").path("date").asString("");
				if (UpstreamPin.isCommitId(sha) && date.length() >= 10) {
					Map<String, Object> seen = new LinkedHashMap<>();
					seen.put("no_later_than", date.substring(0, 10));
					seen.put("commit", sha);
					seen.put("basis", "committer date of the revision this file was read at: weak (self-declared, "
							+ "and the file may be older); the source declared no contribution date");
					out.put("upstream_seen", seen);
				}
			} catch (IOException | InterruptedException | RuntimeException e) {
				log.warn("no commit date for {}@{}: {}", repo.repo(), ref, e.toString());
			}
			return out;
		});
	}

	/** The commit the repository's branch points at now. */
	static String headCommit(UpstreamSchemeRepo repo) throws IOException, InterruptedException {
		String sha = MAPPER.readTree(ImportPerminovSchemes.fetch(
				"https://api.github.com/repos/" + repo.repo() + "/commits/" + repo.branch())).path("sha").asString("");
		if (!UpstreamPin.isCommitId(sha)) throw new IOException("cannot resolve " + repo.repo() + "@" + repo.branch());
		return sha;
	}

	/**
	 * Gate each large candidate exactly like an explicit import, then write a <b>stub</b> whose
	 * lineage is the pinned {@link UpstreamPin} atom — the matrices stay upstream (and in the
	 * {@code solven-eu} mirror fork). Returns {@code {written, failed}}.
	 */
	static int[] pinAll(UpstreamSchemeRepo repo, String commit, List<Candidate> todo, KnownSchemeKeys.Held held,
			Map<Path, String> hashes, FieldAwareLookup lookup, int limit, SchemeRepositoryIndex idx, String indexUrl,
			UpstreamExtraIndexes extras, Run run) throws IOException, InterruptedException {
		return pinAll(repo, commit, todo, held, hashes, new java.util.HashMap<>(), lookup, limit, idx, indexUrl, extras,
				run);
	}

	/**
	 * {@link #pinAll}, addition-reduced candidates included: each is pinned by {@link #pinReduced} — its
	 * program attached by reference to the held scheme with the same matrices, or to a new stub on the
	 * reduced file's own pin. {@code slpHave} is updated as programs land.
	 */
	static int[] pinAll(UpstreamSchemeRepo repo, String commit, List<Candidate> todo, KnownSchemeKeys.Held held,
			Map<Path, String> hashes, Map<String, Set<String>> slpHave, FieldAwareLookup lookup, int limit,
			SchemeRepositoryIndex idx, String indexUrl, UpstreamExtraIndexes extras, Run run)
			throws IOException, InterruptedException {
		Set<String> have = held.keys();
		int wrote = 0, fail = 0, already = 0, sameContent = 0, attached = 0, kept = 0;
		long t0 = System.nanoTime();
		String rawAtCommit = "https://raw.githubusercontent.com/" + repo.repo() + "/" + commit + "/";
		for (Candidate c : todo) {
			if (run.outOfTime()) {
				log.info("{}: --budget-minutes reached, stopping; the rest waits for the next run", repo.key());
				break;
			}
			if (c.reduced()) {
				Set<String> sources = slpHave.get(KnownSchemeKeys.key(c.n(), c.m(), c.p(), c.rank(), c.cls()));
				if (sources != null && sources.contains(repo.source())) {
					// A program of this source landed at the key earlier in this run (fewest additions first).
					already++;
					continue;
				}
			} else if (KnownSchemeKeys.coversFrom(have, c.n(), c.m(), c.p(), c.rank(), c.cls(), repo.source())) {
				already++;
				continue;
			}
			try {
				byte[] raw = download(rawAtCommit + c.path(), false);
				SchemeRepositoryIndex.Entry entry = idx == null ? null : idx.entry(c.path()).orElse(null);
				if (entry != null) {
					SchemeRepositoryIndex.checkBytes(entry, raw, UpstreamPin.decompress(raw, c.path()));
				}
				var extraRow = extras.entry(c.path());
				if (extraRow.isPresent()) ShapeRankFieldTsvIndex.checkBytes(extraRow.get(), raw);
				String sha = UpstreamPin.sha256(raw);
				NonCubicBilinearAlgorithm alg = UpstreamPin.decode(raw, c.path());
				if (!KnownSchemeKeys.key(alg.n, alg.m, alg.p, alg.r, "")
						.equals(KnownSchemeKeys.key(c.n(), c.m(), c.p(), c.rank(), ""))) {
					log.warn("[SKIP] {} content ⟨{},{},{}⟩ r{} != filename", c.path(), alg.n, alg.m, alg.p, alg.r);
					run.refuse(c, "content is ⟨" + alg.n + "," + alg.m + "," + alg.p + "⟩ r" + alg.r + ", not what the filename says");
					fail++;
					continue;
				}
				if (c.reduced()) {
					switch (pinReduced(repo, commit, c, raw, sha, alg, held, hashes, slpHave, lookup, idx, indexUrl, entry, run)) {
					case PINNED -> wrote++;
					case ATTACHED -> attached++;
					case KEPT -> kept++;
					case FAILED -> fail++;
					}
					if (limit > 0 && wrote + attached >= limit) break;
					continue;
				}
				Path twin = sameContentAsAnotherSource(repo, c, alg, held, hashes);
				if (twin == null && KnownSchemeKeys.F2.equals(c.cls())) {
					// A GF(2) certificate keys its own class: compare with every held file at its
					// (shape, rank), any class and any source — identical matrices are never duplicated.
					twin = KnownSchemeKeys.sameContent(held, alg, hashes);
				}
				if (twin != null) {
					run.refuse(c, sameContentReason(twin));
					sameContent++;
					continue;
				}
				if (KnownSchemeKeys.F2.equals(c.cls())) {
					String indexUrl2 = extras.indexOf(c.path()).map(x -> rawAtCommit + x.path()).orElse(null);
					if (pinF2(repo, commit, c, raw, sha, alg, indexUrl2, held, run)) {
						wrote++;
						run.accepted(c);
					} else fail++;
					if (limit > 0 && wrote >= limit) break;
					continue;
				}
				ImportContributedSchemes.Gate g = ImportContributedSchemes.gate(alg, lookup);
				if (!g.passed()) {
					log.warn("[FAIL] {} did not pass the gate (exact={}, spot-check={})", c.path(), g.exactSymbolic(),
							g.spotCheck());
					run.refuse(c, "gate: exact=" + g.exactSymbolic() + ", spot-check=" + g.spotCheck());
					fail++;
					continue;
				}
				String cls = classOf(g);
				UpstreamPin pin = new UpstreamPin(repo.repo(), cls, commit, c.path(), sha);
				File out = writePinStub(repo, commit, c, raw, alg, g, pin, idx, indexUrl, entry);
				if (out == null) {
					already++;
					continue;
				}
				held.add(out.toPath(), alg.n, alg.m, alg.p, alg.r, cls, repo.source());
				wrote++;
				run.accepted(c);
				log.info("[progress] {} {}/{} pinned — {} r={} {} catalog(Q): {} ({}ms elapsed)", repo.key(), wrote,
						todo.size(), out.getName(), alg.r, cls, g.vsCatalog(), (System.nanoTime() - t0) / 1_000_000L);
			} catch (RuntimeException e) {
				// Undecodable content or a hash the index contradicts: refused until the file changes.
				log.warn("[ERR] {}: {}", c.path(), e.toString());
				run.refuse(c, "error: " + e);
				fail++;
			} catch (OutOfMemoryError e) {
				// One file too large for this heap must not end the run: the error is not caught
				// anywhere else, so it used to abort the whole step, every repository included.
				// Its matrices are garbage now; ledger the file (retry with --retry-refused on a
				// bigger heap) and go on.
				log.warn("[OOM] {}: does not fit in {}", c.path(), heapDescription());
				run.refuse(c, outOfMemoryReason());
				fail++;
			} catch (IOException e) {
				// Network / disk: transient, retried next run, never recorded.
				log.warn("[ERR] {}: {}", c.path(), e.toString());
				fail++;
			}
			if (limit > 0 && wrote >= limit) break;
		}
		log.info("{}: {} pinned, {} programs attached by reference, {} programs not better than what we hold, {} already"
				+ " held, {} identical to another source's file, {} failed ({}ms)", repo.key(), wrote, attached, kept, already,
				sameContent, fail, (System.nanoTime() - t0) / 1_000_000L);
		return new int[] { wrote + attached, fail };
	}

	/** What {@link #pinReduced} did with one addition-reduced file. */
	enum ReducedOutcome {
		/** No held scheme has its matrices: a new stub on the reduced file's pin, its program attached. */
		PINNED,
		/** Its program, by reference, now backs the held scheme with the same matrices. */
		ATTACHED,
		/** The held scheme already carries a program at most as costly: nothing written. */
		KEPT,
		/** Refused (no program, a program that does not replay, a failed gate). */
		FAILED
	}

	/**
	 * Pin one <b>addition-reduced</b> file (Perminov's {@code _reduced} layout: fresh variables + the rows
	 * that use them). Its matrices ({@code alg}, decoded from the pinned bytes) pass the exact gate; its
	 * program ({@link SlpJson#fromFreshVars}) must replay to exactly those matrices. Then:
	 * <ul>
	 *   <li>a held file (any source) with the same matrices gets the program <b>by reference</b>
	 *       ({@link #attachProgramRef}): {@code min_additions} + an {@code slp} whose {@code upstream} is
	 *       this file's pin, unless it already holds a program at most as costly;</li>
	 *   <li>otherwise a stub on this file's pin is written ({@link #writePinStub}) and the program attached
	 *       to it by reference.</li>
	 * </ul>
	 * The program's operations are never copied: only its counts and the pin that holds it (the pin-only
	 * rule of 2026-12-22, for programs as for coefficients). Until 2027-01 no addition-reduced file was
	 * read at {@code explicitMaxDim = 0}: only the explicit path handled them, and it copied the program.
	 */
	static ReducedOutcome pinReduced(UpstreamSchemeRepo repo, String commit, Candidate c, byte[] raw, String sha,
			NonCubicBilinearAlgorithm alg, KnownSchemeKeys.Held held, Map<Path, String> hashes,
			Map<String, Set<String>> slpHave, FieldAwareLookup lookup, SchemeRepositoryIndex idx, String indexUrl,
			SchemeRepositoryIndex.Entry entry, Run run) throws IOException, InterruptedException {
		JsonNode root = MAPPER.readTree(UpstreamPin.decompress(raw, c.path()));
		if (!SlpJson.isFreshVarLayout(root)) {
			log.warn("[SKIP] {} is named as an addition-reduced file but carries no fresh variables", c.path());
			run.refuse(c, "named addition-reduced but carries no fresh variables");
			return ReducedOutcome.FAILED;
		}
		SchemeSlp program = SlpJson.fromFreshVars(root);
		if (!program.reconstructs(alg)) {
			log.warn("[FAIL] {}: the program does not replay to its own matrices — refused", c.path());
			run.refuse(c, "the program does not replay to its own matrices");
			return ReducedOutcome.FAILED;
		}
		int declared = root.path("complexity").path("reduced").asInt(-1);
		if (declared >= 0 && declared != program.additions()) {
			log.warn("{}: declared complexity.reduced={} but the program costs {} additions — using the replay",
					c.path(), declared, program.additions());
		}
		ImportContributedSchemes.Gate g = ImportContributedSchemes.gate(alg, lookup);
		if (!g.passed()) {
			log.warn("[FAIL] {} did not pass the gate (exact={}, spot-check={})", c.path(), g.exactSymbolic(),
					g.spotCheck());
			run.refuse(c, "gate: exact=" + g.exactSymbolic() + ", spot-check=" + g.spotCheck());
			return ReducedOutcome.FAILED;
		}
		String cls = classOf(g);
		UpstreamPin pin = new UpstreamPin(repo.repo(), cls, commit, c.path(), sha);
		Path holder = KnownSchemeKeys.sameContent(held, alg, hashes);
		ReducedOutcome outcome;
		File target;
		if (holder != null) {
			target = holder.toFile();
			outcome = attachProgramRef(target, alg, program, pin, programMethod(repo), repo.source())
					? ReducedOutcome.ATTACHED
					: ReducedOutcome.KEPT;
		} else {
			target = writePinStub(repo, commit, c, raw, alg, g, pin, idx, indexUrl, entry);
			if (target == null) {
				// A file of that canonical name with other matrices: not ours to overwrite.
				log.warn("[SKIP] {}: {} exists with other matrices", c.path(), SchemeIO.canonicalName(alg, repo.note()));
				return ReducedOutcome.FAILED;
			}
			attachProgramRef(target, alg, program, pin, programMethod(repo), repo.source());
			held.add(target.toPath(), alg.n, alg.m, alg.p, alg.r, cls, repo.source());
			hashes.put(target.toPath(), SchemeIO.contentHash(alg));
			outcome = ReducedOutcome.PINNED;
		}
		slpHave.computeIfAbsent(KnownSchemeKeys.key(alg.n, alg.m, alg.p, alg.r, cls), k -> new java.util.HashSet<>())
				.add(repo.source());
		if (outcome == ReducedOutcome.KEPT) {
			// Ledgered by blob: the next sync does not download it again to learn the same thing.
			run.refuse(c, "program at " + program.additions() + " additions, not fewer than what "
					+ target.getName() + " holds");
		} else {
			run.accepted(c);
		}
		log.info("[progress] {} {} {} ({} additions, {}) {} {}", repo.key(), outcome, c.path(), program.additions(),
				cls, outcome == ReducedOutcome.PINNED ? "as" : "on", target.getName());
		return outcome;
	}

	/**
	 * {@link #attachProgram} for a program that stays upstream: {@code min_additions} + an {@code slp}
	 * holding the counts and {@code upstream} = the pin of the contributor's file
	 * ({@link SlpJson#toPinnedJson}), never the operations. Kept out when the file already holds a program
	 * or schedule at most as costly. Returns whether the file was written.
	 */
	static boolean attachProgramRef(File f, NonCubicBilinearAlgorithm alg, SchemeSlp program, UpstreamPin pin,
			String method, String source) throws IOException {
		ObjectNode root = (ObjectNode) SchemeIO.parseJson(f);
		int current = root.path("min_additions").asInt(Integer.MAX_VALUE);
		JsonNode slp = root.get("slp");
		if (slp != null && slp.isObject() && slp.path("additions").isInt()) {
			current = Math.min(current, slp.get("additions").asInt());
		}
		if (root.path("scheduled_additions").isInt()) {
			current = Math.min(current, root.get("scheduled_additions").asInt());
		}
		if (program.additions() >= current) {
			log.info("[slp-kept] {} already holds a program at {} ≤ {} additions ({})", f.getName(), current,
					program.additions(), source);
			return false;
		}
		if (!root.path("additions").isInt()) {
			root.put("additions", Verifier.additionCount(alg));
		}
		root.put("min_additions", program.additions());
		root.put("additions_optimal", false);
		root.set("slp", SlpJson.toPinnedJson(MAPPER, program, SlpJson.OPTIMALITY_BOUND, method, source, pin.ref()));
		MatrixJsonFormatter.write(f, root);
		return true;
	}

	/** The coefficient class the exact gate proved: {@code ZT}, {@code Z} or {@code Q}. */
	static String classOf(ImportContributedSchemes.Gate g) {
		return g.ternary() ? KnownSchemeKeys.ZT : g.integer() ? KnownSchemeKeys.Z : KnownSchemeKeys.Q;
	}

	/**
	 * Write the stub of a gated upstream file on its pin ({@code pin}), with its provenance; null (nothing
	 * written) when a file of that canonical name exists already.
	 */
	static File writePinStub(UpstreamSchemeRepo repo, String commit, Candidate c, byte[] raw,
			NonCubicBilinearAlgorithm alg, ImportContributedSchemes.Gate g, UpstreamPin pin, SchemeRepositoryIndex idx,
			String indexUrl, SchemeRepositoryIndex.Entry entry) throws IOException, InterruptedException {
		// Seed the cache: the replay checks below (and the next sweep) need no second download.
		Files.createDirectories(UpstreamPin.cacheDir());
		Files.write(UpstreamPin.cacheDir().resolve(pin.sha256()), raw);
		// A stub claims what its lineage proves (the PR field check): the verified fields
		// of these bytes, capped by what the atom's class proves as a formula leaf on the
		// characteristic-0 side; the gate's exact F2/F3 residuals stand (a Q scheme with
		// denominators coprime to 3 reduces mod 3 — UpstreamPin.stubFields).
		List<String> fields = pin.stubFields(g.fields());
		int maxd = Math.max(alg.n, Math.max(alg.m, alg.p));
		Path dir = KNOWN.resolve("section" + maxd);
		Files.createDirectories(dir);
		File out = dir.resolve(SchemeIO.canonicalName(alg, repo.note())).toFile();
		if (out.isFile()) return null;
		SchemeIO.writeStub(alg, out, new Lineage.Atom(pin.ref()), fields);
		ImportContributedSchemes.Options o = options(repo, g);
		Map<String, Object> meta = new LinkedHashMap<>();
		meta.put("fields", fields);
		meta.put("commutative", false);
		// zt, additions, buds, bud_classes, projection_margin, mergeable_products: stamped by writeStub
		// from the matrices in hand (ProvenMetrics) — the manifest never decodes a pin to learn them.
		meta.put("source", o.source());
		meta.put("year", o.year());
		meta.put("source_paper_url", o.sourceUrl());
		meta.put("source_scheme_url", pin.blobUrl());
		meta.put("original_source_path", c.path());
		meta.put("upstream_mirror", "https://github.com/" + pin.mirror());
		meta.put("discovery", o.discovery());
		meta.put("discovery_note", o.discoveryNote());
		meta.put("verified", true);
		meta.put("verification", "exact identity (Verifier.isExactNonCubic) + random matmul spot-check mod a 31-bit prime on the exact"
				+ " coefficients, run by "
				+ "ImportUpstreamSchemeRepos --pin-large on the pinned bytes (sha256 " + pin.sha256() + ")");
		meta.put("notes", "Held upstream, not here: " + (repo.explicitMaxDim(idx) == 0
				? pinOnlyReason(repo, idx)
				: "above the repository's explicit-import cap of " + repo.explicitMaxDim(idx))
				+ ". The lineage atom pins commit " + commit + " and the sha256 of the"
				+ " raw file; replay fetches it from the origin or the solven-eu mirror fork and refuses any"
				+ " other bytes. " + repo.citation() + ".");
		if (entry != null) meta.putAll(entry.stamp(idx, indexUrl));
		if (entry == null || entry.contribution() == null) meta.putAll(seenStamp(repo, commit));
		SchemeIO.addFields(out, meta, /* apply */ true);
		return out;
	}

	/**
	 * The gate of a GF(2) certificate (class {@code F2}, issue #70): the exact identity mod 2 decides;
	 * the same exact residual mod 3 and in characteristic 0 says which other fields the coefficients, as
	 * written, refute ({@code fields_not}). Nothing is claimed over ℤ / ℚ from a mod-2 certificate.
	 *
	 * @param wrongMod2 cells of the mod-2 residual that are not zero (0 = passed)
	 * @param fields    fields verified on the coefficients as written ({@code F2}, plus {@code F3} or the
	 *                  characteristic-0 chain if those identities happen to hold too)
	 * @param fieldsNot the refuted ones, canonical order: a nonzero residual mod 3 refutes F₃; a nonzero
	 *                  integer residual refutes Z, and Q, R, C with it (the coefficients are integers)
	 */
	record F2Gate(int wrongMod2, int wrongMod3, int wrongChar0, List<String> fields, List<String> fieldsNot) {
		boolean passed() {
			return wrongMod2 == 0;
		}

		String verification(String sha) {
			return "exact identity mod 2 (Verifier.residualNonCubicFp, p = 2) on the pinned bytes (sha256 " + sha
					+ "), run by ImportUpstreamSchemeRepos --pin-large. The same residual, as written: "
					+ (wrongMod3 == 0 ? "zero mod 3" : "nonzero mod 3 at " + wrongMod3 + " tensor cells") + "; "
					+ (wrongChar0 == 0 ? "zero over Z" : "nonzero over Z at " + wrongChar0 + " tensor cells")
					+ " (computed mod " + CHAR0_PRIME + ", exact for 0/1 coefficients: every integer entry has"
					+ " absolute value at most rank + 1)";
		}
	}

	/** A prime above any residual entry of a 0/1 scheme of rank below it (|entry| ≤ rank + 1). */
	static final int CHAR0_PRIME = 1_000_003;

	/** {@link F2Gate} of a decoded GF(2) certificate (0/1 coefficients). */
	static F2Gate gateF2(NonCubicBilinearAlgorithm alg) {
		Verifier.FpReduction mod2 = Verifier.residualNonCubicFp(alg, 2);
		int wrong2 = mod2.representable() ? mod2.wrong() : Integer.MAX_VALUE;
		if (wrong2 != 0) return new F2Gate(wrong2, -1, -1, List.of(), List.of());
		if (alg.r + 1 >= CHAR0_PRIME) throw new IllegalArgumentException("rank " + alg.r + " too large for the char-0 residual");
		Verifier.FpReduction mod3 = Verifier.residualNonCubicFp(alg, 3);
		Verifier.FpReduction big = Verifier.residualNonCubicFp(alg, CHAR0_PRIME);
		int wrong3 = mod3.representable() ? mod3.wrong() : Integer.MAX_VALUE;
		int wrong0 = big.representable() ? big.wrong() : Integer.MAX_VALUE;
		List<String> fields = new ArrayList<>(List.of("F2"));
		List<String> not = new ArrayList<>();
		if (wrong3 == 0) fields.add("F3");
		else not.add("F3");
		if (wrong0 == 0) fields.addAll(List.of("Z", "Q", "R", "C"));
		else not.addAll(List.of("Z", "Q", "R", "C"));
		return new F2Gate(0, wrong3, wrong0, List.copyOf(fields), List.copyOf(not));
	}

	/**
	 * Gate a GF(2) certificate mod 2 and write its pinned stub ({@code class=F2}). No {@code zt}: ZT is a
	 * sub-class of ℤ (CLAUDE.md), and a mod-2 certificate claims nothing over ℤ. Returns whether a stub
	 * was written.
	 */
	static boolean pinF2(UpstreamSchemeRepo repo, String commit, Candidate c, byte[] raw, String sha,
			NonCubicBilinearAlgorithm alg, String indexUrl, KnownSchemeKeys.Held held, Run run) throws IOException {
		long t0 = System.nanoTime();
		F2Gate g = gateF2(alg);
		if (!g.passed()) {
			log.warn("[FAIL] {} does not compute matmul mod 2 ({} residual cells)", c.path(), g.wrongMod2());
			run.refuse(c, "gate: identity mod 2 fails at " + g.wrongMod2() + " tensor cells");
			return false;
		}
		UpstreamPin pin = new UpstreamPin(repo.repo(), KnownSchemeKeys.F2, commit, c.path(), sha);
		Files.createDirectories(UpstreamPin.cacheDir());
		Files.write(UpstreamPin.cacheDir().resolve(sha), raw);
		List<String> fields = pin.stubFields(g.fields());
		int maxd = Math.max(alg.n, Math.max(alg.m, alg.p));
		Path dir = KNOWN.resolve("section" + maxd);
		Files.createDirectories(dir);
		File out = dir.resolve(SchemeIO.canonicalName(alg, repo.note())).toFile();
		if (out.isFile()) return false;
		SchemeIO.writeStub(alg, out, new Lineage.Atom(pin.ref()), fields);
		String today = LocalDate.now(ZoneOffset.UTC).toString();
		Map<String, Object> meta = new LinkedHashMap<>();
		meta.put("fields", fields);
		meta.put("fields_not", g.fieldsNot());
		meta.put("commutative", false);
		meta.put("source", repo.source());
		meta.put("year", repo.year());
		meta.put("source_paper_url", "https://github.com/" + repo.repo());
		meta.put("source_scheme_url", pin.blobUrl());
		meta.put("original_source_path", c.path());
		meta.put("upstream_mirror", "https://github.com/" + pin.mirror());
		meta.put("discovery", "TBD");
		meta.put("discovery_note", repo.citation() + ". Auto-imported " + today + " by ImportUpstreamSchemeRepos"
				+ " --pin-large as a GF(2) certificate (class F2: exact identity mod 2 on the pinned bytes). Record"
				+ " status over F₂ not yet audited against the other F₂ ranks — `discovery` stays TBD until it is.");
		meta.put("verified", true);
		meta.put("verification", g.verification(sha));
		meta.put("notes", "Held upstream, not here: pin-only repository (no licence we read as covering its"
				+ " coefficients, so none is copied). A GF(2) certificate in the hex-mask layout (io.Gf2MaskScheme:"
				+ " one product per line, masks u v w over A row-major, B row-major, C row-major; coefficients 0/1)."
				+ " Valid over F₂ only as written: " + (g.fieldsNot().isEmpty() ? "no other field is refuted"
						: "refuted over " + String.join(", ", g.fieldsNot()))
				+ ". The lineage atom pins commit " + commit + " and the sha256 of the raw file; replay fetches it"
				+ " from the origin or the solven-eu mirror fork and refuses any other bytes. " + repo.citation() + ".");
		if (indexUrl != null) meta.put("upstream_index", indexUrl);
		meta.put("upstream_licence", eu.solven.matmul.io.UpstreamRepositoryRegistry.get().byKey(repo.key())
				.map(eu.solven.matmul.io.UpstreamRepositoryRegistry.Entry::licence).orElse("none"));
		meta.put("upstream_sha256", sha);
		meta.putAll(seenStamp(repo, commit));
		SchemeIO.addFields(out, meta, /* apply */ true);
		held.add(out.toPath(), alg.n, alg.m, alg.p, alg.r, KnownSchemeKeys.F2, repo.source());
		log.info("[progress] {} pinned GF(2) {} r={} fields={} fields_not={} ({}ms)", repo.key(), out.getName(), alg.r,
				fields, g.fieldsNot(), (System.nanoTime() - t0) / 1_000_000L);
		return true;
	}

	/**
	 * Why a stub is pinned rather than copied, as its {@code notes} say. Every registry entry is pin-only
	 * since 2026-12-22, whatever its licence: a licensed repository must not read as unlicensed (Lyle's
	 * MIT repositories, 2026-12-30, were the first stubs to say so wrongly).
	 */
	static String pinOnlyReason(UpstreamSchemeRepo repo, SchemeRepositoryIndex idx) {
		String licence = eu.solven.matmul.io.UpstreamRepositoryRegistry.get().byKey(repo.key())
				.map(eu.solven.matmul.io.UpstreamRepositoryRegistry.Entry::licence).orElse("none");
		if ((idx != null && !idx.licensed()) || "none".equals(licence)) {
			return "pin-only repository (no licence we read as covering its coefficients, so none is copied)";
		}
		return "pin-only: no external coefficient is copied (policy since 2026-12-22, whatever the licence; this"
				+ " repository is " + licence + ")";
	}

	/** Does any source hold the candidate's {@code (shape, rank, class)}? (Asked after the per-source rule.) */
	static boolean heldByOtherSource(Set<String> have, Candidate c) {
		return KnownSchemeKeys.covers(have, c.n(), c.m(), c.p(), c.rank(), c.cls());
	}

	/**
	 * The held file (another source's) with exactly these matrices, or null. Logged as
	 * {@code [same-content]}. The extra source is not recorded on the holder yet; the proposal is an
	 * {@code also_published_by} list ({@code source}, {@code source_scheme_url}) on the held file, so the
	 * second author is credited without a duplicate scheme. Until then the ledger entry keeps the file
	 * from being fetched again while its blob is unchanged.
	 */
	static Path sameContentAsAnotherSource(UpstreamSchemeRepo repo, Candidate c, NonCubicBilinearAlgorithm alg,
			KnownSchemeKeys.Held held, Map<Path, String> hashes) {
		if (!heldByOtherSource(held.keys(), c)) return null;
		Path twin = KnownSchemeKeys.sameContent(held, alg, hashes);
		if (twin != null) {
			log.info("[same-content] {} {} has the matrices of {}: not duplicated (also published by {})",
					repo.key(), c.path(), twin.getFileName(), repo.source());
		}
		return twin;
	}

	static String sameContentReason(Path twin) {
		return "same content as " + twin.getFileName() + " (another source's file): not duplicated";
	}

	static String rawAtRef(UpstreamSchemeRepo repo, String commit) {
		return "https://raw.githubusercontent.com/" + repo.repo() + "/" + (commit != null ? commit : repo.branch())
				+ "/";
	}

	/**
	 * The dry-run digest of one repository: how many candidates, how many of them only the per-source
	 * rule admits (the key is held, by another source), and, with {@code rawBase} (i.e.
	 * {@code --dry-run-content}), how many of those carry exactly a held file's matrices (downloaded and
	 * decoded, never gated nor written).
	 */
	static void dryRunSummary(UpstreamSchemeRepo repo, String verb, List<Candidate> cands, Set<String> have,
			KnownSchemeKeys.Held held, Map<Path, String> hashes, String rawBase) {
		List<Candidate> other = cands.stream().filter(c -> !c.reduced() && heldByOtherSource(have, c)).toList();
		int identical = 0, unreadable = 0;
		if (rawBase != null) {
			long t0 = System.nanoTime();
			int done = 0;
			for (Candidate c : other) {
				try {
					byte[] raw = download(rawBase + c.path(), false);
					NonCubicBilinearAlgorithm alg = UpstreamPin.decode(raw, c.path());
					if (KnownSchemeKeys.sameContent(held, alg, hashes) != null) identical++;
				} catch (IOException | RuntimeException | OutOfMemoryError e) {
					unreadable++;
					log.warn("[dry-run] {} {}: {}", repo.key(), c.path(), e.toString());
				} catch (InterruptedException e) {
					Thread.currentThread().interrupt();
					break;
				}
				if (++done % 20 == 0) {
					log.info("[progress] {} content check {}/{} ({} identical) {}ms elapsed", repo.key(), done,
							other.size(), identical, (System.nanoTime() - t0) / 1_000_000L);
				}
			}
		}
		log.info("[dry-run-summary] {} {}: {} candidates, {} at a key held only by another source{}", repo.key(), verb,
				cands.size(), other.size(), rawBase == null ? "" : ", of which " + identical
						+ " content-identical to a held file (" + unreadable + " unreadable)");
	}

	/**
	 * Attach a replayed program to a scheme file as {@code min_additions} + object-layout
	 * {@code slp} (tier {@code bound}), unless the file already holds a program or schedule
	 * at a count at most {@code program}'s. Returns whether the file was written.
	 */
	static boolean attachProgram(File f, NonCubicBilinearAlgorithm alg, SchemeSlp program, String method, String source)
			throws IOException {
		ObjectNode root = (ObjectNode) SchemeIO.parseJson(f);
		int current = root.path("min_additions").asInt(Integer.MAX_VALUE);
		JsonNode slp = root.get("slp");
		if (slp != null && slp.isObject() && slp.path("additions").isInt()) {
			current = Math.min(current, slp.get("additions").asInt());
		}
		if (root.path("scheduled_additions").isInt()) {
			current = Math.min(current, root.get("scheduled_additions").asInt());
		}
		if (program.additions() >= current) {
			log.info("[slp-kept] {} already holds a program at {} ≤ {} additions ({})", f.getName(), current,
					program.additions(), source);
			return false;
		}
		if (!root.path("additions").isInt()) {
			root.put("additions", Verifier.additionCount(alg));
		}
		root.put("min_additions", program.additions());
		// Honesty flag (CLAUDE.md optimality discipline): a contributor's reducer is a
		// heuristic too — an upper bound, never a proven minimum.
		root.put("additions_optimal", false);
		root.set("slp", SlpJson.toJson(MAPPER, program, SlpJson.OPTIMALITY_BOUND, method, source));
		MatrixJsonFormatter.write(f, root);
		return true;
	}

	/** The catalog file (any label, same orientation) whose matrices are {@code alg}'s, or null. */
	static File heldWithSameContent(NonCubicBilinearAlgorithm alg, int maxd) {
		String hash = SchemeIO.contentHash(alg);
		for (String category : new String[] { "known", "constructed", "curated" }) {
			File dir = SCHEMES_ROOT.resolve(category).resolve("section" + maxd).toFile();
			File[] files = dir.listFiles((d, name) -> name.endsWith(".json"));
			if (files == null) continue;
			for (File f : files) {
				try {
					JsonNode root = SchemeIO.parseJson(f);
					JsonNode n = root.get("n");
					if (n == null || !n.isArray() || n.size() != 3 || root.path("m").asInt(-1) != alg.r
							|| n.get(0).asInt() != alg.n || n.get(1).asInt() != alg.m || n.get(2).asInt() != alg.p
							|| SchemeIO.isStub(root) || root.path("complex").asBoolean(false)) {
						continue;
					}
					if (hash.equals(SchemeIO.contentHash(SchemeIO.readBilinear(f)))) {
						return f;
					}
				} catch (Exception e) {
					log.debug("heldWithSameContent: skipping {}: {}", f.getName(), e.toString());
				}
			}
		}
		return null;
	}

	private static String programMethod(UpstreamSchemeRepo repo) {
		return "contributor's addition-reduced program (" + repo.repo()
				+ "), replayed exactly against the catalog matrices on import by ImportUpstreamSchemeRepos";
	}

	/** Provenance stamped on an automated import (see the class doc for {@code discovery: "TBD"}). */
	private static ImportContributedSchemes.Options options(UpstreamSchemeRepo repo, ImportContributedSchemes.Gate g) {
		String today = LocalDate.now(ZoneOffset.UTC).toString();
		String discoveryNote = repo.citation() + ". Auto-imported " + today + " by ImportUpstreamSchemeRepos (exact"
				+ " BigInteger symbolic proof, random spot-check, mod-2 / mod-3 reductions, canonical-disk round-trip)."
				+ " Against this catalog over Q at import time: " + g.vsCatalog() + ". Record status (any ring / Z / ZT"
				+ " class) not yet audited against the dataset's own table — `discovery` stays TBD until it is"
				+ " (RestampContributedProvenance).";
		String layout = repo.name().pattern().contains("\\.mpl") ? "FMM-Lille Maple tensor (TriadSet of U, V, Wᵀ)"
				: (repo.rankRows() ? "rank-row sparse or Perminov-style" : "Perminov-style") + " JSON (n, m, u, v, w)";
		String notes = "Re-encoded from the upstream " + layout + " into the catalog's canonical"
				+ " format — no coefficient was changed. " + repo.citation() + ".";
		return new ImportContributedSchemes.Options(List.of(), repo.note(), repo.source(), repo.year(),
				"https://github.com/" + repo.repo(), "TBD", null, discoveryNote, notes, "known", "Q", true);
	}

	/** The body at {@code url}, gunzipped when the upstream file is a {@code .gz}. */
	static byte[] download(String url, boolean gzipped) throws IOException, InterruptedException {
		HttpClient client = HttpClient.newBuilder().followRedirects(HttpClient.Redirect.NORMAL)
				.connectTimeout(Duration.ofSeconds(30)).build();
		HttpRequest req = HttpRequest.newBuilder(URI.create(url)).header("User-Agent", "solven-matmul-catalog/upstream-import")
				.timeout(Duration.ofSeconds(180)).GET().build();
		IOException last = null;
		for (int attempt = 0; attempt <= 2; attempt++) {
			try {
				HttpResponse<byte[]> resp = client.send(req, HttpResponse.BodyHandlers.ofByteArray());
				if (resp.statusCode() / 100 == 2) return gzipped ? gunzip(resp.body()) : resp.body();
				last = new IOException("HTTP " + resp.statusCode() + " for " + url);
			} catch (IOException e) {
				last = e;
			}
			if (attempt < 2) Thread.sleep(2000L * (attempt + 1));
		}
		throw last;
	}

	static byte[] gunzip(byte[] gz) throws IOException {
		try (GZIPInputStream in = new GZIPInputStream(new ByteArrayInputStream(gz))) {
			return in.readAllBytes();
		}
	}

	private static int intArg(String[] args, String key, int dflt) {
		for (String a : args) {
			if (a.startsWith(key + "=")) return Integer.parseInt(a.substring(key.length() + 1));
		}
		return dflt;
	}
}
