package eu.solven.matmul.docs.migrate;

import java.io.File;
import java.io.IOException;
import java.net.URI;
import java.net.http.HttpClient;
import java.net.http.HttpRequest;
import java.net.http.HttpResponse;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.time.Duration;
import java.time.LocalDate;
import java.time.ZoneOffset;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Optional;
import java.util.TreeMap;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import java.util.stream.Collectors;
import java.util.stream.Stream;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.SparseFactorMatrix;
import eu.solven.matmul.catalog.Compose;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.MatrixJsonFormatter;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.io.FmmPageConstruction;
import eu.solven.matmul.io.FmmPageConstruction.Kind;
import eu.solven.matmul.io.FmmPageConstruction.Term;
import eu.solven.matmul.search.ExactLeafRef;
import eu.solven.matmul.search.LineageReplayer;
import lombok.extern.slf4j.Slf4j;
import tools.jackson.databind.JsonNode;
import tools.jackson.databind.json.JsonMapper;
import tools.jackson.databind.node.ArrayNode;
import tools.jackson.databind.node.ObjectNode;

/**
 * Credits the RANK of an imported scheme to the construction that yields it, when FMM-Lille's page
 * for the format states one (CLAUDE.md "Distinguish discoveries from re-discoveries": an import that
 * merely recomputes a rank carries {@code discovery:false} + {@code attribution_for_rank}).
 *
 * <p>Trigger (2026-12-25): the SPA credited ZT ⟨10,10,10⟩=651 to "FMM-Lille" with no lineage, while
 * FMM-Lille's own page says "⟨10×10×10:651⟩ is the (Kronecker) tensor product of ⟨2×2×2:7⟩ with
 * ⟨5×5×5:93⟩".</p>
 *
 * <h2>What is stamped, and when</h2>
 * For every import ({@code schemes/known/**}: explicit copies and pin stubs alike):
 * <ol>
 * <li>its rank equals the FMM-Lille digest rank of the sorted format, and the page
 * ({@code https://fmm.univ-lille.fr/{n}x{m}x{p}.html}, cached under {@code --pages}) states a
 * construction ({@link FmmPageConstruction}: Kronecker / decomposition / serendipitous product /
 * other) <b>at that rank</b>;</li>
 * <li><b>field discipline</b>: every format the construction names is held by the catalog, at that rank
 * or below, over the import's narrowest field ({@code Z} before {@code Q} before {@code R} before
 * {@code C}; {@code F2}/{@code F3} for a modular-only import). A construction over Q does not attribute a
 * Z import. Naive formats (rank = n·m·p) exist over every field;</li>
 * <li>the file has no {@code discovery:true} and no other non-empty {@code attribution_for_rank}: those
 * are reported as conflicts, never overwritten.</li>
 * </ol>
 * Then: {@code discovery:false}, {@code attribution_for_rank} (a sentence, the catalog's existing
 * string convention — readers call {@code asString()} on it) and {@code rank_construction} (the
 * structured record: kind, construction, factors with the catalog file and their own origin, field,
 * evidence URL).
 *
 * <h2>Exact lineage (Kronecker)</h2>
 * For a Kronecker construction the driver also looks for the exact factors: every catalog file at the
 * two factor formats with that rank (at most {@link #MAX_FACTOR_FILES} each), each of the 6 S₃
 * orientations, both operand orders, pruned by the per-factor non-zero counts, composed with the
 * replayer's own {@code KronProduct} ({@link Compose#kroneckerGeneral}). A hit is written to
 * {@code rank_construction.lineage} (pinned {@code shape@hash7} leaves, {@link ExactLeafRef}) only after
 * replaying it: {@code lineage_match = "content-hash"} when the replay IS the file, or
 * {@code "rank-one-terms"} when it has exactly the file's rank-one terms in another product order (the
 * lineage grammar has no product permutation, so the hash cannot match). Nothing is written when no
 * factor pair reproduces the terms — never an invented lineage. The lineage is NOT the file's top-level
 * {@code lineage}: an import keeps its matrices or its pin, and a top-level lineage would turn it into a
 * derivation for every reader (manifest atom flag, DAG checks, stub replay).
 *
 * <h2>Not stamped, reported</h2>
 * A format where only our own derivation reaches the import's rank (no FMM construction statement) is
 * listed ({@code CATALOG_DERIVABLE_ONLY}) but not stamped: a derivation we found later says nothing about
 * whether the import was a discovery when it was published (e.g. AlphaTensor's Q ⟨9,9,9⟩=498 is
 * re-derived by a 2026 recombination here).
 *
 * <pre>
 *   --execute            write (default: dry run)
 *   --report=PATH        TSV report (default target/import-rank-attribution.tsv)
 *   --changed-list=PATH  the files written, one per line (default target/import-rank-attribution.changed)
 *   --pages=DIR          FMM page cache (default target/fmm-pages); missing pages are fetched politely
 *   --offline            never fetch a page (a missing page is reported PAGE_MISSING)
 *   --schemes-root=PATH  default src/main/resources/catalog/schemes
 *   --no-lineage         skip the exact Kronecker search
 * </pre>
 */
@Slf4j
public final class StampImportRankAttribution {
	private StampImportRankAttribution() {}

	static final int MAX_FACTOR_FILES = 24;
	static final String FMM_BASE = "https://fmm.univ-lille.fr/";
	private static final JsonMapper MAPPER = JsonMapper.builder().build();
	private static final Pattern YEAR = Pattern.compile("(19|20)\\d\\d");

	public enum Status {
		STAMPED, ALREADY, CONFLICT_DISCOVERY_TRUE, CONFLICT_ATTRIBUTION, FIELD_UNCONFIRMED, FMM_REFERENCE,
		FMM_RANK_DIFFERS, NO_FMM_FORMAT, PAGE_MISSING, PAGE_RANK_DIFFERS, PAGE_UNKNOWN, NOT_APPLICABLE
	}

	/** One scheme file's metadata (no matrices). */
	public record Meta(Path file, int n, int m, int p, int rank, List<String> fields, String source, String hash,
			boolean commutative, boolean hasLineage, JsonNode lineage) {
		int[] sorted() {
			int[] s = { n, m, p };
			Arrays.sort(s);
			return s;
		}

		String sortedKey() {
			int[] s = sorted();
			return s[0] + "x" + s[1] + "x" + s[2];
		}

		String hash7() {
			return hash == null ? null : hash.substring(0, Math.min(7, hash.length()));
		}

		String ref() {
			return n + "x" + m + "x" + p + "@" + hash7();
		}
	}

	/** The outcome for one import. */
	public record Row(Meta imp, Status status, String kind, String construction, String detail,
			String lineageMatch, String catalogDerivable) {}

	/** FMM-Lille digest row. */
	record FmmRow(int rank, List<String> references, String description) {}

	// ── catalog index ───────────────────────────────────────────────────────────────────────────

	static List<Meta> index(Path root) throws IOException {
		List<Path> files;
		try (Stream<Path> s = Files.walk(root)) {
			files = s.filter(p -> p.toString().endsWith(".json")).sorted().collect(Collectors.toList());
		}
		long t0 = System.nanoTime();
		java.util.concurrent.atomic.AtomicInteger done = new java.util.concurrent.atomic.AtomicInteger();
		List<Meta> out = files.parallelStream().map(f -> {
			int d = done.incrementAndGet();
			if (d % 4000 == 0) {
				log.info("[progress] indexed {}/{} scheme files, {}ms", d, files.size(), (System.nanoTime() - t0) / 1_000_000L);
			}
			try {
				return meta(f, SchemeIO.parseJson(f.toFile()));
			} catch (Exception e) {
				log.warn("unreadable {}: {}", f, e.toString());
				return null;
			}
		}).filter(x -> x != null).collect(Collectors.toList());
		return out;
	}

	static Meta meta(Path f, JsonNode root) {
		JsonNode nn = root.path("n");
		if (!nn.isArray() || nn.size() != 3 || !root.path("m").isInt()) return null;
		if (SchemeIO.isNonBilinear(root) || SchemeIO.isComplex(root)) return null;
		List<String> fields = SchemeIO.fieldTags(root);
		String hash = SchemeIO.readHash(root);
		if (hash == null) {
			Matcher mt = Pattern.compile("-([0-9a-f]{7,})\\.json$").matcher(f.getFileName().toString());
			if (mt.find()) hash = mt.group(1);
		}
		return new Meta(f, nn.get(0).asInt(), nn.get(1).asInt(), nn.get(2).asInt(), root.path("m").asInt(), fields,
				root.path("source").asString(""), hash, root.path("commutative").asBoolean(false),
				root.hasNonNull("lineage"), root.get("lineage"));
	}

	/** The import's narrowest field: the one a construction must hold over to attribute its rank. */
	static String narrowField(List<String> fields) {
		for (String f : List.of("Z", "Q", "R", "C", "F2", "F3")) {
			if (fields.contains(f)) return f;
		}
		return null;
	}

	static boolean isImport(Path root, Path file) {
		return root.relativize(file).toString().replace('\\', '/').startsWith("known/");
	}

	// ── FMM pages ───────────────────────────────────────────────────────────────────────────────

	static Map<String, FmmRow> loadDigest(Path digest) throws IOException {
		Map<String, FmmRow> out = new HashMap<>();
		for (JsonNode e : MAPPER.readTree(digest.toFile()).path("entries")) {
			JsonNode f = e.path("format");
			List<String> refs = new ArrayList<>();
			e.path("references").forEach(r -> refs.add(r.asString()));
			out.put(f.get(0).asInt() + "x" + f.get(1).asInt() + "x" + f.get(2).asInt(),
					new FmmRow(e.path("rank").asInt(), refs, e.path("description").asString("")));
		}
		return out;
	}

	/** Polite page cache: one request at a time, ≥1.1 s apart; a fetched page is kept under {@code dir}. */
	static final class Pages {
		final Path dir;
		final boolean offline;
		final HttpClient http = HttpClient.newBuilder().connectTimeout(Duration.ofSeconds(20)).build();
		long last;

		Pages(Path dir, boolean offline) throws IOException {
			this.dir = dir;
			this.offline = offline;
			Files.createDirectories(dir);
		}

		synchronized Optional<String> get(String key) {
			Path f = dir.resolve(key + ".html");
			try {
				if (Files.isRegularFile(f) && Files.size(f) > 0) return Optional.of(Files.readString(f));
				if (offline) return Optional.empty();
				long wait = 1100 - (System.currentTimeMillis() - last);
				if (wait > 0) Thread.sleep(wait);
				last = System.currentTimeMillis();
				HttpResponse<String> r = http.send(HttpRequest.newBuilder(URI.create(FMM_BASE + key + ".html"))
						.header("User-Agent", "matmulcatalog-crosscheck").timeout(Duration.ofSeconds(60)).GET().build(),
						HttpResponse.BodyHandlers.ofString(StandardCharsets.UTF_8));
				if (r.statusCode() != 200) {
					log.warn("{}{}.html → HTTP {}", FMM_BASE, key, r.statusCode());
					return Optional.empty();
				}
				Files.writeString(f, r.body());
				return Optional.of(r.body());
			} catch (IOException e) {
				log.warn("page {}: {}", key, e.toString());
				return Optional.empty();
			} catch (InterruptedException e) {
				Thread.currentThread().interrupt();
				return Optional.empty();
			}
		}
	}

	// ── exact Kronecker recovery ────────────────────────────────────────────────────────────────

	/** A recovered Kronecker lineage, and how its replay compares with the import. */
	public record KronHit(Lineage.Node lineage, String match, Meta outer, Meta inner, String detail) {}

	static int nnz(eu.solven.matmul.FactorMatrix f) {
		SparseFactorMatrix s = (SparseFactorMatrix) f;
		int[] c = { 0 };
		for (int k = 0; k < s.cols(); k++) s.forEachExactInColumn(k, (r, q) -> c[0]++);
		return c[0];
	}

	static String termKey(NonCubicBilinearAlgorithm a, int c, boolean signNormalised) {
		boolean[] neg = { false, false };
		if (signNormalised) {
			((SparseFactorMatrix) a.u()).forEachExactInColumn(c, (r, q) -> {
				if (!neg[1]) {
					neg[0] = q.signum() < 0;
					neg[1] = true;
				}
			});
		}
		boolean[] negV = { false, false };
		if (signNormalised) {
			((SparseFactorMatrix) a.v()).forEachExactInColumn(c, (r, q) -> {
				if (!negV[1]) {
					negV[0] = q.signum() < 0;
					negV[1] = true;
				}
			});
		}
		StringBuilder sb = new StringBuilder();
		((SparseFactorMatrix) a.u()).forEachExactInColumn(c, (r, q) -> sb.append(r).append(':')
				.append(neg[0] ? q.negate().hashToken() : q.hashToken()).append(','));
		sb.append('|');
		((SparseFactorMatrix) a.v()).forEachExactInColumn(c, (r, q) -> sb.append(r).append(':')
				.append(negV[0] ? q.negate().hashToken() : q.hashToken()).append(','));
		sb.append('|');
		((SparseFactorMatrix) a.w()).forEachExactInColumn(c, (r, q) -> sb.append(r).append(':')
				.append(neg[0] ^ negV[0] ? q.negate().hashToken() : q.hashToken()).append(','));
		return sb.toString();
	}

	static List<String> termSet(NonCubicBilinearAlgorithm a, boolean signNormalised) {
		List<String> out = new ArrayList<>(a.r);
		for (int c = 0; c < a.r; c++) out.add(termKey(a, c, signNormalised));
		out.sort(Comparator.naturalOrder());
		return out;
	}

	/**
	 * Search the factor files for a Kronecker product with the import's rank-one terms. Bounded:
	 * {@link #MAX_FACTOR_FILES} files per factor, pruned by non-zero counts before any product is built.
	 */
	static Optional<KronHit> recoverKronecker(NonCubicBilinearAlgorithm target, List<Meta> outerFiles,
			List<Meta> innerFiles, LineageReplayer replayer) {
		String targetHash = SchemeIO.contentHash(target);
		long[] tn = { nnz(target.u()), nnz(target.v()), nnz(target.w()) };
		List<String> exactSet = null, signSet = null;
		record Oriented(Meta meta, NonCubicBilinearAlgorithm alg, long[] nnz) {}
		List<List<Oriented>> sides = new ArrayList<>();
		for (List<Meta> files : List.of(outerFiles, innerFiles)) {
			List<Oriented> side = new ArrayList<>();
			for (Meta f : files) {
				NonCubicBilinearAlgorithm base;
				try {
					base = SchemeIO.read(f.file().toFile());
				} catch (Exception | OutOfMemoryError e) {
					continue; // an unreadable factor is no candidate (a pin whose bytes are not cached, …)
				}
				java.util.Set<String> seen = new java.util.HashSet<>();
				for (int o = 0; o < 6; o++) {
					NonCubicBilinearAlgorithm a = base.applyOrientation(o);
					if (!seen.add(a.n + "x" + a.m + "x" + a.p + ":" + SchemeIO.contentHash(a))) continue;
					side.add(new Oriented(f, a, new long[] { nnz(a.u()), nnz(a.v()), nnz(a.w()) }));
				}
			}
			sides.add(side);
		}
		KronHit best = null;
		for (Oriented a : sides.get(0)) {
			for (Oriented b : sides.get(1)) {
				for (int ord = 0; ord < 2; ord++) {
					Oriented o = ord == 0 ? a : b, i = ord == 0 ? b : a;
					if (o.alg().n * i.alg().n != target.n || o.alg().m * i.alg().m != target.m
							|| o.alg().p * i.alg().p != target.p || o.alg().r * i.alg().r != target.r) {
						continue;
					}
					if (o.nnz()[0] * i.nnz()[0] != tn[0] || o.nnz()[1] * i.nnz()[1] != tn[1]
							|| o.nnz()[2] * i.nnz()[2] != tn[2]) {
						continue;
					}
					NonCubicBilinearAlgorithm k = Compose.kroneckerGeneral(o.alg(), i.alg());
					String match;
					if (SchemeIO.contentHash(k).equals(targetHash)) {
						match = "content-hash";
					} else {
						if (exactSet == null) exactSet = termSet(target, false);
						if (termSet(k, false).equals(exactSet)) {
							match = "rank-one-terms";
						} else {
							if (signSet == null) signSet = termSet(target, true);
							if (!termSet(k, true).equals(signSet)) continue;
							match = "rank-one-terms-up-to-sign";
						}
					}
					Lineage.Node node;
					try {
						node = new Lineage.KronProduct(ExactLeafRef.of(o.meta().file(), o.alg(), replayer),
								ExactLeafRef.of(i.meta().file(), i.alg(), replayer));
					} catch (RuntimeException e) {
						continue; // a factor without an exact durable ref is no lineage
					}
					// The written lineage must replay to what was compared — through the replayer, not Compose.
					NonCubicBilinearAlgorithm replayed = replayer.replay(node);
					if (!SchemeIO.contentHash(replayed).equals(SchemeIO.contentHash(k))) continue;
					KronHit hit = new KronHit(node, match, o.meta(), i.meta(),
							"KronProduct(" + o.meta().file().getFileName() + ", " + i.meta().file().getFileName() + ")");
					if (match.equals("content-hash")) return Optional.of(hit);
					if (best == null || rankMatch(match) < rankMatch(best.match())) best = hit;
				}
			}
		}
		return Optional.ofNullable(best);
	}

	private static int rankMatch(String m) {
		return switch (m) {
		case "content-hash" -> 0;
		case "rank-one-terms" -> 1;
		default -> 2;
		};
	}

	// ── the decision ────────────────────────────────────────────────────────────────────────────

	/** Catalog files at {@code term}'s format (any orientation), rank ≤ the term's, valid over {@code field}. */
	static List<Meta> holders(Map<String, List<Meta>> bySorted, Term term, String field) {
		int[] s = term.sortedShape();
		return bySorted.getOrDefault(s[0] + "x" + s[1] + "x" + s[2], List.of()).stream()
				.filter(x -> x.rank() <= term.rank() && !x.commutative() && x.fields().contains(field))
				.collect(Collectors.toList());
	}

	static boolean naive(Term t) {
		return t.rank() == t.n() * t.m() * t.p();
	}

	/** Earliest year named in a source label, 9999 when none. */
	static int year(String source) {
		Matcher m = YEAR.matcher(source == null ? "" : source);
		int y = 9999;
		while (m.find()) y = Math.min(y, Integer.parseInt(m.group()));
		return y;
	}

	/** Where the factor's own rank comes from: FMM's citation when FMM holds that rank, else our files' sources. */
	static String factorOrigin(Term t, Map<String, FmmRow> digest, List<Meta> holders) {
		if (naive(t)) return "naive (rank n·m·p)";
		int[] s = t.sortedShape();
		FmmRow r = digest.get(s[0] + "x" + s[1] + "x" + s[2]);
		if (r != null && r.rank() == t.rank() && !r.description().isBlank()) {
			return r.description().replaceAll("\\s*\\[[^\\]]*\\]", "").trim() + " (FMM-Lille)";
		}
		return holders.stream().filter(h -> h.rank() == t.rank()).map(Meta::source).filter(x -> !x.isBlank())
				.min(Comparator.comparingInt(StampImportRankAttribution::year).thenComparing(Comparator.naturalOrder()))
				.orElse("catalog");
	}

	/** Pick the representative file for a factor: rank-exact first, explicit before stub, oldest source label. */
	static Optional<Meta> representative(List<Meta> holders, Term t) {
		return holders.stream()
				.sorted(Comparator.comparingInt((Meta h) -> h.rank() == t.rank() ? 0 : 1)
						.thenComparingInt(h -> year(h.source())).thenComparing(h -> h.file().toString()))
				.findFirst();
	}

	static String kindLabel(Kind k) {
		return switch (k) {
		case KRONECKER -> "kronecker";
		case DECOMPOSITION -> "decomposition";
		case SERENDIPITOUS -> "serendipitous";
		default -> "other";
		};
	}

	static String sentence(Kind k, String construction, String field) {
		String what = switch (k) {
		case KRONECKER -> "Kronecker product " + construction;
		case DECOMPOSITION -> "decomposition " + construction;
		case SERENDIPITOUS -> "serendipitous tensor product " + construction;
		default -> "construction " + construction;
		};
		return "Rank obtained by the " + what + " (construction stated by FMM-Lille; every factor held here over "
				+ field + ") — not a discovery of this file's publisher.";
	}

	/** A file that names our own derivation at the same shape, rank ≤, over the field, not standing on the import. */
	static String catalogDerivable(Meta imp, String field, Map<String, List<Meta>> bySorted, Path root) {
		String h7 = imp.hash7();
		return bySorted.getOrDefault(imp.sortedKey(), List.of()).stream()
				.filter(d -> !isImport(root, d.file()) && d.hasLineage() && d.rank() <= imp.rank() && !d.commutative()
						&& d.fields().contains(field))
				.filter(d -> h7 == null || d.lineage() == null || !d.lineage().toString().contains(h7))
				.min(Comparator.comparingInt(Meta::rank).thenComparing(d -> d.file().toString()))
				.map(d -> root.relativize(d.file()) + " (r" + d.rank() + ")").orElse("");
	}

	// ── driver ──────────────────────────────────────────────────────────────────────────────────

	public static void main(String[] args) throws Exception {
		List<String> argv = List.of(args);
		boolean execute = argv.contains("--execute");
		boolean offline = argv.contains("--offline");
		boolean noLineage = argv.contains("--no-lineage");
		Path root = Path.of(arg(argv, "--schemes-root", "src/main/resources/catalog/schemes"));
		Path report = Path.of(arg(argv, "--report", "target/import-rank-attribution.tsv"));
		Path changedList = Path.of(arg(argv, "--changed-list", "target/import-rank-attribution.changed"));
		Pages pages = new Pages(Path.of(arg(argv, "--pages", "target/fmm-pages")), offline);
		Map<String, FmmRow> digest = loadDigest(Path.of("references/catalogs/fmm-lille-catalog.json"));
		String today = LocalDate.now(ZoneOffset.UTC).toString();

		log.info("StampImportRankAttribution ({}): indexing {}", execute ? "EXECUTE" : "dry run", root);
		List<Meta> all = index(root);
		Map<String, List<Meta>> bySorted = all.stream().collect(Collectors.groupingBy(Meta::sortedKey));
		List<Meta> imports = all.stream().filter(m -> isImport(root, m.file()) && !m.commutative())
				.sorted(Comparator.comparing(m -> m.file().toString())).collect(Collectors.toList());
		log.info("{} scheme files, {} imports under known/", all.size(), imports.size());

		FieldAwareLookup lookup = new FieldAwareLookup("Q", root);
		LineageReplayer replayer = LineageReplayer.withDefaultPool(lookup);
		List<Row> rows = new ArrayList<>();
		List<String> changed = new ArrayList<>();
		long t0 = System.nanoTime();
		// Weighted ETA: the late (large) formats cost more; weight by rank.
		long totalW = imports.stream().mapToLong(Meta::rank).sum(), doneW = 0;
		int i = 0;
		for (Meta imp : imports) {
			i++;
			doneW += imp.rank();
			Row row = decide(imp, root, digest, pages, bySorted, replayer, noLineage, execute, today, changed);
			rows.add(row);
			if (row.status() == Status.STAMPED) {
				log.info("{} {} — {} {}{}", execute ? "STAMPED" : "would stamp", root.relativize(imp.file()), row.kind(),
						row.construction(), row.lineageMatch().isEmpty() ? "" : " [lineage: " + row.lineageMatch() + "]");
			}
			if (i % 250 == 0 || i == imports.size()) {
				long el = (System.nanoTime() - t0) / 1_000_000L;
				long eta = doneW == 0 ? 0 : (long) (el * (double) (totalW - doneW) / doneW / 1000);
				log.info("[progress] {}/{} imports, {}ms elapsed, ~{}s remaining", i, imports.size(), el, eta);
			}
		}
		writeReport(report, root, rows);
		Files.createDirectories(changedList.toAbsolutePath().getParent());
		Files.write(changedList, changed);
		Map<String, Long> byStatus = rows.stream().collect(Collectors.groupingBy(
				r -> r.status() + (r.kind().isEmpty() ? "" : "/" + r.kind()), TreeMap::new, Collectors.counting()));
		log.info("=== {} — report {} ===", execute ? "EXECUTE" : "dry run", report);
		byStatus.forEach((k, v) -> log.info("  {} = {}", k, v));
		Map<String, Long> lineages = rows.stream().filter(r -> !r.lineageMatch().isEmpty())
				.collect(Collectors.groupingBy(Row::lineageMatch, TreeMap::new, Collectors.counting()));
		log.info("lineages recovered: {}", lineages);
		log.info("{} files {}; list in {}", changed.size(), execute ? "written" : "would be written", changedList);
	}

	static Row decide(Meta imp, Path root, Map<String, FmmRow> digest, Pages pages, Map<String, List<Meta>> bySorted,
			LineageReplayer replayer, boolean noLineage, boolean execute, String today, List<String> changed)
			throws IOException {
		String field = narrowField(imp.fields());
		if (field == null) return new Row(imp, Status.NOT_APPLICABLE, "", "", "no fields[]", "", "");
		String derivable = catalogDerivable(imp, field, bySorted, root);
		FmmRow fmm = digest.get(imp.sortedKey());
		if (fmm == null) return new Row(imp, Status.NO_FMM_FORMAT, "", "", "", "", derivable);
		if (fmm.rank() != imp.rank()) {
			return new Row(imp, Status.FMM_RANK_DIFFERS, "", "", "FMM-Lille r" + fmm.rank(), "", derivable);
		}
		if (!fmm.references().isEmpty()) {
			return new Row(imp, Status.FMM_REFERENCE, "", "", fmm.description(), "", derivable);
		}
		Optional<String> html = pages.get(imp.sortedKey());
		if (html.isEmpty()) return new Row(imp, Status.PAGE_MISSING, "", "", "", "", derivable);
		FmmPageConstruction.Parsed page = FmmPageConstruction.parse(html.get());
		if (page.subject() == null || page.subject().rank() != imp.rank()) {
			return new Row(imp, Status.PAGE_RANK_DIFFERS, "", "", String.valueOf(page.subject()), "", derivable);
		}
		if (page.kind() == Kind.REFERENCE) {
			return new Row(imp, Status.FMM_REFERENCE, "", "", page.sentence(), "", derivable);
		}
		if (!page.kind().isConstruction()) {
			return new Row(imp, Status.PAGE_UNKNOWN, "", "", page.sentence(), "", derivable);
		}
		String kind = kindLabel(page.kind());
		// Field discipline: every factor over the import's narrowest field.
		List<String> missing = new ArrayList<>();
		Map<Term, List<Meta>> factorHolders = new LinkedHashMap<>();
		for (Term t : page.terms()) {
			List<Meta> h = holders(bySorted, t, field);
			factorHolders.put(t, h);
			if (h.isEmpty() && !naive(t)) missing.add(t.label());
		}
		if (!missing.isEmpty()) {
			return new Row(imp, Status.FIELD_UNCONFIRMED, kind, page.expression(),
					"no catalog scheme over " + field + " at " + String.join(", ", missing), "", derivable);
		}
		JsonNode root0 = SchemeIO.parseJson(imp.file().toFile());
		JsonNode disc = root0.get("discovery");
		if (disc != null && disc.isBoolean() && disc.asBoolean()) {
			return new Row(imp, Status.CONFLICT_DISCOVERY_TRUE, kind, page.expression(), "discovery:true on file", "",
					derivable);
		}
		JsonNode afr = root0.get("attribution_for_rank");
		JsonNode existing = root0.get("rank_construction");
		if (existing != null && existing.path("construction").asString("").equals(page.expression())) {
			return new Row(imp, Status.ALREADY, kind, page.expression(), "", existing.path("lineage_match").asString(""),
					derivable);
		}
		if (afr != null && !afr.isNull() && !afr.asString("").isBlank()) {
			return new Row(imp, Status.CONFLICT_ATTRIBUTION, kind, page.expression(),
					"existing attribution_for_rank: " + afr.asString(""), "", derivable);
		}

		// Exact lineage, Kronecker only, bounded.
		KronHit hit = null;
		if (!noLineage && page.kind() == Kind.KRONECKER && page.terms().size() == 2) {
			Term a = page.terms().get(0), b = page.terms().get(1);
			try {
				NonCubicBilinearAlgorithm target = SchemeIO.read(imp.file().toFile());
				hit = recoverKronecker(target, factorFiles(bySorted, a, root), factorFiles(bySorted, b, root), replayer)
						.orElse(null);
			} catch (Exception | OutOfMemoryError e) {
				log.warn("{}: Kronecker search failed: {}", imp.file().getFileName(), e.toString());
			}
		}

		ObjectNode rc = MAPPER.createObjectNode();
		rc.put("kind", kind);
		rc.put("construction", page.expression());
		ArrayNode factors = rc.putArray("factors");
		for (Map.Entry<Term, List<Meta>> e : factorHolders.entrySet()) {
			Term t = e.getKey();
			ObjectNode f = factors.addObject();
			f.put("format", t.label());
			Meta rep = null;
			if (hit != null && page.terms().size() == 2) {
				int[] s = t.sortedShape();
				for (Meta m : List.of(hit.outer(), hit.inner())) {
					if (Arrays.equals(m.sorted(), s) && m.rank() == t.rank()) rep = m;
				}
			}
			if (rep == null) rep = representative(e.getValue(), t).orElse(null);
			if (rep != null) f.put("catalog", rep.ref());
			else f.put("catalog", "naive");
			f.put("origin", factorOrigin(t, digest, e.getValue()));
		}
		rc.put("field", field);
		rc.put("evidence", FMM_BASE + imp.sortedKey() + ".html (read " + today + ")");
		if (hit != null) {
			rc.set("lineage", MAPPER.readTree(shortRefs(Lineage.toJson(hit.lineage()))));
			rc.put("lineage_match", hit.match());
		}
		rc.put("stamped_by", "StampImportRankAttribution " + today);

		if (execute) {
			ObjectNode out = (ObjectNode) root0;
			out.put("discovery", false);
			out.put("attribution_for_rank", sentence(page.kind(), page.expression(), field));
			out.set("rank_construction", rc);
			Path tmp = imp.file().resolveSibling(imp.file().getFileName() + ".rankattr.tmp");
			Files.writeString(tmp, MatrixJsonFormatter.format(out));
			// The content (and the stub's pin) is untouched: the file must read back to the same scheme.
			String before = imp.hash();
			JsonNode back = SchemeIO.parseJson(tmp.toFile());
			String after = SchemeIO.readHash(back);
			if (before != null && after != null && !after.equals(SchemeIO.readHash(root0))) {
				Files.deleteIfExists(tmp);
				throw new IOException(imp.file() + ": hash changed on rewrite");
			}
			Files.move(tmp, imp.file(), java.nio.file.StandardCopyOption.REPLACE_EXISTING,
					java.nio.file.StandardCopyOption.ATOMIC_MOVE);
		}
		changed.add(root.relativize(imp.file()).toString());
		return new Row(imp, Status.STAMPED, kind, page.expression(),
				rc.path("factors").toString(), hit == null ? "" : hit.match(), derivable);
	}

	private static final Pattern FULL_REF = Pattern.compile("\"(\\d+x\\d+x\\d+)@([0-9a-f]{7})[0-9a-f]+\"");

	/** Pinned leaves as {@code shape@hash7}, the catalog's ref convention ({@link ExactLeafRef} writes the full hash). */
	static String shortRefs(String lineageJson) {
		return FULL_REF.matcher(lineageJson).replaceAll("\"$1@$2\"");
	}

	/** Candidate files for an exact factor: the format at exactly that rank, any field, capped. */
	static List<Meta> factorFiles(Map<String, List<Meta>> bySorted, Term t, Path root) {
		int[] s = t.sortedShape();
		return bySorted.getOrDefault(s[0] + "x" + s[1] + "x" + s[2], List.of()).stream()
				.filter(m -> m.rank() == t.rank() && !m.commutative() && m.hash() != null)
				.sorted(Comparator.comparingInt((Meta m) -> m.hasLineage() && !isPinOrAtom(m) ? 1 : 0)
						.thenComparing(m -> m.file().toString()))
				.limit(MAX_FACTOR_FILES).collect(Collectors.toList());
	}

	private static boolean isPinOrAtom(Meta m) {
		return m.lineage() != null && "Atom".equals(m.lineage().path("op").asString(""));
	}

	static void writeReport(Path report, Path root, List<Row> rows) throws IOException {
		Files.createDirectories(report.toAbsolutePath().getParent());
		StringBuilder sb = new StringBuilder(
				"status\tkind\tfile\tshape\trank\tfields\tsource\tconstruction\tlineage_match\tcatalog_derivable\tdetail\n");
		for (Row r : rows) {
			sb.append(r.status()).append('\t').append(r.kind()).append('\t').append(root.relativize(r.imp().file()))
					.append('\t').append(r.imp().n()).append('x').append(r.imp().m()).append('x').append(r.imp().p())
					.append('\t').append(r.imp().rank()).append('\t').append(String.join(",", r.imp().fields()))
					.append('\t').append(r.imp().source()).append('\t').append(r.construction()).append('\t')
					.append(r.lineageMatch()).append('\t').append(r.catalogDerivable()).append('\t')
					.append(r.detail().replace('\t', ' ').replace('\n', ' ')).append('\n');
		}
		Files.writeString(report, sb);
	}

	private static String arg(List<String> argv, String name, String dflt) {
		return argv.stream().filter(a -> a.startsWith(name + "=")).map(a -> a.substring(name.length() + 1)).findFirst()
				.orElse(dflt);
	}

	/** For tests: the file {@code f}'s metadata. */
	static Meta metaOf(File f) throws IOException {
		return meta(f.toPath(), SchemeIO.parseJson(f));
	}
}
