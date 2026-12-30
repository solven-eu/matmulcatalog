package eu.solven.matmul.docs.migrate;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Collections;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;
import java.util.concurrent.ConcurrentHashMap;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.concurrent.atomic.AtomicLong;
import java.util.stream.Collectors;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.MatrixJsonFormatter;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.search.LineageReplayer;
import tools.jackson.databind.JsonNode;
import tools.jackson.databind.json.JsonMapper;
import tools.jackson.databind.node.ObjectNode;

/**
 * Turn every <em>derived</em> explicit scheme file (matrices AND a lineage) whose lineage replays to exactly
 * its own content into a lineage-only stub (user decision, 2026-12-25: "we should not store explicit scheme
 * even on small matrix if there is a lineage"; matrices are a cache any procedure rebuilds on demand —
 * {@code FieldAwareLookup} serves derived stubs up to {@code stubReplayCap()} through {@code ReplayCache}).
 *
 * <p>Scope: files under {@code schemes/derived/} only. An import ({@code known/}, {@code curated/}: someone
 * else's scheme, carrying a {@code source}) is never derived, whatever its lineage says; the
 * {@code constructed/} files with a lineage are Rosowski's non-bilinear schemes (no bilinear replay).</p>
 *
 * <p>Classes per file (replay under a {@code Q} lookup, oriented to the file's shape): {@code SAME} (content
 * hash equal: convertible), {@code SAME_RANK}, {@code BETTER}, {@code WORSE} (other content), {@code FAILS}
 * (does not replay). Only {@code SAME} is converted.</p>
 *
 * <p>The conversion is a JSON edit, not {@link SchemeIO#writeStub}: {@code writeStub} rebuilds the file from
 * {@code (n, m, hash, fields, contribution)} and re-serialises the lineage, which would drop every other key
 * ({@code fields_not}, {@code zt}, {@code additions}, {@code verified}, {@code buds}, {@code projection_margin},
 * {@code slp}, …) and the lineage's shared-node definitions. Here only the matrix keys ({@code u v w},
 * {@code u_sparse v_sparse w_sparse}) are dropped; {@code hash} (the full content hash, which pinned refs and
 * the replay cache key on) is inserted after {@code m}, {@code contribution.found} (when absent: the date the
 * file first appeared in the schemes repository, {@code --found-dates=}) and {@code scheme_type: stub} after
 * {@code fields_not}. Same path, same content hash: the filename's hash7 stays true. Each written stub is
 * replayed back from disk ({@link LineageReplayer#replayFromFile}) and restored byte-for-byte if it does not
 * reproduce the hash (a cycle that only appears once the file stops being a leaf, e.g. a lineage that pins
 * the file's own hash).</p>
 *
 * <p>Run with the disk replay cache off ({@code -Dmatmul.replay.cache=}), so the post-write check is a real
 * replay.</p>
 *
 * <pre>MAVEN_OPTS="-Xmx8g -Dmatmul.replay.cache= -XX:+HeapDumpOnOutOfMemoryError -XX:HeapDumpPath=target/oom-dumps/" \
 *   mvn -q -ntp exec:java -Dexec.mainClass=eu.solven.matmul.docs.migrate.StubExplicitLineages \
 *   -Dexec.args="--report=target/stub-explicit.tsv [--found-dates=dates.tsv] [--files=list] [--execute]
 *                [--verify-stubs=list]"</pre>
 *
 * {@code --retire-lineage=<report.tsv> [--skip=<list>] [--execute]}: for every {@code SAME_RANK} / {@code BETTER} /
 * {@code WORSE} row of a classification report, the matrices stay (they are the only record of that scheme) and
 * the lineage, which no longer rebuilds them, is replaced by the marker {@code lineage_unreproducible}
 * ({@link #retireLineage}): a lineage that does not reproduce the file is a false provenance claim, and a
 * consumer replaying lineages instead of matrices would build another scheme.
 *
 * <p>{@code --rebuild-unreproducible [--files=list] [--execute]}: the way back. For every file carrying
 * {@code lineage_unreproducible} (default: all under {@code derived/}), look for a lineage that rebuilds its EXACT
 * matrices (content hash), with {@link RestoreStubHashes}'s candidates: every earlier lineage of the file in the
 * schemes repository's history, each with its legacy filename stems pinned to their own hash7, then same-rank
 * leaf substitutions (single and joint) and one-level-down substitutions; a candidate whose provenance leads back
 * to the file is refused ({@link FreezeLineageLeaves#loopBackTo}). A hit puts the lineage back in place of the
 * marker ({@link #restoreLineage}); the matrices stay, so the usual pipeline takes over:
 * {@code FreezeLineageLeaves} (pins what still moves, hash-checked against the matrices), then this class's
 * classification, which converts the now-{@code SAME} file to a stub (same path, same hash).</p>
 *
 * <p>{@code --verify-stubs=<list>}: no classification; replay each listed stub from disk and compare with its
 * stamped hash (OK / MISMATCH / FAILS), e.g. on the converted files in a fresh JVM.
 */
public final class StubExplicitLineages {
	private static final org.slf4j.Logger LOG = org.slf4j.LoggerFactory.getLogger(StubExplicitLineages.class);
	private static final JsonMapper MAPPER = JsonMapper.builder().build();

	/** Matrix keys of the bilinear encodings an explicit derived file uses. */
	static final Set<String> MATRIX_KEYS = Set.of("u", "v", "w", "u_sparse", "v_sparse", "w_sparse");

	private StubExplicitLineages() {}

	public static void main(String[] args) throws Exception {
		boolean execute = List.of(args).contains("--execute");
		Path root = Path.of("src/main/resources/catalog/schemes");
		Path report = Path.of("target/stub-explicit.tsv");
		Path fileList = null, dates = null, verify = null, retire = null, skip = null;
		for (String a : args) {
			if (a.startsWith("--report=")) report = Path.of(a.substring(9));
			if (a.startsWith("--schemes-root=")) root = Path.of(a.substring(15));
			if (a.startsWith("--files=")) fileList = Path.of(a.substring(8));
			if (a.startsWith("--found-dates=")) dates = Path.of(a.substring(14));
			if (a.startsWith("--verify-stubs=")) verify = Path.of(a.substring(15));
			if (a.startsWith("--retire-lineage=")) retire = Path.of(a.substring(17));
			if (a.startsWith("--skip=")) skip = Path.of(a.substring(7));
		}
		if (List.of(args).contains("--rebuild-unreproducible")) {
			rebuildUnreproducible(root, fileList != null ? readList(fileList) : unreproducible(root), report, execute);
			return;
		}
		if (retire != null) {
			retireLineages(root, retire, skip == null ? Set.of() : Set.copyOf(readList(skip)), execute);
			return;
		}
		Replayers replayers = new Replayers(root);
		if (verify != null) {
			verifyStubs(readList(verify), replayers, report);
			return;
		}
		List<Path> files = fileList != null ? readList(fileList) : candidates(root);
		Map<String, String> found = dates == null ? Map.of() : readDates(dates);
		LOG.info("StubExplicitLineages: {} explicit derived files with a lineage ({})", files.size(),
				execute ? "EXECUTE" : "dry run");

		Map<Path, Long> weight = new ConcurrentHashMap<>();
		for (Path f : files) weight.put(f, Files.size(f));
		long totalW = weight.values().stream().mapToLong(Long::longValue).sum();
		Map<Path, Row> rows = new ConcurrentHashMap<>();
		Map<String, AtomicInteger> counts = new ConcurrentHashMap<>();
		AtomicInteger done = new AtomicInteger();
		AtomicLong doneW = new AtomicLong();
		long t0 = System.nanoTime();
		files.parallelStream().forEach(f -> {
			Row r = classify(f, replayers);
			rows.put(f, r);
			counts.computeIfAbsent(r.cls, k -> new AtomicInteger()).incrementAndGet();
			int d = done.incrementAndGet();
			long dw = doneW.addAndGet(weight.get(f));
			if (d % 50 == 0) {
				long ms = (System.nanoTime() - t0) / 1_000_000;
				LOG.info("[progress] classify {}/{} {} | {} ms, ~{} s remaining (byte-weighted)", d, files.size(),
						new TreeMap<>(counts), ms, (long) ((double) ms / dw * (totalW - dw) / 1000));
			}
		});
		LOG.info("classified: {}", new TreeMap<>(counts));

		if (execute) {
			// Write every SAME file first (the replays above all ran on the explicit catalog), then replay each
			// written stub back from disk: a file whose lineage only reproduced it because it was itself a leaf
			// (its own hash pinned, a cycle through it) fails there and is restored.
			List<Path> same = rows.entrySet().stream().filter(e -> "SAME".equals(e.getValue().cls))
					.map(Map.Entry::getKey).sorted().collect(Collectors.toList());
			Map<Path, byte[]> originals = new HashMap<>();
			for (Path f : same) {
				originals.put(f, Files.readAllBytes(f));
				Files.writeString(f, toStub(f, found));
				FieldAwareLookup.onSchemeWritten(f.toFile());
			}
			LOG.info("wrote {} stubs; replaying each back from disk", same.size());
			// Re-check with a fresh lookup and replayer (their caches saw the explicit files).
			FieldAwareLookup.invalidateCache();
			Replayers replayers2 = new Replayers(root);
			AtomicInteger checked = new AtomicInteger();
			List<Path> failed = Collections.synchronizedList(new ArrayList<>());
			same.parallelStream().forEach(f -> {
				String why = checkStub(f, replayers2);
				if (why != null) {
					failed.add(f);
					rows.get(f).cls = "SAME_BUT_STUB_FAILS";
					rows.get(f).note = why;
				} else {
					rows.get(f).cls = "CONVERTED";
				}
				int c = checked.incrementAndGet();
				if (c % 100 == 0) LOG.info("[progress] verify {}/{} ({} failed)", c, same.size(), failed.size());
			});
			for (Path f : failed) {
				Files.write(f, originals.get(f));
				FieldAwareLookup.onSchemeWritten(f.toFile());
			}
			LOG.info("converted {}, restored {} (stub replay did not reproduce the file)", same.size() - failed.size(),
					failed.size());
		}

		List<String> out = new ArrayList<>();
		out.add("class\tfile\tshape\tstored_r\treplay_r\tstored_hash7\treplay_hash7\tfields\tbytes\tnote");
		Path rootF = root;
		rows.entrySet().stream().sorted(Map.Entry.comparingByKey()).forEach(e -> out.add(e.getValue().tsv(
				rootF.relativize(e.getKey()).toString(), weight.get(e.getKey()))));
		Files.createDirectories(report.toAbsolutePath().getParent());
		Files.write(report, out);
		Map<String, Integer> fin = new TreeMap<>();
		rows.values().forEach(r -> fin.merge(r.cls, 1, Integer::sum));
		LOG.info("=== StubExplicitLineages done: {} → {} ===", fin, report);
	}

	/**
	 * One replayer per lookup field, picked from a file's {@code fields[]} the way the lookup indexes it (the
	 * strictest characteristic-0 tag, else the prime field): the replayer of the lookup that serves the stub.
	 */
	static final class Replayers {
		final Map<String, LineageReplayer> byField = new ConcurrentHashMap<>();
		final Path root;

		Replayers(Path root) {
			this.root = root;
		}

		LineageReplayer forFields(List<String> fields) {
			String f = fields.contains("Z") || fields.contains("Q") ? "Q"
					: fields.contains("R") ? "R" : fields.contains("C") ? "C"
							: fields.contains("F2") ? "F2" : fields.contains("F3") ? "F3" : "Q";
			return byField.computeIfAbsent(f,
					k -> LineageReplayer.withDefaultPool(new FieldAwareLookup(k, root)));
		}
	}

	/** One file's classification. */
	static final class Row {
		String cls;
		String shape = "", storedR = "", replayR = "", storedH = "", replayH = "", fields = "", note = "";

		String tsv(String rel, long bytes) {
			return String.join("\t", cls, rel, shape, storedR, replayR, storedH, replayH, fields, "" + bytes,
					note.replace('\t', ' ').replace('\n', ' '));
		}
	}

	static List<Path> candidates(Path root) throws Exception {
		List<Path> out = new ArrayList<>();
		try (var s = Files.walk(root.resolve("derived"))) {
			for (Path p : s.filter(p -> p.toString().endsWith(".json")).sorted().collect(Collectors.toList())) {
				if (isExplicitWithLineage(SchemeIO.parseJson(p.toFile()))) out.add(p);
			}
		}
		return out;
	}

	/** Matrices on disk (not a stub, not non-bilinear) AND a lineage. */
	public static boolean isExplicitWithLineage(JsonNode r) {
		if (SchemeIO.isStub(r) || SchemeIO.isNonBilinear(r)) return false;
		JsonNode l = r.get("lineage");
		if (l == null || l.isNull()) return false;
		for (String k : MATRIX_KEYS) if (r.has(k)) return true;
		return false;
	}

	static Row classify(Path f, Replayers replayers) {
		Row row = new Row();
		try {
			JsonNode json = SchemeIO.parseJson(f.toFile());
			NonCubicBilinearAlgorithm own = SchemeIO.read(json);
			String ownHash = SchemeIO.contentHash(own);
			row.shape = own.n + "x" + own.m + "x" + own.p;
			row.storedR = "" + own.r;
			row.storedH = ownHash.substring(0, 7);
			row.fields = String.join(",", SchemeIO.fieldTags(json));
			String stamped = SchemeIO.readHash(json);
			if (stamped != null && stamped.length() == 64 && !stamped.equals(ownHash)) {
				row.cls = "STAMP_MISMATCH";
				row.note = "stamped hash " + stamped.substring(0, 7) + " is not the matrices' hash";
				return row;
			}
			Lineage.Node lin = SchemeIO.readLineage(json).orElseThrow();
			LineageReplayer replayer = replayers.forFields(SchemeIO.fieldTags(json));
			NonCubicBilinearAlgorithm rep;
			try {
				rep = replayer.replay(lin);
			} catch (RuntimeException | StackOverflowError e) {
				row.cls = "FAILS";
				row.note = e.toString();
				return row;
			}
			if (rep.n != own.n || rep.m != own.m || rep.p != own.p) {
				rep = rep.orientAs(own.n, own.m, own.p).orElse(rep);
			}
			String repHash = SchemeIO.contentHash(rep);
			row.replayR = "" + rep.r;
			row.replayH = repHash.substring(0, 7);
			if (repHash.equals(ownHash)) row.cls = "SAME";
			else if (rep.r == own.r) row.cls = "SAME_RANK";
			else if (rep.r < own.r) row.cls = "BETTER";
			else row.cls = "WORSE";
			if (!"SAME".equals(row.cls)) {
				row.note = "replay valid over " + String.join(",", NarrowFields.verifyFields(rep));
			}
		} catch (Exception | StackOverflowError e) {
			row.cls = "FAILS";
			row.note = e.toString();
		}
		return row;
	}

	/** The stub JSON for an explicit file: every key but the matrices, plus hash / contribution / scheme_type. */
	static String toStub(Path f, Map<String, String> found) throws Exception {
		JsonNode json = SchemeIO.parseJson(f.toFile());
		eu.solven.matmul.NonCubicBilinearAlgorithm alg = SchemeIO.read(json);
		String hash = SchemeIO.contentHash(alg);
		// Last moment the matrices are on disk: stamp every field they prove before dropping them.
		eu.solven.matmul.catalog.ProvenFields.apply((ObjectNode) json, alg, f.getFileName().toString());
		return MatrixJsonFormatter.format(stubOf((ObjectNode) json, hash, found.get(f.getFileName().toString())));
	}

	/**
	 * {@code json} without its matrices: {@code hash} after {@code m}; {@code contribution.found} (when absent and
	 * {@code foundDate} is given) and {@code scheme_type: stub} after {@code fields_not} (else {@code fields},
	 * else at the end). Key order otherwise kept.
	 */
	static ObjectNode stubOf(ObjectNode json, String hash, String foundDate) {
		ObjectNode out = MAPPER.createObjectNode();
		boolean hasContribution = json.has("contribution");
		String anchor = json.has("fields_not") ? "fields_not" : json.has("fields") ? "fields" : null;
		for (var e : json.properties()) {
			String k = e.getKey();
			if (MATRIX_KEYS.contains(k) || "hash".equals(k) || "scheme_type".equals(k)) continue;
			out.set(k, e.getValue());
			if ("m".equals(k)) out.put("hash", hash);
			if (k.equals(anchor)) addStubKeys(out, hasContribution, foundDate);
		}
		if (!out.has("hash")) out.put("hash", hash);
		if (anchor == null) addStubKeys(out, hasContribution, foundDate);
		return out;
	}

	private static void addStubKeys(ObjectNode out, boolean hasContribution, String foundDate) {
		if (!hasContribution && foundDate != null) out.putObject("contribution").put("found", foundDate);
		out.put("scheme_type", "stub");
	}

	/** Null when the stub at {@code f} replays to its stamped hash, else why not. */
	static String checkStub(Path f, Replayers replayers) {
		try {
			JsonNode json = SchemeIO.parseJson(f.toFile());
			LineageReplayer replayer = replayers.forFields(SchemeIO.fieldTags(json));
			String stamped = SchemeIO.readHash(json);
			NonCubicBilinearAlgorithm rep = replayer.replayFromFile(f.toFile());
			String got = SchemeIO.contentHash(rep);
			if (got.equals(stamped)) return null;
			return "stub replays to " + got.substring(0, 7) + " r" + rep.r + ", stamped "
					+ (stamped == null ? "none" : stamped.substring(0, Math.min(7, stamped.length())));
		} catch (Exception | StackOverflowError e) {
			return "stub replay fails: " + e;
		}
	}

	static void verifyStubs(List<Path> files, Replayers replayer, Path report) throws Exception {
		Map<String, AtomicInteger> counts = new ConcurrentHashMap<>();
		List<String> out = Collections.synchronizedList(new ArrayList<>());
		AtomicInteger done = new AtomicInteger();
		files.parallelStream().forEach(f -> {
			String why = checkStub(f, replayer);
			String cls = why == null ? "OK" : why.startsWith("stub replay fails") ? "FAILS" : "MISMATCH";
			counts.computeIfAbsent(cls, k -> new AtomicInteger()).incrementAndGet();
			out.add(cls + "\t" + f + "\t" + (why == null ? "" : why.replace('\t', ' ').replace('\n', ' ')));
			int d = done.incrementAndGet();
			if (d % 100 == 0) LOG.info("[progress] verify {}/{} {}", d, files.size(), new TreeMap<>(counts));
		});
		List<String> sorted = new ArrayList<>(out);
		Collections.sort(sorted);
		Files.createDirectories(report.toAbsolutePath().getParent());
		Files.write(report, sorted);
		LOG.info("=== verify-stubs: {} → {} ===", new TreeMap<>(counts), report);
	}

	/** The text of the marker that replaces a lineage that no longer rebuilds its file's matrices. */
	static final String RETIRED_REASON = "the recorded lineage no longer rebuilds these matrices (its moving leaves"
			+ " now resolve to other schemes); the matrices are kept as the only record of this scheme, the lineage"
			+ " is kept as text for history only and is not a recipe";

	static void retireLineages(Path root, Path report, Set<Path> skip, boolean execute) throws Exception {
		Set<String> classes = Set.of("SAME_RANK", "BETTER", "WORSE");
		Set<String> skipNames = skip.stream().map(p -> p.getFileName().toString()).collect(Collectors.toSet());
		int n = 0;
		for (String l : Files.readAllLines(report)) {
			String[] c = l.split("\t", -1);
			if (c.length < 7 || !classes.contains(c[0])) continue;
			Path f = root.resolve(c[1]);
			if (skipNames.contains(f.getFileName().toString())) continue;
			JsonNode json = SchemeIO.parseJson(f.toFile());
			if (!isExplicitWithLineage(json)) continue;
			String replay = c[0] + ": replays to r" + c[4] + " (stored r" + c[3] + "), content " + c[6] + " instead of "
					+ c[5];
			ObjectNode out = retireLineage((ObjectNode) json, replay, java.time.LocalDate.now(java.time.ZoneOffset.UTC)
					.toString());
			n++;
			LOG.info("{} {} — {}", execute ? "retired" : "would retire", c[1], replay);
			if (execute) {
				Files.writeString(f, MatrixJsonFormatter.format(out));
				FieldAwareLookup.onSchemeWritten(f.toFile());
			}
		}
		LOG.info("=== retire-lineage: {} files {} ===", n, execute ? "written" : "(dry run)");
	}

	/**
	 * {@code json} with {@code lineage}, {@code lineage_str}, {@code lineage_compact} replaced (at the position of the
	 * first of them) by {@code lineage_unreproducible: {reason, checked, replay, lineage_compact}}: the matrices and
	 * every other key unchanged. The old lineage survives as its compact text only (no {@code ref} atom a scanner
	 * could mistake for a live edge).
	 */
	static ObjectNode retireLineage(ObjectNode json, String replay, String date) {
		ObjectNode out = MAPPER.createObjectNode();
		boolean placed = false;
		for (var e : json.properties()) {
			String k = e.getKey();
			if ("lineage".equals(k) || "lineage_str".equals(k) || "lineage_compact".equals(k)) {
				if (!placed) {
					ObjectNode m = out.putObject("lineage_unreproducible");
					m.put("reason", RETIRED_REASON);
					m.put("checked", date);
					m.put("replay", replay);
					String compact = json.path("lineage_compact").asString("");
					if (compact.isEmpty()) compact = json.path("lineage_str").asString("");
					if (!compact.isEmpty()) m.put("lineage_compact", compact);
					placed = true;
				}
				continue;
			}
			out.set(k, e.getValue());
		}
		return out;
	}

	static List<Path> readList(Path list) throws Exception {
		return Files.readAllLines(list).stream().map(String::strip).filter(l -> !l.isEmpty()).map(Path::of)
				.sorted().collect(Collectors.toList());
	}

	static Map<String, String> readDates(Path tsv) throws Exception {
		Map<String, String> out = new HashMap<>();
		for (String l : Files.readAllLines(tsv)) {
			String[] p = l.split("\t");
			if (p.length == 2) out.put(Path.of(p[0].strip()).getFileName().toString(), p[1].strip());
		}
		return out;
	}

	/** Files under {@code derived/} carrying the {@code lineage_unreproducible} marker. */
	static List<Path> unreproducible(Path root) throws Exception {
		List<Path> out = new ArrayList<>();
		try (var s = Files.walk(root.resolve("derived"))) {
			for (Path p : s.filter(p -> p.toString().endsWith(".json")).sorted().collect(Collectors.toList())) {
				if (Files.readString(p).contains("\"lineage_unreproducible\"")) out.add(p);
			}
		}
		return out;
	}

	/** How {@link #rebuild} found (or did not find) a lineage that rebuilds a file's matrices. */
	record Rebuilt(Path file, String how, int tried, JsonNode lineage, String detail) {}

	static void rebuildUnreproducible(Path root, List<Path> files, Path report, boolean execute) throws Exception {
		Path repo = root.getParent();
		Replayers replayers = new Replayers(root);
		LOG.info("rebuild-unreproducible: {} files ({})", files.size(), execute ? "EXECUTE" : "dry run");
		Map<String, AtomicInteger> counts = new ConcurrentHashMap<>();
		Map<Path, Rebuilt> rows = new ConcurrentHashMap<>();
		AtomicInteger done = new AtomicInteger();
		long t0 = System.nanoTime();
		files.parallelStream().forEach(f -> {
			Rebuilt r;
			try {
				r = rebuild(f, replayers, repo);
			} catch (Exception | StackOverflowError e) {
				r = new Rebuilt(f, "FAILS", 0, null, e.toString());
			}
			rows.put(f, r);
			counts.computeIfAbsent(r.how(), k -> new AtomicInteger()).incrementAndGet();
			LOG.info("  {} {} ({} candidates){}", r.how(), f.getFileName(), r.tried(),
					r.detail() == null ? "" : " — " + r.detail());
			int d = done.incrementAndGet();
			if (d % 20 == 0) {
				LOG.info("[progress] rebuild {}/{} {} | {} ms", d, files.size(), new TreeMap<>(counts),
						(System.nanoTime() - t0) / 1_000_000);
			}
		});
		if (execute) {
			for (Rebuilt r : rows.values()) {
				if (r.lineage() == null) continue;
				ObjectNode json = (ObjectNode) SchemeIO.parseJson(r.file().toFile());
				Files.writeString(r.file(), MatrixJsonFormatter.format(restoreLineage(json, r.lineage())));
				FieldAwareLookup.onSchemeWritten(r.file().toFile());
			}
		}
		List<String> out = new ArrayList<>();
		out.add("how\tfile\ttried\tlineage_compact\tdetail");
		rows.values().stream().sorted((x, y) -> x.file().compareTo(y.file())).forEach(r -> {
			String compact = "";
			if (r.lineage() != null) {
				ObjectNode t = MAPPER.createObjectNode();
				t.set("lineage", r.lineage());
				compact = SchemeIO.readLineage(t).map(Lineage::prettyCompact).orElse("");
			}
			out.add(String.join("\t", r.how(), root.relativize(r.file()).toString(), "" + r.tried(), compact,
					r.detail() == null ? "" : r.detail().replace('\t', ' ').replace('\n', ' ')));
		});
		Files.createDirectories(report.toAbsolutePath().getParent());
		Files.write(report, out);
		LOG.info("=== rebuild-unreproducible ({}): {} → {} ===", execute ? "written" : "dry run", new TreeMap<>(counts),
				report);
	}

	/**
	 * A lineage that rebuilds {@code f}'s exact matrices, cheapest candidates first (see the class doc); how =
	 * {@code HISTORY}, {@code HISTORY_STEMS}, {@code SUBSTITUTION}, {@code DEEP_SUBSTITUTION} or {@code UNREBUILT}.
	 */
	static Rebuilt rebuild(Path f, Replayers replayers, Path repo) throws Exception {
		ObjectNode json = (ObjectNode) SchemeIO.parseJson(f.toFile());
		NonCubicBilinearAlgorithm own = SchemeIO.read(json);
		String ownHash = SchemeIO.contentHash(own);
		LineageReplayer replayer = replayers.forFields(SchemeIO.fieldTags(json));
		ObjectNode probe = json.deepCopy();
		probe.put("m", own.r);
		List<JsonNode> history = new ArrayList<>();
		for (JsonNode l : RestoreStubHashes.historicalLineages(f, repo)) {
			if (history.stream().noneMatch(h -> h.equals(l))) history.add(l);
		}
		if (history.isEmpty()) return new Rebuilt(f, "NO_HISTORY", 0, null, null);
		int[] tried = { 0 };
		java.util.function.Predicate<JsonNode> hits = l -> {
			tried[0]++;
			return RestoreStubHashes.rebuilds(probe, l, ownHash, replayer)
					&& FreezeLineageLeaves.loopBackTo(f, l, replayer).isEmpty();
		};
		for (JsonNode l : history) if (hits.test(l)) return new Rebuilt(f, "HISTORY", tried[0], l, null);
		List<JsonNode> stems = new ArrayList<>();
		for (JsonNode l : history) {
			JsonNode p = RestoreStubHashes.pinStems(l, replayer);
			if (p != null && stems.stream().noneMatch(s -> s.equals(p))) stems.add(p);
		}
		for (JsonNode l : stems) if (hits.test(l)) return new Rebuilt(f, "HISTORY_STEMS", tried[0], l, null);
		// Substitutions on the newest lineage, as recorded and with its stems pinned.
		List<JsonNode> bases = new ArrayList<>();
		bases.add(history.get(0));
		JsonNode newestStems = RestoreStubHashes.pinStems(history.get(0), replayer);
		if (newestStems != null) bases.add(newestStems);
		for (JsonNode b : bases) {
			for (JsonNode l : RestoreStubHashes.substitutions(b, replayer, f)) {
				if (hits.test(l)) return new Rebuilt(f, "SUBSTITUTION", tried[0], l, null);
			}
		}
		for (JsonNode b : bases) {
			for (JsonNode l : RestoreStubHashes.deepSubstitutions(b, replayer, f)) {
				if (hits.test(l)) return new Rebuilt(f, "DEEP_SUBSTITUTION", tried[0], l, null);
			}
		}
		return new Rebuilt(f, "UNREBUILT", tried[0], null, history.size() + " historical lineage(s)");
	}

	/**
	 * The inverse of {@link #retireLineage}: {@code json} with the {@code lineage_unreproducible} marker replaced (at
	 * its position) by {@code lineage}, {@code lineage_str} and {@code lineage_compact}; every other key unchanged.
	 */
	static ObjectNode restoreLineage(ObjectNode json, JsonNode lineage) {
		ObjectNode t = MAPPER.createObjectNode();
		t.set("lineage", lineage);
		Lineage.Node ln = SchemeIO.readLineage(t).orElseThrow();
		ObjectNode out = MAPPER.createObjectNode();
		for (var e : json.properties()) {
			String k = e.getKey();
			if ("lineage_unreproducible".equals(k)) {
				out.put("lineage_str", Lineage.prettyString(ln));
				out.put("lineage_compact", Lineage.prettyCompact(ln));
				out.set("lineage", lineage);
				continue;
			}
			out.set(k, e.getValue());
		}
		return out;
	}
}
