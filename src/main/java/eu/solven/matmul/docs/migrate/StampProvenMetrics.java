package eu.solven.matmul.docs.migrate;

import java.io.BufferedWriter;
import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Random;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.concurrent.Semaphore;
import java.util.concurrent.TimeUnit;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.concurrent.atomic.AtomicLong;
import java.util.stream.Stream;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.algebra.Field;
import eu.solven.matmul.catalog.BudParetoSelection;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.ProvenMetrics;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.catalog.SharedProductCensus;
import eu.solven.matmul.io.UpstreamPinStubs;
import eu.solven.matmul.search.LineageReplayer;
import lombok.extern.slf4j.Slf4j;
import tools.jackson.databind.JsonNode;
import tools.jackson.databind.json.JsonMapper;
import tools.jackson.databind.node.ObjectNode;

/**
 * Backfill of the write-time metrics ({@link ProvenMetrics}: {@code additions}, {@code zt},
 * {@code has_buds}/{@code buds}, {@code bud_classes}, {@code projection_margin},
 * {@code mergeable_products}) on the files written before the funnel existed — and, in the same single
 * decode per scheme, the <b>census of shared products</b> ({@link SharedProductCensus}) as a TSV.
 *
 * <p>Scope (each scheme decoded once):</p>
 * <ul>
 *   <li><b>pins</b>: upstream pin stubs, decoded from the pin cache ({@code ~/.cache/matmulcatalog/upstream}),
 *       the decoded content hash checked against the stamped {@code hash} before anything is stamped;</li>
 *   <li><b>explicit</b>: files holding matrices;</li>
 *   <li><b>stubs</b>: derived stubs up to {@code --stub-max-dim} (default 16), replayed (the replay cache
 *       makes most of these reads); stamped only when the replay's hash is the stamped hash (a drifted
 *       stub is reported, never stamped from a replay that is not its content);</li>
 *   <li><b>sample</b>: {@code --sample-large=N} derived stubs above that dimension, chosen with a fixed
 *       seed, replayed within {@code --sample-budget-min} — census rows (and stamps, hash permitting).</li>
 * </ul>
 * <p>Only missing keys are added (never a clobber); a stamped value that disagrees with the
 * recomputation is counted and logged as a mismatch. Dry-run unless {@code --execute}.</p>
 *
 * <pre>{@code
 * MAVEN_OPTS="-Xmx8g -XX:+HeapDumpOnOutOfMemoryError -XX:HeapDumpPath=target/oom-dumps/" \
 *   mvn -q -ntp exec:java -Dexec.mainClass=eu.solven.matmul.docs.migrate.StampProvenMetrics \
 *   -Dexec.args="--execute --threads=4 --census=research/shared-products-census.tsv --sample-large=200"
 * }</pre>
 */
@Slf4j
public final class StampProvenMetrics {
	private StampProvenMetrics() {}

	private static final Path ROOT = Path.of("src/main/resources/catalog/schemes");
	private static final JsonMapper MAPPER = JsonMapper.builder().build();
	/** Above this weight (r·(nm+mp+np)) a decode holds the heavy gate: bounded peak memory. */
	private static final long HEAVY_WEIGHT = 20_000_000L;

	enum Kind { PIN, EXPLICIT, STUB, SAMPLE }

	/**
	 * {@code --overwrite-stale}: replace a stamped metric that disagrees with the recomputation — only ever
	 * reached when the decoded content's hash IS the stamped hash, so the stamp described other matrices
	 * (a stub restamped to a new replay whose metrics were never refreshed: 9 of the 2026-12-30 sample).
	 */
	static volatile boolean OVERWRITE_STALE = false;

	record Task(Path file, Kind kind, long weight) {}

	public static void main(String[] args) throws Exception {
		boolean execute = false;
		boolean overwriteStale = false;
		int threads = 4, stubMaxDim = 16, sampleLarge = 0;
		long sampleBudgetMin = 60;
		String census = null;
		java.util.Set<String> only = null;
		java.util.Set<Kind> kinds = java.util.EnumSet.of(Kind.PIN, Kind.EXPLICIT, Kind.STUB, Kind.SAMPLE);
		for (String a : args) {
			if (a.equals("--execute")) execute = true;
			else if (a.equals("--overwrite-stale")) overwriteStale = true;
			else if (a.startsWith("--threads=")) threads = Integer.parseInt(a.substring(10));
			else if (a.startsWith("--stub-max-dim=")) stubMaxDim = Integer.parseInt(a.substring(15));
			else if (a.startsWith("--sample-large=")) sampleLarge = Integer.parseInt(a.substring(15));
			else if (a.startsWith("--sample-budget-min=")) sampleBudgetMin = Long.parseLong(a.substring(20));
			else if (a.startsWith("--census=")) census = a.substring(9);
			else if (a.startsWith("--files=")) {
				// A list of file names (one per line) to restrict the run to, e.g. a previous run's failures.
				only = new java.util.HashSet<>(Files.readAllLines(Path.of(a.substring(8))));
			}
			else if (a.startsWith("--kinds=")) {
				kinds.clear();
				for (String k : a.substring(8).split(",")) kinds.add(Kind.valueOf(k.trim().toUpperCase()));
			} else throw new IllegalArgumentException("unknown arg " + a);
		}
		List<Task> tasks = plan(stubMaxDim, sampleLarge, kinds);
		if (only != null) {
			java.util.Set<String> names = only;
			tasks = tasks.stream().filter(t -> names.contains(t.file().getFileName().toString())).toList();
		}
		OVERWRITE_STALE = overwriteStale;
		run(tasks, execute, threads, census, sampleBudgetMin);
	}

	static List<Task> plan(int stubMaxDim, int sampleLarge, java.util.Set<Kind> kinds) throws IOException {
		List<Path> files;
		try (Stream<Path> w = Files.walk(ROOT)) {
			files = w.filter(p -> p.getFileName().toString().endsWith(".json")).sorted().toList();
		}
		List<Task> tasks = new ArrayList<>();
		List<Task> large = new ArrayList<>();
		for (Path p : files) {
			JsonNode root;
			try {
				root = SchemeIO.parseJson(p.toFile());
			} catch (IOException e) {
				continue;
			}
			JsonNode n = root.get("n");
			if (n == null || !n.isArray() || n.size() != 3 || !root.path("m").isInt()) continue;
			if (SchemeIO.isNonBilinear(root) || SchemeIO.isComplex(root)) continue;
			if (FieldAwareLookup.isKnownBroken(p.getFileName().toString())) continue;
			int a = n.get(0).asInt(), b = n.get(1).asInt(), c = n.get(2).asInt(), r = root.get("m").asInt();
			long weight = (long) r * (a * b + b * c + a * c);
			int maxDim = Math.max(a, Math.max(b, c));
			if (!SchemeIO.isStub(root)) {
				if (kinds.contains(Kind.EXPLICIT)) tasks.add(new Task(p, Kind.EXPLICIT, weight));
			} else if (UpstreamPinStubs.pinOf(root).isPresent()) {
				if (kinds.contains(Kind.PIN)) tasks.add(new Task(p, Kind.PIN, weight));
			} else if (SchemeIO.isCorrupted(root)) {
				continue;
			} else if (maxDim <= stubMaxDim) {
				if (kinds.contains(Kind.STUB)) tasks.add(new Task(p, Kind.STUB, weight));
			} else if (kinds.contains(Kind.SAMPLE)) {
				large.add(new Task(p, Kind.SAMPLE, weight));
			}
		}
		Collections.shuffle(large, new Random(20261230L));
		tasks.addAll(large.subList(0, Math.min(sampleLarge, large.size())));
		return tasks;
	}

	static void run(List<Task> tasks, boolean execute, int threads, String census, long sampleBudgetMin)
			throws Exception {
		long totalWeight = tasks.stream().mapToLong(Task::weight).sum();
		log.info("StampProvenMetrics: {} schemes ({}), {} threads, execute={}, census={}", tasks.size(),
				tasks.stream().collect(java.util.stream.Collectors.groupingBy(Task::kind,
						java.util.stream.Collectors.counting())), threads, execute, census);
		BufferedWriter tsv = census == null ? null : Files.newBufferedWriter(Path.of(census));
		if (tsv != null) {
			tsv.write(String.join("\t", "file", "kind", "n", "m", "p", "rank", "fields", "census_char", "dead",
					"pairs_uv", "pairs_uw", "pairs_vw", "slice_saved_U", "slice_saved_V", "slice_saved_W", "slices_U",
					"slices_V", "slices_W", "max_slice", "mergeable", "best_axis", "bud_score", "buds", "hash_ok"));
			tsv.newLine();
		}
		// One replayer per field: a stub valid over F₂ (or F₃) only has leaves a ℚ lookup does not see
		// ("pinned ref … no longer resolves"), so it is replayed over its own field.
		Map<Field, LineageReplayer> replayers = new java.util.concurrent.ConcurrentHashMap<>();
		java.util.function.Function<Field, LineageReplayer> replayer = f -> replayers.computeIfAbsent(f,
				x -> LineageReplayer.withDefaultPool(new FieldAwareLookup(x)));
		ExecutorService pool = Executors.newFixedThreadPool(threads);
		Semaphore heavy = new Semaphore(Math.max(1, threads / 2));
		AtomicLong doneWeight = new AtomicLong();
		AtomicInteger done = new AtomicInteger(), stamped = new AtomicInteger(), mismatched = new AtomicInteger(),
				drifted = new AtomicInteger(), failed = new AtomicInteger(), withMergeable = new AtomicInteger(),
				skippedBudget = new AtomicInteger();
		long t0 = System.nanoTime();
		long sampleDeadline = t0 + TimeUnit.MINUTES.toNanos(sampleBudgetMin);
		AtomicLong lastLog = new AtomicLong(t0);
		List<Future<?>> fs = new ArrayList<>();
		for (Task t : tasks) {
			fs.add(pool.submit(() -> {
				boolean gated = t.weight() > HEAVY_WEIGHT;
				if (t.kind() == Kind.SAMPLE && System.nanoTime() > sampleDeadline) {
					skippedBudget.incrementAndGet();
				} else {
					if (gated) heavy.acquireUninterruptibly();
					try {
						processOne(t, execute, replayer, tsv, stamped, mismatched, drifted, withMergeable);
					} catch (Throwable e) {
						failed.incrementAndGet();
						log.warn("[fail] {}: {}", t.file().getFileName(), e.toString());
					} finally {
						if (gated) heavy.release();
					}
				}
				long dw = doneWeight.addAndGet(t.weight());
				int d = done.incrementAndGet();
				long now = System.nanoTime(), last = lastLog.get();
				if (now - last > 15_000_000_000L && lastLog.compareAndSet(last, now)) {
					long ms = (now - t0) / 1_000_000L;
					// Work-weighted ETA: pins span four orders of magnitude of r·dim, so count weight, not files.
					long eta = dw == 0 ? -1 : ms * (totalWeight - dw) / dw / 1000;
					log.info("[progress] {}/{} schemes, {}% of work, stamped={} mismatched={} drifted={} failed={} "
							+ "mergeable>0={} ({}s elapsed, ~{}s remaining)", d, tasks.size(), 100 * dw / Math.max(1, totalWeight),
							stamped.get(), mismatched.get(), drifted.get(), failed.get(), withMergeable.get(), ms / 1000, eta);
				}
			}));
		}
		for (Future<?> f : fs) f.get();
		pool.shutdown();
		if (tsv != null) tsv.close();
		log.info("StampProvenMetrics done: {} schemes, {} {} , {} stamped-value mismatches, {} drifted stubs (not "
				+ "stamped), {} failed, {} sample skipped (budget), {} with mergeable_products > 0 ({}s)", tasks.size(),
				stamped.get(), execute ? "stamped" : "would stamp", mismatched.get(), drifted.get(), failed.get(),
				skippedBudget.get(), withMergeable.get(), (System.nanoTime() - t0) / 1_000_000_000L);
	}

	/** ℚ for a characteristic-0 (or unlabelled) stub, else its prime field. */
	static Field replayField(List<String> fields) {
		return switch (ProvenMetrics.censusChar(fields)) {
			case 2 -> Field.F2;
			case 3 -> Field.F3;
			default -> Field.Q;
		};
	}

	private static void processOne(Task t, boolean execute, java.util.function.Function<Field, LineageReplayer> replayer,
			BufferedWriter tsv,
			AtomicInteger stamped, AtomicInteger mismatched, AtomicInteger drifted, AtomicInteger withMergeable)
			throws IOException {
		File f = t.file().toFile();
		String existing = Files.readString(t.file());
		ObjectNode root = (ObjectNode) MAPPER.readTree(existing);
		NonCubicBilinearAlgorithm alg = switch (t.kind()) {
			case PIN -> UpstreamPinStubs.decode(root).orElseThrow(() -> new IOException("pin not decodable"));
			case EXPLICIT -> SchemeIO.isReduced(root) ? SchemeIO.readReduced(root) : SchemeIO.read(root);
			case STUB, SAMPLE -> replayer.apply(replayField(SchemeIO.fieldTags(root))).replayFromFile(f);
		};
		String stampedHash = SchemeIO.readHash(root);
		boolean hashOk = stampedHash == null || stampedHash.equals(SchemeIO.contentHash(alg));
		List<String> fields = SchemeIO.fieldTags(root);
		int ch = ProvenMetrics.censusChar(fields);
		SharedProductCensus.Result c = ch == 3 ? null : SharedProductCensus.of(alg, ch);
		Map<String, Object> metrics = ProvenMetrics.of(alg, fields);
		if (c != null && c.mergeable() > 0) withMergeable.incrementAndGet();
		if (tsv != null) {
			String rel = ROOT.relativize(t.file()).toString();
			String row = c == null
					? String.join("\t", rel, t.kind().name(), "" + alg.n, "" + alg.m, "" + alg.p, "" + alg.r,
							String.join(",", fields), "3", "", "", "", "", "", "", "", "", "", "", "", "", "-",
							"" + BudParetoSelection.budScore((String) metrics.get("buds")), (String) metrics.get("buds"),
							"" + hashOk)
					: String.join("\t", rel, t.kind().name(), "" + alg.n, "" + alg.m, "" + alg.p, "" + alg.r,
							String.join(",", fields), "" + ch, "" + c.dead(), "" + c.pairsUv(), "" + c.pairsUw(),
							"" + c.pairsVw(), "" + c.sliceSaved()[0], "" + c.sliceSaved()[1], "" + c.sliceSaved()[2],
							"" + c.slices()[0], "" + c.slices()[1], "" + c.slices()[2], "" + c.maxSlice(),
							"" + c.mergeable(), c.bestAxis(),
							"" + BudParetoSelection.budScore((String) metrics.get("buds")), (String) metrics.get("buds"),
							"" + hashOk);
			synchronized (tsv) {
				tsv.write(row);
				tsv.newLine();
				tsv.flush();
			}
		}
		if (!hashOk) {
			// A stub whose replay is not its stamped content: its metrics would describe other matrices.
			drifted.incrementAndGet();
			log.warn("[drift] {} replays to {}, stamped {}: not stamped", t.file().getFileName(),
					SchemeIO.contentHash(alg).substring(0, 12), stampedHash.substring(0, Math.min(12, stampedHash.length())));
			return;
		}
		Map<String, Object> toAdd = new LinkedHashMap<>();
		for (Map.Entry<String, Object> e : metrics.entrySet()) {
			JsonNode have = root.get(e.getKey());
			// `buds` was not stamped on bud-free schemes before 2026-12-30 (has_buds:false alone): add it.
			if (have == null) {
				toAdd.put(e.getKey(), e.getValue());
			} else if (!have.equals(MAPPER.valueToTree(e.getValue()))) {
				mismatched.incrementAndGet();
				log.warn("[mismatch] {} {}: stamped {} vs recomputed {}", t.file().getFileName(), e.getKey(), have,
						e.getValue());
			}
		}
		List<String> stale = new ArrayList<>();
		if (OVERWRITE_STALE) {
			for (Map.Entry<String, Object> e : metrics.entrySet()) {
				JsonNode have = root.get(e.getKey());
				if (have != null && !have.equals(MAPPER.valueToTree(e.getValue()))) {
					stale.add(e.getKey());
					toAdd.put(e.getKey(), e.getValue());
				}
			}
		}
		if (toAdd.isEmpty()) return;
		if (SchemeIO.updateFields(f, root, existing, toAdd, stale, execute)) stamped.incrementAndGet();
	}
}
