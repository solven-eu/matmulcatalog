package eu.solven.matmul.docs.verify;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Optional;
import java.util.Set;
import java.util.TreeMap;
import java.util.TreeSet;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.TimeUnit;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.concurrent.atomic.AtomicLong;
import java.util.stream.Collectors;
import java.util.stream.Stream;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.docs.VerifySchemes;
import eu.solven.matmul.io.UpstreamPin;
import eu.solven.matmul.io.UpstreamPinStubs;
import eu.solven.matmul.io.UpstreamRepositoryRegistry;
import eu.solven.matmul.search.LineageReplayer;
import eu.solven.matmul.verifiers.Verifier;
import lombok.extern.slf4j.Slf4j;
import tools.jackson.databind.JsonNode;
import tools.jackson.databind.json.JsonMapper;
import tools.jackson.databind.node.ArrayNode;
import tools.jackson.databind.node.ObjectNode;

/**
 * The replay snapshot: from a COLD pin cache, rebuild every catalog-best scheme per (format, field)
 * and check it is still the scheme the catalog recorded. Run quarterly by
 * {@code .github/workflows/replay-snapshot.yml}; the guarantee it buys is that a pin (a stub naming
 * {@code repo@commit:path#sha256}, the only way the catalog holds third-party schemes since
 * 2026-12-22) and every derived stub standing on one still BUILD, months after they were written.
 *
 * <h3>What is replayed</h3>
 * For every sorted format ⟨n≤m≤p⟩ and every axis {@code F2, F3, Z, ZT, Q, R, C}, the lowest-rank
 * non-commutative scheme declaring that field: a RANK-ORIENTED export. Ties go to the cheapest
 * record to ship and rebuild (a lineage, then a pin, then explicit matrices; then the first relative
 * path); additions are not a criterion; {@code ZT} is {@code Z} with {@code "zt": true} (or ternary explicit matrices). One
 * file is often best on several axes: it is replayed once, its row lists the axes. Commutative
 * schemes (Rosowski, Waksman, non-bilinear) are not selected: they are explicit files, there is
 * nothing to replay. Stubs flagged {@code corrupted} are counted, not selected (the lookup treats
 * them as absent).
 *
 * <h3>Checks per scheme</h3>
 * <ol>
 *   <li>it builds: explicit file read, pin stub fetched + decoded, derived stub replayed through
 *       {@link LineageReplayer} (pins reached through its leaves fetched on the way);</li>
 *   <li>its content hash ({@link SchemeIO#contentHash}) equals the stamped {@code hash} (stubs; an
 *       explicit file without a {@code hash} field is its own content: recorded, not compared);</li>
 *   <li>the rank and the declared format agree with the record;</li>
 *   <li>it computes matmul: {@link VerifySchemes#fullVerifyViolation} (F2/F3 exact, char-0 spot check)
 *       up to {@code --exact-max-dim}, random spot checks above.</li>
 * </ol>
 *
 * <h3>Outputs ({@code --out}, default {@code target/replay-snapshot})</h3>
 * <ul>
 *   <li>{@code manifest.jsonl}: one row per replayed file: format, axes, file, kind, rank, stamped and
 *       replayed hash, the pins its build reached (repo, commit, path, sha256, which source served them
 *       — {@code ORIGIN} / {@code MIRROR} / {@code CACHE} — publisher and licence), status, time;</li>
 *   <li>{@code summary.json}, {@code failures.txt};</li>
 *   <li>{@code lineage_files} per row: every catalog file the replay reads below the scheme (nested
 *       stubs, explicit atoms), so the manifest records the whole reference tree, not only the pins;</li>
 *   <li>with {@code --bundle}: what REBUILDS each scheme, not its expansion: the scheme and every
 *       catalog file its replay reads at {@code bundle/schemes/<catalog path>} (stubs as their lineage;
 *       an explicit file carrying a lineage as that lineage when it replays to the same hash, else its
 *       matrices), and every pin it reaches, converted to our own JSON, at {@code bundle/pins/<sha256>.json}.
 *       The bundle replays offline: {@code --schemes-root=bundle/schemes} with
 *       {@code -Dmatmul.upstream.converted=bundle/pins -Dmatmul.upstream.sources=}: no network. Plain JSON: the
 *       workflow compresses each shard's bundle once, as a solid {@code .tar.xz}. REDISTRIBUTABLE
 *       schemes only — every pin its build reached has a licence in the
 *       registry, and is not under review ({@link #LICENCE_UNDER_REVIEW}). A scheme resting on an
 *       unlicensed repository (Canli, Shukla, the vendored LITA archives) appears in the manifest with
 *       its hash only; we never redistribute its coefficients ({@code references/EXTERNAL_SCHEME_REPOSITORIES.md} §5).
 *       {@code notice.tsv} lists the publishers whose files the bundle holds (attribution).</li>
 * </ul>
 *
 * <h3>CLI</h3>
 * <pre>
 *   --schemes-root=PATH     default src/main/resources/catalog/schemes
 *   --min-dim=N --max-dim=N select formats by their largest dimension (default 1..32)
 *   --shard=K/N             this run's share (1-based), balanced by estimated work across N shards
 *   --threads=N             default min(4, cpus)
 *   --exact-max-dim=N       exact F2/F3 identity up to this max dimension (default 16), spot checks above
 *   --sources=origin,mirror network sources after the cache (sets -Dmatmul.upstream.sources);
 *                           {@code mirror} proves the forks alone can serve every pin
 *   --sample-composites-above=D  above max dim D (default 32), derived stubs (composites: lineages
 *                           over other catalog files) are replayed on a rotating sample only; every pin
 *                           and explicit file (the leaves, i.e. what can disappear upstream) is always
 *                           replayed. A 33..64 cold replay of every composite is ~100x the 25..32 band.
 *   --rotation=K/N          which composites: those whose path hashes to bucket K-1 of N (default: the
 *                           current quarter's slot of 12, so every composite is replayed within 3 years)
 *   --bundle                write the redistributable replayed matrices under {@code out/bundle}
 *   --plan                  print the selection and the shard split, replay nothing
 *   --out=DIR
 * </pre>
 * Run it with a cold cache ({@code -Dmatmul.upstream.cache=<empty dir>}) to test the network path;
 * with the default cache it tests the catalog, not the hosts.
 *
 * <pre>
 * MAVEN_OPTS="-Xmx6g -XX:+HeapDumpOnOutOfMemoryError -XX:HeapDumpPath=target/oom-dumps/ -Dmatmul.upstream.cache=target/cold-pins" \
 *   mvn -q -ntp exec:java -Dexec.mainClass=eu.solven.matmul.docs.verify.ReplaySnapshot -Dexec.args="--max-dim=6"
 * </pre>
 * Exit code 1 if any selected scheme fails.
 */
@Slf4j
public final class ReplaySnapshot {
	private ReplaySnapshot() {}

	static final List<String> AXES = List.of("F2", "F3", "Z", "ZT", "Q", "R", "C");

	/**
	 * Registry keys whose licence is recorded but not reviewed for redistribution: Zortex added an MIT
	 * LICENSE on 2026-12-12, after most of its pinned commits (registry {@code licenceNote}). Excluded
	 * from the bundle until the review flips this, like an unlicensed repository.
	 */
	static final Set<String> LICENCE_UNDER_REVIEW = Set.of("zortex");

	private static final JsonMapper MAPPER = JsonMapper.builder().build();

	/** A selected file: where, which axes it is best on, and the header facts the plan needs. */
	/**
	 * @param storage 0 = a lineage (derived stub), 1 = a pin, 2 = explicit matrices (imports, formula atoms'
	 *                archives): the export preference at equal rank, and what {@link #sampleComposites} keeps
	 */
	record Selected(Path file, String rel, int[] declared, int rank, List<String> axes, List<String> fields,
			int storage) {
		Selected(Path file, String rel, int[] declared, int rank, List<String> axes, List<String> fields) {
			this(file, rel, declared, rank, axes, fields, 0);
		}

		int maxDim() {
			return Math.max(declared[0], Math.max(declared[1], declared[2]));
		}

		/** Estimated work: the dense cell count of the factor matrices. */
		long weight() {
			long n = declared[0], m = declared[1], p = declared[2];
			return (long) rank * (n * m + m * p + n * p);
		}
	}

	/** What a build reached: catalog files (nested stubs, atoms), pins, vendored archives. */
	static final class Provenance {
		/** Every catalog file the replay reads below the scheme itself: nested stubs and explicit atoms. */
		final Set<Path> files = new java.util.LinkedHashSet<>();
		final Map<String, UpstreamPin> pins = new TreeMap<>();
		final Set<String> vendored = new TreeSet<>();
		final Set<String> unknown = new TreeSet<>();
		/** A leaf resolved as the shape's best of the day (bare shape, legacy stem): depends on what else is present. */
		boolean moving;
		/** Content hashes of the files reached (stubs: stamped; explicit: computed), for twin detection. */
		final Set<String> hashes = new TreeSet<>();
	}

	public static void main(String[] args) throws Exception {
		List<String> argv = Arrays.asList(args);
		Path root = Path.of(arg(argv, "--schemes-root", "src/main/resources/catalog/schemes"));
		int minDim = Integer.parseInt(arg(argv, "--min-dim", "1"));
		int maxDim = Integer.parseInt(arg(argv, "--max-dim", "32"));
		String shardSpec = arg(argv, "--shard", "1/1");
		int threads = Integer.parseInt(arg(argv, "--threads",
				Integer.toString(Math.min(4, Runtime.getRuntime().availableProcessors()))));
		int exactMaxDim = Integer.parseInt(arg(argv, "--exact-max-dim", "16"));
		String sources = arg(argv, "--sources", null);
		if (sources != null) System.setProperty("matmul.upstream.sources", sources);
		boolean bundle = argv.contains("--bundle");
		boolean planOnly = argv.contains("--plan");
		Path out = Path.of(arg(argv, "--out", "target/replay-snapshot"));
		int shard = Integer.parseInt(shardSpec.split("/")[0]);
		int shards = Integer.parseInt(shardSpec.split("/")[1]);

		long t0 = System.nanoTime();
		AtomicInteger corrupted = new AtomicInteger();
		List<Selected> all = select(root, minDim, maxDim, corrupted);
		int sampleAbove = Integer.parseInt(arg(argv, "--sample-composites-above", "32"));
		int[] rotation = parseRotation(arg(argv, "--rotation", null), java.time.LocalDate.now());
		int before = all.size();
		all = sampleComposites(all, sampleAbove, rotation[0], rotation[1]);
		if (all.size() != before) {
			log.info("ReplaySnapshot: composites above max-dim {} sampled, rotation {}/{}: {} of {} file(s) kept"
					+ " (every pin and explicit file kept)", sampleAbove, rotation[0] + 1, rotation[1], all.size(), before);
		}
		List<Selected> mine = shardOf(all, shard, shards);
		long totalWeight = mine.stream().mapToLong(Selected::weight).sum();
		log.info("ReplaySnapshot: {} catalog-best file(s) for max-dim {}..{} ({} corrupted stub(s) not selected); shard {}/{}: {} file(s), weight {} cells; pin cache {} ({} entries); sources {}; {}ms",
				all.size(), minDim, maxDim, corrupted.get(), shard, shards, mine.size(), totalWeight,
				UpstreamPin.cacheDir(), countEntries(UpstreamPin.cacheDir()),
				System.getProperty("matmul.upstream.sources", "origin,mirror"), (System.nanoTime() - t0) / 1_000_000);
		if (planOnly) {
			printPlan(all, mine);
			return;
		}

		Files.createDirectories(out);
		// Per-run bundle state: what this run wrote, and the catalog-best set of ALL shards (a bundled file
		// outside it is an atom carried for a lineage). Never static: two runs in one JVM must not share it.
		Bundle bundleRun = bundle ? new Bundle(out.resolve("bundle"),
				all.stream().map(Selected::rel).collect(Collectors.toUnmodifiableSet())) : null;
		if (bundleRun != null) Files.createDirectories(bundleRun.dir());
		Engines engines = new Engines(root);
		UpstreamRepositoryRegistry.Registry registry = UpstreamRepositoryRegistry.get();

		// Heaviest first: a 6 h shard must not discover its ⟨32,32,32⟩ in its last minutes; the small
		// tail then fills the threads.
		List<Selected> order = new ArrayList<>(mine);
		order.sort(Comparator.comparingLong(Selected::weight).reversed().thenComparing(Selected::rel));

		List<String> failures = java.util.Collections.synchronizedList(new ArrayList<>());
		Map<String, String> notice = new java.util.concurrent.ConcurrentSkipListMap<>();
		AtomicInteger done = new AtomicInteger(), ok = new AtomicInteger(), bundled = new AtomicInteger(),
				withheld = new AtomicInteger();
		AtomicLong doneWeight = new AtomicLong();
		Map<String, AtomicInteger> viaCounts = new java.util.concurrent.ConcurrentSkipListMap<>();
		long start = System.nanoTime();
		AtomicLong lastLog = new AtomicLong(start);
		try (BufferedWriter manifest = Files.newBufferedWriter(out.resolve("manifest.jsonl"), StandardCharsets.UTF_8)) {
			ExecutorService pool = Executors.newFixedThreadPool(threads);
			for (Selected s : order) {
				pool.submit(() -> {
					Engine eng = engines.forFields(s.fields());
					ObjectNode row = replayOne(s, eng.lookup(), eng.replayer(), registry, exactMaxDim, bundleRun);
					synchronized (manifest) {
						try {
							manifest.write(MAPPER.writeValueAsString(row));
							manifest.newLine();
							manifest.flush();
						} catch (IOException e) {
							throw new java.io.UncheckedIOException(e);
						}
					}
					if ("ok".equals(row.path("status").asString())) ok.incrementAndGet();
					else failures.add(s.rel() + " [" + row.path("status").asString() + "] " + row.path("error").asString(""));
					if (row.path("bundled").isString()) bundled.incrementAndGet();
					if (!row.path("redistributable").asBoolean(true)) withheld.incrementAndGet();
					for (JsonNode pin : row.path("pins")) {
						viaCounts.computeIfAbsent(pin.path("via").asString("?"), k -> new AtomicInteger()).incrementAndGet();
						if (row.path("bundled").isString()) {
							notice.put(pin.path("publisher").asString("?"), pin.path("licence").asString("?") + "\t"
									+ pin.path("citation").asString(""));
						}
					}
					int d = done.incrementAndGet();
					long w = doneWeight.addAndGet(s.weight());
					long now = System.nanoTime();
					long prev = lastLog.get();
					if (d == order.size() || (now - prev > 30_000_000_000L && lastLog.compareAndSet(prev, now))) {
						// ETA by remaining WEIGHT (heaviest first, so the per-file rate is meaningless).
						double elapsed = (now - start) / 1e9;
						double eta = w == 0 ? 0 : elapsed * (totalWeight - w) / w;
						log.info("[progress] {}/{} replayed ({} ok, {} failed), {}% of the work, {}s elapsed, ~{}s remaining",
								d, order.size(), ok.get(), failures.size(), totalWeight == 0 ? 100 : 100 * w / totalWeight,
								(long) elapsed, (long) eta);
					}
					relieveMemory();
					return null;
				});
			}
			pool.shutdown();
			pool.awaitTermination(7, TimeUnit.DAYS);
		}

		if (bundle) {
			try (BufferedWriter w = Files.newBufferedWriter(out.resolve("notice.tsv"), StandardCharsets.UTF_8)) {
				for (Map.Entry<String, String> e : notice.entrySet()) {
					w.write(e.getKey() + "\t" + e.getValue());
					w.newLine();
				}
			}
		}
		ObjectNode summary = MAPPER.createObjectNode();
		summary.put("shard", shardSpec);
		summary.put("min_dim", minDim);
		summary.put("max_dim", maxDim);
		summary.put("selected_total", all.size());
		summary.put("replayed", done.get());
		summary.put("ok", ok.get());
		summary.put("failed", failures.size());
		summary.put("corrupted_not_selected", corrupted.get());
		summary.put("bundled", bundled.get());
		summary.put("withheld_unlicensed", withheld.get());
		ObjectNode vias = summary.putObject("pins_by_source");
		viaCounts.forEach((k, v) -> vias.put(k, v.get()));
		if (bundleRun != null) {
			ObjectNode bs = summary.putObject("bundle");
			bundleRun.stats().forEach((k, c) -> {
				ObjectNode o = bs.putObject(k);
				o.put("files", c[0]);
				o.put("bytes", c[1]);
			});
		}
		summary.put("sources", System.getProperty("matmul.upstream.sources", "origin,mirror"));
		summary.put("seconds", (System.nanoTime() - t0) / 1_000_000_000L);
		Files.writeString(out.resolve("summary.json"), MAPPER.writerWithDefaultPrettyPrinter().writeValueAsString(summary) + "\n");
		List<String> sorted = new ArrayList<>(failures);
		sorted.sort(null);
		Files.write(out.resolve("failures.txt"), sorted, StandardCharsets.UTF_8);

		log.info("=== ReplaySnapshot shard {}: {} replayed, {} ok, {} FAILED, {} bundled, {} withheld (unlicensed), pins by source {}, {}s ===",
				shardSpec, done.get(), ok.get(), failures.size(), bundled.get(), withheld.get(), viaCounts,
				(System.nanoTime() - t0) / 1_000_000_000L);
		if (bundleRun != null) bundleRun.logStats();
		sorted.stream().limit(100).forEach(f -> log.error("  [FAIL] {}", f));
		if (!failures.isEmpty()) System.exit(1);
	}

	/** A lookup and the replayer over it: what resolves a lineage's leaves within one field universe. */
	record Engine(FieldAwareLookup lookup, LineageReplayer replayer) {}

	/**
	 * One {@link Engine} per field universe, built on first use. A lookup only admits leaves of its
	 * field's fallback chain ({@code Q} = Q, Z; {@code F2} = F2 alone), so an F2-only stub replayed
	 * through a {@code Q} lookup could not resolve its F2-only atoms: ⟨8,8,8⟩=329 over F2
	 * (AlphaTensor ⟨2,2,2⟩ ⊗ ⟨4,4,4⟩=47) failed "pinned ref no longer resolves" in the first
	 * run after the F2 pins landed. Same rule as {@code StampStubHashes.lookupFor}.
	 */
	static final class Engines {
		private final Path root;
		private final Map<String, Engine> byField = new java.util.concurrent.ConcurrentHashMap<>();

		Engines(Path root) {
			this.root = root;
		}

		Engine forFields(List<String> tags) {
			return byField.computeIfAbsent(universe(tags), f -> {
				FieldAwareLookup lookup = new FieldAwareLookup(f, root);
				return new Engine(lookup, LineageReplayer.withDefaultPool(lookup));
			});
		}

		/**
		 * The lookup field for a scheme declaring {@code tags}: {@code Q} when it holds over Z or Q (the
		 * default sweep scope, Z+Q leaves), else the narrowest characteristic-0 field it declares, else
		 * its finite field. A scheme over F2 AND a characteristic-0 field replays in the latter.
		 */
		static String universe(List<String> tags) {
			if (tags.contains("Z") || tags.contains("Q")) return "Q";
			if (tags.contains("R")) return "R";
			if (tags.contains("C")) return "C";
			if (tags.contains("F2")) return "F2";
			if (tags.contains("F3")) return "F3";
			return "Q";
		}
	}

	// ── selection ─────────────────────────────────────────────────────────────

	/** Every catalog-best file per (sorted format, axis), max dimension in [minDim, maxDim]. */
	static List<Selected> select(Path root, int minDim, int maxDim, AtomicInteger corrupted) throws IOException {
		List<Path> files;
		try (Stream<Path> s = Files.walk(root)) {
			files = s.filter(p -> p.toString().endsWith(".json")).sorted().collect(Collectors.toList());
		}
		// (sorted format, axis) → best (rank, rel path, file)
		// storage: 0 = a lineage (derived stub), 1 = a pin, 2 = explicit matrices. RANK-ORIENTED export
		// (user 2026-12-25): the lowest rank per (format, field); at equal rank, the cheapest record to
		// ship and rebuild — a lineage over a pin over explicit matrices. Additions play no part (an
		// additions-oriented export would be a separate selection), so ⟨10,10,10⟩=651 ships as
		// 2x2x2 ⊗ 5x5x5, not as the imported Kronecker product with a cheaper addition schedule.
		record Cand(int rank, int storage, String rel, Path file, int[] declared, List<String> fields) {}
		Map<String, Cand> best = new java.util.concurrent.ConcurrentHashMap<>();
		files.parallelStream().forEach(f -> {
			try {
				// A big explicit file is parsed only when its header passes; cheap pre-filter by name is
				// not allowed (filenames are labels), so parse.
				JsonNode r = SchemeIO.parseJson(f.toFile());
				JsonNode n = r.get("n");
				if (n == null || !n.isArray() || n.size() != 3 || !r.has("m")) return;
				int[] dims = { n.get(0).asInt(), n.get(1).asInt(), n.get(2).asInt() };
				int md = Math.max(dims[0], Math.max(dims[1], dims[2]));
				if (md < minDim || md > maxDim) return;
				if (r.path("commutative").asBoolean(false) || SchemeIO.isNonBilinear(r)) return;
				if (r.path("corrupted").asBoolean(false)) {
					corrupted.incrementAndGet();
					return;
				}
				List<String> tags = SchemeIO.fieldTags(r);
				if (tags.isEmpty()) return;
				List<String> axes = new ArrayList<>();
				for (String a : AXES) {
					if (!a.equals("ZT") && tags.contains(a)) axes.add(a);
				}
				if (tags.contains("Z") && isZt(r)) axes.add("ZT");
				int[] sorted = dims.clone();
				Arrays.sort(sorted);
				String key = sorted[0] + "x" + sorted[1] + "x" + sorted[2];
				int storage = !SchemeIO.isStub(r) ? 2 : UpstreamPinStubs.pinOf(r).isPresent() ? 1 : 0;
				Cand c = new Cand(r.get("m").asInt(), storage, root.relativize(f).toString(), f, dims, tags);
				for (String a : axes) {
					best.merge(key + "|" + a, c, (x, y) -> x.rank() != y.rank() ? (x.rank() < y.rank() ? x : y)
							: x.storage() != y.storage() ? (x.storage() < y.storage() ? x : y)
							: (x.rel().compareTo(y.rel()) <= 0 ? x : y));
				}
			} catch (Exception e) {
				log.warn("unreadable {}: {}", f, e.toString());
			}
		});
		Map<String, Selected> byFile = new TreeMap<>();
		new TreeMap<>(best).forEach((k, c) -> {
			String axis = k.substring(k.indexOf('|') + 1);
			Selected s = byFile.get(c.rel());
			if (s == null) {
				s = new Selected(c.file(), c.rel(), c.declared(), c.rank(), new ArrayList<>(), c.fields(), c.storage());
				byFile.put(c.rel(), s);
			}
			s.axes().add(axis);
		});
		List<Selected> out = new ArrayList<>(byFile.values());
		out.forEach(s -> s.axes().sort(Comparator.comparingInt(AXES::indexOf)));
		return out;
	}

	/**
	 * Keeps every selected file at or below {@code sampleAbove}, and above it every pin and explicit file
	 * but only the derived stubs in rotation bucket {@code slot} of {@code buckets} (by path hash, stable
	 * across runs). Leaves are what can vanish upstream, so they are always replayed; a composite only
	 * re-derives leaves that are all replayed, so a rotating sample of them still catches a broken op.
	 */
	static List<Selected> sampleComposites(List<Selected> all, int sampleAbove, int slot, int buckets) {
		if (buckets <= 1) return all;
		List<Selected> out = new ArrayList<>(all.size());
		for (Selected s : all) {
			if (s.maxDim() <= sampleAbove || s.storage() != 0 || Math.floorMod(s.rel().hashCode(), buckets) == slot) {
				out.add(s);
			}
		}
		return out;
	}

	/** {@code --rotation=K/N} as {@code {K-1, N}}; absent: the calendar quarter's slot of 12. */
	public static int[] parseRotation(String spec, java.time.LocalDate today) {
		if (spec == null) {
			int quarter = today.getYear() * 4 + (today.getMonthValue() - 1) / 3;
			return new int[] { Math.floorMod(quarter, 12), 12 };
		}
		String[] kn = spec.split("/");
		int k = Integer.parseInt(kn[0]), n = Integer.parseInt(kn[1]);
		if (n < 1 || k < 1 || k > n) throw new IllegalArgumentException("--rotation=" + spec);
		return new int[] { k - 1, n };
	}

	private static boolean isZt(JsonNode r) {
		if (r.has("zt")) return r.get("zt").asBoolean(false);
		if (SchemeIO.isStub(r)) return false;
		try {
			return SchemeIO.isTernary(SchemeIO.isReduced(r) ? SchemeIO.readReduced(r) : SchemeIO.read(r));
		} catch (Exception e) {
			return false;
		}
	}

	/**
	 * Shard {@code k} of {@code n} (1-based): longest-processing-time assignment by estimated weight,
	 * deterministic (same selection, same split), so the shards of one run partition the selection
	 * and are balanced in work, not in file count.
	 */
	static List<Selected> shardOf(List<Selected> all, int k, int n) {
		if (k < 1 || k > n) throw new IllegalArgumentException("--shard=" + k + "/" + n);
		if (n == 1) return all;
		List<Selected> order = new ArrayList<>(all);
		order.sort(Comparator.comparingLong(Selected::weight).reversed().thenComparing(Selected::rel));
		long[] load = new long[n];
		List<Selected> mine = new ArrayList<>();
		for (Selected s : order) {
			int target = 0;
			for (int i = 1; i < n; i++) {
				if (load[i] < load[target]) target = i;
			}
			load[target] += Math.max(1, s.weight());
			if (target == k - 1) mine.add(s);
		}
		return mine;
	}

	private static void printPlan(List<Selected> all, List<Selected> mine) {
		Map<String, long[]> byKind = new TreeMap<>();
		for (Selected s : all) {
			String bucket = "max-dim " + (s.maxDim() <= 8 ? "1-8" : s.maxDim() <= 12 ? "9-12" : s.maxDim() <= 16 ? "13-16"
					: s.maxDim() <= 24 ? "17-24" : "25-32");
			long[] a = byKind.computeIfAbsent(bucket, x -> new long[2]);
			a[0]++;
			a[1] += s.weight();
		}
		byKind.forEach((k, v) -> log.info("  {}: {} file(s), weight {}", k, v[0], v[1]));
		log.info("  this shard: {} file(s), weight {}", mine.size(), mine.stream().mapToLong(Selected::weight).sum());
	}

	// ── one scheme ────────────────────────────────────────────────────────────

	static ObjectNode replayOne(Selected s, FieldAwareLookup lookup, LineageReplayer replayer,
			UpstreamRepositoryRegistry.Registry registry, int exactMaxDim, Bundle bundle) {
		long t0 = System.nanoTime();
		ObjectNode row = MAPPER.createObjectNode();
		ArrayNode fmt = row.putArray("format");
		for (int d : s.declared()) fmt.add(d);
		ArrayNode axes = row.putArray("axes");
		s.axes().forEach(axes::add);
		row.put("file", s.rel());
		row.put("rank", s.rank());
		try {
			JsonNode root = SchemeIO.parseJson(s.file().toFile());
			String stamped = SchemeIO.readHash(root);
			boolean stub = SchemeIO.isStub(root);
			boolean complex = SchemeIO.isComplex(root);
			String kind = complex ? "complex" : !stub ? "explicit"
					: UpstreamPinStubs.pinOf(root).isPresent() ? "pin" : "derived";
			row.put("kind", kind);
			if (stamped != null) row.put("hash", stamped);

			Provenance prov = new Provenance();
			NonCubicBilinearAlgorithm alg = null;
			String replayedHash;
			if (complex) {
				// Complex coefficients: no NonCubicBilinearAlgorithm; the hash is over the stored lists.
				replayedHash = SchemeIO.contentHashComplexJson(root);
			} else {
				if (stub || root.has("lineage")) collect(root, lookup, replayer, prov, new LinkedHashSet<>());
				alg = build(s, root, stub, replayer);
				replayedHash = SchemeIO.contentHash(alg);
			}
			row.put("replayed_hash", replayedHash);
			writeProvenance(row, prov, registry);
			ArrayNode lineageFiles = row.putArray("lineage_files");
			prov.files.forEach(f -> lineageFiles.add(relativeTo(schemesRoot(s), f)));
			boolean redistributable = prov.unknown.isEmpty() && prov.vendored.isEmpty()
					&& prov.pins.values().stream().allMatch(p -> redistributable(registry, p));
			row.put("redistributable", redistributable);

			// Every check runs, the most severe failure names the status: a stale stamp on a scheme
			// that still computes matmul at its recorded rank is not the same alarm as a broken one.
			String status = "ok";
			String error = null;
			String notMatmul = null;
			String rankWhy = null;
			if (alg != null) {
				if (alg.r != s.rank() || alg.n != s.declared()[0] || alg.m != s.declared()[1]
						|| alg.p != s.declared()[2]) {
					rankWhy = String.format("recorded ⟨%d,%d,%d⟩:%d, built ⟨%d,%d,%d⟩:%d", s.declared()[0],
							s.declared()[1], s.declared()[2], s.rank(), alg.n, alg.m, alg.p, alg.r);
				}
				notMatmul = s.maxDim() <= exactMaxDim ? VerifySchemes.fullVerifyViolation(alg, s.fields())
						: spotViolation(alg, s.fields());
				row.put("identity", notMatmul == null ? (s.maxDim() <= exactMaxDim ? "exact-fp+spot" : "spot")
						: "FAILS");
			}
			boolean hashOk = stamped == null ? !stub : stamped.equals(replayedHash);
			if (notMatmul != null) {
				status = "not-matmul";
				error = notMatmul + " (declared " + s.fields() + ")";
			} else if (rankWhy != null) {
				status = "rank-mismatch";
				error = rankWhy;
			} else if (stamped == null && stub) {
				status = "unstamped-stub";
				error = "a stub without a hash cannot be checked";
			} else if (!hashOk) {
				status = "hash-mismatch";
				error = "stamped " + stamped.substring(0, Math.min(12, stamped.length())) + " ≠ replayed "
						+ replayedHash.substring(0, 12) + (alg != null
								? " (the replay is a valid scheme at the recorded rank: the stamp, or a leaf, moved)"
								: "");
			}
			row.put("status", status);
			if (error != null) row.put("error", error);
			if ("ok".equals(status) && bundle != null && redistributable) {
				row.put("bundled", bundle.write(s, prov, lookup, replayer, row));
			}
		} catch (Throwable e) {
			row.put("status", "replay-error");
			row.put("error", String.valueOf(e).replace('\n', ' '));
			if (e instanceof OutOfMemoryError oom) throw oom;
		}
		row.put("ms", (System.nanoTime() - t0) / 1_000_000);
		return row;
	}

	/** Build the scheme; a pin fetch that failed is retried once after a pause (rate limits, a 5xx). */
	private static NonCubicBilinearAlgorithm build(Selected s, JsonNode root, boolean stub, LineageReplayer replayer)
			throws Exception {
		for (int attempt = 0;; attempt++) {
			try {
				if (stub) return replayer.replayFromFile(s.file().toFile());
				return SchemeIO.isReduced(root) ? SchemeIO.readReduced(root) : SchemeIO.read(root);
			} catch (RuntimeException e) {
				if (attempt > 0 || !String.valueOf(e).contains("unavailable from every source")) throw e;
				log.warn("{}: a pin fetch failed, retrying once in 30s: {}", s.rel(), e.toString());
				Thread.sleep(30_000);
				FieldAwareLookup.invalidateCache();
			}
		}
	}

	/** Random spot checks for the declared fields (the exact F2/F3 residual is too heavy above a size). */
	static String spotViolation(NonCubicBilinearAlgorithm alg, List<String> declared) {
		if ((declared.contains("Z") || declared.contains("Q") || declared.contains("R") || declared.contains("C"))
				&& !Verifier.passesRandomMatmulSpotCheck(alg)) {
			return "char-0 matmul spot-check fails";
		}
		if (declared.contains("F2") && !Verifier.passesRandomMatmulSpotCheckFp(alg, 2)) return "F2 spot-check fails";
		if (declared.contains("F3") && !Verifier.passesRandomMatmulSpotCheckFp(alg, 3)) return "F3 spot-check fails";
		return null;
	}

	/**
	 * Walk a stub's lineage and record every pin (and vendored archive) its build reaches, through
	 * pinned leaves ({@code shape@hash}), nested stubs and pin stubs: the licence of the replayed
	 * matrices is the union of theirs. Uses the replayer's own leaf grammar
	 * ({@link LineageReplayer#classifyLeaf}), so it follows exactly the files the replay will read.
	 */
	static void collect(JsonNode root, FieldAwareLookup lookup, LineageReplayer replayer, Provenance acc,
			Set<String> seen) {
		Optional<Lineage.Node> lin = SchemeIO.readLineage(root);
		if (lin.isEmpty()) return;
		java.util.ArrayDeque<Lineage.Node> todo = new java.util.ArrayDeque<>();
		todo.add(lin.get());
		while (!todo.isEmpty()) {
			Lineage.Node node = todo.pop();
			todo.addAll(Lineage.childrenOf(node));
			// A serendipitous product re-derives its inner blocks as the best of the day
			// (LineageReplayer.resolveInner): a moving resolution with no Atom to show for it.
			if (node instanceof Lineage.SerendipitousProduct) acc.moving = true;
			if (!(node instanceof Lineage.Atom a)) continue;
			String ref = a.ref();
			Optional<UpstreamPin> pin = UpstreamPin.parse(ref);
			if (pin.isPresent()) {
				acc.pins.put(pin.get().sha256(), pin.get());
				continue;
			}
			if (ref.startsWith("TA_lita_npz(")) {
				acc.vendored.add("khoruzhii/lita");
				continue;
			}
			if (LineageReplayer.isParametricRef(ref)) continue;
			LineageReplayer.LeafResolution leaf;
			try {
				leaf = replayer.classifyLeaf(ref);
			} catch (RuntimeException e) {
				acc.unknown.add(ref);
				continue;
			}
			Path file = switch (leaf.cls()) {
				case PINNED -> leaf.pinned().path();
				case PINNED_STUB -> leaf.stubFile();
				// The replayer's own resolution, not findNcFile: when the best stub does not replay (a
				// cycle through a legacy stem), the replay falls back to the best materialised file,
				// and the bundle must hold THAT file (⟨3,3,6⟩ smirnov13 vs its derived twin, 2026-12-25).
				case SHAPE_BEST, LEGACY_SHAPE_BEST -> {
					acc.moving = true;
					try {
						yield replayer.resolveShapeWithSource(leaf.shape()[0], leaf.shape()[1], leaf.shape()[2])
								.source();
					} catch (RuntimeException e) {
						acc.unknown.add(ref);
						yield null;
					}
				}
				default -> null;
			};
			if (file == null || !seen.add(file.toAbsolutePath().toString())) continue;
			acc.files.add(file.toAbsolutePath().normalize());
			try {
				JsonNode child = SchemeIO.parseJson(file.toFile());
				String h = SchemeIO.readHash(child);
				if (h != null) acc.hashes.add(h);
				// An explicit atom carrying a lineage is walked too: the bundle may hold it as its
				// lineage (when that replays to the same matrices), and then needs what it reads.
				if (SchemeIO.isStub(child) || child.has("lineage")) collect(child, lookup, replayer, acc, seen);
			} catch (IOException e) {
				acc.unknown.add(ref);
			}
		}
	}

	static boolean redistributable(UpstreamRepositoryRegistry.Registry registry, UpstreamPin pin) {
		Optional<UpstreamRepositoryRegistry.Entry> e = registry.publisherOf(pin);
		return e.isPresent() && !"none".equals(e.get().licence()) && !LICENCE_UNDER_REVIEW.contains(e.get().key());
	}

	private static void writeProvenance(ObjectNode row, Provenance prov, UpstreamRepositoryRegistry.Registry registry) {
		ArrayNode pins = row.putArray("pins");
		for (UpstreamPin p : prov.pins.values()) {
			ObjectNode o = pins.addObject();
			o.put("repo", p.repo());
			o.put("commit", p.commit());
			o.put("path", p.path());
			o.put("sha256", p.sha256());
			o.put("via", UpstreamPin.obtainedVia(p.sha256()).map(Enum::name).orElse("NOT_FETCHED"));
			Optional<UpstreamRepositoryRegistry.Entry> e = registry.publisherOf(p);
			o.put("publisher", e.map(UpstreamRepositoryRegistry.Entry::key).orElse("unregistered"));
			o.put("licence", e.map(UpstreamRepositoryRegistry.Entry::licence).orElse("unknown"));
			e.ifPresent(x -> o.put("citation", x.citation()));
		}
		if (!prov.vendored.isEmpty()) {
			ArrayNode v = row.putArray("vendored");
			prov.vendored.forEach(v::add);
		}
		if (!prov.unknown.isEmpty()) {
			ArrayNode u = row.putArray("unresolved_leaves");
			prov.unknown.forEach(u::add);
		}
	}

	/**
	 * One run's bundle: where it is written and the state that must not outlive the run (static, it
	 * leaked between two runs in one JVM: a second run skipped every path the first had written and
	 * reported the first run's stats as its own).
	 *
	 * @param dir      {@code out/bundle}
	 * @param bestRels catalog-relative paths of every catalog-best file (all shards): a bundled file
	 *                 outside it is an atom carried only because a lineage needs it, though it is not the
	 *                 best at its own format
	 * @param written  paths already written into the bundle by this run (atoms are shared by many schemes)
	 * @param stats    what the bundle holds, by {@code role/form}: {files, bytes}; each file counted once,
	 *                 when first written
	 */
	record Bundle(Path dir, Set<String> bestRels, Set<Path> written, Map<String, long[]> stats) {
		Bundle(Path dir, Set<String> bestRels) {
			this(dir, Set.copyOf(bestRels), java.util.concurrent.ConcurrentHashMap.newKeySet(),
					new java.util.concurrent.ConcurrentSkipListMap<>());
		}

		void tally(String key, long bytes) {
			long[] c = stats.computeIfAbsent(key, k -> new long[2]);
			synchronized (c) {
				c[0]++;
				c[1] += bytes;
			}
		}

		String write(Selected s, Provenance prov, FieldAwareLookup lookup, LineageReplayer replayer, ObjectNode row)
				throws IOException {
			return writeBundle(s, prov, lookup, replayer, this, row);
		}

		/**
		 * The bundle's contents, one line per {@code role/form} with its file count and JSON size:
		 * catalog-best schemes (pinned, lineage, explicit, explicit stored as its lineage), atoms carried
		 * only because a lineage needs them though they are not the best at their own format, and the
		 * third-party schemes its pins reach, converted to our own JSON.
		 */
		void logStats() {
			long files = 0, bytes = 0;
			StringBuilder sb = new StringBuilder("=== bundle contents (files, JSON size) ===");
			for (Map.Entry<String, long[]> e : stats.entrySet()) {
				sb.append(String.format("%n  %-40s %7d files %10.1f MB", e.getKey(), e.getValue()[0], e.getValue()[1] / 1e6));
				files += e.getValue()[0];
				bytes += e.getValue()[1];
			}
			sb.append(String.format("%n  %-40s %7d files %10.1f MB", "total", files, bytes / 1e6));
			log.info("{}", sb);
		}
	}

	/** A catalog file as bundled, and its form: pin, lineage, explicit, explicit-as-lineage, complex. */
	record BundledFile(byte[] bytes, String form) {}

	/**
	 * Bundle what REBUILDS the scheme, not its expansion: the scheme file and every catalog file its
	 * replay reads, at {@code bundle/schemes/<catalog path>}, and every pin it reaches, as the pinned
	 * schemes, converted to our own JSON, at {@code bundle/pins/<sha256>.json} ({@link UpstreamPin#converted}). A stub is bundled as is
	 * (its lineage). An explicit file carrying a lineage is bundled as that lineage when it replays to
	 * the same content hash ({@link #bundleForm}), else as its matrices. Replay the bundle offline with
	 * {@code --schemes-root=bundle/schemes} and {@code -Dmatmul.upstream.converted=bundle/pins
	 * -Dmatmul.upstream.sources=} ({@code TestReplaySnapshot}). Each path is written once per run.
	 * Returns the scheme's own bundle path; {@code bundle_files} lists everything its rebuild needs.
	 */
	static String writeBundle(Selected s, Provenance prov, FieldAwareLookup lookup, LineageReplayer replayer,
			Bundle bundle, ObjectNode row)
			throws IOException {
		Path bundleDir = bundle.dir();
		Path schemesRoot = schemesRoot(s);
		ArrayNode files = row.putArray("bundle_files");
		List<Path> catalogFiles = new ArrayList<>();
		catalogFiles.add(s.file().toAbsolutePath().normalize());
		catalogFiles.addAll(prov.files);
		String own = null;
		for (Path f : catalogFiles) {
			String catalogRel = relativeTo(schemesRoot, f);
			String rel = "schemes/" + catalogRel;
			boolean isScheme = own == null || bundle.bestRels().contains(catalogRel);
			if (own == null) own = rel;
			files.add(rel);
			Path out = bundleDir.resolve(rel);
			if (!bundle.written().add(out)) continue;
			Files.createDirectories(out.getParent());
			BundledFile b = bundleForm(f, lookup, replayer);
			Files.write(out, b.bytes());
			bundle.tally((isScheme ? "scheme" : "atom-not-best") + "/" + b.form(), b.bytes().length);
		}
		// Pins in OUR format (decoded, exact, sparse from the threshold up), not the upstream bytes: the
		// archive rebuilds with no network, holding each third-party scheme once, as we read it.
		// Replayed with -Dmatmul.upstream.converted=bundle/pins (UpstreamPin.readConverted checks the
		// content hash each file records; every stub then checks its own stamped hash).
		for (UpstreamPin pin : prov.pins.values()) {
			String rel = "pins/" + pin.sha256() + ".json";
			files.add(rel);
			Path out = bundleDir.resolve(rel);
			if (!bundle.written().add(out)) continue;
			Files.createDirectories(out.getParent());
			byte[] b = pin.converted(); // fetched from the cache, else the network: sha256-checked, then decoded
			Files.write(out, b);
			bundle.tally("pin/converted", b.length);
		}
		return own;
	}

	/**
	 * A catalog file as the bundle holds it: its bytes, except an explicit file carrying a lineage
	 * that replays to the same content hash, has no moving leaf and never leads back to itself, which
	 * becomes that lineage (a stub: matrices dropped,
	 * {@code hash} stamped). A lineage that does not reproduce the matrices keeps the matrices.
	 */
	static BundledFile bundleForm(Path f, FieldAwareLookup lookup, LineageReplayer replayer) throws IOException {
		byte[] bytes = Files.readAllBytes(f);
		JsonNode root = SchemeIO.parseJson(f.toFile());
		if (SchemeIO.isComplex(root)) return new BundledFile(bytes, "complex");
		if (SchemeIO.isStub(root)) {
			return new BundledFile(bytes, UpstreamPinStubs.pinOf(root).isPresent() ? "pin" : "lineage");
		}
		if (!root.has("lineage")) return new BundledFile(bytes, "explicit");
		BundledFile keep = new BundledFile(bytes, "explicit-with-lineage-kept");
		try {
			String explicitHash = SchemeIO.contentHash(SchemeIO.readBilinear(f.toFile()));
			// Its matrices stay when the lineage could replay differently inside the bundle: a moving
			// leaf (resolved as the best of the day among the files present), or a path back to itself
			// or to a same-content twin (in the catalog its matrices break that loop; as a stub it
			// would be a cycle: ⟨3,3,7⟩ 00460b6 → legacy ⟨3,3,6⟩ → derived d246191 → ⟨3,3,7⟩ 00460b6).
			Provenance reach = new Provenance();
			collect(root, lookup, replayer, reach, new LinkedHashSet<>());
			if (reach.moving || !reach.unknown.isEmpty() || reach.files.contains(f.toAbsolutePath().normalize())
					|| reach.hashes.contains(explicitHash)) {
				return keep;
			}
			ObjectNode stub = ((ObjectNode) root).deepCopy();
			for (String k : new String[] { "u", "v", "w", "U", "V", "W", "u_sparse", "v_sparse", "w_sparse" }) {
				stub.remove(k);
			}
			stub.put("scheme_type", "stub");
			stub.put("hash", explicitHash);
			Path tmp = Files.createTempFile("bundle-stub-", ".json");
			try {
				Files.writeString(tmp, eu.solven.matmul.catalog.MatrixJsonFormatter.format(stub));
				String replayed = SchemeIO.contentHash(replayer.replayFromFile(tmp.toFile()));
				if (!replayed.equals(explicitHash)) return keep;
				return new BundledFile(Files.readAllBytes(tmp), "explicit-as-lineage");
			} finally {
				Files.deleteIfExists(tmp);
			}
		} catch (RuntimeException e) {
			log.debug("{}: lineage does not replay, bundled explicit: {}", f, e.toString());
			return keep;
		}
	}

	/** The catalog's {@code schemes/} directory a selected file sits in (its {@code rel} is relative to it). */
	static Path schemesRoot(Selected s) {
		Path abs = s.file().toAbsolutePath().normalize();
		Path rel = Path.of(s.rel());
		Path root = abs;
		for (int i = 0; i < rel.getNameCount(); i++) root = root.getParent();
		return root;
	}

	static String relativeTo(Path root, Path f) {
		Path abs = f.toAbsolutePath().normalize();
		return abs.startsWith(root) ? root.relativize(abs).toString().replace('\\', '/') : abs.getFileName().toString();
	}

	/** Above ~70 % heap, drop the lookup's decoded-scheme cache (big pins decoded once stay there). */
	private static void relieveMemory() {
		Runtime rt = Runtime.getRuntime();
		long used = rt.totalMemory() - rt.freeMemory();
		if (used > 0.7 * rt.maxMemory()) {
			FieldAwareLookup.invalidateCache();
		}
	}

	private static long countEntries(Path dir) {
		if (!Files.isDirectory(dir)) return 0;
		try (Stream<Path> s = Files.list(dir)) {
			return s.count();
		} catch (IOException e) {
			return -1;
		}
	}

	private static String arg(List<String> argv, String key, String dflt) {
		for (String a : argv) {
			if (a.startsWith(key + "=")) return a.substring(key.length() + 1);
		}
		return dflt;
	}

	/** For tests: the selection over a root, all dimensions. */
	static List<Selected> selectAll(Path root) throws IOException {
		return select(root, 1, Integer.MAX_VALUE, new AtomicInteger());
	}
}
