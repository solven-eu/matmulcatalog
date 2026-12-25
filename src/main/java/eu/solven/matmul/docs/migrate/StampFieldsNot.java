package eu.solven.matmul.docs.migrate;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.Map;
import java.util.Optional;
import java.util.TreeMap;
import java.util.concurrent.ConcurrentHashMap;
import java.util.concurrent.ForkJoinPool;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.concurrent.atomic.AtomicLong;
import java.util.stream.Stream;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.FieldRefutation;
import eu.solven.matmul.catalog.MatrixJsonFormatter;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.io.UpstreamPin;
import eu.solven.matmul.io.UpstreamPinStubs;
import eu.solven.matmul.search.LineageReplayer;
import lombok.extern.slf4j.Slf4j;
import tools.jackson.databind.JsonNode;
import tools.jackson.databind.json.JsonMapper;
import tools.jackson.databind.node.ArrayNode;
import tools.jackson.databind.node.ObjectNode;

/**
 * Stamps every scheme's {@code fields_not[]} with exactly the fields its coefficients refute
 * ({@link FieldRefutation}) — a proof per field, never the complement of {@code fields[]}.
 *
 * <p>Coefficients come from: the file itself (explicit schemes, complex included); the pinned
 * upstream bytes (pin stubs, from the local cache {@code ~/.cache/matmulcatalog/upstream}, unless
 * {@code --download}); the lineage replay for derived stubs whose largest dimension is at most
 * {@code --max-stub-dim} (default: no cap — measured 2026-12-25 at ~0.5 s per stub up to ⟨32,32,32⟩,
 * since only a denominator scan follows the replay), accepted only when the replay reproduces the
 * recorded rank and content hash (a stub whose lineage has moved replays another scheme).
 * Otherwise no coefficients: a scheme claiming every field gets {@code fields_not: []} (nothing can
 * be refuted without contradicting the claim), any other has its {@code fields_not} key removed
 * ("not established"). Refutations are never inferred from a lineage's leaves: a composition can
 * cancel a leaf's denominators. Non-bilinear schemes are left alone.</p>
 *
 * <p>A refuted field the scheme claims is an <b>over-claim</b>: listed in the report, left in
 * {@code fields[]} (never silently fixed), and kept out of {@code fields_not}, so
 * {@code fields ∩ fields_not = ∅} holds whatever the verdict.</p>
 *
 * <p>Only the {@code fields_not} key changes (a new key lands right after {@code fields}); a file
 * that is not canonical on disk is skipped and reported, so the diff never carries a reformat.</p>
 *
 * <p>Flags: {@code --execute} (default dry-run), {@code --report=PATH} (TSV of every change and
 * over-claim), {@code --changed-list=PATH} (one changed file per line, for
 * {@code ReformatSchemes --check @PATH}), {@code --threads=N} (default 4), {@code --max-stub-dim=N},
 * {@code --verify-claims=always|small|never} (default small: residual-check claimed fields too when
 * the largest dimension is ≤ 16), {@code --schemes-root=DIR}, {@code --files=PATH} (one scheme per
 * line instead of the whole tree), {@code --download}.</p>
 *
 * <pre>MAVEN_OPTS="-Xmx8g -XX:+HeapDumpOnOutOfMemoryError -XX:HeapDumpPath=target/oom-dumps/" \
 *     mvn -q -ntp exec:java -Dexec.mainClass=eu.solven.matmul.docs.migrate.StampFieldsNot \
 *     -Dexec.args="--report=target/fields-not.tsv --changed-list=target/fields-not.changed"</pre>
 */
@Slf4j
public final class StampFieldsNot {

	private static final Path SCHEMES_ROOT = Path.of("src/main/resources/catalog/schemes");
	private static final JsonMapper MAPPER = JsonMapper.builder().build();
	private static final int SMALL_DIM = 16;

	private StampFieldsNot() {}

	/** Where a scheme's coefficients came from (or why there are none). */
	enum Source {
		EXPLICIT, COMPLEX, PIN, REPLAY, NONE_LARGE_STUB, NONE_PIN_MISS, NONE_REPLAY_DRIFT, NONE_ERROR, NON_BILINEAR
	}

	/** One file's outcome: the target {@code fields_not} (null = key absent). */
	record Outcome(Source source, List<String> target, List<String> overclaims, Map<String, String> reasons) {}

	record Todo(Path file, long weight) {}

	public static void main(String[] args) throws Exception {
		List<String> a = List.of(args);
		boolean execute = a.contains("--execute");
		boolean download = a.contains("--download");
		int threads = intArg(a, "--threads=", 4);
		int maxStubDim = intArg(a, "--max-stub-dim=", Integer.MAX_VALUE);
		String verifyClaims = strArg(a, "--verify-claims=", "small");
		Path root = Path.of(strArg(a, "--schemes-root=", SCHEMES_ROOT.toString()));
		String report = strArg(a, "--report=", null);
		String changedList = strArg(a, "--changed-list=", null);
		String filesList = strArg(a, "--files=", null);

		List<Todo> todo = new ArrayList<>();
		if (filesList != null) {
			for (String l : Files.readAllLines(Path.of(filesList))) {
				if (!l.isBlank()) todo.add(new Todo(Path.of(l.strip()), Files.size(Path.of(l.strip()))));
			}
		} else {
			try (Stream<Path> walk = Files.walk(root)) {
				for (Path f : walk.filter(p -> p.toString().endsWith(".json")).sorted().toList()) {
					todo.add(new Todo(f, Files.size(f)));
				}
			}
		}
		long totalWeight = todo.stream().mapToLong(Todo::weight).sum();
		log.info("StampFieldsNot: {} files under {} (threads={}, max-stub-dim={}, verify-claims={}, execute={})",
				todo.size(), root, threads, maxStubDim, verifyClaims, execute);

		Context ctx = new Context(maxStubDim, verifyClaims, download);
		Map<Source, AtomicInteger> bySource = new ConcurrentHashMap<>();
		Map<String, AtomicInteger> byRefuted = new ConcurrentHashMap<>();
		Map<String, AtomicInteger> transitions = new ConcurrentHashMap<>();
		List<String> changed = Collections.synchronizedList(new ArrayList<>());
		List<String> lines = Collections.synchronizedList(new ArrayList<>());
		List<String> overclaims = Collections.synchronizedList(new ArrayList<>());
		List<String> skipped = Collections.synchronizedList(new ArrayList<>());
		AtomicInteger done = new AtomicInteger();
		AtomicLong doneWeight = new AtomicLong();
		long t0 = System.nanoTime();
		ForkJoinPool pool = new ForkJoinPool(threads);
		try {
			pool.submit(() -> todo.parallelStream().forEach(t -> {
				try {
					String existing = Files.readString(t.file());
					ObjectNode node = (ObjectNode) MAPPER.readTree(existing);
					Outcome o = outcome(t.file(), node, ctx);
					bySource.computeIfAbsent(o.source(), k -> new AtomicInteger()).incrementAndGet();
					if (o.target() != null) {
						for (String f : o.target()) byRefuted.computeIfAbsent(f, k -> new AtomicInteger()).incrementAndGet();
					}
					if (!o.overclaims().isEmpty()) {
						overclaims.add(t.file() + "\t" + SchemeIO.fieldTags(node) + "\t" + o.overclaims() + "\t"
								+ o.reasons());
					}
					List<String> before = node.has("fields_not") ? strings(node.get("fields_not")) : null;
					String formatted = withFieldsNot(node, o.target());
					if (formatted == null) return; // unchanged
					if (!MatrixJsonFormatter.format(existing).equals(existing)) {
						skipped.add(t.file() + "\tnot canonical on disk");
						return;
					}
					transitions.computeIfAbsent(label(before) + " → " + label(o.target()), k -> new AtomicInteger())
							.incrementAndGet();
					changed.add(t.file().toString());
					lines.add(t.file() + "\t" + o.source() + "\t" + SchemeIO.fieldTags(node) + "\t" + label(before)
							+ "\t" + label(o.target()) + "\t" + o.reasons());
					if (execute) {
						Files.writeString(t.file(), formatted);
						FieldAwareLookup.onSchemeWritten(t.file().toFile());
					}
				} catch (Exception | OutOfMemoryError e) {
					bySource.computeIfAbsent(Source.NONE_ERROR, k -> new AtomicInteger()).incrementAndGet();
					skipped.add(t.file() + "\terror: " + e);
					log.warn("[ERR] {}: {}", t.file(), e.toString());
				} finally {
					int d = done.incrementAndGet();
					long w = doneWeight.addAndGet(t.weight());
					if (d % 500 == 0 || d == todo.size()) {
						long ms = (System.nanoTime() - t0) / 1_000_000L;
						// Weighted by file size (pins are tiny but decode big; the cache read dominates
						// either way): a count-based rate would mislead on the heavy tail.
						long eta = w == 0 ? -1 : (long) (ms * (double) (totalWeight - w) / w / 1000);
						log.info("[progress] {}/{} processed ({} changed, {} over-claims) {}ms elapsed, ~{}s remaining",
								d, todo.size(), changed.size(), overclaims.size(), ms, eta);
					}
				}
			})).get();
		} finally {
			pool.shutdown();
		}

		log.info("== coefficient source ==");
		new TreeMap<>(bySource).forEach((k, v) -> log.info("  {}: {}", k, v.get()));
		log.info("== refuted field (in the stamped fields_not) ==");
		for (String f : FieldRefutation.UNIVERSE) {
			log.info("  ¬{}: {}", f, byRefuted.getOrDefault(f, new AtomicInteger()).get());
		}
		log.info("== fields_not transitions (changed files) ==");
		new TreeMap<>(transitions).forEach((k, v) -> log.info("  {}  ×{}", k, v.get()));
		log.info("== over-claims (claimed field refuted by the coefficients): {} ==", overclaims.size());
		Collections.sort(overclaims);
		overclaims.forEach(s -> log.warn("  OVERCLAIM {}", s));
		Collections.sort(skipped);
		skipped.forEach(s -> log.warn("  SKIPPED {}", s));
		log.info("StampFieldsNot: {} files, {} changed, {} over-claims, {} skipped, execute={}", todo.size(),
				changed.size(), overclaims.size(), skipped.size(), execute);
		if (report != null) {
			List<String> out = new ArrayList<>();
			out.add("# changed: file\tsource\tfields\tfields_not before\tfields_not after\treasons");
			Collections.sort(lines);
			out.addAll(lines);
			out.add("# over-claims: file\tfields\trefuted claims\treasons");
			out.addAll(overclaims);
			out.add("# skipped");
			out.addAll(skipped);
			Files.write(Path.of(report), out);
		}
		if (changedList != null) {
			Collections.sort(changed);
			Files.write(Path.of(changedList), changed);
		}
	}

	/** Lazily-built replay machinery (only when a small stub needs it) and the run's options. */
	static final class Context {
		final int maxStubDim;
		final String verifyClaims;
		final boolean download;
		private volatile LineageReplayer replayer;

		Context(int maxStubDim, String verifyClaims, boolean download) {
			this.maxStubDim = maxStubDim;
			this.verifyClaims = verifyClaims;
			this.download = download;
		}

		LineageReplayer replayer() {
			if (replayer == null) {
				synchronized (this) {
					if (replayer == null) replayer = LineageReplayer.withDefaultPool(new FieldAwareLookup("Q"));
				}
			}
			return replayer;
		}

		boolean verify(int maxDim) {
			return switch (verifyClaims) {
				case "always" -> true;
				case "never" -> false;
				default -> maxDim <= SMALL_DIM;
			};
		}
	}

	/** The target {@code fields_not} of one scheme and where its evidence came from. */
	static Outcome outcome(Path file, JsonNode node, Context ctx) throws IOException {
		List<String> claimed = SchemeIO.fieldTags(node);
		if (SchemeIO.isNonBilinear(node)) return none(Source.NON_BILINEAR, node, claimed, true);
		int maxDim = maxDim(node);
		if (SchemeIO.isComplex(node)) {
			FieldRefutation.Verdict v = FieldRefutation.refute(SchemeIO.readComplex(node), claimed);
			return new Outcome(Source.COMPLEX, v.fieldsNot(claimed), v.overclaims(), v.reasons());
		}
		NonCubicBilinearAlgorithm alg;
		Source src;
		if (!SchemeIO.isStub(node)) {
			alg = SchemeIO.read(node);
			src = Source.EXPLICIT;
		} else {
			Optional<UpstreamPin> pin = UpstreamPinStubs.pinOf(node);
			if (pin.isPresent()) {
				if (!ctx.download && !Files.isRegularFile(UpstreamPin.cacheDir().resolve(pin.get().sha256()))) {
					return none(Source.NONE_PIN_MISS, node, claimed, false);
				}
				alg = pin.get().build();
				src = Source.PIN;
			} else if (maxDim <= ctx.maxStubDim) {
				try {
					alg = ctx.replayer().replayFromFile(file.toFile());
				} catch (RuntimeException e) {
					log.warn("[REPLAY-FAIL] {}: {}", file, e.toString());
					return none(Source.NONE_REPLAY_DRIFT, node, claimed, false);
				}
				String hash = SchemeIO.readHash(node);
				if (alg.r != node.path("m").asInt()
						|| (hash != null && !hash.isEmpty() && !hash.equals(SchemeIO.contentHash(alg)))) {
					// The replay is another scheme than the one recorded: its coefficients prove nothing here.
					log.warn("[REPLAY-DRIFT] {}: replays r={} hash={} (recorded m={} hash={})", file, alg.r,
							SchemeIO.contentHash(alg), node.path("m").asInt(), hash);
					return none(Source.NONE_REPLAY_DRIFT, node, claimed, false);
				}
				src = Source.REPLAY;
			} else {
				return none(Source.NONE_LARGE_STUB, node, claimed, false);
			}
		}
		FieldRefutation.Verdict v = FieldRefutation.refute(alg, claimed, ctx.verify(maxDim));
		return new Outcome(src, v.fieldsNot(claimed), v.overclaims(), v.reasons());
	}

	/**
	 * No coefficients: claiming every field leaves nothing refutable ({@code []}); otherwise the key
	 * is absent. {@code keep} leaves the file as it is (non-bilinear schemes).
	 */
	private static Outcome none(Source s, JsonNode node, List<String> claimed, boolean keep) {
		List<String> target;
		if (keep) {
			target = node.has("fields_not") ? strings(node.get("fields_not")) : null;
		} else {
			target = claimed.containsAll(FieldRefutation.UNIVERSE) ? List.of() : null;
		}
		return new Outcome(s, target, List.of(), Map.of());
	}

	/**
	 * The canonical file text with {@code fields_not} set to {@code target} (null: removed), or
	 * null when that is what the file already holds. A new key goes right after {@code fields}.
	 */
	static String withFieldsNot(ObjectNode node, List<String> target) {
		JsonNode cur = node.get("fields_not");
		if (target == null ? cur == null : (cur != null && strings(cur).equals(target))) return null;
		ObjectNode out = node.objectNode();
		boolean placed = false;
		for (Map.Entry<String, JsonNode> e : node.properties()) {
			String k = e.getKey();
			if (k.equals("fields_not")) {
				if (target != null) {
					out.set(k, array(node, target));
					placed = true;
				}
				continue;
			}
			out.set(k, e.getValue());
			if (k.equals("fields") && target != null && !node.has("fields_not")) {
				out.set("fields_not", array(node, target));
				placed = true;
			}
		}
		if (target != null && !placed) out.set("fields_not", array(node, target));
		return MatrixJsonFormatter.format(out);
	}

	private static ArrayNode array(ObjectNode node, List<String> values) {
		ArrayNode arr = node.arrayNode();
		values.forEach(arr::add);
		return arr;
	}

	static List<String> strings(JsonNode arr) {
		List<String> out = new ArrayList<>();
		if (arr != null && arr.isArray()) arr.forEach(e -> out.add(e.asString()));
		return out;
	}

	private static String label(List<String> l) {
		return l == null ? "absent" : l.toString();
	}

	private static int maxDim(JsonNode node) {
		JsonNode n = node.path("n");
		return Math.max(n.path(0).asInt(), Math.max(n.path(1).asInt(), n.path(2).asInt()));
	}

	private static int intArg(List<String> a, String prefix, int dflt) {
		return a.stream().filter(s -> s.startsWith(prefix)).map(s -> Integer.parseInt(s.substring(prefix.length())))
				.findFirst().orElse(dflt);
	}

	private static String strArg(List<String> a, String prefix, String dflt) {
		return a.stream().filter(s -> s.startsWith(prefix)).map(s -> s.substring(prefix.length())).findFirst()
				.orElse(dflt);
	}
}
