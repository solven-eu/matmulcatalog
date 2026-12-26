package eu.solven.matmul.docs.migrate;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.Map;
import java.util.Optional;
import java.util.TreeMap;
import java.util.concurrent.ConcurrentHashMap;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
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
import eu.solven.matmul.verifiers.Verifier;
import lombok.extern.slf4j.Slf4j;
import tools.jackson.databind.JsonNode;
import tools.jackson.databind.json.JsonMapper;
import tools.jackson.databind.node.ArrayNode;
import tools.jackson.databind.node.ObjectNode;

/**
 * Widens {@code fields[]} with the fields a scheme's own coefficients PROVE, among those in neither
 * {@code fields} nor {@code fields_not} (the "not established" ones). The upward sibling of
 * {@link StampFieldsNot}: same coefficient sources, same exactness, never a heuristic.
 *
 * <p>Rule, on exact rationals only (never doubles):</p>
 * <ul>
 *   <li>{@code Q, R, C}: the exact characteristic-0 identity ({@link Verifier#isExactNonCubic}) holds;</li>
 *   <li>{@code Z}: that identity holds and every coefficient is an integer;</li>
 *   <li>{@code F_p}: no reduced denominator is divisible by p, and either that identity holds (it then
 *       lives in {@code Z_(p)}, which maps onto F_p) or the exact residual mod p
 *       ({@link Verifier#residualNonCubicFp}) is zero.</li>
 * </ul>
 * <p>{@code --char0-from-claim} (the heavy-stub pass): for a stub whose replay reproduces its
 * recorded rank and content hash, or a pin stub (bytes checked against the pinned sha256), that
 * already claims a characteristic-0 field, the identity is taken from that claim instead of being
 * recomputed ({@link FieldRefutation#provenGivenChar0}): {@code Z} from integer coefficients,
 * {@code F_p} from denominators coprime to p, {@code Q} from an {@code R}/{@code C} claim with
 * rational coefficients. Exact given the premise, never a heuristic — and no stronger than the claim
 * it extends: the stub's fields already assert char-0 validity (for a derived stub, on the
 * soundness of its composition over valid leaves; for a pin, on the import's exact gate), and the
 * hash check makes sure the coefficients read are the ones that claim is about. The exact residual
 * on a ⟨28..32⟩ stub takes minutes, which stopped the first pass after ~3,000 of 5,082 stubs above
 * dimension 16; the replay and the denominator scan take milliseconds. A stub claiming F2/F3 only is
 * not covered (there F_p validity says nothing about Q) and keeps the residual.</p>
 *
 * <p>{@code --also-fields-not}: from the same coefficients, also stamp {@code fields_not} with what
 * they refute ({@link StampFieldsNot}'s rule, {@link FieldRefutation#refute} without re-verifying
 * claims), so one replay serves both stamps; a scheme with no undetermined field but no
 * {@code fields_not} key is then processed too. Over-claims are reported, never resolved.</p>
 *
 * <p>A numerical (raw-double) coefficient blocks everything. A field in {@code fields_not} is never
 * considered (the two lists stay disjoint). {@code ZT} is not a field: the manifest computes it.
 * Complex, commutative and non-bilinear schemes are left alone.</p>
 *
 * <p>Coefficients: the file itself (explicit), the pinned upstream bytes (pin stubs, local cache
 * unless {@code --download}), or the lineage replay for derived stubs whose largest dimension is at
 * most {@code --max-stub-dim} (default {@link FieldAwareLookup#stubReplayCap()}), accepted only when
 * the replay reproduces the recorded rank and content hash. Only the {@code fields} key changes; a
 * file that is not canonical on disk is skipped and reported.</p>
 *
 * <p>Flags: {@code --execute} (default dry-run), {@code --report=PATH} (TSV: file, shape, rank,
 * coefficient source, fields before, fields after, added, reason), {@code --changed-list=PATH},
 * {@code --threads=N} (default 4), {@code --max-stub-dim=N}, {@code --min-stub-dim=N} (skip stubs at
 * or below N: a second pass over the large ones), {@code --files=PATH}, {@code --schemes-root=DIR},
 * {@code --download}, {@code --light-first} (smallest predicted work first), {@code --budget-minutes=N}
 * (tasks starting after N minutes are skipped and reported as {@code NONE_BUDGET}).</p>
 *
 * <pre>MAVEN_OPTS="-Xmx6g -XX:+HeapDumpOnOutOfMemoryError -XX:HeapDumpPath=target/oom-dumps/" \
 *     mvn -q -ntp exec:java -Dexec.mainClass=eu.solven.matmul.docs.migrate.WidenProvenFields \
 *     -Dexec.args="--report=target/widen-fields.tsv --changed-list=target/widen-fields.changed"</pre>
 */
@Slf4j
public final class WidenProvenFields {

	private static final Path SCHEMES_ROOT = Path.of("src/main/resources/catalog/schemes");
	private static final JsonMapper MAPPER = JsonMapper.builder().build();

	private WidenProvenFields() {}

	enum Source {
		EXPLICIT, PIN, REPLAY, NOTHING_TO_WIDEN, SKIPPED_KIND, NONE_LARGE_STUB, NONE_PIN_MISS, NONE_REPLAY_DRIFT,
		NONE_NUMERICAL, NONE_BUDGET, NONE_ERROR
	}

	/** One file's outcome: the fields proven and not yet claimed (empty: no change). */
	record Outcome(Source source, List<String> added, String reason, List<String> fieldsNot, List<String> overclaims) {
		Outcome(Source source, List<String> added, String reason) {
			this(source, added, reason, null, List.of());
		}

		static Outcome none(Source s) {
			return new Outcome(s, List.of(), "");
		}

		/** This outcome plus the {@code fields_not} its coefficients prove (null: leave the key alone). */
		Outcome withFieldsNot(List<String> target, List<String> over) {
			return new Outcome(source, added, reason, target, over);
		}
	}

	record Todo(Path file, long weight) {}

	/** The undetermined fields: in neither {@code fields} nor {@code fields_not}. */
	static List<String> undetermined(JsonNode node) {
		List<String> claimed = SchemeIO.fieldTags(node);
		List<String> refuted = StampFieldsNot.strings(node.get("fields_not"));
		List<String> out = new ArrayList<>();
		for (String f : FieldRefutation.UNIVERSE) {
			if (!claimed.contains(f) && !refuted.contains(f)) out.add(f);
		}
		return out;
	}

	/**
	 * The fields of {@code candidates} that {@code alg}'s exact coefficients prove, in canonical order,
	 * with a one-line reason per field. The characteristic-0 identity is checked only when a
	 * characteristic-0 field could be gained (it costs ten times the residual mod p on a ⟨32,32,32⟩);
	 * an F_p alone is proven by its own exact residual mod p.
	 */
	static Outcome prove(NonCubicBilinearAlgorithm alg, List<String> candidates, Source src) {
		return prove(alg, candidates, src, false);
	}

	/**
	 * @param char0Premise the scheme's characteristic-0 validity is taken as given (its own claim,
	 *                     see {@link #outcome}): no residual is computed, every reason says so
	 */
	static Outcome prove(NonCubicBilinearAlgorithm alg, List<String> candidates, Source src, boolean char0Premise) {
		FieldRefutation.Denominators d = FieldRefutation.denominators(alg);
		if (d.numerical()) return Outcome.none(Source.NONE_NUMERICAL);
		if (char0Premise) {
			List<String> proven = FieldRefutation.provenGivenChar0(d);
			List<String> added = new ArrayList<>();
			List<String> why = new ArrayList<>();
			for (String f : FieldRefutation.UNIVERSE) {
				if (!candidates.contains(f) || !proven.contains(f)) continue;
				added.add(f);
				why.add(switch (f) {
					case "Z" -> "Z: integer coefficients";
					case "F2", "F3" -> f + ": no denominator divisible by " + f.substring(1);
					default -> f + ": rational coefficients";
				});
			}
			String reason = added.isEmpty() ? ""
					: String.join("; ", why) + " (given the claimed char-0 validity; replay = recorded hash)";
			return new Outcome(src, List.copyOf(added), reason);
		}
		boolean needChar0 = candidates.contains("Q") || candidates.contains("R") || candidates.contains("C")
				|| (candidates.contains("Z") && !d.nonInteger());
		boolean char0 = needChar0 && Verifier.isExactNonCubic(alg);
		List<String> added = new ArrayList<>();
		List<String> why = new ArrayList<>();
		for (String f : FieldRefutation.UNIVERSE) {
			if (!candidates.contains(f)) continue;
			switch (f) {
				case "Z" -> {
					if (char0 && !d.nonInteger()) {
						added.add(f);
						why.add("Z: exact char-0 identity, integer coefficients");
					}
				}
				case "F2", "F3" -> {
					int p = f.equals("F2") ? 2 : 3;
					if (p == 2 ? d.den2() : d.den3()) break;
					if (char0) {
						added.add(f);
						why.add(f + ": exact char-0 identity, no denominator divisible by " + p);
					} else if (Verifier.residualNonCubicFp(alg, p).exact()) {
						added.add(f);
						why.add(f + ": exact residual mod " + p + " is zero");
					}
				}
				default -> {
					if (char0) {
						added.add(f);
						why.add(f + ": exact char-0 identity");
					}
				}
			}
		}
		return new Outcome(src, List.copyOf(added), String.join("; ", why));
	}

	/** One scheme: its undetermined fields, its coefficients if they are needed, the proven ones. */
	static Outcome outcome(Path file, JsonNode node, StampFieldsNot.Context ctx, int minStubDim)
			throws java.io.IOException {
		if (SchemeIO.isNonBilinear(node) || SchemeIO.isComplex(node) || node.path("commutative").asBoolean(false)) {
			return Outcome.none(Source.SKIPPED_KIND);
		}
		List<String> candidates = undetermined(node);
		// --also-fields-not: a scheme still lacking fields_not is worth its coefficients too.
		if (candidates.isEmpty() && !(ctx.alsoFieldsNot && !node.has("fields_not"))) {
			return Outcome.none(Source.NOTHING_TO_WIDEN);
		}
		int maxDim = maxDim(node);
		NonCubicBilinearAlgorithm alg;
		Source src;
		if (!SchemeIO.isStub(node)) {
			alg = SchemeIO.read(node);
			src = Source.EXPLICIT;
		} else {
			Optional<UpstreamPin> pin = UpstreamPinStubs.pinOf(node);
			if (pin.isPresent()) {
				if (!ctx.download && !Files.isRegularFile(UpstreamPin.cacheDir().resolve(pin.get().sha256()))) {
					return Outcome.none(Source.NONE_PIN_MISS);
				}
				alg = pin.get().build();
				src = Source.PIN;
			} else if (maxDim <= ctx.maxStubDim && maxDim > minStubDim) {
				try {
					alg = ctx.replayer().replayFromFile(file.toFile());
				} catch (RuntimeException e) {
					log.warn("[REPLAY-FAIL] {}: {}", file, e.toString());
					return Outcome.none(Source.NONE_REPLAY_DRIFT);
				}
				String hash = SchemeIO.readHash(node);
				if (alg.r != node.path("m").asInt()
						|| (hash != null && !hash.isEmpty() && !hash.equals(SchemeIO.contentHash(alg)))) {
					log.warn("[REPLAY-DRIFT] {}: replays r={} (recorded m={})", file, alg.r, node.path("m").asInt());
					return Outcome.none(Source.NONE_REPLAY_DRIFT);
				}
				src = Source.REPLAY;
			} else {
				return Outcome.none(Source.NONE_LARGE_STUB);
			}
		}
		// The premise (--char0-from-claim): a stub's coefficients are replayed (to the recorded hash)
		// or decoded (a pin), so they are the ones its claim is about; that claim names a char-0
		// field, so Z / F_p follow from the denominators without the residual (minutes on a
		// ⟨28..32⟩). Explicit schemes are cheap to verify and keep the residual.
		boolean premise = ctx.char0FromClaim && src != Source.EXPLICIT
				&& FieldRefutation.claimsChar0(SchemeIO.fieldTags(node));
		Outcome o = prove(alg, candidates, src, premise);
		if (!ctx.alsoFieldsNot || o.source() == Source.NONE_NUMERICAL) return o;
		// The same coefficients, the other direction (StampFieldsNot's rule): what they refute among the
		// fields claimed after widening. With a char-0 claim and no claim re-verified, FieldRefutation
		// reads denominators only — one replay serves both stamps.
		List<String> claimed = new ArrayList<>(SchemeIO.fieldTags(node));
		for (String f : o.added()) if (!claimed.contains(f)) claimed.add(f);
		FieldRefutation.Verdict v = FieldRefutation.refute(alg, claimed, false);
		return o.withFieldsNot(v.fieldsNot(claimed), v.overclaims());
	}

	/** The canonical file text with {@code added} merged into {@code fields} (canonical order), or null. */
	static String withFields(ObjectNode node, List<String> added) {
		if (added.isEmpty()) return null;
		List<String> cur = SchemeIO.fieldTags(node);
		List<String> next = new ArrayList<>();
		for (String f : FieldRefutation.UNIVERSE) if (cur.contains(f) || added.contains(f)) next.add(f);
		for (String f : cur) if (!next.contains(f)) next.add(f); // a non-universe tag keeps its place at the end
		if (next.equals(cur)) return null;
		ObjectNode out = node.objectNode();
		boolean placed = false;
		for (Map.Entry<String, JsonNode> e : node.properties()) {
			if (e.getKey().equals("fields")) {
				ArrayNode arr = node.arrayNode();
				next.forEach(arr::add);
				out.set("fields", arr);
				placed = true;
			} else {
				out.set(e.getKey(), e.getValue());
			}
		}
		if (!placed) return null; // no fields key: not this tool's business
		return MatrixJsonFormatter.format(out);
	}

	public static void main(String[] args) throws Exception {
		List<String> a = List.of(args);
		boolean execute = a.contains("--execute");
		int threads = intArg(a, "--threads=", 4);
		int maxStubDim = intArg(a, "--max-stub-dim=", FieldAwareLookup.stubReplayCap());
		int minStubDim = intArg(a, "--min-stub-dim=", 0);
		Path root = Path.of(strArg(a, "--schemes-root=", SCHEMES_ROOT.toString()));
		String report = strArg(a, "--report=", null);
		String changedList = strArg(a, "--changed-list=", null);
		String filesList = strArg(a, "--files=", null);

		List<Todo> todo = new ArrayList<>();
		List<Path> paths = new ArrayList<>();
		if (filesList != null) {
			for (String l : Files.readAllLines(Path.of(filesList))) if (!l.isBlank()) paths.add(Path.of(l.strip()));
		} else {
			try (Stream<Path> walk = Files.walk(root)) {
				paths.addAll(walk.filter(p -> p.toString().endsWith(".json")).sorted().toList());
			}
		}
		for (Path p : paths) todo.add(new Todo(p, StampFieldsNot.weight(p)));
		// Heaviest first balances the threads; light first covers the most files within a budget.
		boolean lightFirst = a.contains("--light-first");
		todo.sort((x, y) -> lightFirst ? Long.compare(x.weight(), y.weight()) : Long.compare(y.weight(), x.weight()));
		long budgetMinutes = intArg(a, "--budget-minutes=", 0);
		long deadline = budgetMinutes <= 0 ? Long.MAX_VALUE : System.nanoTime() + budgetMinutes * 60_000_000_000L;
		long totalWeight = todo.stream().mapToLong(Todo::weight).sum();
		log.info("WidenProvenFields: {} files (threads={}, stub dims ({}, {}], execute={})", todo.size(), threads,
				minStubDim, maxStubDim, execute);

		StampFieldsNot.Context ctx = new StampFieldsNot.Context(maxStubDim, "never", a.contains("--download"));
		ctx.char0FromClaim = a.contains("--char0-from-claim");
		ctx.alsoFieldsNot = a.contains("--also-fields-not");
		Map<Source, AtomicInteger> bySource = new ConcurrentHashMap<>();
		Map<String, AtomicInteger> byAdded = new ConcurrentHashMap<>();
		List<String> changed = Collections.synchronizedList(new ArrayList<>());
		List<String> lines = Collections.synchronizedList(new ArrayList<>());
		List<String> skipped = Collections.synchronizedList(new ArrayList<>());
		List<String> budgetSkipped = Collections.synchronizedList(new ArrayList<>());
		List<String> overclaims = Collections.synchronizedList(new ArrayList<>());
		AtomicInteger fieldsNotStamped = new AtomicInteger();
		AtomicLong lastLog = new AtomicLong(System.nanoTime());
		AtomicInteger done = new AtomicInteger();
		AtomicLong doneWeight = new AtomicLong();
		long t0 = System.nanoTime();
		java.util.function.Consumer<Todo> work = t -> {
			try {
				String existing = Files.readString(t.file());
				ObjectNode node = (ObjectNode) MAPPER.readTree(existing);
				// Past the budget, a task records itself as skipped (never killed mid-write).
				Outcome o = System.nanoTime() > deadline ? Outcome.none(Source.NONE_BUDGET)
						: outcome(t.file(), node, ctx, minStubDim);
				bySource.computeIfAbsent(o.source(), k -> new AtomicInteger()).incrementAndGet();
				if (o.source() == Source.NONE_BUDGET) budgetSkipped.add(t.file().toString());
				String formatted = withFields(node, o.added());
				if (!o.overclaims().isEmpty()) overclaims.add(t.file() + "\t" + o.overclaims());
				if (o.fieldsNot() != null) {
					ObjectNode base = formatted == null ? node : (ObjectNode) MAPPER.readTree(formatted);
					String withNot = StampFieldsNot.withFieldsNot(base, o.fieldsNot());
					if (withNot != null) {
						formatted = withNot;
						fieldsNotStamped.incrementAndGet();
					}
				}
				if (formatted == null) return;
				if (!MatrixJsonFormatter.format(existing).equals(existing)) {
					skipped.add(t.file() + "\tnot canonical on disk");
					return;
				}
				o.added().forEach(f -> byAdded.computeIfAbsent(f, k -> new AtomicInteger()).incrementAndGet());
				JsonNode n = node.path("n");
				changed.add(t.file().toString());
				lines.add(t.file() + "\t" + n.path(0).asInt() + "x" + n.path(1).asInt() + "x" + n.path(2).asInt() + "\t"
						+ node.path("m").asInt() + "\t" + o.source() + "\t" + SchemeIO.fieldTags(node) + "\t"
						+ SchemeIO.fieldTags(MAPPER.readTree(formatted)) + "\t" + o.added() + "\t" + o.reason()
						+ (o.fieldsNot() == null ? "" : "\tfields_not=" + o.fieldsNot()));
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
				long now = System.nanoTime();
				long last = lastLog.get();
				// Every 500 files, or every minute: the heavy tail runs a few files per minute.
				if (d % 500 == 0 || d == todo.size() || (now - last > 60_000_000_000L && lastLog.compareAndSet(last, now))) {
					long ms = (System.nanoTime() - t0) / 1_000_000L;
					long eta = w == 0 ? -1 : (long) (ms * (double) (totalWeight - w) / w / 1000);
					log.info("[progress] {}/{} processed ({} widened) {}ms elapsed, ~{}s remaining", d, todo.size(),
							changed.size(), ms, eta);
				}
			}
		};
		ExecutorService pool = Executors.newFixedThreadPool(threads);
		try {
			List<Future<?>> futures = new ArrayList<>();
			for (Todo t : todo) futures.add(pool.submit(() -> work.accept(t)));
			for (Future<?> f : futures) f.get();
		} finally {
			pool.shutdown();
		}

		log.info("== coefficient source ==");
		new TreeMap<>(bySource).forEach((k, v) -> log.info("  {}: {}", k, v.get()));
		log.info("== field added ==");
		for (String f : FieldRefutation.UNIVERSE) {
			log.info("  +{}: {}", f, byAdded.getOrDefault(f, new AtomicInteger()).get());
		}
		Collections.sort(skipped);
		skipped.forEach(s -> log.warn("  SKIPPED {}", s));
		budgetSkipped.forEach(s -> log.info("  BUDGET {}", s));
		log.info("fields_not stamped/changed on {} files; {} over-claim(s)", fieldsNotStamped.get(), overclaims.size());
		overclaims.forEach(s -> log.warn("  OVERCLAIM {}", s));
		log.info("WidenProvenFields: {} files, {} changed, {} skipped, execute={}", todo.size(), changed.size(),
				skipped.size(), execute);
		if (report != null) {
			List<String> out = new ArrayList<>();
			out.add("# file\tshape\trank\tsource\tfields before\tfields after\tadded\treason");
			Collections.sort(lines);
			out.addAll(lines);
			out.add("# over-claims (claimed fields the coefficients refute; left in fields[])");
			out.addAll(overclaims);
			out.add("# skipped");
			out.addAll(skipped);
			out.add("# not reached within the budget");
			Collections.sort(budgetSkipped);
			out.addAll(budgetSkipped);
			out.add("# coefficient source");
			new TreeMap<>(bySource).forEach((k, v) -> out.add("#  " + k + "\t" + v.get()));
			Files.write(Path.of(report), out);
		}
		if (changedList != null) {
			Collections.sort(changed);
			Files.write(Path.of(changedList), changed);
		}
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
