package eu.solven.matmul.docs;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Locale;
import java.util.Optional;
import java.util.Set;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.stream.Collectors;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.verifiers.Verifier;
import eu.solven.matmul.algebra.Field;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.search.LineageReplayer;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.docs.verify.VerifyLineageFieldCompat;

import lombok.extern.slf4j.Slf4j;
import tools.jackson.databind.JsonNode;

/**
 * Single CLI entry-point for VERIFYING catalog schemes — the read-side
 * counterpart of {@link SchemeSweep} (which GENERATES schemes). One driver,
 * three independent checks selectable via {@code --check=}, cheapest first:
 *
 * <ol>
 *   <li><b>{@code lineage}</b> (cheap, NO dense) — a derived scheme must not
 *       declare a characteristic-0 field <i>narrower</i> than its lineage atoms
 *       support ({@code Z < Q < R < C}). This is the check that catches the
 *       derived ⟨3,3,8⟩=55 "declares Z but its smirnov13 ⟨3,3,6⟩ leaf is Q-only"
 *       over-claim. Pure metadata: reads each atom's own {@code fields[]}, never
 *       materializes a tensor. Delegates to {@link VerifyLineageFieldCompat#check}.</li>
 *   <li><b>{@code coefficients}</b> (cheap, content) — for a scheme that carries
 *       explicit matrices (an atom / materialized scheme), the declared fields
 *       must be consistent with the EXACT coefficient denominators: a declared
 *       {@code Z} demands all-integer entries (a {@code 1/8} coefficient
 *       disproves it); declared {@code F2} demands odd denominators and
 *       {@code F3} demands denominators coprime to 3 ({@code 1/8} ∈ F₃ but ∉ F₂).
 *       These are NECESSARY conditions read straight off the raw tokens via
 *       {@link SchemeIO#fieldsContradictedByCoefficients} (no dense
 *       materialization); the exact modular identity is the {@code full} check.</li>
 *   <li><b>{@code full}</b> (EXPENSIVE, dense) — the scheme must actually COMPUTE
 *       matmul over each declared field: an exact symbolic residual for
 *       F₂/F₃ ({@link Verifier#isExactNonCubicF2}/{@code F3}) and a random
 *       matmul spot-check for characteristic-0 fields
 *       ({@link Verifier#passesRandomMatmulSpotCheck}). This subsumes what
 *       {@code VerifyAllSchemes} does.</li>
 * </ol>
 *
 * <h3>CLI</h3>
 * <pre>
 *   --check=lineage,coefficients       checks to run (default: this pair — the cheap ones)
 *   --check=full                       add the dense identity verification
 *   --check=rank                       recorded m/shape vs the replayed lineage (stubs) or the
 *                                      stored matrices (explicit): a replay ABOVE the record is a
 *                                      false rank claim — see rankViolation (parallel; ~minutes);
 *                                      a stub's declared Z/F2/F3 is also checked against its
 *                                      replayed coefficients, and its stamped content hash against
 *                                      the replay's (hash drift: replayViolations)
 *   --check=all                        lineage,coefficients,full,rank
 *   --field=Z|Q|R|C|F2|F3              restrict to schemes declaring this field
 *   --shape=NxMxP[,NxMxP…]             restrict to these shapes (sorted-agnostic)
 *   --min-dim=N / --max-dim=N          restrict to schemes whose largest dimension lies in [N, M]
 *                                      (e.g. --check=rank --min-dim=22: the heavy replays alone)
 *   --stubs-only                       restrict to lineage-only stubs
 *   --no-group                         rank check: keep the directory-walk order (default: stubs that
 *                                      share lineage leaves are checked next to each other, so the
 *                                      replayer's bounded caches hit; see groupBySharedLeaves)
 *   --files=@list.txt                  only the files the list names (one path per line, e.g. the
 *                                      changed files of a pull request; missing files are skipped)
 *   --sample-above=D                   the rank check (a full replay) runs on every scheme of max dim
 *                                      ≤ D, every pin and every explicit file, but only on the derived
 *                                      stubs above D in rotation slot K of N ({@code --rotation=K/N},
 *                                      by path hash; default: the ISO day of the week, of 7, so a daily
 *                                      run replays every stub above D once a week). The cheap checks
 *                                      still run on every file.
 *   --schemes-root=PATH                default src/main/resources/catalog/schemes
 *   --max-report=N                     cap printed failures (default 50)
 * </pre>
 *
 * <pre>mvn -q -ntp exec:java -Dexec.mainClass=eu.solven.matmul.docs.VerifySchemes -Dexec.args="--check=lineage,coefficients"</pre>
 *
 * Exit code 1 if any selected check fails on any scheme (CI merge gate).
 */
@Slf4j
public final class VerifySchemes {
	private VerifySchemes() {}

	enum Check { LINEAGE, COEFFICIENTS, FULL, RANK, SLP }

	/**
	 * One replayer per lookup, shared by every {@code rank} check of a run (thread-safe:
	 * its replay descent is thread-local). Keyed by lookup identity: a run uses the Q lookup
	 * and, for F2/F3-only stubs, their modular lookup.
	 */
	private static final java.util.Map<FieldAwareLookup, LineageReplayer> REPLAYERS =
			java.util.Collections.synchronizedMap(new java.util.IdentityHashMap<>());

	public static LineageReplayer replayerFor(FieldAwareLookup lookup) {
		return REPLAYERS.computeIfAbsent(lookup, LineageReplayer::withDefaultPool);
	}

	/**
	 * The lookup a stub replays under: {@code dflt} (the Q lookup, which admits Z and Q atoms) unless the stub
	 * claims only F2 / F3, whose atoms (AlphaTensor-F2, …) the Q lookup does not index.
	 */
	public static FieldAwareLookup lookupFor(JsonNode root, FieldAwareLookup dflt) {
		List<String> f = SchemeIO.fieldTags(root);
		if (f.isEmpty() || f.stream().anyMatch(t -> Set.of("Z", "Q", "R", "C").contains(t))) return dflt;
		// On dflt's own schemes root (a temporary catalog in tests), one shared lookup per root and field.
		if (f.contains("F2")) return dflt.forField(eu.solven.matmul.algebra.Field.F2);
		return f.contains("F3") ? dflt.forField(eu.solven.matmul.algebra.Field.F3) : dflt;
	}

	public static void main(String[] args) throws Exception {
		List<String> argv = Arrays.asList(args);
		Set<Check> checks = parseChecks(arg(argv, "--check", "lineage,coefficients,slp"));
		Optional<Field> fieldFilter = parseField(arg(argv, "--field", null));
		Set<String> shapeFilter = parseShapes(arg(argv, "--shape", null));
		int minDim = Integer.parseInt(arg(argv, "--min-dim", "0"));
		int maxDim = Integer.parseInt(arg(argv, "--max-dim", "" + Integer.MAX_VALUE));
		boolean stubsOnly = argv.contains("--stubs-only");
		Path root = Path.of(arg(argv, "--schemes-root", "src/main/resources/catalog/schemes"));
		int maxReport = Integer.parseInt(arg(argv, "--max-report", "50"));
		int sampleAbove = Integer.parseInt(arg(argv, "--sample-above", "" + Integer.MAX_VALUE));
		String rotationSpec = arg(argv, "--rotation", null);
		int[] rotation = rotationSpec != null ? eu.solven.matmul.docs.verify.ReplaySnapshot.parseRotation(rotationSpec, null)
				: new int[] { java.time.LocalDate.now(java.time.ZoneOffset.UTC).getDayOfWeek().getValue() - 1, 7 };
		String fileList = arg(argv, "--files", null);

		FieldAwareLookup lookup = new FieldAwareLookup("Q");
		List<Path> files;
		if (fileList != null) {
			try (var lines = Files.lines(Path.of(fileList.startsWith("@") ? fileList.substring(1) : fileList))) {
				files = lines.map(String::strip).filter(l -> l.endsWith(".json")).map(Path::of)
						.filter(Files::isRegularFile).collect(Collectors.toList());
			}
		} else {
			try (var s = Files.walk(root)) {
				files = s.filter(p -> p.toString().endsWith(".json")).collect(Collectors.toList());
			}
		}
		if (sampleAbove != Integer.MAX_VALUE && checks.contains(Check.RANK)) {
			log.info("rank check: derived stubs above dim {} sampled, slot {}/{}", sampleAbove, rotation[0] + 1, rotation[1]);
		}
		log.info("VerifySchemes: {} files under {} | checks={} field={} shapes={}",
				files.size(), root, checks, fieldFilter.map(Enum::name).orElse("*"),
				shapeFilter.isEmpty() ? "*" : shapeFilter);
		if (checks.contains(Check.RANK) && !argv.contains("--no-group")) {
			long tg = System.nanoTime();
			files = groupBySharedLeaves(files);
			log.info("rank check: files ordered by shared lineage leaves ({}ms; --no-group keeps the walk order)",
					(System.nanoTime() - tg) / 1_000_000);
		}

		Run run = run(files, new Filter(fieldFilter, shapeFilter, minDim, maxDim, stubsOnly),
				new RankSample(sampleAbove, rotation[0], rotation[1]), checks, lookup);
		List<String> failures = run.failures();
		log.info("=== VerifySchemes done: scanned={} skipped={} failures={} (rank check sampled out on {}) ===",
				run.scanned(), run.skipped(), failures.size(), run.rankSampledOut());
		failures.stream().limit(maxReport).forEach(m -> log.error("  [FAIL] {}", m));
		if (failures.size() > maxReport) {
			log.error("  … and {} more (raise --max-report to see all)", failures.size() - maxReport);
		}
		if (!failures.isEmpty()) {
			System.exit(1);
		}
		log.info("OK: all selected checks passed.");
	}

	/** Which files a run checks. */
	record Filter(Optional<Field> field, Set<String> shapes, int minDim, int maxDim, boolean stubsOnly) {
		static final Filter ALL = new Filter(Optional.empty(), Set.of(), 0, Integer.MAX_VALUE, false);
	}

	/** {@code --sample-above=D --rotation=K/N}: which derived stubs above D get the rank check this run. */
	record RankSample(int above, int slot, int of) {
		static final RankSample NONE = new RankSample(Integer.MAX_VALUE, 0, 1);
	}

	/**
	 * A run's outcome: failure messages (in completion order), files checked, files skipped by the filter, and
	 * files whose rank check the sample left out.
	 */
	record Run(List<String> failures, int scanned, int skipped, int rankSampledOut) {}

	/** The selected checks over {@code files}, in parallel, in list order per worker (the driver's loop). */
	static Run run(List<Path> files, Filter filter, RankSample sample, Set<Check> checks, FieldAwareLookup lookup) {
		List<String> failures = java.util.Collections.synchronizedList(new ArrayList<>());
		AtomicInteger scanned = new AtomicInteger(), skipped = new AtomicInteger(), processed = new AtomicInteger();
		AtomicInteger rankSampledOut = new AtomicInteger();
		long t0 = System.nanoTime();
		// Parallel: every check is per-file (the lookup and the replayer are shared and
		// thread-safe); the `rank` check replays ~8k stubs, which is hours sequentially.
		files.parallelStream().forEach(f -> {
			try {
				JsonNode root2 = SchemeIO.parseJson(f.toFile());
				if (!matchesShape(root2, filter.shapes()) || !matchesDims(root2, filter.minDim(), filter.maxDim())
						|| filter.stubsOnly() && !SchemeIO.isStub(root2)) {
					skipped.incrementAndGet();
					return;
				}
				List<String> declared = SchemeIO.fieldTags(root2);
				if (filter.field().isPresent() && !declared.contains(filter.field().get().name())) {
					skipped.incrementAndGet();
					return;
				}
				scanned.incrementAndGet();
				Set<Check> fileChecks = checks;
				if (checks.contains(Check.RANK) && !inRankSample(f, root2, sample.above(), sample.slot(), sample.of())) {
					fileChecks = java.util.EnumSet.copyOf(checks);
					fileChecks.remove(Check.RANK);
					rankSampledOut.incrementAndGet();
				}
				failures.addAll(checkOne(f, root2, declared, fileChecks, lookup));
			} catch (java.io.FileNotFoundException | java.nio.file.NoSuchFileException e) {
				// File vanished between the directory walk and the read (e.g. a
				// regenerator deleting an old emission). Not a verification failure.
				skipped.incrementAndGet();
			} catch (Exception e) {
				failures.add(f.getFileName() + " [UNREADABLE] " + e);
			}
			int done = processed.incrementAndGet();
			if (done % 2000 == 0) {
				log.info("[progress] {}/{} processed, {} failure(s), {}ms",
						done, files.size(), failures.size(), (System.nanoTime() - t0) / 1_000_000);
			}
		});
		return new Run(new ArrayList<>(failures), scanned.get(), skipped.get(), rankSampledOut.get());
	}

	/**
	 * {@code files} reordered so that stubs standing on the same lineage leaves are checked next to each other
	 * (2027-01-01). The rank check replays every stub, and at dim ≥ 22 a replay is mostly its leaves: dim-9..16
	 * stubs replayed in turn, and pins of rank 5–10k decoded. The replayer's caches are bounded (an eighth of the
	 * heap for stubs, an eighth for pins), and the directory walk interleaves shapes so that a leaf shared by many
	 * stubs of different sections had been evicted by the time the next one needed it: the same leaves were
	 * rebuilt over and over (17,188 stubs at dim ≥ 22 took 2 h 50 min). A parallel stream over a list splits it
	 * into contiguous runs, so adjacency in the list is adjacency in each worker.
	 *
	 * <p>The key is the stub's leaf refs, heaviest first (by the ref's shape volume), so stubs sharing their
	 * heaviest leaf form one run, sub-grouped by the next. Files without a lineage (explicit schemes, unreadable
	 * ones) keep their relative order after the stubs. Only the order changes: every file is still checked once,
	 * with the same checks, so the failures are the same set (TestVerifySchemesGrouping).</p>
	 */
	static List<Path> groupBySharedLeaves(List<Path> files) {
		record Keyed(Path path, String key, int index) {}
		List<Path> in = new ArrayList<>(files);
		List<Keyed> keyed = java.util.stream.IntStream.range(0, in.size()).parallel().mapToObj(i -> {
			Path f = in.get(i);
			String key = null;
			try {
				JsonNode lineage = eu.solven.matmul.search.ProvenOuterBases.readHeadLineage(f.toFile());
				if (lineage != null) key = leafKey(lineage);
			} catch (Exception e) {
				// unreadable here: the check itself reports it, in walk order
			}
			return new Keyed(f, key, i);
		}).collect(Collectors.toList());
		keyed.sort(java.util.Comparator.comparing((Keyed k) -> k.key() == null)
				.thenComparing(k -> k.key() == null ? "" : k.key())
				.thenComparingInt(Keyed::index));
		return keyed.stream().map(Keyed::path).collect(Collectors.toList());
	}

	/** The lineage's leaf refs ({@code ref} of every {@code Atom}, pins included), distinct, heaviest first. */
	static String leafKey(JsonNode lineage) {
		java.util.Set<String> refs = new java.util.TreeSet<>();
		collectRefs(lineage, refs);
		return refs.stream()
				.sorted(java.util.Comparator.comparingLong(VerifySchemes::refVolume).reversed()
						.thenComparing(java.util.Comparator.naturalOrder()))
				.collect(Collectors.joining("|"));
	}

	private static void collectRefs(JsonNode node, java.util.Set<String> refs) {
		if (node == null) return;
		if (node.isObject()) {
			JsonNode ref = node.get("ref");
			if (ref != null && ref.isString()) refs.add(ref.asString());
			for (JsonNode child : node) collectRefs(child, refs);
		} else if (node.isArray()) {
			for (JsonNode child : node) collectRefs(child, refs);
		}
	}

	private static final java.util.regex.Pattern REF_SHAPE = java.util.regex.Pattern.compile("(\\d+)x(\\d+)x(\\d+)");

	/** {@code n·m·p} of the first {@code NxMxP} in a ref ({@code 10x12x9@636c3f5}, {@code naive-1x1x2}), else 0. */
	static long refVolume(String ref) {
		java.util.regex.Matcher mt = REF_SHAPE.matcher(ref);
		if (!mt.find()) return 0;
		return Long.parseLong(mt.group(1)) * Long.parseLong(mt.group(2)) * Long.parseLong(mt.group(3));
	}

	/** Run the selected checks on one scheme; returns the (possibly empty) failure messages. */
	static List<String> checkOne(Path f, JsonNode root, List<String> declared,
			Set<Check> checks, FieldAwareLookup lookup) {
		List<String> out = new ArrayList<>();
		String name = f.getFileName().toString();

		// (1) lineage field-compat — derived scheme vs its atoms (no dense).
		if (checks.contains(Check.LINEAGE)) {
			Optional<VerifyLineageFieldCompat.Violation> v =
					VerifyLineageFieldCompat.check(f, root, lookup);
			v.ifPresent(viol -> out.add("lineage: " + viol));
		}

		// (2) coefficients — declared field vs actual U/V/W content (matrix-bearing only).
		boolean hasMatrices = root.has("u") || root.has("u_sparse");
		boolean bilinear = hasMatrices && !SchemeIO.isComplex(root)
				&& !SchemeIO.isNonBilinear(root) && !SchemeIO.isReduced(root);
		if (checks.contains(Check.COEFFICIENTS) && bilinear) {
			// EXACT, cheap necessary-condition gate read straight off the raw
			// coefficient tokens (no dense materialization): a declared Z must be
			// all-integer, F2 must have odd denominators, F3 denominators coprime
			// to 3. This is the over-claim that has bitten the catalog repeatedly
			// (a 1/8 coefficient tagged Z/F2). See
			// SchemeIO.fieldsContradictedByCoefficients.
			for (String why : SchemeIO.fieldsContradictedByCoefficients(root)) {
				out.add(name + " coefficients: " + why);
			}
		}
		// (2b) a pin stub's coefficients live upstream (a copy turned into a pin, 2026-12): check them
		// from the local pin cache when it holds the bytes - never a download from here, so a CI run
		// with an empty cache costs nothing; without this the conversion silently removed ~3k schemes
		// from the coefficients and slp checks.
		NonCubicBilinearAlgorithm pinned = (checks.contains(Check.COEFFICIENTS) || checks.contains(Check.SLP))
				? cachedPin(root) : null;
		if (checks.contains(Check.COEFFICIENTS) && pinned != null && !declared.isEmpty()) {
			for (String why : SchemeIO.fieldsContradictedByCoefficients(pinned, declared)) {
				out.add(name + " coefficients (pinned upstream bytes): " + why);
			}
		}
		// (3) full identity verification per declared field (dense, expensive).
		if (checks.contains(Check.FULL) && bilinear) {
			NonCubicBilinearAlgorithm alg;
			try {
				alg = SchemeIO.read(root);
			} catch (Exception e) {
				out.add(name + " full: cannot read matrices: " + e);
				return out;
			}
			String why = fullVerifyViolation(alg, declared);
			if (why != null) out.add(name + " full: " + why);
		}
		// (4) rank honesty — the recorded `m` must be what the file actually holds:
		// for a stub, its lineage replayed TODAY (bare / legacy refs resolve to the
		// catalog-best of the day, a serendipitous node re-derives its decomposition,
		// a pinned ref to another stub pins a lineage, not matrices — so a projection's
		// dead-code count can move after the stub was written); for explicit matrices,
		// the number of products. A replay ABOVE the record is a false rank claim
		// (the 2026-10-14 ⟨13,13,17⟩ 1876→1879 / ⟨20,26,30⟩ 8590→8594 projections);
		// a replay below it is merely loose and is not a failure
		// (docs.migrate.RestampStubRanks tightens either).
		// The same replay also judges a derived stub's fields: its coefficients exist only once
		// replayed, so (2) never saw them, and 43 stubs claimed F2/F3 (most also Z) their
		// coefficients' denominators refuse (the #88 cold replay, 2026-12-22). Given the char-0
		// identity, the denominator test is exact both ways: a rational scheme reduces mod p iff
		// every denominator is coprime to p.
		if (checks.contains(Check.RANK)) {
			for (String why : replayViolations(f, root, declared, lookup)) out.add(name + " rank: " + why);
		}
		// (5) slp honesty - a stored object-layout program (SlpJson) must replay to the file's
		// own matrices and cost what it claims (issue #20): until 2026-11-02 a program was
		// write-only, so a wrong schedule or count could sit in the catalog unchallenged.
		if (checks.contains(Check.SLP) && root.has("slp") && root.get("slp").isObject()) {
			String why = slpViolation(root, pinned);
			if (why != null) out.add(name + " slp: " + why);
		}
		return out;
	}

	private static final tools.jackson.databind.json.JsonMapper SLP_MAPPER = tools.jackson.databind.json.JsonMapper.builder()
			.build();

	/** A stored object-layout program vs the file's matrices and counts. Returns a reason or null. */
	public static String slpViolation(JsonNode root) {
		return slpViolation(root, null);
	}

	/** {@link #slpViolation(JsonNode)}, the matrices of a pin stub given ({@code pinned}, else null). */
	static String slpViolation(JsonNode root, NonCubicBilinearAlgorithm pinned) {
		Optional<eu.solven.matmul.additions.SlpJson.SchemeSlp> prog;
		if (eu.solven.matmul.additions.SlpJson.isPinnedProgram(root.get("slp"))) {
			// The program stays upstream (SlpJson.toPinnedJson): replay the pinned file's program when the
			// local pin cache holds its bytes (never downloads, like cachedPin), else leave it unchecked.
			String ref = root.get("slp").get("upstream").asString();
			Optional<eu.solven.matmul.io.UpstreamPin> pin = eu.solven.matmul.io.UpstreamPin.parse(ref);
			if (pin.isEmpty()) return "slp.upstream is not a valid pin: " + ref;
			Path cached = eu.solven.matmul.io.UpstreamPin.cacheDir().resolve(pin.get().sha256());
			if (!Files.isRegularFile(cached)) return null;
			try {
				prog = Optional.of(eu.solven.matmul.additions.SlpJson.fromFreshVars(SLP_MAPPER
						.readTree(eu.solven.matmul.io.UpstreamPin.decompress(pin.get().bytes(), pin.get().path()))));
			} catch (Exception e) {
				return "cannot read the pinned program " + ref + ": " + e;
			}
		} else {
			prog = eu.solven.matmul.additions.SlpJson.readScheme(root.get("slp"));
		}
		if (prog.isEmpty()) return "object-layout slp without a/b/out sides";
		if (SchemeIO.isComplex(root) || SchemeIO.isNonBilinear(root)) return null;
		NonCubicBilinearAlgorithm alg = pinned;
		if (alg == null) {
			if (!(root.has("u") || root.has("u_sparse"))) return null;
			try {
				alg = SchemeIO.read(root);
			} catch (Exception e) {
				return "cannot read matrices: " + e;
			}
		}
		if (!prog.get().reconstructs(alg)) return "the stored program does not replay to the file's U/V/W";
		int claimed = root.path("slp").path("additions").asInt(-1);
		if (claimed >= 0 && claimed != prog.get().additions()) {
			return String.format("slp.additions=%d but the program costs %d", claimed, prog.get().additions());
		}
		int min = root.path("min_additions").asInt(-1);
		if (min >= 0 && min < prog.get().additions()) {
			return String.format("min_additions=%d below the stored program's %d (unbacked claim)", min, prog.get().additions());
		}
		return null;
	}

	/** The matrices of a pin stub whose bytes the local pin cache holds, else null (never downloads). */
	static NonCubicBilinearAlgorithm cachedPin(JsonNode root) {
		Optional<eu.solven.matmul.io.UpstreamPin> pin = eu.solven.matmul.io.UpstreamPinStubs.pinOf(root);
		if (pin.isEmpty() || !Files.isRegularFile(eu.solven.matmul.io.UpstreamPin.cacheDir().resolve(pin.get().sha256()))) {
			return null;
		}
		try {
			return pin.get().build();
		} catch (Exception e) {
			return null;
		}
	}

	/** Recorded rank/shape vs replayed (stub) or stored (explicit) content. Returns a reason or null. */
	static String rankViolation(Path f, JsonNode root, FieldAwareLookup lookup) {
		List<String> out = replayViolations(f, root, List.of(), lookup);
		return out.isEmpty() ? null : out.get(0);
	}

	/**
	 * {@link #rankViolation}, plus, for a stub (whose coefficients nothing else reads), every
	 * {@code declared} field its replayed coefficients' denominators contradict
	 * ({@link SchemeIO#fieldsContradictedByCoefficients(NonCubicBilinearAlgorithm, List)}). A pin
	 * stub is judged by (2b) from the cache; here it is judged as any stub.
	 */
	static List<String> replayViolations(Path f, JsonNode root, List<String> declared, FieldAwareLookup lookup) {
		int recorded = root.path("m").asInt(-1);
		JsonNode nn = root.path("n");
		if (recorded < 0 || !nn.isArray() || nn.size() != 3) return List.of(); // not a scheme record we stamp
		int[] shape = { nn.get(0).asInt(), nn.get(1).asInt(), nn.get(2).asInt() };
		NonCubicBilinearAlgorithm actual;
		try {
			if (SchemeIO.isStub(root)) {
				actual = replayerFor(lookupFor(root, lookup)).replayFromFile(f.toFile());
			} else if (root.has("u") || root.has("u_sparse")) {
				if (SchemeIO.isComplex(root) || SchemeIO.isNonBilinear(root)) return List.of();
				actual = SchemeIO.isReduced(root) ? SchemeIO.readReduced(root) : SchemeIO.read(root);
			} else {
				return List.of();
			}
		} catch (Exception e) {
			return List.of("cannot replay/read: " + e);
		}
		if (actual.n != shape[0] || actual.m != shape[1] || actual.p != shape[2]) {
			return List.of(String.format("recorded shape ⟨%d,%d,%d⟩ but content is ⟨%d,%d,%d⟩", shape[0], shape[1],
					shape[2], actual.n, actual.m, actual.p));
		}
		List<String> out = new ArrayList<>();
		if (actual.r > recorded) {
			out.add(String.format("recorded m=%d but %s r=%d (false rank claim)", recorded,
					SchemeIO.isStub(root) ? "lineage replays to" : "matrices hold", actual.r));
		}
		if (SchemeIO.isStub(root)) {
			// Hash drift: the stamped hash names the matrices the lineage built when the stub was written;
			// every `shape@hash` pin, deep link and field proof relies on it. A lineage that builds other
			// matrices today (a leaf that moved, a same-rank sibling frozen in its place) is a broken record
			// even at the same rank (1,118 stubs above dim 16 on 2026-12-26; RestoreStubHashes repairs them).
			String stamped = SchemeIO.readHash(root);
			String replayed = SchemeIO.contentHash(actual);
			if (stamped != null && !stamped.isBlank() && !replayed.startsWith(stamped)) {
				out.add(String.format("recorded hash %s but lineage replays to %s (r=%d, recorded m=%d): hash drift",
						stamped.substring(0, Math.min(7, stamped.length())), replayed.substring(0, 7), actual.r, recorded));
			}
			for (String why : SchemeIO.fieldsContradictedByCoefficients(actual, declared)) {
				out.add("replayed coefficients: " + why);
			}
		}
		return out;
	}

	/** Dense identity verification over each declared field. Returns a reason or null. Also used by
	 *  {@code docs.verify.ReplaySnapshot} on every replayed catalog-best scheme. */
	public static String fullVerifyViolation(NonCubicBilinearAlgorithm alg, List<String> declared) {
		boolean char0Checked = false;
		for (String tag : declared) {
			switch (tag) {
				case "F2":
					// Fp (not the integer-only isExactNonCubicF2) so a rational coprime
					// to 2 is judged on the actual modular identity, not its denominator.
					if (!Verifier.isExactNonCubicFp(alg, 2)) return "F2 identity fails";
					break;
				case "F3":
					if (!Verifier.isExactNonCubicFp(alg, 3)) return "F3 identity fails";
					break;
				case "Z": case "Q": case "R": case "C":
					// One char-0 spot-check covers the whole Z⊂Q⊂R⊂C chain.
					if (!char0Checked) {
						if (!Verifier.passesRandomMatmulSpotCheck(alg)) return "char-0 matmul spot-check fails";
						char0Checked = true;
					}
					break;
				default:
					break;  // ZT and friends: not a verification field
			}
		}
		return null;
	}

	// ── arg parsing ─────────────────────────────────────────────────────────

	private static Set<Check> parseChecks(String spec) {
		Set<Check> out = new LinkedHashSet<>();
		for (String tok : spec.split(",")) {
			switch (tok.trim().toLowerCase(Locale.ROOT)) {
				case "lineage" -> out.add(Check.LINEAGE);
				case "coefficients", "coeff", "coeffs" -> out.add(Check.COEFFICIENTS);
				case "full", "identity" -> out.add(Check.FULL);
				case "rank", "honesty" -> out.add(Check.RANK);
				case "slp", "additions" -> out.add(Check.SLP);
				case "all" -> { out.add(Check.LINEAGE); out.add(Check.COEFFICIENTS); out.add(Check.FULL); out.add(Check.RANK); out.add(Check.SLP); }
				case "" -> { }
				default -> throw new IllegalArgumentException("Unknown --check token: " + tok);
			}
		}
		if (out.isEmpty()) throw new IllegalArgumentException("--check selected no checks");
		return out;
	}

	private static Optional<Field> parseField(String s) {
		return s == null ? Optional.empty() : Optional.of(Field.valueOf(s.trim()));
	}

	private static Set<String> parseShapes(String s) {
		if (s == null) return Set.of();
		Set<String> out = new LinkedHashSet<>();
		for (String tok : s.split(",")) {
			int[] d = Arrays.stream(tok.trim().split("x")).mapToInt(Integer::parseInt).toArray();
			Arrays.sort(d);
			out.add(d[0] + "x" + d[1] + "x" + d[2]);
		}
		return out;
	}

	private static boolean matchesShape(JsonNode root, Set<String> shapeFilter) {
		if (shapeFilter.isEmpty()) return true;
		JsonNode n = root.get("n");
		if (n == null || !n.isArray() || n.size() != 3) return false;
		int[] d = { n.get(0).asInt(), n.get(1).asInt(), n.get(2).asInt() };
		Arrays.sort(d);
		return shapeFilter.contains(d[0] + "x" + d[1] + "x" + d[2]);
	}

	/**
	 * Whether the rank check (a full replay) runs on {@code f}: always at max dim ≤ {@code sampleAbove} and for
	 * anything that is not a derived stub (pins and explicit files are leaves: every replay above stands on
	 * them); a derived stub above that only in rotation slot {@code slot} of {@code buckets}, by file name.
	 */
	static boolean inRankSample(Path f, JsonNode root, int sampleAbove, int slot, int buckets) {
		if (buckets <= 1 || !SchemeIO.isStub(root) || eu.solven.matmul.io.UpstreamPinStubs.pinOf(root).isPresent()) {
			return true;
		}
		JsonNode n = root.get("n");
		int d = n == null ? 0 : Math.max(n.get(0).asInt(), Math.max(n.get(1).asInt(), n.get(2).asInt()));
		return d <= sampleAbove || Math.floorMod(f.getFileName().toString().hashCode(), buckets) == slot;
	}

	/** Whether the scheme's largest dimension lies in {@code [minDim, maxDim]}. */
	static boolean matchesDims(JsonNode root, int minDim, int maxDim) {
		JsonNode n = root.get("n");
		if (n == null || !n.isArray() || n.size() != 3) return minDim <= 0;
		int d = Math.max(n.get(0).asInt(), Math.max(n.get(1).asInt(), n.get(2).asInt()));
		return d >= minDim && d <= maxDim;
	}

	private static String arg(List<String> argv, String key, String dflt) {
		for (String a : argv) {
			if (a.startsWith(key + "=")) return a.substring(key.length() + 1);
		}
		return dflt;
	}
}
