package eu.solven.matmul.docs.verify;

import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.EnumSet;
import java.util.List;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.concurrent.Semaphore;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import java.util.stream.Stream;

import eu.solven.matmul.ComplexNonCubicBilinearAlgorithm;
import eu.solven.matmul.NonBilinearAlgorithm;
import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.verifiers.Verifier;
import eu.solven.matmul.algebra.Field;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.verifiers.LineageVerifier;
import eu.solven.matmul.util.ProgressMonitor;
import lombok.extern.slf4j.Slf4j;
import tools.jackson.databind.JsonNode;

/**
 * Generic catalog-integrity tool: walk every {@code *.json} under
 * {@code src/main/resources/catalog/schemes/}, load it via {@link SchemeIO},
 * verify the matmul tensor identity via {@link Verifier}, and report
 * a structured summary.
 *
 * <p>Exit code: {@code 0} if every scheme verifies, {@code 1}
 * otherwise — so CI can fail the workflow on any broken scheme.</p>
 *
 * <p>Concurrency: a fixed pool of {@code availableProcessors - 1}
 * worker threads. Progress is logged every 250 files with a
 * <strong>shape-weighted ETA</strong>: heavier shapes ({@code ⟨24,24,24⟩
 * = r·(n·m + m·p + n·p)}) count proportionally more than tiny ones, so
 * the remaining-time estimate doesn't collapse when the easy files clear
 * fast and the hard ones drag.</p>
 *
 * <p>Run locally:</p>
 * <pre>
 *   mvn -q exec:java -Dexec.mainClass=eu.solven.matmul.docs.verify.VerifyAllSchemes
 * </pre>
 *
 * <p>Or from CI: see {@code .github/workflows/verify-catalog.yml}.</p>
 */
@Slf4j
public final class VerifyAllSchemes {

	private static final Path SCHEMES_ROOT = Path.of("src/main/resources/catalog/schemes");

	/** Weight (= r·(nm+mp+np)) above which a scheme densifies to roughly &ge;30 MB of
	 *  factor matrices and is throttled to bounded concurrency to cap peak heap. */
	private static final long HEAVY_WEIGHT = 10_000_000L;

	/** Compositional verifier for lineage-only STUB schemes (maxDim &gt; materialise
	 *  cap): they carry no explicit U/V/W matrices, so they're verified by exact-
	 *  checking their primitive leaves + trusting the operators — never expanded.
	 *  Shared (thread-safe: concurrent atom cache + read-only lookup). */
	private static final LineageVerifier STUB_VERIFIER =
			new LineageVerifier(new FieldAwareLookup(Field.Q));

	/**
	 * Stub verifiers for finite-field-only stubs, whose pinned atoms are finite-field-only files too: a
	 * {@link Field#Q} lookup does not admit an F₃-only file, so every F₃-only stub standing on an F₃-only
	 * stub read "pinned ref … no longer resolves" although the file was on disk (schemes#55, 2027-01-02:
	 * 22 BROKEN). Lazy: most runs never need them.
	 */
	private static final java.util.concurrent.ConcurrentMap<Field, LineageVerifier> FINITE_STUB_VERIFIERS =
			new java.util.concurrent.ConcurrentHashMap<>();

	/**
	 * The stub verifier whose lookup admits the stub's own atoms: characteristic 0 if it claims any
	 * char-0 field (a char-0 stub stands on char-0 atoms), else its finite field (F₃ first, then F₂).
	 */
	static LineageVerifier stubVerifierFor(JsonNode root) {
		EnumSet<CheckField> toCheck = fieldsToCheck(root);
		if (toCheck.contains(CheckField.CHAR0)) return STUB_VERIFIER;
		Field f = toCheck.contains(CheckField.F3) ? Field.F3 : Field.F2;
		return FINITE_STUB_VERIFIERS.computeIfAbsent(f, k -> new LineageVerifier(new FieldAwareLookup(k)));
	}

	/**
	 * Shape and rank from the filename label, for the ETA weight only (never for a verdict):
	 * the current {@code {n}x{m}x{p}-r{rank}-…} naming, and the legacy {@code …_{n}x{m}x{p}_r{rank}}.
	 * Only the legacy form used to match, so nearly every file weighed 1 and the progress line
	 * read "83% by weight, ~0s remaining" two seconds into a 37-minute run.
	 */
	static final Pattern SHAPE = Pattern.compile("(?:^|[_-])(\\d+)x(\\d+)x(\\d+)[_-](?:r|m)(\\d+)");

	private VerifyAllSchemes() {}

	/**
	 * Every {@code *.json} under the schemes root, or, given {@code @list.txt}, only the files that
	 * list names (one path per line, as {@code git diff --name-only} prints them; missing files,
	 * deleted by the change, are skipped). Pull requests verify only the schemes they change; the
	 * push to master and the daily run still walk everything.
	 */
	static List<Path> selectFiles(String[] args) throws java.io.IOException {
		for (String a : args) {
			if (a.startsWith("@")) {
				try (Stream<String> lines = Files.lines(Path.of(a.substring(1)))) {
					List<Path> listed = lines.map(String::strip)
							.filter(l -> !l.isEmpty() && l.endsWith(".json"))
							.map(Path::of)
							.filter(Files::isRegularFile)
							.sorted()
							.toList();
					log.info("Verifying the {} scheme file(s) listed in {}", listed.size(), a.substring(1));
					return listed;
				}
			}
		}
		try (Stream<Path> walk = Files.walk(SCHEMES_ROOT)) {
			return walk.filter(p -> p.toString().endsWith(".json")).sorted().toList();
		}
	}

	public static void main(String[] args) throws Exception {
		List<Path> files = selectFiles(args);
		if (files.isEmpty()) {
			log.info("No scheme file to verify");
			return;
		}

		// Per-file weight from filename: r·(n·m + m·p + n·p) ≈ cost of one
		// random-matmul spot check on that shape. Drives the ETA so it
		// stays accurate when the easy half clears quickly and the
		// remaining files are 30× heavier.
		long[] weights = new long[files.size()];
		long totalWeight = 0L;
		for (int i = 0; i < files.size(); i++) {
			weights[i] = weightOf(files.get(i));
			totalWeight += weights[i];
		}
		log.info("Verifying {} scheme files ({} weight units) under {}",
				files.size(), totalWeight, SCHEMES_ROOT);

		int nThreads = Math.max(1, Runtime.getRuntime().availableProcessors() - 1);
		ExecutorService pool = Executors.newFixedThreadPool(nThreads);
		log.info("Parallel verify on {} threads", nThreads);

		AtomicInteger verified = new AtomicInteger();
		AtomicInteger broken = new AtomicInteger();
		AtomicInteger unreadable = new AtomicInteger();
		List<String> brokenList = new ArrayList<>();
		long t0 = System.nanoTime();
		int total = files.size();

		// Shape-weighted ETA + heap stats via the shared ProgressMonitor.
		long[] weightsRef = weights;
		ProgressMonitor monitor = ProgressMonitor.builder()
				.total(total)
				.weight(i -> weightsRef[(int) i])
				.logEveryMillis(2_000)
				.logger(log)
				.label("verify-catalog")
				.build();
		monitor.start();

		// Bound peak memory. A big dense scheme (SZ n≥24 cubes, FMM cubes) densifies
		// to hundreds of MB of double[][]; with all 15 worker threads loading one at
		// once a 5 GB heap GC-thrashes then OOMs. So THROTTLE the heavy schemes to a
		// few concurrent (HEAVY_WEIGHT ≈ ≥~30 MB of factor matrices) while the small
		// ones — the vast majority — run unthrottled. Stubs cost ~nothing (compositional)
		// and never trip the gate.
		int heavyConcurrency = Math.max(1, nThreads / 4);
		Semaphore heavyGate = new Semaphore(heavyConcurrency);
		log.info("Heavy-scheme throttle: {} concurrent above weight {}", heavyConcurrency, HEAVY_WEIGHT);

		List<Future<?>> futures = new ArrayList<>(total);
		for (int i = 0; i < files.size(); i++) {
			final Path p = files.get(i);
			final int idx = i;
			final boolean heavy = weights[i] > HEAVY_WEIGHT;
			futures.add(pool.submit(() -> {
				try {
					if (heavy) heavyGate.acquireUninterruptibly();
					try {
						verifyCounted(p, () -> verifyOne(p, brokenList, verified, broken, unreadable), brokenList,
								unreadable);
					} finally {
						if (heavy) heavyGate.release();
					}
				} finally {
					monitor.tick(idx);
				}
			}));
		}
		for (Future<?> f : futures) {
			try { f.get(); } catch (Exception ignored) {}
		}
		pool.shutdown();
		monitor.done();

		long elapsedMs = (System.nanoTime() - t0) / 1_000_000L;
		brokenList.sort(Comparator.naturalOrder());
		for (String line : brokenList) log.warn("  {}", line);

		log.info("");
		log.info("Catalog verification complete: {} verified, {} broken, {} unreadable, {}ms",
				verified.get(), broken.get(), unreadable.get(), elapsedMs);
		int unaccounted = total - verified.get() - broken.get() - unreadable.get();
		if (unaccounted != 0) {
			log.error("{} file(s) got no verdict at all (verified + broken + unreadable != {})", unaccounted, total);
		}

		if (broken.get() > 0 || unreadable.get() > 0 || unaccounted != 0) {
			System.exit(1);
		}
	}

	/**
	 * Runs one file's verification so that it always ends in a verdict. An {@link Error} (an
	 * {@link OutOfMemoryError} on a large pin, a {@link StackOverflowError}) escaped
	 * {@link #verifyOne}'s {@code catch (Exception)}, the {@link Future} swallowed it, and the file
	 * was counted nowhere: two CI runs on 2026-12-22 reported "15 850 verified, 1 broken" of 16 261
	 * files and went green on the 410 they never judged. The error now counts as unreadable.
	 */
	static void verifyCounted(Path p, Runnable verify, List<String> brokenList, AtomicInteger unreadable) {
		try {
			verify.run();
		} catch (Throwable t) {
			unreadable.incrementAndGet();
			synchronized (brokenList) {
				brokenList.add(String.format("ERROR  %s  (%s: %s)", p, t.getClass().getSimpleName(),
						truncate(String.valueOf(t.getMessage()), 80)));
			}
			if (t instanceof OutOfMemoryError) log.error("OutOfMemoryError verifying {}", p);
		}
	}

	private static void verifyOne(Path p, List<String> brokenList,
			AtomicInteger verified, AtomicInteger broken, AtomicInteger unreadable) {
		File f = p.toFile();
		// Load the file ONCE into a JsonNode; the kind-checks and readers all
		// accept JsonNode so dispatch costs zero re-reads. Previous version
		// re-read the file 2–3× per scheme (isNonBilinear, isComplex,
		// isReduced, then the matching read*), which dominated wall-clock
		// on large catalogs.
		JsonNode root;
		try {
			root = SchemeIO.parseJson(f);
		} catch (Exception e) {
			unreadable.incrementAndGet();
			synchronized (brokenList) {
				brokenList.add(String.format("UNREADABLE  %s  (parse: %s: %s)",
						SCHEMES_ROOT.relativize(p),
						e.getClass().getSimpleName(),
						truncate(String.valueOf(e.getMessage()), 80)));
			}
			return;
		}
		try {
			// Lineage-only STUB (maxDim > materialise cap): no explicit matrices to
			// read — verify compositionally (exact leaves + trusted operators).
			if (SchemeIO.isStub(root)) {
				java.util.Optional<Lineage.Node> ln = SchemeIO.readLineage(root);
				LineageVerifier.Result vr = ln.isPresent()
						? stubVerifierFor(root).verify(ln.get())
						: LineageVerifier.Result.fail("stub missing lineage");
				record(vr.certified(), verified, broken, brokenList,
						String.format("BROKEN  %s  (stub: %s)",
								SCHEMES_ROOT.relativize(p), vr.detail()));
				return;
			}
			if (SchemeIO.isNonBilinear(root)) {
				NonBilinearAlgorithm nb = SchemeIO.readNonBilinear(root);
				boolean ok = Verifier.passesRandomMatmulSpotCheckNB(nb);
				record(ok, verified, broken, brokenList,
						String.format("BROKEN  %s  ⟨%d,%d,%d⟩=r%d  (non-bilinear)",
								SCHEMES_ROOT.relativize(p), nb.n, nb.m, nb.p, nb.r));
				return;
			}
			if (SchemeIO.isComplex(root)) {
				ComplexNonCubicBilinearAlgorithm cx = SchemeIO.readComplex(root);
				boolean ok = Verifier.isExactComplex(cx);
				record(ok, verified, broken, brokenList,
						String.format("BROKEN  %s  ⟨%d,%d,%d⟩=r%d  (complex)",
								SCHEMES_ROOT.relativize(p), cx.n, cx.m, cx.p, cx.r));
				return;
			}
			NonCubicBilinearAlgorithm alg = SchemeIO.isReduced(root)
					? SchemeIO.readReduced(root) : SchemeIO.read(root);
			// Verify the matmul-tensor identity over EVERY algebra the scheme
			// actually claims (see CheckField / fieldsToCheck). The scheme is
			// verified iff it holds over all of them. This replaces an ad-hoc
			// "F2 ? modular : real" fork that silently mis-routed F3-only schemes
			// to the real check (→ spurious BROKEN).
			EnumSet<CheckField> toCheck = fieldsToCheck(root);
			boolean ok = toCheck.stream().allMatch(cf -> cf.holds(alg));
			record(ok, verified, broken, brokenList,
					String.format("BROKEN  %s  ⟨%d,%d,%d⟩=r%d  (%s)",
							SCHEMES_ROOT.relativize(p), alg.n, alg.m, alg.p, alg.r,
							fieldLabel(toCheck)));
		} catch (Exception e) {
			unreadable.incrementAndGet();
			synchronized (brokenList) {
				brokenList.add(String.format("UNREADABLE  %s  (%s: %s)",
						SCHEMES_ROOT.relativize(p),
						e.getClass().getSimpleName(),
						truncate(String.valueOf(e.getMessage()), 80)));
			}
		}
	}

	/**
	 * An algebra over which a bilinear scheme's matmul-tensor identity is checked.
	 * These are distinct <em>characteristics</em>, not the catalog's field tags: an
	 * integer/rational (characteristic-0) identity reduces mod p (the reduction is
	 * a ring homomorphism), so a single {@link #CHAR0} check certifies every char-0
	 * field <em>and</em> its finite reductions; only a finite-field-ONLY scheme
	 * needs its own modular check.
	 *
	 * <p>{@link #CHAR0} uses a random real-valued spot check (cheap, and a wrong
	 * integer identity fails it with probability ≈ 1); {@link #F2}/{@link #F3} use
	 * exact modular arithmetic (a real-valued check would fail spuriously since,
	 * e.g., {@code 1+1=0} in F₂ but {@code ≠0} in ℝ).</p>
	 */
	private enum CheckField {
		CHAR0("char-0") {
			@Override boolean holds(NonCubicBilinearAlgorithm a) {
				return Verifier.passesRandomMatmulSpotCheck(a);
			}
		},
		F2("F2") {
			@Override boolean holds(NonCubicBilinearAlgorithm a) {
				return Verifier.residualNonCubicF2(a) == 0;
			}
		},
		F3("F3") {
			@Override boolean holds(NonCubicBilinearAlgorithm a) {
				return Verifier.residualNonCubicF3(a) == 0;
			}
		};

		private final String label;
		CheckField(String label) { this.label = label; }

		abstract boolean holds(NonCubicBilinearAlgorithm alg);
	}

	/**
	 * The minimal set of algebras to actually verify for a bilinear scheme, from
	 * its declared {@code fields[]}. Any characteristic-0 tag (Z/Q/R/C) collapses
	 * to a single {@link CheckField#CHAR0} check (it subsumes the super-fields and
	 * the finite reductions); a finite-field-only scheme is checked in each finite
	 * field it claims. Falls back to the filename F₂ signal when {@code fields[]}
	 * is absent (legacy / synthetic names).
	 */
	private static EnumSet<CheckField> fieldsToCheck(JsonNode root) {
		List<String> tags = SchemeIO.fieldTags(root);
		boolean char0 = tags.contains("Z") || tags.contains("Q")
				|| tags.contains("R") || tags.contains("C");
		if (char0) {
			return EnumSet.of(CheckField.CHAR0);
		}
		EnumSet<CheckField> out = EnumSet.noneOf(CheckField.class);
		if (tags.contains("F2")) out.add(CheckField.F2);
		if (tags.contains("F3")) out.add(CheckField.F3);
		if (out.isEmpty()) {
			out.add(SchemeIO.isZ2(root) ? CheckField.F2 : CheckField.CHAR0);
		}
		return out;
	}

	/** Human-readable label of the algebras checked, for the BROKEN report line. */
	private static String fieldLabel(EnumSet<CheckField> fs) {
		return fs.stream().map(c -> c.label).collect(java.util.stream.Collectors.joining(","));
	}

	private static void record(boolean ok, AtomicInteger verified, AtomicInteger broken,
			List<String> brokenList, String brokenMsg) {
		if (ok) {
			verified.incrementAndGet();
		} else {
			broken.incrementAndGet();
			synchronized (brokenList) {
				brokenList.add(brokenMsg);
			}
		}
	}

	private static String truncate(String s, int n) {
		if (s == null) return "";
		return s.length() <= n ? s : s.substring(0, n) + "…";
	}

	/**
	 * Per-file work-weight from the filename: {@code r·(n·m + m·p + n·p)},
	 * matching the dominant cost of {@code Verifier.passesRandomMatmulSpotCheck}
	 * (three matrix scans). Files without a parseable shape fall back to 1.
	 */
	static long weightOf(Path p) {
		Matcher m = SHAPE.matcher(p.getFileName().toString());
		if (!m.find()) return 1L;
		long n = Long.parseLong(m.group(1));
		long mm = Long.parseLong(m.group(2));
		long pp = Long.parseLong(m.group(3));
		long r = Long.parseLong(m.group(4));
		return r * (n * mm + mm * pp + n * pp);
	}
}
