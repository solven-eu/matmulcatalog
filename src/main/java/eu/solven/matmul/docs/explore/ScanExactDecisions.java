package eu.solven.matmul.docs.explore;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.Map;
import java.util.Optional;
import java.util.concurrent.ConcurrentHashMap;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.TimeUnit;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.stream.Stream;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.ProvenFields;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.io.UpstreamPin;
import eu.solven.matmul.io.UpstreamPinStubs;
import eu.solven.matmul.search.LineageReplayer;
import eu.solven.matmul.verifiers.Verifier;
import lombok.extern.slf4j.Slf4j;
import tools.jackson.databind.JsonNode;

/**
 * Exact-only audit, catalog side (2027-01-02, read-only): for every scheme whose coefficients are cheap to get
 * (explicit files, cached pins, stubs replayed up to {@code --max-stub-dim}), compare what the old floating-point
 * decisions said with what the exact ones say, and what a restamp through {@link ProvenFields} would change:
 * <ul>
 *   <li>{@code INTEGER}: integral by the old 1e-9 double test vs exactly ({@link NonCubicBilinearAlgorithm#isIntegral});</li>
 *   <li>{@code VALIDITY}: the old double spot check vs the exact one mod 31-bit primes;</li>
 *   <li>{@code OVERCLAIM}: a claimed field the exact coefficients refute;</li>
 *   <li>{@code RESTAMP}: the fields {@link ProvenFields} would write differ from the recorded ones.</li>
 * </ul>
 * One TSV line per finding ({@code kind, file, detail}). Stubs above the replay cap are composed from leaves this
 * scan covers and are skipped. Run:
 * <pre>
 *   mvn -q exec:java -Dexec.mainClass=eu.solven.matmul.docs.explore.ScanExactDecisions \
 *       -Dexec.args="--threads=2 --report=target/exact-decisions.tsv" -Dmatmul.lookup.pins=cached
 * </pre>
 */
@Slf4j
public final class ScanExactDecisions {
	private ScanExactDecisions() {}

	public static void main(String[] args) throws Exception {
		List<String> a = List.of(args);
		int threads = intArg(a, "--threads=", 2);
		int maxStubDim = intArg(a, "--max-stub-dim=", FieldAwareLookup.stubReplayCap());
		Path root = Path.of(strArg(a, "--schemes-root=", "src/main/resources/catalog/schemes"));
		Path report = Path.of(strArg(a, "--report=", "target/exact-decisions.tsv"));
		List<Path> paths;
		try (Stream<Path> walk = Files.walk(root)) {
			paths = walk.filter(p -> p.toString().endsWith(".json")).sorted().toList();
		}
		LineageReplayer replayer = LineageReplayer.withDefaultPool(new FieldAwareLookup("Q"));
		Map<String, AtomicInteger> counts = new ConcurrentHashMap<>();
		List<String> findings = Collections.synchronizedList(new ArrayList<>());
		AtomicInteger done = new AtomicInteger();
		long t0 = System.nanoTime();
		ExecutorService pool = Executors.newFixedThreadPool(threads);
		for (Path p : paths) {
			pool.submit(() -> {
				try {
					scan(p, replayer, maxStubDim, counts, findings);
				} catch (Throwable e) {
					counts.computeIfAbsent("error", k -> new AtomicInteger()).incrementAndGet();
					findings.add("ERROR\t" + p + "\t" + e);
				}
				int d = done.incrementAndGet();
				if (d % 1000 == 0) {
					long ms = (System.nanoTime() - t0) / 1_000_000;
					log.info("[progress] {}/{} scanned, {} findings, {}ms elapsed, ~{}s remaining", d, paths.size(),
							findings.size(), ms, ms * (paths.size() - d) / d / 1000);
				}
			});
		}
		pool.shutdown();
		pool.awaitTermination(7, TimeUnit.DAYS);
		Files.createDirectories(report.toAbsolutePath().getParent());
		List<String> sorted = new ArrayList<>(findings);
		Collections.sort(sorted);
		Files.write(report, sorted);
		log.info("ScanExactDecisions: {} files; counts {}; {} findings → {}", paths.size(), new java.util.TreeMap<>(counts),
				sorted.size(), report);
	}

	private static void scan(Path p, LineageReplayer replayer, int maxStubDim, Map<String, AtomicInteger> counts,
			List<String> findings) throws IOException {
		JsonNode node = SchemeIO.parseJson(p.toFile());
		if (!node.path("n").isArray() || SchemeIO.isNonBilinear(node) || SchemeIO.isComplex(node)
				|| node.path("commutative").asBoolean(false)) {
			count(counts, "skipped-kind");
			return;
		}
		NonCubicBilinearAlgorithm alg;
		if (!SchemeIO.isStub(node)) {
			alg = SchemeIO.isReduced(node) ? SchemeIO.readReduced(node) : SchemeIO.read(node);
			count(counts, "explicit");
		} else {
			Optional<UpstreamPin> pin = UpstreamPinStubs.pinOf(node);
			if (pin.isPresent()) {
				if (!Files.isRegularFile(UpstreamPin.cacheDir().resolve(pin.get().sha256()))) {
					count(counts, "pin-not-cached");
					return;
				}
				alg = pin.get().build();
				count(counts, "pin");
			} else {
				JsonNode n = node.path("n");
				int maxDim = Math.max(n.path(0).asInt(), Math.max(n.path(1).asInt(), n.path(2).asInt()));
				if (maxDim > maxStubDim) {
					count(counts, "large-stub");
					return;
				}
				try {
					alg = replayer.replayFromFile(p.toFile());
				} catch (RuntimeException e) {
					count(counts, "replay-fail");
					return;
				}
				count(counts, "stub");
			}
		}
		List<String> claim = SchemeIO.fieldTags(node);
		boolean exactInt = alg.isIntegral();
		boolean oldInt = toleranceIntegral(alg);
		if (exactInt != oldInt) {
			findings.add("INTEGER\t" + p + "\texact=" + exactInt + " old(1e-9 double)=" + oldInt + " claim=" + claim);
		}
		boolean charZero = claim.stream().anyMatch(List.of("Z", "Q", "R", "C")::contains);
		if (charZero) {
			boolean exact = Verifier.passesRandomMatmulSpotCheckExact(alg);
			boolean numerical = Verifier.passesRandomMatmulSpotCheckNumerical(alg);
			if (exact != numerical) {
				findings.add("VALIDITY\t" + p + "\texact=" + exact + " old(double)=" + numerical + " numericalCoefficient="
						+ Verifier.hasNumericalCoefficient(alg) + " claim=" + claim);
			}
		}
		ProvenFields.Stamp s = ProvenFields.prove(alg, claim);
		if (!s.overclaims().isEmpty()) {
			findings.add("OVERCLAIM\t" + p + "\t" + s.overclaims() + " claim=" + claim);
		}
		if (!s.fields().equals(claim)) {
			findings.add("RESTAMP\t" + p + "\t" + claim + " -> " + s.fields());
		}
	}

	/** The old decision, for comparison only: every double within 1e-9 of an integer. */
	private static boolean toleranceIntegral(NonCubicBilinearAlgorithm alg) {
		boolean[] ok = { true };
		for (eu.solven.matmul.FactorMatrix f : List.of(alg.u(), alg.v(), alg.w())) {
			f.forEachNonZero((r, c, v) -> ok[0] &= Math.abs(v - Math.rint(v)) <= 1e-9);
		}
		return ok[0];
	}

	private static void count(Map<String, AtomicInteger> counts, String k) {
		counts.computeIfAbsent(k, x -> new AtomicInteger()).incrementAndGet();
	}

	private static int intArg(List<String> a, String prefix, int def) {
		return a.stream().filter(s -> s.startsWith(prefix)).findFirst().map(s -> Integer.parseInt(s.substring(prefix.length())))
				.orElse(def);
	}

	private static String strArg(List<String> a, String prefix, String def) {
		return a.stream().filter(s -> s.startsWith(prefix)).findFirst().map(s -> s.substring(prefix.length())).orElse(def);
	}
}
