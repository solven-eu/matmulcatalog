package eu.solven.matmul.docs.migrate;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.Map;
import java.util.Optional;
import java.util.concurrent.ForkJoinPool;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.concurrent.atomic.AtomicLong;
import java.util.stream.Stream;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldRefutation;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.io.UpstreamPin;
import eu.solven.matmul.io.UpstreamPinStubs;
import lombok.extern.slf4j.Slf4j;
import tools.jackson.databind.JsonNode;
import tools.jackson.databind.node.ArrayNode;
import tools.jackson.databind.node.ObjectNode;

/**
 * Re-stamps F₂ / F₃ on every {@code class=Q} upstream pin stub from its decoded coefficients (exact
 * residual mod 2 and mod 3, {@link UpstreamPin#modularFields}). Until 2026-12-22 the pin importer
 * capped a stub's fields by its class ({@code Q → [Q,R,C]}), so a rational scheme whose denominators
 * are coprime to 3 lost its F₃ (two Perminov pins were fixed by hand in schemes#8); the producer now
 * keeps the gate's verdict ({@link UpstreamPin#stubFields}), this driver repairs the stubs written
 * before. The characteristic-0 part of {@code fields[]} is kept as is; {@code fields_not[]} becomes
 * what the coefficients refute ({@link FieldRefutation}). Both directions are applied: a stub claiming F₂/F₃ its bytes do
 * not reduce to loses it.
 *
 * <p>Reads the pinned bytes from the local cache ({@code ~/.cache/matmulcatalog/upstream}); a cache
 * miss is reported and skipped unless {@code --download}. Dry-run unless {@code --execute}.
 * {@code --threads=N} (default 2): each exact residual is itself parallel.</p>
 *
 * <pre>MAVEN_OPTS="-Xmx6g -XX:+HeapDumpOnOutOfMemoryError -XX:HeapDumpPath=target/oom-dumps/" \
 *     mvn -q -ntp exec:java -Dexec.mainClass=eu.solven.matmul.docs.migrate.RestampPinModularFields \
 *     -Dexec.args="--execute"</pre>
 */
@Slf4j
public final class RestampPinModularFields {

	private static final Path SCHEMES_ROOT = Path.of("src/main/resources/catalog/schemes");
	private static final List<String> ORDER = List.of("F2", "F3", "Z", "Q", "R", "C");

	private RestampPinModularFields() {}

	/** A Q pin stub to restamp, with a work weight (dense cells × rank) for the ETA. */
	record Todo(Path file, UpstreamPin pin, long weight) {}

	public static void main(String[] args) throws Exception {
		List<String> a = List.of(args);
		boolean execute = a.contains("--execute");
		boolean download = a.contains("--download");
		int threads = a.stream().filter(s -> s.startsWith("--threads=")).map(s -> Integer.parseInt(s.substring(10)))
				.findFirst().orElse(2);
		Path root = a.stream().filter(s -> s.startsWith("--schemes-root=")).map(s -> Path.of(s.substring(15)))
				.findFirst().orElse(SCHEMES_ROOT);

		List<Todo> todo = new ArrayList<>();
		try (Stream<Path> walk = Files.walk(root)) {
			for (Path f : walk.filter(p -> p.toString().endsWith(".json")).toList()) {
				JsonNode node = SchemeIO.parseJson(f.toFile());
				Optional<UpstreamPin> pin = UpstreamPinStubs.pinOf(node);
				if (pin.isEmpty() || !pin.get().cls().equals("Q")) continue;
				JsonNode n = node.path("n");
				long cells = (long) n.path(0).asInt() * n.path(1).asInt() * n.path(1).asInt() * n.path(2).asInt();
				todo.add(new Todo(f, pin.get(), cells * Math.max(1, node.path("m").asInt())));
			}
		}
		todo.sort((x, y) -> Long.compare(x.weight(), y.weight()));
		long totalWeight = todo.stream().mapToLong(Todo::weight).sum();
		log.info("RestampPinModularFields: {} Q pin stubs under {} (threads={}, execute={}, download={})", todo.size(),
				root, threads, execute, download);

		AtomicInteger done = new AtomicInteger(), changed = new AtomicInteger(), missing = new AtomicInteger(),
				errors = new AtomicInteger();
		AtomicLong doneWeight = new AtomicLong();
		List<String> report = Collections.synchronizedList(new ArrayList<>());
		long t0 = System.nanoTime();
		ForkJoinPool pool = new ForkJoinPool(threads);
		try {
			pool.submit(() -> todo.parallelStream().forEach(t -> {
				try {
					if (!download && !Files.isRegularFile(UpstreamPin.cacheDir().resolve(t.pin().sha256()))) {
						missing.incrementAndGet();
						log.warn("[MISS] {} not in the pin cache (rerun with --download)", t.file().getFileName());
						return;
					}
					String why = restamp(t.file(), t.pin().build(), execute);
					if (why != null) {
						changed.incrementAndGet();
						report.add(t.file().getFileName() + ": " + why);
						log.info("[CHANGE] {}: {}{}", t.file().getFileName(), why, execute ? "" : " (dry-run)");
					}
				} catch (Exception | OutOfMemoryError e) {
					errors.incrementAndGet();
					log.warn("[ERR] {}: {}", t.file().getFileName(), e.toString());
				} finally {
					int d = done.incrementAndGet();
					long w = doneWeight.addAndGet(t.weight());
					if (d % 50 == 0 || d == todo.size()) {
						long ms = (System.nanoTime() - t0) / 1_000_000L;
						// Weighted ETA: the list runs light-to-heavy, so a count-based rate under-estimates.
						long eta = w == 0 ? -1 : (long) (ms * (double) (totalWeight - w) / w / 1000);
						log.info("[progress] {}/{} processed ({} changed, {} cache-miss, {} error) {}ms elapsed, ~{}s remaining",
								d, todo.size(), changed.get(), missing.get(), errors.get(), ms, eta);
					}
				}
			})).get();
		} finally {
			pool.shutdown();
		}
		Collections.sort(report);
		report.forEach(r -> log.info("  {}", r));
		log.info("RestampPinModularFields: {} Q pin stubs, {} changed, {} cache-miss, {} error(s), execute={}",
				todo.size(), changed.get(), missing.get(), errors.get(), execute);
	}

	/**
	 * Re-stamps one Q pin stub's F₂/F₃ from {@code alg}; returns a description of the change, or
	 * null when the stamp already matches. Writes through the canonical formatter, in place (the
	 * keys keep their position).
	 */
	static String restamp(Path file, NonCubicBilinearAlgorithm alg, boolean execute) throws Exception {
		String existing = Files.readString(file);
		ObjectNode root = (ObjectNode) SchemeIO.parseJson(file.toFile());
		List<String> cur = SchemeIO.fieldTags(root);
		List<String> modular = UpstreamPin.modularFields(alg);
		List<String> next = new ArrayList<>();
		for (String t : ORDER) {
			boolean isModular = t.equals("F2") || t.equals("F3");
			if (isModular ? modular.contains(t) : cur.contains(t)) next.add(t);
		}
		if (next.equals(cur)) return null;
		root.set("fields", strings(root, next));
		// What the decoded coefficients refute, never the complement of fields[].
		root.set("fields_not", strings(root, FieldRefutation.refute(alg, next, false).fieldsNot(next)));
		SchemeIO.updateFields(file.toFile(), root, existing, Map.of(), List.of(), execute);
		return "fields " + cur + " → " + next;
	}

	private static ArrayNode strings(ObjectNode root, List<String> values) {
		ArrayNode arr = root.arrayNode();
		values.forEach(arr::add);
		return arr;
	}
}
