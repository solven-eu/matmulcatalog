package eu.solven.matmul.docs.verify;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.IdentityHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;
import java.util.concurrent.ConcurrentHashMap;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.concurrent.atomic.AtomicLong;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import java.util.stream.Stream;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.search.LineageReplayer;
import lombok.extern.slf4j.Slf4j;
import tools.jackson.databind.JsonNode;

/**
 * Catalog-wide stub hash-drift scan: replay every stub and compare what it builds TODAY, (rank, content hash),
 * with what it recorded ({@code m}, {@code hash}). A stub's {@code hash} is the identity every {@code shape@hash}
 * pin, deep link and field proof relies on, so a stub that builds other matrices than it recorded is a broken
 * record even at the same rank.
 *
 * <p>Classes ({@link Cls}): {@code SAME}, {@code SAME_RANK_OTHER_HASH}, {@code LOWER} (replays below the record:
 * loose), {@code HIGHER} (replays above it: a false claim), {@code FAILS} (no replay). For a drifted stub the row
 * also tells which moving parts its own lineage holds: bare / legacy shape-best leaves, unpinned
 * {@code SerendipitousProduct} nodes, recombinations, and the stubs it pins (a pin on a stub pins a lineage, so a
 * drifted pinned stub propagates). With {@code --legacy}, a drifted stub is also replayed the legacy way
 * (recombination leaves ignored) to tell whether that semantics still rebuilds the stamp.</p>
 *
 * <p>The {@code numerical} column flags a replay holding a raw-double coefficient (no exact field provable).</p>
 *
 * <p>One TSV row per stub, appended and flushed as it completes ({@code --out}); {@code --resume} skips the files
 * already in it, so a killed run continues. Lightest first (rank × max dim), 4 threads by default.</p>
 *
 * <pre>
 * MAVEN_OPTS="-Xmx8g -XX:+HeapDumpOnOutOfMemoryError -XX:HeapDumpPath=target/oom-dumps/" \
 *   mvn -q -ntp exec:java -Dexec.mainClass=eu.solven.matmul.docs.verify.ScanStubHashDrift \
 *   -Dexec.args="--out=target/hash-drift.tsv [--files=list] [--min-dim=N] [--max-dim=N] [--threads=4] [--legacy] [--resume]"
 * </pre>
 */
@Slf4j
public final class ScanStubHashDrift {
	private ScanStubHashDrift() {}

	/** Recorded (m, hash) vs replayed (r, hash). */
	public enum Cls {
		SAME, SAME_RANK_OTHER_HASH, LOWER, HIGHER, FAILS, NO_HASH
	}

	public static final String HEADER = "file\tshape\tdim\tclass\tm\tr\thash7\treplay7\tmoving_leaves"
			+ "\tunpinned_sp\trecombs\tpinned_stubs\tlegacy7\tms\tnumerical\terror";

	public static void main(String[] args) throws Exception {
		List<String> a = List.of(args);
		Path out = Path.of(arg(a, "--out=", "target/hash-drift.tsv"));
		Path root = Path.of(arg(a, "--schemes-root=", "src/main/resources/catalog/schemes"));
		String filesList = arg(a, "--files=", null);
		int minDim = Integer.parseInt(arg(a, "--min-dim=", "0"));
		int maxDim = Integer.parseInt(arg(a, "--max-dim=", "1000"));
		int threads = Integer.parseInt(arg(a, "--threads=", "4"));
		boolean legacy = a.contains("--legacy");
		boolean resume = a.contains("--resume");

		List<Path> paths = new ArrayList<>();
		if (filesList != null) {
			for (String l : Files.readAllLines(Path.of(filesList))) if (!l.isBlank()) paths.add(Path.of(l.strip()));
		} else {
			try (Stream<Path> w = Files.walk(root)) {
				paths.addAll(w.filter(p -> p.toString().endsWith(".json")).sorted().toList());
			}
		}
		Set<String> done0 = new HashSet<>();
		if (resume && Files.exists(out)) {
			for (String l : Files.readAllLines(out)) if (!l.startsWith("file\t")) done0.add(l.split("\t", 2)[0]);
		}
		record Todo(Path file, int dim, long weight) {}
		List<Todo> todo = new ArrayList<>();
		for (Path p : paths) {
			if (done0.contains(p.toString())) continue;
			Header h = header(p);
			if (h == null || !h.stub() || h.dim() < minDim || h.dim() > maxDim) continue;
			todo.add(new Todo(p, h.dim(), Math.max(1L, (long) h.m() * h.dim())));
		}
		todo.sort((x, y) -> Long.compare(x.weight(), y.weight()));
		long totalWeight = todo.stream().mapToLong(Todo::weight).sum();
		log.info("ScanStubHashDrift: {} stubs (dims [{}, {}], threads={}, legacy={}, {} already done) → {}", todo.size(),
				minDim, maxDim, threads, legacy, done0.size(), out);
		if (out.getParent() != null) Files.createDirectories(out.getParent());
		if (!Files.exists(out) || !resume) Files.writeString(out, HEADER + "\n");

		// A char-0 stub replays through the Q lookup (it admits Z and Q atoms); a stub claiming only F2 / F3
		// stands on atoms the Q lookup does not index, so it replays through its own field's lookup.
		Map<String, LineageReplayer> replayers = new ConcurrentHashMap<>();
		java.util.function.Function<Path, LineageReplayer> replayerOf = p -> replayers.computeIfAbsent(replayField(p),
				fld -> LineageReplayer.withDefaultPool(new FieldAwareLookup(fld)));
		Map<Cls, AtomicInteger> counts = new ConcurrentHashMap<>();
		AtomicInteger done = new AtomicInteger();
		AtomicLong doneWeight = new AtomicLong(), lastLog = new AtomicLong(System.nanoTime());
		long t0 = System.nanoTime();
		try (BufferedWriter w = Files.newBufferedWriter(out, StandardCharsets.UTF_8, StandardOpenOption.APPEND)) {
			ExecutorService pool = Executors.newFixedThreadPool(threads);
			try {
				List<Future<?>> fs = new ArrayList<>();
				for (Todo t : todo) {
					fs.add(pool.submit(() -> {
						Row row = scan(t.file(), replayerOf.apply(t.file()), legacy);
						counts.computeIfAbsent(row.cls(), k -> new AtomicInteger()).incrementAndGet();
						synchronized (w) {
							try {
								w.write(row.tsv());
								w.write('\n');
								w.flush();
							} catch (IOException e) {
								throw new java.io.UncheckedIOException(e);
							}
						}
						int d = done.incrementAndGet();
						long dw = doneWeight.addAndGet(t.weight());
						long now = System.nanoTime(), last = lastLog.get();
						if (d % 500 == 0 || d == todo.size()
								|| (now - last > 60_000_000_000L && lastLog.compareAndSet(last, now))) {
							long ms = (now - t0) / 1_000_000L;
							// Work-weighted ETA (rank × max dim): the heavy tail is ~1000× the head.
							long eta = dw == 0 ? -1 : (long) (ms * (double) (totalWeight - dw) / dw / 1000);
							log.info("[progress] {}/{} stubs (dim {}), {} | {}ms elapsed, ~{}s remaining (work-weighted)", d,
									todo.size(), t.dim(), new TreeMap<>(counts), ms, eta);
						}
					}));
				}
				for (Future<?> f : fs) f.get();
			} finally {
				pool.shutdown();
			}
		}
		log.info("=== ScanStubHashDrift done: {} ===", new TreeMap<>(counts));
	}

	record Header(boolean stub, int dim, int m) {}

	/**
	 * The lookup field a stub replays under: {@code Q} when it claims any characteristic-0 field (or none), else its
	 * modular field ({@code F2} before {@code F3}).
	 */
	public static String replayField(Path p) {
		try {
			List<String> f = SchemeIO.fieldTags(SchemeIO.parseJson(p.toFile()));
			if (f.isEmpty() || f.stream().anyMatch(t -> Set.of("Z", "Q", "R", "C").contains(t))) return "Q";
			return f.contains("F2") ? "F2" : f.contains("F3") ? "F3" : "Q";
		} catch (IOException e) {
			return "Q";
		}
	}

	// Top-level keys only (two-space indent): lineage nodes carry their own "n" / "m" (OrientAs).
	private static final Pattern N_HEADER = Pattern.compile("\n  \"n\"\\s*:\\s*\\[\\s*(\\d+)\\s*,\\s*(\\d+)\\s*,\\s*(\\d+)\\s*\\]");
	private static final Pattern M_HEADER = Pattern.compile("\n  \"m\"\\s*:\\s*(\\d+)");
	private static final Pattern STUB = Pattern.compile("\n  \"scheme_type\"\\s*:\\s*\"stub\"");

	/**
	 * Is it a stub, its max dim and recorded m. Explicit files are told apart from a head sniff (their {@code u}
	 * matrices are large); a stub is parsed whole, since its top-level keys follow a lineage of any length.
	 */
	static Header header(Path p) throws IOException {
		String h;
		try (var in = Files.newInputStream(p)) {
			h = new String(in.readNBytes(8192), StandardCharsets.UTF_8);
		}
		if (h.contains("\n  \"u\"") || h.contains("\n  \"u_sparse\"")) return new Header(false, 0, 0);
		String all = Files.readString(p);
		Matcher n = N_HEADER.matcher(all), m = M_HEADER.matcher(all);
		boolean stub = STUB.matcher(all).find();
		if (!n.find() || !m.find()) return new Header(stub, 0, 0);
		int d = Math.max(Integer.parseInt(n.group(1)), Math.max(Integer.parseInt(n.group(2)), Integer.parseInt(n.group(3))));
		return new Header(stub, d, Integer.parseInt(m.group(1)));
	}

	/** One scanned stub. */
	public record Row(Path file, String shape, int dim, Cls cls, int m, int r, String hash, String replay,
			int movingLeaves, int unpinnedSp, int recombs, List<String> pinnedStubs, String legacy,
			long ms, boolean numerical, String error) {
		String tsv() {
			return String.join("\t", file.toString(), shape, Integer.toString(dim), cls.name(), Integer.toString(m),
					Integer.toString(r), h7(hash), h7(replay),
					Integer.toString(movingLeaves), Integer.toString(unpinnedSp), Integer.toString(recombs),
					String.join(",", pinnedStubs), h7(legacy), Long.toString(ms),
					numerical ? "NUMERICAL" : "",
					error == null ? "" : error.replace('\t', ' ').replace('\n', ' '));
		}

		private static String h7(String h) {
			return h == null ? "" : h.substring(0, Math.min(7, h.length()));
		}
	}

	/** Replay one stub and classify it against its record. */
	public static Row scan(Path f, LineageReplayer replayer, boolean legacy) {
		long t0 = System.nanoTime();
		String shape = "?";
		int dim = 0, m = -1, moving = 0, sp = 0, rc = 0;
		String hash = null;
		List<String> pinnedStubs = new ArrayList<>();
		try {
			JsonNode root = SchemeIO.parseJson(f.toFile());
			JsonNode n = root.path("n");
			shape = n.path(0).asInt() + "x" + n.path(1).asInt() + "x" + n.path(2).asInt();
			dim = Math.max(n.path(0).asInt(), Math.max(n.path(1).asInt(), n.path(2).asInt()));
			m = root.path("m").asInt(-1);
			hash = SchemeIO.readHash(root);
			JsonNode lin = root.get("lineage");
			List<String> refs = new ArrayList<>();
			walk(lin, refs);
			for (String ref : new LinkedHashSet<>(refs)) {
				LineageReplayer.LeafResolution lr = replayer.classifyLeaf(ref, f);
				switch (lr.cls()) {
					case SHAPE_BEST, LEGACY_SHAPE_BEST -> moving++;
					case PINNED_STUB -> pinnedStubs.add(lr.stubFile().getFileName().toString());
					default -> {
					}
				}
			}
			sp = count(lin, "SerendipitousProduct", true);
			rc = count(lin, "Recombination", false) + count(lin, "RecombinationN", false);
			NonCubicBilinearAlgorithm alg;
			try {
				alg = replayer.replayFromFile(f.toFile());
			} catch (RuntimeException | StackOverflowError e) {
				return new Row(f, shape, dim, Cls.FAILS, m, -1, hash, null, moving, sp, rc, pinnedStubs, null,
						ms(t0), false, e.toString());
			}
			String rh = SchemeIO.contentHash(alg);
			Cls cls;
			if (alg.r > m) cls = Cls.HIGHER;
			else if (alg.r < m) cls = Cls.LOWER;
			else if (hash == null || hash.isBlank()) cls = Cls.NO_HASH;
			else cls = rh.startsWith(hash) ? Cls.SAME : Cls.SAME_RANK_OTHER_HASH;
			String legacyHash = null;
			if (cls != Cls.SAME && cls != Cls.NO_HASH) {
				if (legacy) {
					try {
						Lineage.Node ln = SchemeIO.readLineage(root).orElseThrow();
						NonCubicBilinearAlgorithm la = replayer.replayRecordingLegacy(ln, new IdentityHashMap<>(),
								new IdentityHashMap<>());
						if (la.n != alg.n || la.m != alg.m || la.p != alg.p) {
							la = la.orientAs(alg.n, alg.m, alg.p).orElse(la);
						}
						legacyHash = SchemeIO.contentHash(la);
					} catch (RuntimeException | StackOverflowError e) {
						legacyHash = "ERR";
					}
				}
			}
			// A raw-double coefficient in the replay: no exact field can be proven on it (exact rationals are a
			// standing requirement; the SubstProject double arithmetic was the 2026-12-30 producer).
			boolean numerical = eu.solven.matmul.catalog.FieldRefutation.denominators(alg).numerical();
			return new Row(f, shape, dim, cls, m, alg.r, hash, rh, moving, sp, rc, pinnedStubs, legacyHash,
					ms(t0), numerical, null);
		} catch (Exception | StackOverflowError e) {
			return new Row(f, shape, dim, Cls.FAILS, m, -1, hash, null, moving, sp, rc, pinnedStubs, null, ms(t0),
					false, e.toString());
		}
	}

	private static long ms(long t0) {
		return (System.nanoTime() - t0) / 1_000_000L;
	}

	private static void walk(JsonNode node, List<String> refs) {
		if (node == null) return;
		if (node.isObject()) {
			if ("Atom".equals(node.path("op").asString("")) && node.has("ref")) {
				refs.add(node.get("ref").asString());
				return;
			}
			for (var e : node.properties()) walk(e.getValue(), refs);
		} else if (node.isArray()) {
			for (JsonNode c : node) walk(c, refs);
		}
	}

	private static int count(JsonNode node, String op, boolean unpinnedOnly) {
		if (node == null) return 0;
		int k = 0;
		if (node.isObject()) {
			if (op.equals(node.path("op").asString("")) && (!unpinnedOnly || !node.has("innerPins"))) k++;
			for (var e : node.properties()) k += count(e.getValue(), op, unpinnedOnly);
		} else if (node.isArray()) {
			for (JsonNode c : node) k += count(c, op, unpinnedOnly);
		}
		return k;
	}

	private static String arg(List<String> a, String prefix, String dflt) {
		return a.stream().filter(s -> s.startsWith(prefix)).map(s -> s.substring(prefix.length())).findFirst().orElse(dflt);
	}
}
