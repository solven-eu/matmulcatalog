package eu.solven.matmul.docs.verify;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.List;
import java.util.Set;
import java.util.TreeSet;
import java.util.concurrent.ConcurrentLinkedQueue;
import java.util.concurrent.ForkJoinPool;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.stream.Stream;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.docs.VerifySchemes;
import eu.solven.matmul.verifiers.Verifier;
import lombok.extern.slf4j.Slf4j;
import tools.jackson.databind.JsonNode;

/**
 * Independent identity check of every stub whose lineage holds a {@code MergeShared} layer (the kin-row
 * "free merges" of schemes#40, written without the full identity check because the merge replay itself
 * proves the tensor is preserved).
 *
 * <p>Each stub is replayed in its own field universe ({@link VerifySchemes#lookupFor}), then:</p>
 * <ul>
 * <li><b>replay</b>: its content hash must start with the stamped {@code hash}, its rank equal {@code m};</li>
 * <li><b>coefficients</b>: no claimed field is contradicted by the replayed coefficients;</li>
 * <li><b>spot</b> (every stub, every claimed field; {@link Verifier#spotCheckFailuresOverFields}): random matmul over GF(q), exact integers: q = 1 000 003
 * for a characteristic-0 claim (Z/Q/R/C), q = 2 / 3 for F2 / F3 with more samples;</li>
 * <li><b>full</b> (every stub with max dim ≤ {@code --full-max-dim}, plus a stratified sample of the larger
 * ones): the whole tensor residual mod a prime ({@link Verifier#residualNonCubicFp}) — mod 2 147 483 647 for a
 * characteristic-0 claim (a residual non-zero over ℚ survives unless that prime divides every residual
 * entry), mod 2 / 3 for F2 / F3 (an exact proof there).</li>
 * </ul>
 *
 * <p>{@code --files=list} (one path per line, {@code @} prefix optional) checks only the listed stubs instead of
 * walking {@code --schemes-root}; the full-check selection then applies to that list.</p>
 *
 * <p>First run, 2027-01-01, schemes ad8cdba: 506 stubs, all OK; the full check on 93 of them (every stub at dim ≤ 20
 * and 60 sampled up to ⟨30,32,32⟩:14153). About 3 h on 3 threads, most of it the dim-32 full checks
 * (⟨30,32,32⟩ alone: 2 h 10 min); the spot checks take about a second each.</p>
 *
 * <pre>
 * mvn -q exec:java -Dexec.mainClass=eu.solven.matmul.docs.verify.VerifyMergeSharedStubs \
 *     -Dexec.args="--threads=3 --full-max-dim=20 --full-sample=60 [--files=@list.txt]"
 * </pre>
 */
@Slf4j
public final class VerifyMergeSharedStubs {
	static final int FULL_PRIME = 2_147_483_647;
	private static final Set<String> CHAR_ZERO = Set.of("Z", "Q", "R", "C");

	private VerifyMergeSharedStubs() {}

	/** True when the file's lineage (the JSON tree, not only {@code lineage_str}) holds a MergeShared node. */
	static boolean hasMergeShared(JsonNode root) {
		JsonNode l = root.get("lineage");
		return l != null && containsOp(l, "MergeShared");
	}

	private static boolean containsOp(JsonNode n, String op) {
		if (n.isObject()) {
			JsonNode o = n.get("op");
			if (o != null && op.equals(o.asString())) return true;
			for (var e : n.properties()) if (containsOp(e.getValue(), op)) return true;
		} else if (n.isArray()) {
			for (JsonNode c : n) if (containsOp(c, op)) return true;
		}
		return false;
	}

	/** Failure messages for one replayed scheme against its claimed fields ({@code full}: whole-tensor check too). */
	static List<String> check(NonCubicBilinearAlgorithm a, List<String> fields, boolean full) {
		List<String> out = new ArrayList<>();
		for (String why : SchemeIO.fieldsContradictedByCoefficients(a, fields)) out.add("coefficients: " + why);
		out.addAll(Verifier.spotCheckFailuresOverFields(a, fields));
		boolean charZero = fields.stream().anyMatch(CHAR_ZERO::contains);
		if (full) {
			if (charZero && !Verifier.residualNonCubicFp(a, FULL_PRIME).exact()) out.add("full mod " + FULL_PRIME);
			if (fields.contains("F2") && !Verifier.residualNonCubicFp(a, 2).exact()) out.add("full mod 2");
			if (fields.contains("F3") && !Verifier.residualNonCubicFp(a, 3).exact()) out.add("full mod 3");
		}
		return out;
	}

	record Row(Path path, String shape, int maxDim, int rank, List<String> fields, String verdict, String detail,
			boolean full, long ms) {}

	public static void main(String[] args) throws Exception {
		List<String> argv = Arrays.asList(args);
		Path root = Path.of(arg(argv, "--schemes-root", "src/main/resources/catalog/schemes"));
		int threads = Integer.parseInt(arg(argv, "--threads", "3"));
		int fullMaxDim = Integer.parseInt(arg(argv, "--full-max-dim", "20"));
		int fullSample = Integer.parseInt(arg(argv, "--full-sample", "60"));
		Path tsv = Path.of(arg(argv, "--tsv", "target/verify-merge-shared.tsv"));

		List<Path> files = new ArrayList<>();
		java.util.Map<Path, int[]> dimRank = new java.util.HashMap<>();
		String only = arg(argv, "--files", null);
		List<Path> candidates;
		if (only != null) {
			candidates = Files.readAllLines(Path.of(only.startsWith("@") ? only.substring(1) : only)).stream()
					.map(String::strip).filter(l -> !l.isEmpty()).map(Path::of).toList();
		} else {
			try (Stream<Path> s = Files.walk(root)) {
				candidates = s.filter(x -> x.toString().endsWith(".json")).toList();
			}
		}
		{
			for (Path p : candidates) {
				if (!Files.readString(p).contains("\"MergeShared\"")) continue;
				JsonNode r = SchemeIO.parseJson(p.toFile());
				if (!hasMergeShared(r)) continue;
				files.add(p);
				JsonNode n = r.get("n");
				int md = Math.max(n.get(0).asInt(), Math.max(n.get(1).asInt(), n.get(2).asInt()));
				dimRank.put(p, new int[] { md, r.path("m").asInt() });
			}
		}
		Collections.sort(files);
		// full set: every stub at max dim <= fullMaxDim, plus a stratified sample (by max dim) of the rest,
		// always including the largest
		List<Path> big = new ArrayList<>();
		Set<Path> fullSet = new TreeSet<>();
		for (Path p : files) {
			if (dimRank.get(p)[0] <= fullMaxDim) fullSet.add(p);
			else big.add(p);
		}
		big.sort(java.util.Comparator.comparingInt((Path x) -> dimRank.get(x)[0]).thenComparingInt(x -> dimRank.get(x)[1]));
		if (!big.isEmpty()) {
			int take = Math.min(fullSample, big.size());
			for (int i = 0; i < take; i++) fullSet.add(big.get((int) ((long) i * (big.size() - 1) / Math.max(1, take - 1))));
			fullSet.add(big.get(big.size() - 1));
		}
		log.info("VerifyMergeSharedStubs: {} MergeShared stubs, {} get the full check", files.size(), fullSet.size());

		FieldAwareLookup q = new FieldAwareLookup("Q");
		ConcurrentLinkedQueue<Row> rows = new ConcurrentLinkedQueue<>();
		AtomicInteger done = new AtomicInteger(), failed = new AtomicInteger();
		long t0 = System.nanoTime();
		ForkJoinPool pool = new ForkJoinPool(threads);
		pool.submit(() -> files.parallelStream().forEach(p -> {
			long s = System.nanoTime();
			Row row;
			try {
				JsonNode r = SchemeIO.parseJson(p.toFile());
				List<String> fields = SchemeIO.fieldTags(r);
				String stamped = SchemeIO.readHash(r);
				int m = r.path("m").asInt();
				NonCubicBilinearAlgorithm a = VerifySchemes.replayerFor(VerifySchemes.lookupFor(r, q)).replayFromFile(p.toFile());
				List<String> why = new ArrayList<>();
				if (a == null) {
					why.add("replay returned null");
				} else {
					String h = SchemeIO.contentHash(a);
					if (stamped != null && !h.startsWith(stamped)) why.add("hash " + stamped + " -> " + h.substring(0, 12));
					if (a.r != m) why.add("rank m=" + m + " replay=" + a.r);
					why.addAll(check(a, fields, fullSet.contains(p)));
				}
				row = new Row(p, shape(r), dimRank.get(p)[0], m, fields, why.isEmpty() ? "OK" : "FAIL", String.join("; ", why),
						fullSet.contains(p), (System.nanoTime() - s) / 1_000_000);
			} catch (Exception | StackOverflowError e) {
				row = new Row(p, "?", dimRank.get(p)[0], -1, List.of(), "ERROR", e.toString(), fullSet.contains(p),
						(System.nanoTime() - s) / 1_000_000);
			}
			rows.add(row);
			if (!"OK".equals(row.verdict())) {
				failed.incrementAndGet();
				log.warn("[{}] {} {}", row.verdict(), p.getFileName(), row.detail());
			}
			int d = done.incrementAndGet();
			if (d % 20 == 0 || d == files.size()) {
				long el = (System.nanoTime() - t0) / 1_000_000;
				log.info("[progress] {}/{} processed, {} not OK, {}ms elapsed", d, files.size(), failed.get(), el);
			}
		})).get();
		pool.shutdown();

		Files.createDirectories(tsv.toAbsolutePath().getParent());
		List<String> lines = new ArrayList<>();
		lines.add("file\tshape\tmax_dim\tm\tfields\tfull\tverdict\tms\tdetail");
		rows.stream().sorted((x, y) -> x.path().compareTo(y.path())).forEach(r -> lines.add(String.join("\t",
				r.path().getFileName().toString(), r.shape(), "" + r.maxDim(), "" + r.rank(), String.join(",", r.fields()),
				"" + r.full(), r.verdict(), "" + r.ms(), r.detail())));
		Files.write(tsv, lines);
		long ok = rows.stream().filter(r -> "OK".equals(r.verdict())).count();
		long fullOk = rows.stream().filter(r -> r.full() && "OK".equals(r.verdict())).count();
		log.info("=== done: {} stubs, {} OK, {} not OK; full check on {} ({} OK); tsv {} ===", rows.size(), ok,
				rows.size() - ok, fullSet.size(), fullOk, tsv);
		if (ok != rows.size()) System.exit(1);
	}

	private static String shape(JsonNode r) {
		JsonNode n = r.get("n");
		return n != null && n.isArray() ? n.get(0).asInt() + "x" + n.get(1).asInt() + "x" + n.get(2).asInt() : "?";
	}

	private static String arg(List<String> argv, String key, String dflt) {
		for (String a : argv) if (a.startsWith(key + "=")) return a.substring(key.length() + 1);
		return dflt;
	}

}
