package eu.solven.matmul.docs.verify;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;
import java.util.concurrent.ConcurrentHashMap;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.concurrent.atomic.AtomicLong;
import java.util.stream.Collectors;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.search.LineageReplayer;
import lombok.extern.slf4j.Slf4j;
import tools.jackson.databind.JsonNode;

/**
 * Replays the lineage of every <em>explicit</em> scheme file (matrices AND a lineage) and compares the
 * result with the file's own matrices: an explicit file's lineage is provenance, and a moving part of it
 * (a bare-shape leaf, an unpinned {@code SerendipitousProduct}, a {@code Recombination} that resolves its
 * sub-blocks by shape) can make it replay to other content — possibly at a lower rank, i.e. a better
 * scheme constructible today from that lineage.
 *
 * <p>Classes: {@code SAME} (content hash equal), {@code SAME_RANK} (other content, same rank),
 * {@code BETTER} / {@code WORSE} (replay rank below / above the stored rank), {@code FAILS} (does not
 * replay). For each {@code BETTER} row the replay rank is compared with the catalog-best of every field the
 * replayed scheme is exactly valid over ({@code NarrowFields.verifyFields}: Z-exact ⇒ every field, else
 * Q / F₂ / F₃ checked one by one); the catalog-best per field is the lowest {@code m} among the
 * non-commutative files whose {@code fields[]} names it. A row below that best is flagged
 * {@code RECORD_CANDIDATE}. The cause column lists the moving parts of the lineage and what they resolve to today.</p>
 *
 * <p>Read-only: nothing in the catalog is written.</p>
 *
 * <pre>MAVEN_OPTS="-Xmx12g -XX:+HeapDumpOnOutOfMemoryError -XX:HeapDumpPath=target/oom-dumps/" \
 *   mvn -q -ntp exec:java -Dexec.mainClass=eu.solven.matmul.docs.verify.ReplayExplicitLineages \
 *   -Dexec.args="--out=target/explicit-replay.tsv [--max-dim=16] [--shape=NxMxP]"</pre>
 */
@Slf4j
public final class ReplayExplicitLineages {
	private ReplayExplicitLineages() {}

	public static final List<String> FIELDS = List.of("F2", "F3", "Z", "Q", "R");

	public static void main(String[] args) throws Exception {
		Path root = Path.of("src/main/resources/catalog/schemes");
		Path out = Path.of("target/explicit-replay.tsv");
		int maxDim = Integer.MAX_VALUE;
		String shape = null;
		for (String a : args) {
			if (a.startsWith("--out=")) out = Path.of(a.substring(6));
			if (a.startsWith("--schemes-root=")) root = Path.of(a.substring(15));
			if (a.startsWith("--max-dim=")) maxDim = Integer.parseInt(a.substring(10));
			if (a.startsWith("--shape=")) shape = a.substring(8);
		}
		FieldAwareLookup lookup = new FieldAwareLookup("Q");
		LineageReplayer replayer = LineageReplayer.withDefaultPool(lookup);
		// Catalog-best per (sorted shape, field), from every file's content (fields[] membership, NC only).
		Map<String, Integer> perField = new ConcurrentHashMap<>();

		// Explicit files with a lineage. Weight = n·m·p·rank, a proxy of the replay cost.
		List<Path> files = new ArrayList<>();
		Map<Path, Long> weight = new ConcurrentHashMap<>();
		String sh = shape;
		try (var s = Files.walk(root)) {
			for (Path p : s.filter(p -> p.toString().endsWith(".json")).sorted().collect(Collectors.toList())) {
				if (sh != null && !p.getFileName().toString().startsWith(sh + "-")) continue;
				JsonNode r = SchemeIO.parseJson(p.toFile());
				JsonNode nn = r.get("n");
				if (nn != null && nn.isArray() && nn.size() == 3 && r.has("m") && !r.path("commutative").asBoolean(false)) {
					String key = sortedKey(nn.get(0).asInt(), nn.get(1).asInt(), nn.get(2).asInt());
					int mm = r.get("m").asInt();
					for (String fl : SchemeIO.fieldTags(r)) perField.merge(key + "|" + fl, mm, Math::min);
				}
				if (SchemeIO.isStub(r) || SchemeIO.isNonBilinear(r) || SchemeIO.isComplex(r)) continue;
				JsonNode l = r.get("lineage");
				if (l == null || l.isNull()) continue;
				JsonNode n = r.get("n");
				if (n == null || !n.isArray() || n.size() != 3) continue;
				int a = n.get(0).asInt(), b = n.get(1).asInt(), c = n.get(2).asInt();
				if (Math.max(a, Math.max(b, c)) > maxDim) continue;
				files.add(p);
				weight.put(p, (long) a * b * c * Math.max(1, r.path("m").asInt(1)));
			}
		}
		long totalW = weight.values().stream().mapToLong(Long::longValue).sum();
		log.info("ReplayExplicitLineages: {} explicit files with a lineage under {} (weight {})", files.size(), root,
				totalW);

		List<String> rows = Collections.synchronizedList(new ArrayList<>());
		Map<String, AtomicInteger> counts = new ConcurrentHashMap<>();
		AtomicInteger done = new AtomicInteger();
		AtomicLong doneW = new AtomicLong();
		long t0 = System.nanoTime();
		Path rootF = root;
		files.parallelStream().forEach(f -> {
			String row;
			String cls;
			try {
				Row r = classify(f, rootF, lookup, replayer, perField);
				cls = r.cls();
				row = r.tsv();
			} catch (Throwable e) {
				cls = "FAILS";
				row = "FAILS\t" + rootF.relativize(f) + "\t\t\t\t\t\t\t\t" + e.toString().replace('\t', ' ').replace('\n', ' ');
			}
			rows.add(row);
			counts.computeIfAbsent(cls, k -> new AtomicInteger()).incrementAndGet();
			int d = done.incrementAndGet();
			long dw = doneW.addAndGet(weight.get(f));
			if (d % 50 == 0) {
				long ms = (System.nanoTime() - t0) / 1_000_000;
				log.info("[progress] {}/{} files, {} | {} ms, ~{} s remaining (work-weighted)", d, files.size(),
						new TreeMap<>(counts), ms, dw == 0 ? -1 : (long) ((double) ms / dw * (totalW - dw) / 1000));
			}
		});
		List<String> sorted = new ArrayList<>(rows);
		Collections.sort(sorted);
		sorted.add(0, "class\tfile\tshape\tstored_r\treplay_r\tstored_hash7\treplay_hash7\tstored_fields\tbest_per_field"
				+ "\tcause_or_error");
		Files.createDirectories(out.toAbsolutePath().getParent());
		Files.write(out, sorted);
		log.info("=== ReplayExplicitLineages done: {} → {} ===", new TreeMap<>(counts), out);
	}

	/** One classified file. */
	record Row(String cls, String tsv) {}

	static Row classify(Path f, Path root, FieldAwareLookup lookup, LineageReplayer replayer,
			Map<String, Integer> perField) throws Exception {
		JsonNode json = SchemeIO.parseJson(f.toFile());
		NonCubicBilinearAlgorithm own = SchemeIO.read(json);
		String ownHash = SchemeIO.contentHash(own);
		List<String> fields = SchemeIO.fieldTags(json);
		String shape = own.n + "x" + own.m + "x" + own.p;
		String rel = root.relativize(f).toString();
		Lineage.Node lin = SchemeIO.readLineage(json).orElseThrow();
		NonCubicBilinearAlgorithm rep;
		try {
			rep = replayer.replay(lin);
		} catch (RuntimeException | StackOverflowError e) {
			return new Row("FAILS", String.join("\t", "FAILS", rel, shape, "" + own.r, "", ownHash.substring(0, 7), "",
					String.join(",", fields), "", e.toString().replace('\t', ' ').replace('\n', ' ')));
		}
		if (rep.n != own.n || rep.m != own.m || rep.p != own.p) {
			rep = rep.orientAs(own.n, own.m, own.p).orElse(rep);
		}
		String repHash = SchemeIO.contentHash(rep);
		String cls;
		if (repHash.equals(ownHash)) cls = "SAME";
		else if (rep.r == own.r) cls = "SAME_RANK";
		else if (rep.r < own.r) cls = "BETTER";
		else cls = "WORSE";
		String best = "";
		if ("BETTER".equals(cls)) {
			// The fields the REPLAYED scheme is exactly valid over (not the stored file's claim).
			List<String> repFields = eu.solven.matmul.docs.migrate.NarrowFields.verifyFields(rep);
			List<String> bests = new ArrayList<>();
			boolean record = false;
			String key = sortedKey(own.n, own.m, own.p);
			for (String fl : FIELDS) {
				if (!repFields.contains(fl)) continue;
				int b = perField.getOrDefault(key + "|" + fl, own.n * own.m * own.p);
				bests.add(fl + "=" + b);
				if (rep.r < b) record = true;
			}
			best = "replay valid over " + String.join(",", repFields) + "; best " + String.join(",", bests);
			if (record) cls = "BETTER_RECORD_CANDIDATE";
		}
		String cause = "SAME".equals(cls) ? "" : movingParts(json.get("lineage"), replayer);
		return new Row(cls, String.join("\t", cls, rel, shape, "" + own.r, "" + rep.r, ownHash.substring(0, 7),
				repHash.substring(0, 7), String.join(",", fields), best, cause));
	}

	static String sortedKey(int a, int b, int c) {
		int[] s = { a, b, c };
		java.util.Arrays.sort(s);
		return s[0] + "x" + s[1] + "x" + s[2];
	}

	/** The moving parts of a lineage JSON and what each resolves to today. */
	static String movingParts(JsonNode lineage, LineageReplayer replayer) {
		List<String> out = new ArrayList<>();
		List<String> refs = new ArrayList<>();
		collect(lineage, refs, out);
		for (String ref : new LinkedHashSet<>(refs)) {
			LineageReplayer.LeafResolution leaf;
			try {
				leaf = replayer.classifyLeaf(ref);
			} catch (RuntimeException e) {
				out.add("leaf " + ref + " unclassifiable");
				continue;
			}
			switch (leaf.cls()) {
				case SHAPE_BEST, LEGACY_SHAPE_BEST -> {
					int[] s = leaf.shape();
					String now;
					String file = null;
					try {
						LineageReplayer.ShapeResolution res = replayer.resolveShapeWithSource(s[0], s[1], s[2]);
						file = res.source() == null ? null : res.source().getFileName().toString();
						now = (file == null ? "built" : file) + " r" + res.alg().r;
					} catch (RuntimeException e) {
						now = "unresolved";
					}
					if (leaf.cls() == LineageReplayer.LeafClass.LEGACY_SHAPE_BEST && file != null
							&& ref.contains(file.replaceAll("\\.json$", ""))) {
						// A legacy stem that still resolves to the file it names: not moved.
						continue;
					}
					out.add((leaf.cls() == LineageReplayer.LeafClass.LEGACY_SHAPE_BEST ? "MOVED leaf " : "bare-shape leaf ")
							+ ref + " → " + now);
				}
				case PINNED_STUB -> out.add("pin-on-stub " + ref);
				default -> {
					// pinned / parametric: frozen
				}
			}
		}
		return out.isEmpty() ? "no moving part found (pinned lineage: a pinned stub ancestor moved, or an operator changed)"
				: String.join("; ", new LinkedHashSet<>(out));
	}

	private static void collect(JsonNode node, List<String> refs, List<String> notes) {
		if (node == null) return;
		if (node.isObject()) {
			String op = node.path("op").asString("");
			if ("Atom".equals(op) && node.has("ref")) {
				refs.add(node.get("ref").asString());
				return;
			}
			if ("SerendipitousProduct".equals(op) && !node.has("innerPins")) notes.add("unpinned SerendipitousProduct");
			if (op.startsWith("Recombination")) notes.add(op + " (sub-blocks resolve to the shape best)");
			for (var e : node.properties()) collect(e.getValue(), refs, notes);
		} else if (node.isArray()) {
			for (JsonNode c : node) collect(c, refs, notes);
		}
	}
}
