package eu.solven.matmul.docs.migrate;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Map;
import java.util.concurrent.ConcurrentHashMap;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.stream.Collectors;

import org.slf4j.Logger;
import org.slf4j.LoggerFactory;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.MatrixJsonFormatter;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.catalog.SerendipitousBudProduct;
import eu.solven.matmul.docs.VerifySchemes;
import eu.solven.matmul.search.LineageReplayer;
import tools.jackson.databind.JsonNode;
import tools.jackson.databind.ObjectMapper;
import tools.jackson.databind.node.ObjectNode;

/**
 * Record, on every {@code SerendipitousProduct} of a stub's lineage that lacks one, the bud grouping its
 * build uses today ({@code "grouping"}, see {@link Lineage.SerendipitousProduct#grouping}). A node with a
 * recorded grouping replays that grouping instead of searching
 * {@link SerendipitousBudProduct#candidateDecompositions} for the cheapest, so the stub no longer moves when
 * that family or its greedy changes.
 *
 * <p>Guard: the stub's current replay must reproduce its stamped hash, and the lineage with groupings
 * recorded must replay to the same content hash; otherwise the file is left as is. Only the lineage changes
 * (never the matrices or the hash); the write goes through {@code ProvenFields} like every other writer.
 * Each stub replays under its own field's lookup ({@link VerifySchemes#lookupFor}).</p>
 *
 * <pre>
 * mvn -q exec:java -Dexec.mainClass=eu.solven.matmul.docs.migrate.RecordBudGroupings \
 *     -Dexec.args="[--execute] [--files=list.txt] [--limit=N] [--changed-list=out.txt] [--report=problems.txt]"
 * </pre>
 */
public final class RecordBudGroupings {
	private static final Logger LOG = LoggerFactory.getLogger(RecordBudGroupings.class);
	private static final ObjectMapper MAPPER = new ObjectMapper();

	private RecordBudGroupings() {}

	/** What happened to one file. */
	public enum Outcome {
		/** No SerendipitousProduct without a grouping. */
		NOTHING_TO_DO,
		/** Groupings recorded (written when executing). */
		RECORDED,
		/** The current replay does not reproduce the stamped hash: left as is. */
		HASH_DRIFT,
		/** Recording the groupings changed the replay: left as is (never expected). */
		CONTENT_CHANGED,
		/** The lineage does not replay. */
		FAILED
	}

	/** One file's outcome; {@code recorded} = SerendipitousProduct nodes given a grouping. */
	public record Result(Outcome outcome, int recorded, int unbuilt, String detail) {}

	public static void main(String[] args) throws Exception {
		boolean execute = List.of(args).contains("--execute");
		int limit = Integer.MAX_VALUE;
		Path root = Path.of("src/main/resources/catalog/schemes");
		Path report = null, changedList = null, fileList = null;
		for (String a : args) {
			if (a.startsWith("--report=")) report = Path.of(a.substring(9));
			if (a.startsWith("--changed-list=")) changedList = Path.of(a.substring(15));
			if (a.startsWith("--limit=")) limit = Integer.parseInt(a.substring(8));
			if (a.startsWith("--schemes-root=")) root = Path.of(a.substring(15));
			if (a.startsWith("--files=")) fileList = Path.of(a.substring(8));
		}
		List<Path> files;
		if (fileList != null) {
			files = Files.readAllLines(fileList).stream().map(String::strip).filter(l -> !l.isEmpty()).map(Path::of)
					.sorted().collect(Collectors.toList());
		} else try (var s = Files.walk(root)) {
			files = s.filter(p -> p.toString().endsWith(".json")).filter(RecordBudGroupings::mentionsSerendipitous)
					.sorted().collect(Collectors.toList());
		}
		files = files.subList(0, Math.min(files.size(), limit));
		LOG.info("RecordBudGroupings: {} files with a SerendipitousProduct under {} ({})", files.size(), root,
				execute ? "EXECUTE" : "dry run");
		FieldAwareLookup q = new FieldAwareLookup("Q");
		Map<String, AtomicInteger> counts = new ConcurrentHashMap<>();
		List<String> problems = java.util.Collections.synchronizedList(new ArrayList<>());
		List<String> changed = java.util.Collections.synchronizedList(new ArrayList<>());
		AtomicInteger done = new AtomicInteger(), nodes = new AtomicInteger(), unbuilt = new AtomicInteger();
		long t0 = System.nanoTime();
		int total = files.size();
		files.parallelStream().forEach(f -> {
			Outcome o;
			try {
				Result r = record(f, q, execute);
				o = r.outcome();
				nodes.addAndGet(r.recorded());
				unbuilt.addAndGet(r.unbuilt());
				if (o == Outcome.RECORDED) changed.add(f.toString());
				if (r.detail() != null) problems.add(o + " " + f + ": " + r.detail());
			} catch (Exception | StackOverflowError e) {
				o = Outcome.FAILED;
				problems.add("FAILED " + f + ": " + e);
			}
			counts.computeIfAbsent(o.name(), k -> new AtomicInteger()).incrementAndGet();
			int d = done.incrementAndGet();
			if (d % 100 == 0) {
				long ms = (System.nanoTime() - t0) / 1_000_000;
				LOG.info("[progress] {}/{} files, {} nodes recorded, {} ms, ~{} s remaining", d, total, nodes, ms,
						(long) ((double) ms / d * (total - d) / 1000));
			}
		});
		LOG.info("=== RecordBudGroupings done ({}): {} | {} SerendipitousProduct nodes recorded, {} not built by the"
				+ " replay (left as is) ===", execute ? "written" : "dry run", new java.util.TreeMap<>(counts), nodes, unbuilt);
		problems.stream().sorted().limit(200).forEach(p -> LOG.warn("  {}", p));
		if (report != null) Files.write(report, problems.stream().sorted().toList());
		if (changedList != null) Files.write(changedList, changed.stream().sorted().toList());
	}

	private static boolean mentionsSerendipitous(Path p) {
		try {
			return Files.readString(p).contains("\"SerendipitousProduct\"");
		} catch (java.io.IOException e) {
			throw new java.io.UncheckedIOException(e);
		}
	}

	/** Record the groupings of one stub (writes only when {@code execute} and the guard holds). */
	public static Result record(Path f, FieldAwareLookup q, boolean execute) throws Exception {
		ObjectNode root = (ObjectNode) MAPPER.readTree(Files.readString(f));
		JsonNode lineageJson = root.get("lineage");
		if (lineageJson == null || lineageJson.isNull() || !SchemeIO.isStub(root)) {
			return new Result(Outcome.NOTHING_TO_DO, 0, 0, null);
		}
		List<JsonNode> todo = new ArrayList<>();
		collectUngrouped(lineageJson, todo);
		if (todo.isEmpty()) return new Result(Outcome.NOTHING_TO_DO, 0, 0, null);

		LineageReplayer replayer = VerifySchemes.replayerFor(VerifySchemes.lookupFor(root, q));
		SchemeIO.IndexedLineage parsed = SchemeIO.parseLineageIndexed(lineageJson);
		IdentityHashMap<Lineage.SerendipitousProduct, SerendipitousBudProduct.Grouping> used = new IdentityHashMap<>();
		NonCubicBilinearAlgorithm before;
		try {
			before = replayer.replayRecordingGroupings(parsed.root(), used);
		} catch (RuntimeException e) {
			return new Result(Outcome.FAILED, 0, 0, "lineage does not replay: " + e);
		}
		String stamped = SchemeIO.readHash(root);
		String hb = SchemeIO.contentHash(before);
		if (stamped == null || stamped.isBlank() || !hb.startsWith(stamped)) {
			return new Result(Outcome.HASH_DRIFT, 0, 0, "replays " + hb.substring(0, 7) + ", stamped "
					+ (stamped == null ? "none" : stamped.substring(0, Math.min(7, stamped.length()))));
		}
		IdentityHashMap<JsonNode, JsonNode> groupingBySp = new IdentityHashMap<>();
		int unbuilt = 0;
		for (JsonNode spJson : todo) {
			Lineage.Node node = parsed.index().get(spJson);
			SerendipitousBudProduct.Grouping g = node instanceof Lineage.SerendipitousProduct sp ? used.get(sp) : null;
			if (g == null) {
				unbuilt++; // e.g. a SerendipitousProduct among recorded leaves the replay does not build
				continue;
			}
			groupingBySp.put(spJson, MAPPER.readTree(Lineage.groupingJson(g)));
		}
		if (groupingBySp.isEmpty()) return new Result(Outcome.NOTHING_TO_DO, 0, unbuilt, null);

		ObjectNode trial = root.deepCopy();
		trial.set("lineage", withGroupings(lineageJson, groupingBySp));
		Lineage.Node newLin = SchemeIO.readLineage(trial).orElseThrow();
		NonCubicBilinearAlgorithm after;
		try {
			after = replayer.replay(newLin);
		} catch (RuntimeException e) {
			return new Result(Outcome.CONTENT_CHANGED, 0, unbuilt, "recorded lineage does not replay: " + e);
		}
		String ha = SchemeIO.contentHash(after);
		if (!ha.equals(hb)) {
			return new Result(Outcome.CONTENT_CHANGED, 0, unbuilt, "replay " + hb.substring(0, 7) + " → " + ha.substring(0, 7));
		}
		eu.solven.matmul.catalog.ProvenFields.apply(trial, after, f.getFileName().toString());
		if (execute) {
			Path tmp = f.resolveSibling(f.getFileName() + ".buds-tmp");
			Files.writeString(tmp, MatrixJsonFormatter.format(trial));
			Files.move(tmp, f, java.nio.file.StandardCopyOption.REPLACE_EXISTING,
					java.nio.file.StandardCopyOption.ATOMIC_MOVE);
		}
		return new Result(Outcome.RECORDED, groupingBySp.size(), unbuilt, null);
	}

	/** Every SerendipitousProduct definition (not an {@code @ref}) without a {@code grouping}, in document order. */
	static void collectUngrouped(JsonNode node, List<JsonNode> out) {
		if (node == null) return;
		if (node.isObject()) {
			if ("SerendipitousProduct".equals(node.path("op").asString("")) && !node.has("grouping")) out.add(node);
			for (var e : node.properties()) collectUngrouped(e.getValue(), out);
		} else if (node.isArray()) {
			for (JsonNode c : node) collectUngrouped(c, out);
		}
	}

	/** A copy of {@code node} with {@code grouping} set on each SerendipitousProduct object keyed in {@code bySp}. */
	static JsonNode withGroupings(JsonNode node, IdentityHashMap<JsonNode, JsonNode> bySp) {
		if (node == null) return null;
		if (node.isObject()) {
			ObjectNode copy = MAPPER.createObjectNode();
			for (var e : node.properties()) copy.set(e.getKey(), withGroupings(e.getValue(), bySp));
			JsonNode g = bySp.get(node);
			if (g != null) copy.set("grouping", g.deepCopy());
			return copy;
		}
		if (node.isArray()) {
			var copy = MAPPER.createArrayNode();
			for (JsonNode c : node) copy.add(withGroupings(c, bySp));
			return copy;
		}
		return node;
	}
}
