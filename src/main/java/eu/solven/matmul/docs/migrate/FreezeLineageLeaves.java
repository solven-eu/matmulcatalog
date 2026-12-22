package eu.solven.matmul.docs.migrate;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Optional;
import java.util.concurrent.ConcurrentHashMap;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.stream.Collectors;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.MatrixJsonFormatter;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.search.ExactLeafRef;
import eu.solven.matmul.search.LineageReplayer;
import tools.jackson.databind.JsonNode;
import tools.jackson.databind.json.JsonMapper;
import tools.jackson.databind.node.ArrayNode;
import tools.jackson.databind.node.ObjectNode;

/**
 * Freeze the <em>moving</em> leaves of every stub's lineage into exact pins, without changing what
 * any stub replays to.
 *
 * <p>A bare shape leaf ({@code 21x22x23}) or a legacy filename stem resolves to the catalog-best at
 * that shape TODAY ({@link LineageReplayer.LeafClass#SHAPE_BEST} / {@code LEGACY_SHAPE_BEST}). When
 * the best moves, the stub replays different matrices: its recorded rank goes stale in either
 * direction, its fields can stop holding, and every stub pinned on it inherits the drift because a
 * pin on a stub pins a lineage, not matrices. (⟨16,25,27⟩ 6048 → 6062 on 2026-12-20: its pinned
 * parent ⟨16,26,27⟩ was itself a stub over moving leaves.) Freezing each such leaf into the native
 * {@code shape@hash} of the file it resolves to now, plus the exact-perm transpose
 * ({@link ExactLeafRef}), stops that.</p>
 *
 * <p>Safety: per file, the whole lineage is replayed before and after; the file is written only if
 * the two content hashes are equal. Only stubs (no matrices) are rewritten. Run right after
 * {@code RestampStubRanks --direction=all --execute}, so every recorded rank equals its replay and
 * the freeze locks in verified state; a stub whose replay rank differs from its recorded {@code m}
 * is skipped and reported.</p>
 *
 * <pre>mvn -q -ntp exec:java -Dexec.mainClass=eu.solven.matmul.docs.migrate.FreezeLineageLeaves
 *     [-Dexec.args="--execute --limit=N --sample=N --shape=NxMxP"]</pre>
 */
public final class FreezeLineageLeaves {
	private static final org.slf4j.Logger LOG = org.slf4j.LoggerFactory.getLogger(FreezeLineageLeaves.class);
	private static final JsonMapper MAPPER = JsonMapper.builder().build();

	private FreezeLineageLeaves() {}

	/** Outcome per file. */
	public enum Outcome {
		NO_LINEAGE, NOT_A_STUB, ALREADY_FROZEN, FROZEN, RANK_DRIFT, CONTENT_CHANGED, UNRESOLVED_LEAF, FAILED
	}

	public static void main(String[] args) throws Exception {
		boolean execute = List.of(args).contains("--execute");
		int limit = Integer.MAX_VALUE;
		String shape = null;
		int sample = 0;
		Path root = Path.of("src/main/resources/catalog/schemes");
		for (String a : args) {
			if (a.startsWith("--limit=")) limit = Integer.parseInt(a.substring(8));
			if (a.startsWith("--shape=")) shape = a.substring(8);
			if (a.startsWith("--schemes-root=")) root = Path.of(a.substring(15));
			if (a.startsWith("--sample=")) sample = Integer.parseInt(a.substring(9));
		}
		FieldAwareLookup lookup = new FieldAwareLookup("Q");
		LineageReplayer replayer = LineageReplayer.withDefaultPool(lookup);
		List<Path> files;
		try (var s = Files.walk(root)) {
			String sh = shape;
			files = s.filter(p -> p.toString().endsWith(".json"))
					.filter(p -> sh == null || p.getFileName().toString().startsWith(sh + "-"))
					.sorted().collect(Collectors.toList());
		}
		// --sample=N: a seeded random N stubs-or-not (sorted order starts with small explicit files).
		if (sample > 0) java.util.Collections.shuffle(files, new java.util.Random(42));
		files = files.subList(0, Math.min(files.size(), Math.min(limit, sample > 0 ? sample : Integer.MAX_VALUE)));
		LOG.info("FreezeLineageLeaves: {} files under {} ({})", files.size(), root, execute ? "EXECUTE" : "dry run");
		Map<Outcome, AtomicInteger> counts = new ConcurrentHashMap<>();
		List<String> problems = java.util.Collections.synchronizedList(new ArrayList<>());
		AtomicInteger done = new AtomicInteger(), leavesFrozen = new AtomicInteger();
		long t0 = System.nanoTime();
		int total = files.size();
		files.parallelStream().forEach(f -> {
			Outcome o;
			try {
				Result r = freeze(f, lookup, replayer, execute);
				o = r.outcome();
				leavesFrozen.addAndGet(r.leaves());
				if (r.detail() != null) problems.add(o + " " + f.getFileName() + ": " + r.detail());
			} catch (Exception e) {
				o = Outcome.FAILED;
				problems.add("FAILED " + f.getFileName() + ": " + e);
			}
			counts.computeIfAbsent(o, k -> new AtomicInteger()).incrementAndGet();
			int d = done.incrementAndGet();
			if (d % 500 == 0) {
				long ms = (System.nanoTime() - t0) / 1_000_000;
				LOG.info("[progress] {}/{} files, {} frozen ({} leaves), {} ms, ~{} s remaining (heavier stubs come last)",
						d, total, counts.getOrDefault(Outcome.FROZEN, new AtomicInteger()), leavesFrozen, ms,
						(long) ((double) ms / d * (total - d) / 1000));
			}
		});
		LOG.info("=== FreezeLineageLeaves done ({}): {} | {} leaves frozen ===", execute ? "written" : "dry run",
				new java.util.TreeMap<>(counts), leavesFrozen);
		problems.stream().sorted().limit(200).forEach(p -> LOG.warn("  {}", p));
		if (problems.size() > 200) LOG.warn("  … and {} more", problems.size() - 200);
	}

	/** One file's outcome and how many leaf refs it froze. */
	public record Result(Outcome outcome, int leaves, String detail) {}

	/** Freeze one file's moving leaves (writes only when {@code execute} and the replay is unchanged). */
	public static Result freeze(Path f, FieldAwareLookup lookup, LineageReplayer replayer, boolean execute)
			throws Exception {
		String existing = Files.readString(f);
		ObjectNode root = (ObjectNode) MAPPER.readTree(existing);
		Optional<Lineage.Node> lin = SchemeIO.readLineage(root);
		if (lin.isEmpty()) return new Result(Outcome.NO_LINEAGE, 0, null);
		if (!SchemeIO.isStub(root)) return new Result(Outcome.NOT_A_STUB, 0, null);

		// The moving refs of this lineage, each mapped to the exact pin of what it resolves to now.
		Map<String, JsonNode> frozen = new LinkedHashMap<>();
		List<String> refs = new ArrayList<>();
		collectAtomRefs(root.get("lineage"), refs);
		for (String ref : refs) {
			if (frozen.containsKey(ref)) continue;
			LineageReplayer.LeafResolution leaf = replayer.classifyLeaf(ref);
			if (leaf.cls() != LineageReplayer.LeafClass.SHAPE_BEST && leaf.cls() != LineageReplayer.LeafClass.LEGACY_SHAPE_BEST) {
				continue;
			}
			int[] sh = leaf.shape();
			LineageReplayer.ShapeResolution now;
			Lineage.Node exact;
			try {
				now = replayer.resolveShapeWithSource(sh[0], sh[1], sh[2]);
				exact = ExactLeafRef.of(now.source(), now.alg(), replayer);
			} catch (RuntimeException e) {
				return new Result(Outcome.UNRESOLVED_LEAF, 0, ref + " → " + e.getMessage());
			}
			frozen.put(ref, MAPPER.readTree(Lineage.toJson(exact)));
		}
		if (frozen.isEmpty()) return new Result(Outcome.ALREADY_FROZEN, 0, null);

		NonCubicBilinearAlgorithm before = replayer.replay(lin.get());
		int recorded = root.path("m").asInt(-1);
		if (before.r != recorded) {
			return new Result(Outcome.RANK_DRIFT, 0, "recorded m=" + recorded + " replays r=" + before.r
					+ " (run RestampStubRanks first)");
		}
		ObjectNode trial = root.deepCopy();
		trial.set("lineage", replace(trial.get("lineage"), frozen));
		Lineage.Node newLin = SchemeIO.readLineage(trial).orElseThrow();
		NonCubicBilinearAlgorithm after = replayer.replay(newLin);
		String hb = SchemeIO.contentHash(before), ha = SchemeIO.contentHash(after);
		if (!hb.equals(ha)) {
			return new Result(Outcome.CONTENT_CHANGED, 0, "replay content " + hb.substring(0, 7) + " → " + ha.substring(0, 7)
					+ " (r " + before.r + " → " + after.r + "); not written");
		}
		if (trial.has("lineage_str")) trial.put("lineage_str", Lineage.prettyString(newLin));
		if (trial.has("lineage_compact")) trial.put("lineage_compact", Lineage.prettyCompact(newLin));
		if (execute) Files.writeString(f, MatrixJsonFormatter.format(trial));
		return new Result(Outcome.FROZEN, frozen.size(), null);
	}

	/** Every {@code {"op":"Atom","ref":…}} ref in a lineage JSON tree, in document order. */
	static void collectAtomRefs(JsonNode node, List<String> out) {
		if (node == null) return;
		if (node.isObject()) {
			if ("Atom".equals(node.path("op").asString("")) && node.has("ref")) {
				out.add(node.get("ref").asString());
				return;
			}
			for (var e : node.properties()) collectAtomRefs(e.getValue(), out);
		} else if (node.isArray()) {
			for (JsonNode c : node) collectAtomRefs(c, out);
		}
	}

	/** A copy of {@code node} with every Atom whose ref is a key of {@code frozen} replaced by its pin. */
	static JsonNode replace(JsonNode node, Map<String, JsonNode> frozen) {
		if (node == null) return null;
		if (node.isObject()) {
			if ("Atom".equals(node.path("op").asString("")) && frozen.containsKey(node.path("ref").asString(""))) {
				return frozen.get(node.get("ref").asString()).deepCopy();
			}
			ObjectNode copy = MAPPER.createObjectNode();
			for (var e : node.properties()) copy.set(e.getKey(), replace(e.getValue(), frozen));
			return copy;
		}
		if (node.isArray()) {
			ArrayNode copy = MAPPER.createArrayNode();
			for (JsonNode c : node) copy.add(replace(c, frozen));
			return copy;
		}
		return node;
	}
}
