package eu.solven.matmul.search;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Deque;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.stream.Stream;

import eu.solven.matmul.catalog.SchemeIO;
import tools.jackson.databind.JsonNode;

/**
 * The catalog's lineage DAG over FILES. A stub (lineage, no matrices) is replayed by walking its
 * lineage; each leaf is either built in code (named base, parametric constructor, naive block),
 * read from a file's matrices, or — the edges of this graph — replayed from ANOTHER stub file:
 * a pin to a stub's hash ({@code PINNED_STUB}), or a moving shape-best leaf whose best is a stub.
 * Edges are computed by {@link LineageReplayer#stubDescent}, i.e. by the replayer's own leaf
 * grammar, so this graph has exactly the edges a replay follows.
 *
 * <p>The invariant is that this graph is ACYCLIC: a cycle means replay never terminates (the
 * replayer's guard turns that into an exception, and the moving-leaf fallback then silently
 * replays a worse scheme — 2026-10-18, ⟨28,28,28⟩ 9846 → 10550). Cycles can hide behind
 * orientation aliases (the ⟨26,29,28⟩ corruption named ⟨26,28,29⟩, which the lookup maps back
 * to the same file), which is why edges go through the lookup, never through ref strings.</p>
 *
 * <p>Two graphs share this class. The REPLAY graph ({@link #scan} / {@link #of}) has the stubs as
 * nodes and only the edges a replay follows: a leaf read from matrices ends the descent. The
 * PROVENANCE graph ({@link #scanProvenance} / {@link #provenanceOf}) has every file carrying a
 * {@code lineage} as a node — explicit files included — and an edge to every file a leaf reads
 * ({@link LineageReplayer#leafFile}), matrices or not. A provenance cycle that is not a replay
 * cycle passes through an explicit file: its matrices make it replay today, but a consumer that
 * replays lineages instead of matrices (a bundle, a re-derivation) loops — e.g. 2026-12-25, the
 * explicit ⟨3,3,7⟩ {@code 00460b6} = ConcatCols over a legacy stem resolving to ⟨3,3,6⟩
 * {@code d246191}, whose lineage is Project(⟨3,3,7⟩@00460b6).</p>
 */
public final class LineageGraph {

	private final Map<Path, List<Path>> edges;
	private final Set<Path> explicitNodes;
	private final int leaves;

	private LineageGraph(Map<Path, List<Path>> edges, Set<Path> explicitNodes, int leaves) {
		this.edges = edges;
		this.explicitNodes = explicitNodes;
		this.leaves = leaves;
	}

	/** The graph of every stub under {@code schemesRoot}. */
	public static LineageGraph scan(Path schemesRoot, LineageReplayer replayer) throws java.io.IOException {
		List<Path> files;
		try (Stream<Path> s = Files.walk(schemesRoot)) {
			files = s.filter(p -> p.toString().endsWith(".json")).sorted().toList();
		}
		return of(files, replayer);
	}

	/** The provenance graph of every lineage-carrying file under {@code schemesRoot}. */
	public static LineageGraph scanProvenance(Path schemesRoot, LineageReplayer replayer) throws java.io.IOException {
		List<Path> files;
		try (Stream<Path> s = Files.walk(schemesRoot)) {
			files = s.filter(p -> p.toString().endsWith(".json")).sorted().toList();
		}
		return provenanceOf(files, replayer);
	}

	/** The graph of the stubs among {@code files} (files with matrices are sinks, not nodes). */
	public static LineageGraph of(List<Path> files, LineageReplayer replayer) {
		return build(files, replayer, false);
	}

	/**
	 * The provenance graph of {@code files}: every file with a {@code lineage} is a node (explicit
	 * ones too), and each leaf is an edge to the file it reads ({@link LineageReplayer#leafFile}).
	 */
	public static LineageGraph provenanceOf(List<Path> files, LineageReplayer replayer) {
		return build(files, replayer, true);
	}

	private static LineageGraph build(List<Path> files, LineageReplayer replayer, boolean provenance) {
		Map<Path, List<Path>> edges = new LinkedHashMap<>();
		Set<Path> explicitNodes = new HashSet<>();
		Map<String, java.util.Optional<Path>> descent = new HashMap<>();
		int leaves = 0;
		for (Path f : files) {
			JsonNode root;
			try {
				root = SchemeIO.parseJson(f.toFile());
			} catch (Exception e) {
				continue; // unreadable: other audits report it
			}
			if (!root.has("lineage")) continue;
			// A stub structurally: a lineage and no matrices (classifyLeaf's PINNED_STUB rule).
			boolean explicit = root.has("u") || root.has("u_sparse");
			if (explicit && !provenance) continue;
			if (explicit) explicitNodes.add(key(f));
			List<String> refs = new ArrayList<>();
			collectAtomRefs(root.get("lineage"), refs);
			Set<Path> out = new LinkedHashSet<>();
			for (String ref : refs) {
				leaves++;
				java.util.Optional<Path> target = descent.computeIfAbsent(ref, r -> {
					try {
						return (provenance ? replayer.leafFile(r) : replayer.stubDescent(r)).map(LineageGraph::key);
					} catch (RuntimeException e) {
						return java.util.Optional.empty(); // unresolvable: AuditLineageRefs' business
					}
				});
				if (provenance && target.isPresent() && target.get().equals(key(f))) {
					// A ref never means the file that carries it: resolve it again without that file (the
					// memo stays the referrer-free answer, right for every other file naming this ref).
					// When no other file holds the content, the self-edge stays: a real self-loop, reported.
					try {
						java.util.Optional<Path> other = replayer.leafFile(ref, f).map(LineageGraph::key);
						if (other.isPresent()) target = other;
					} catch (RuntimeException e) {
						// keep the self-edge
					}
				}
				target.ifPresent(out::add);
			}
			edges.put(key(f), new ArrayList<>(out));
		}
		return new LineageGraph(edges, explicitNodes, leaves);
	}

	/** Collect every {@code {"op":"Atom","ref":…}} ref in a lineage JSON tree. */
	public static void collectAtomRefs(JsonNode node, List<String> out) {
		if (node == null) return;
		if (node.isObject()) {
			JsonNode op = node.get("op");
			JsonNode ref = node.get("ref");
			if (op != null && "Atom".equals(op.asString()) && ref != null && ref.isTextual()) {
				out.add(ref.asString());
			}
			node.properties().forEach(e -> collectAtomRefs(e.getValue(), out));
		} else if (node.isArray()) {
			node.forEach(child -> collectAtomRefs(child, out));
		}
	}

	private static Path key(Path p) {
		return p.toAbsolutePath().normalize();
	}

	/** Nodes: the stubs (replay graph), or every lineage-carrying file (provenance graph). */
	public int stubs() {
		return edges.size();
	}

	/** The nodes that carry matrices next to their lineage (empty in the replay graph). */
	public Set<Path> explicitNodes() {
		return explicitNodes;
	}

	public int leaves() {
		return leaves;
	}

	public int edgeCount() {
		return edges.values().stream().mapToInt(List::size).sum();
	}

	public Map<Path, List<Path>> edges() {
		return edges;
	}

	/**
	 * Every elementary cycle found by DFS back-edges (each listed once, from the node the back-edge
	 * targets). A self-loop (a stub whose leaf descends into itself) is a cycle of length 1.
	 */
	public List<List<Path>> cycles() {
		List<List<Path>> cycles = new ArrayList<>();
		Map<Path, Integer> colour = new HashMap<>(); // absent white, 1 grey, 2 black
		for (Path start : edges.keySet()) {
			if (colour.containsKey(start)) continue;
			Deque<Path> stack = new ArrayDeque<>();
			Deque<Integer> next = new ArrayDeque<>();
			List<Path> path = new ArrayList<>();
			stack.push(start);
			next.push(0);
			while (!stack.isEmpty()) {
				Path u = stack.peek();
				int i = next.pop();
				if (i == 0) {
					colour.put(u, 1);
					path.add(u);
				}
				List<Path> adj = edges.getOrDefault(u, List.of());
				if (i < adj.size()) {
					next.push(i + 1);
					Path v = adj.get(i);
					Integer c = colour.get(v);
					if (c == null) {
						stack.push(v);
						next.push(0);
					} else if (c == 1) {
						cycles.add(new ArrayList<>(path.subList(path.indexOf(v), path.size())));
					}
				} else {
					colour.put(u, 2);
					path.remove(path.size() - 1);
					stack.pop();
				}
			}
		}
		return cycles;
	}

	/** Every stub on a cycle or reaching one: its replay cannot terminate. */
	public Set<Path> reachingCycles() {
		Set<Path> bad = new HashSet<>();
		cycles().forEach(bad::addAll);
		Map<Path, List<Path>> rev = new HashMap<>();
		edges.forEach((u, vs) -> vs.forEach(v -> rev.computeIfAbsent(v, k -> new ArrayList<>()).add(u)));
		Deque<Path> q = new ArrayDeque<>(bad);
		while (!q.isEmpty()) {
			for (Path pre : rev.getOrDefault(q.poll(), List.of())) {
				if (bad.add(pre)) q.add(pre);
			}
		}
		return bad;
	}
}
