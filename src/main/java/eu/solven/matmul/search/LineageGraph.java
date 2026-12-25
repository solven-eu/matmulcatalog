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
 */
public final class LineageGraph {

	private final Map<Path, List<Path>> edges;
	private final int leaves;

	private LineageGraph(Map<Path, List<Path>> edges, int leaves) {
		this.edges = edges;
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

	/** The graph of the stubs among {@code files} (files with matrices are sinks, not nodes). */
	public static LineageGraph of(List<Path> files, LineageReplayer replayer) {
		Map<Path, List<Path>> edges = new LinkedHashMap<>();
		Map<String, java.util.Optional<Path>> descent = new HashMap<>();
		int leaves = 0;
		for (Path f : files) {
			JsonNode root;
			try {
				root = SchemeIO.parseJson(f.toFile());
			} catch (Exception e) {
				continue; // unreadable: other audits report it
			}
			// A stub structurally: a lineage and no matrices (classifyLeaf's PINNED_STUB rule).
			if (!root.has("lineage") || root.has("u") || root.has("u_sparse")) continue;
			List<String> refs = new ArrayList<>();
			collectAtomRefs(root.get("lineage"), refs);
			Set<Path> out = new LinkedHashSet<>();
			for (String ref : refs) {
				leaves++;
				descent.computeIfAbsent(ref, r -> {
					try {
						return replayer.stubDescent(r).map(LineageGraph::key);
					} catch (RuntimeException e) {
						return java.util.Optional.empty(); // unresolvable: AuditLineageRefs' business
					}
				}).ifPresent(out::add);
			}
			edges.put(key(f), new ArrayList<>(out));
		}
		return new LineageGraph(edges, leaves);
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

	public int stubs() {
		return edges.size();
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
