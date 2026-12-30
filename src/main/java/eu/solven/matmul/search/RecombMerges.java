package eu.solven.matmul.search;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Optional;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.recombination.KinRowReduction;
import eu.solven.matmul.recombination.Recombination;

/**
 * Bridge between a recombination lineage and {@link KinRowReduction}: resolve the leaf of every
 * sub-block exactly as {@code LineageReplayer.applyRecomb} does, and turn a plan back into a lineage
 * {@code MergeShared(Recombination(base, allocs, [Isotropy(leaf)…]))}.
 */
public final class RecombMerges {
	private RecombMerges() {}

	/** The recombination under a node, with the lineage node of each sub-block's leaf. */
	public record Unwrapped(Lineage.RecombinationN node, KinRowReduction.Recomb recomb, Map<String, Lineage.Node> leafNodes) {}

	public static Optional<Unwrapped> unwrap(Lineage.Node node, LineageReplayer replayer) {
		while (true) {
			if (node instanceof Lineage.Dce d) node = d.child();
			else if (node instanceof Lineage.MergeShared m) node = m.child();
			else break;
		}
		if (!(node instanceof Lineage.RecombinationN r) || r.leaves() == null || r.leaves().isEmpty()) return Optional.empty();
		NonCubicBilinearAlgorithm base = replayer.replay(r.base());
		if (base.n != r.allocA().length || base.m != r.allocB().length || base.p != r.allocC().length) {
			Optional<NonCubicBilinearAlgorithm> o = base.orientAs(r.allocA().length, r.allocB().length, r.allocC().length);
			if (o.isEmpty()) return Optional.empty();
			base = o.get();
		}
		Map<String, NonCubicBilinearAlgorithm> exact = new HashMap<>(), sorted = new HashMap<>();
		Map<String, Lineage.Node> exactN = new HashMap<>(), sortedN = new HashMap<>();
		for (Lineage.Node lf : r.leaves()) {
			NonCubicBilinearAlgorithm a = replayer.replay(lf);
			String k = a.n + "x" + a.m + "x" + a.p, s = sortedKey(a.n, a.m, a.p);
			if (!exact.containsKey(k)) { exact.put(k, a); exactN.put(k, lf); }
			if (!sorted.containsKey(s)) { sorted.put(s, a); sortedN.put(s, lf); }
		}
		int[][] sizes = Recombination.recombineWithAllocation(base, (a, b, c) -> 0, r.allocA(), r.allocB(), r.allocC())
				.smallMatrixSizes;
		Map<String, NonCubicBilinearAlgorithm> leaves = new LinkedHashMap<>();
		Map<String, Lineage.Node> nodes = new LinkedHashMap<>();
		for (int[] sz : sizes) {
			if (sz[0] == 0 || sz[1] == 0 || sz[2] == 0) continue;
			String key = sz[0] + "x" + sz[1] + "x" + sz[2];
			if (leaves.containsKey(key)) continue;
			NonCubicBilinearAlgorithm a = exact.get(key);
			Lineage.Node n = exactN.get(key);
			if (a == null) {
				String s = sortedKey(sz[0], sz[1], sz[2]);
				NonCubicBilinearAlgorithm src = sorted.get(s);
				if (src == null) return Optional.empty();
				// the node and the matrices must use the SAME axis map (dims may repeat)
				int[] perm = NonCubicBilinearAlgorithm.orientPermForShapes(src.n, src.m, src.p, sz[0], sz[1], sz[2])
						.orElse(null);
				if (perm == null) return Optional.empty();
				a = src.orientByPerm(perm);
				n = new Lineage.OrientAs(sortedN.get(s), sz[0], sz[1], sz[2], perm.clone());
			}
			leaves.put(key, a);
			nodes.put(key, n);
		}
		return Optional.of(new Unwrapped(r, new KinRowReduction.Recomb(base, r.allocA(), r.allocB(), r.allocC(), leaves), nodes));
	}

	/** {@code MergeShared(Recombination(base, allocs, leaves with the plan's isotropies))}. */
	public static Lineage.Node lineage(Unwrapped u, KinRowReduction.Plan plan) {
		List<Lineage.Node> leaves = new ArrayList<>();
		for (Map.Entry<String, Lineage.Node> e : u.leafNodes().entrySet()) {
			KinRowReduction.LeafIso iso = plan.isos().get(e.getKey());
			leaves.add(iso == null || iso.identity() ? e.getValue()
					: new Lineage.Isotropy(e.getValue(), iso.p(), iso.q(), iso.r()));
		}
		Lineage.RecombinationN r = u.node();
		return Lineage.mergeShared(new Lineage.RecombinationN(r.base(), r.allocA(), r.allocB(), r.allocC(), leaves),
				plan.steps());
	}

	private static String sortedKey(int n, int m, int p) {
		int[] s = { n, m, p };
		java.util.Arrays.sort(s);
		return s[0] + "x" + s[1] + "x" + s[2];
	}
}
