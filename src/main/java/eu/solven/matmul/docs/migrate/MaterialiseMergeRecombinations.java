package eu.solven.matmul.docs.migrate;

import java.io.File;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.recombination.AnalyticalMaskSearch;
import eu.solven.matmul.recombination.KinRowReduction;
import eu.solven.matmul.search.LineageReplayer;
import eu.solven.matmul.verifiers.Verifier;

/**
 * Uneven block recombinations re-priced with <em>merged</em> and dead products ({@link KinRowReduction}):
 * the leaves' changes of basis are chosen so that instances of leaf products of different base
 * products read the same forms (they merge into one, {@code Lineage.MergeShared}) or only padded cells
 * (they die). Aviv Orly's "merging of products that share a factor" (issue #33).
 *
 * <p>Per target: every rep × orientation of {@code --bases}, every allocation, the {@code --top}
 * cheapest plain tilings re-priced by the planner (one leaf per sub-block: the rank-best
 * representative with the most rank-one factors); the best is replayed from its lineage, verified
 * exactly, and written (stub) when it beats the catalog over {@code --field}. Every count is a
 * <b>bound</b> (greedy planner, bounded candidate list).</p>
 *
 * <p>Args: {@code --field=Q --targets=NxMxP[:posted[:issue]],… [--bases=2x2x2] [--top=40]
 * [--restarts=12] [--threads=1] [--execute]}. Targets run in parallel over {@code --threads}; the leaf memo is
 * concurrent, writes are serialised.</p>
 */
public final class MaterialiseMergeRecombinations {
	private MaterialiseMergeRecombinations() {}

	public record Found(int[] shape, int plain, int rank, int merges, int kills, String describe,
			Lineage.Node lineage, NonCubicBilinearAlgorithm alg) {}

	public static void main(String[] args) throws Exception {
		String field = "Q", targets = null, basesArg = "2x2x2";
		int top = 40, restarts = 12, threads = 1;
		boolean execute = false;
		for (String a : args) {
			if (a.startsWith("--field=")) field = a.substring(8);
			else if (a.startsWith("--targets=")) targets = a.substring(10);
			else if (a.startsWith("--targets-file=")) targets = String.join(",", Files.readAllLines(Path.of(a.substring(15))));
			else if (a.startsWith("--bases=")) basesArg = a.substring(8);
			else if (a.startsWith("--top=")) top = Integer.parseInt(a.substring(6));
			else if (a.startsWith("--restarts=")) restarts = Integer.parseInt(a.substring(11));
			else if (a.startsWith("--threads=")) threads = Integer.parseInt(a.substring(10));
			else if (a.equals("--execute")) execute = true;
		}
		if (targets == null) throw new IllegalArgumentException("--targets is required");
		MaterialiseDceRecombinations.useField(field);
		FieldAwareLookup lookup = MaterialiseDceRecombinations.CAT.resolver();
		LineageReplayer replayer = LineageReplayer.withDefaultPool(lookup);
		List<MaterialiseDceRecombinations.Base> bases = MaterialiseDceRecombinations.loadBases(lookup, replayer, basesArg);
		Map<String, List<MaterialiseDceRecombinations.Leaf>> leafMemo = new java.util.concurrent.ConcurrentHashMap<>();
		List<String> toks = new ArrayList<>();
		for (String t : targets.split(",")) if (!t.isBlank()) toks.add(t.trim());
		long t0 = System.currentTimeMillis();
		double[] work = { 0, 0 }; // done, total
		for (String t : toks) work[1] += work(MaterialiseDceRecombinations.parse(t.split(":")[0]));
		int[] done = { 0 };
		boolean doWrite = execute;
		int topK = top, nRestarts = restarts;
		java.util.concurrent.ExecutorService pool = java.util.concurrent.Executors.newFixedThreadPool(Math.max(1, threads));
		List<java.util.concurrent.Future<?>> futures = new ArrayList<>();
		for (String t : toks) futures.add(pool.submit(() -> {
			String[] tp = t.split(":");
			int[] d = MaterialiseDceRecombinations.parse(tp[0]);
			int posted = tp.length > 1 ? Integer.parseInt(tp[1]) : Integer.MAX_VALUE;
			String issue = tp.length > 2 ? tp[2] : null;
			int ours = MaterialiseDceRecombinations.CAT.best(d[0], d[1], d[2]);
			Found f = search(replayer, bases, leafMemo, d, topK, nRestarts);
			synchronized (done) {
				done[0]++;
				work[0] += work(d);
				long el = System.currentTimeMillis() - t0;
				long eta = work[0] == 0 ? 0 : (long) (el * (work[1] - work[0]) / work[0] / 1000);
				System.out.printf("[progress] %d/%d %s ours=%d posted=%s → %s (%ds elapsed, ~%ds remaining, work-weighted)%n",
						done[0], toks.size(), tp[0], ours, posted == Integer.MAX_VALUE ? "-" : posted,
						f == null ? "none" : f.rank + " (plain " + f.plain + ", merges " + f.merges + ", kills " + f.kills + ") "
								+ f.describe,
						el / 1000, eta);
			}
			if (f == null || f.rank >= ours) return null;
			NonCubicBilinearAlgorithm alg = replayer.replay(f.lineage);
			boolean exact = alg.n == d[0] && alg.m == d[1] && alg.p == d[2] && Verifier.isExactNonCubic(alg);
			System.out.printf("   %s replayed r=%d (planned %d) exact=%s%n", tp[0], alg.r, f.rank, exact);
			if (!exact || alg.r >= ours) return null;
			if (doWrite) synchronized (MaterialiseMergeRecombinations.class) {
				write(lookup, alg, f.lineage, d, posted, issue);
			}
			return null;
		}));
		pool.shutdown();
		for (java.util.concurrent.Future<?> fu : futures) fu.get();
	}

	/** Work weight of a target (matrix entries × an operand dim): the ETA weighting. */
	static double work(int[] d) {
		return (double) d[0] * d[1] * d[2] * Math.max(d[0], Math.max(d[1], d[2]));
	}

	/** The best merge-priced recombination of {@code d} over the bases, or {@code null}. */
	public static Found search(LineageReplayer replayer, List<MaterialiseDceRecombinations.Base> bases,
			Map<String, List<MaterialiseDceRecombinations.Leaf>> leafMemo, int[] d, int top, int restarts) {
		FieldAwareLookup lookup = MaterialiseDceRecombinations.CAT.resolver();
		record Alloc(int price, int bi, int[] a, int[] b, int[] c) {}
		java.util.PriorityQueue<Alloc> heap = new java.util.PriorityQueue<>((x, y) -> Integer.compare(y.price, x.price));
		int[][][] memo = new int[64][64][64];
		for (int bi = 0; bi < bases.size(); bi++) {
			MaterialiseDceRecombinations.Base base = bases.get(bi);
			for (int[] a : MaterialiseDceRecombinations.comps(d[0], base.alg().n))
				for (int[] b : MaterialiseDceRecombinations.comps(d[1], base.alg().m))
					for (int[] c : MaterialiseDceRecombinations.comps(d[2], base.alg().p)) {
						int[][] sh = AnalyticalMaskSearch.shapesAt(base.sup(), a, b, c);
						int tot = 0;
						for (int[] s : sh) tot += rank(memo, s[0], s[1], s[2]);
						if (heap.size() < top || tot < heap.peek().price) {
							heap.add(new Alloc(tot, bi, a, b, c));
							if (heap.size() > top) heap.poll();
						}
					}
		}
		List<Alloc> cands = new ArrayList<>(heap);
		cands.sort((x, y) -> Integer.compare(x.price, y.price));
		Found best = null;
		for (Alloc al : cands) {
			MaterialiseDceRecombinations.Base base = bases.get(al.bi);
			int[][] sizes = eu.solven.matmul.recombination.Recombination.recombineWithAllocation(base.alg(), (x, y, z) -> 0,
					al.a, al.b, al.c).smallMatrixSizes;
			Map<String, NonCubicBilinearAlgorithm> leaves = new LinkedHashMap<>();
			Map<String, Lineage.Node> nodes = new LinkedHashMap<>();
			boolean ok = true;
			for (int[] s : sizes) {
				if (s[0] == 0 || s[1] == 0 || s[2] == 0) continue;
				String key = s[0] + "x" + s[1] + "x" + s[2];
				if (leaves.containsKey(key)) continue;
				MaterialiseDceRecombinations.Leaf lf = pickLeaf(MaterialiseDceRecombinations.leaves(lookup, replayer, leafMemo, s));
				if (lf == null) { ok = false; break; }
				leaves.put(key, lf.alg());
				nodes.put(key, lf.node());
			}
			if (!ok) continue;
			KinRowReduction.Plan plan;
			try {
				plan = KinRowReduction.plan(new KinRowReduction.Recomb(base.alg(), al.a, al.b, al.c, leaves), restarts, 1L);
			} catch (RuntimeException e) {
				continue;
			}
			if (Boolean.getBoolean("merge.debug")) System.out.printf("    alloc %s %s|%s|%s plain=%d planned=%d merges=%d kills=%d%n",
					base.label(), Arrays.toString(al.a), Arrays.toString(al.b), Arrays.toString(al.c), al.price, plan.rank(),
					plan.merges(), plan.kills());
			if (best != null && plan.rank() >= best.rank) continue;
			List<Lineage.Node> lv = new ArrayList<>();
			for (Map.Entry<String, Lineage.Node> e : nodes.entrySet()) {
				KinRowReduction.LeafIso iso = plan.isos().get(e.getKey());
				lv.add(iso == null || iso.identity() ? e.getValue()
						: new Lineage.Isotropy(e.getValue(), iso.p(), iso.q(), iso.r()));
			}
			Lineage.Node rec = new Lineage.RecombinationN(base.node(), al.a, al.b, al.c, lv);
			Lineage.Node lin = Lineage.mergeShared(rec, plan.steps());
			best = new Found(d, al.price, plan.rank(), plan.merges(), plan.kills(),
					base.label() + " " + Arrays.toString(al.a) + "|" + Arrays.toString(al.b) + "|" + Arrays.toString(al.c), lin,
					plan.alg());
		}
		return best;
	}

	/** Opaque per-thread leaf memo for {@link #searchWithBase} callers outside this package. */
	public static final class LeafMemo {
		final Map<String, List<MaterialiseDceRecombinations.Leaf>> map = new HashMap<>();
	}

	/** Selects the catalog field every helper below prices against (e.g. {@code "Q"}). */
	public static void useField(String field) {
		MaterialiseDceRecombinations.useField(field);
	}

	/** Every catalog file of shape {@code d} over the selected field. */
	public static List<Path> catalogFiles(int[] d) {
		return MaterialiseDceRecombinations.CAT.files(d[0], d[1], d[2]);
	}

	/** The catalog-best rank of {@code d} over the selected field. */
	public static int catalogBest(int[] d) {
		return MaterialiseDceRecombinations.CAT.best(d[0], d[1], d[2]);
	}

	/**
	 * {@link #search} over ONE explicit base (every orientation, deduped by supports) — for probes that
	 * generate bases (flip walks) rather than read them from the catalog. {@code node} is the lineage the
	 * base would carry once registered; a probe may pass a placeholder atom.
	 */
	public static Found searchWithBase(LineageReplayer replayer, NonCubicBilinearAlgorithm base, Lineage.Node node,
			LeafMemo memo, int[] d, int top, int restarts) {
		List<MaterialiseDceRecombinations.Base> bases = new ArrayList<>();
		java.util.Set<String> seen = new java.util.HashSet<>();
		for (int[] perm : NonCubicBilinearAlgorithm.ORIENT_PERMS) {
			NonCubicBilinearAlgorithm o = base.orientByPerm(perm);
			if (!seen.add(eu.solven.matmul.recombination.BlockSplitSearch.poolContentKey(o))) continue;
			Lineage.Node on = Arrays.equals(perm, new int[] { 0, 1, 2 }) ? node
					: new Lineage.OrientAs(node, o.n, o.m, o.p, perm.clone());
			bases.add(new MaterialiseDceRecombinations.Base(o.n + "x" + o.m + "x" + o.p + "/" + Lineage.axisMapToStr(perm), o,
					on, AnalyticalMaskSearch.SchemeSupports.extract(o)));
		}
		return search(replayer, bases, memo.map, d, top, restarts);
	}

	/** The representative with the most rank-one factors among the rank-best ones. */
	static MaterialiseDceRecombinations.Leaf pickLeaf(List<MaterialiseDceRecombinations.Leaf> reps) {
		if (reps.isEmpty()) return null;
		int bestR = Integer.MAX_VALUE;
		for (MaterialiseDceRecombinations.Leaf l : reps) bestR = Math.min(bestR, l.alg().r);
		MaterialiseDceRecombinations.Leaf pick = null;
		int pickScore = -1;
		for (MaterialiseDceRecombinations.Leaf l : reps) {
			if (l.alg().r != bestR) continue;
			int s = KinRowReduction.rankOneFactors(l.alg());
			if (s > pickScore) { pick = l; pickScore = s; }
		}
		return pick;
	}

	private static int rank(int[][][] memo, int a, int b, int c) {
		if (a == 0 || b == 0 || c == 0) return 0;
		if (a == 1) return b * c;
		if (b == 1) return a * c;
		if (c == 1) return a * b;
		int v = memo[a][b][c];
		if (v == 0) {
			v = MaterialiseDceRecombinations.CAT.best(a, b, c);
			if (v <= 0 || v > a * b * c) v = a * b * c;
			memo[a][b][c] = v;
		}
		return v;
	}

	/** Writes the stub (the {@code ProvenFields} funnel); returns the file, or {@code null} when skipped. */
	static File write(FieldAwareLookup lookup, NonCubicBilinearAlgorithm alg, Lineage.Node lineage, int[] d, int posted,
			String issue) throws Exception {
		List<String> fields = lookup.fieldNamesFromLineage(lineage);
		if (fields.isEmpty()) throw new IllegalStateException("empty field inference for " + Arrays.toString(d));
		// One funnel (ProvenFields, via writeStub): only checked here so a build that does not hold over
		// the target field is not written at all.
		if (!eu.solven.matmul.catalog.ProvenFields.prove(alg, fields).fields()
				.contains(MaterialiseDceRecombinations.CAT.tag)) {
			System.out.printf("   SKIP %s: the build does not hold over %s (claim %s)%n", Arrays.toString(d),
					MaterialiseDceRecombinations.CAT.tag, fields);
			return null;
		}
		int maxDim = Math.max(d[0], Math.max(d[1], d[2]));
		String fn = String.format("%dx%dx%d-r%d-derived_merge-%s.json", d[0], d[1], d[2], alg.r,
				SchemeIO.contentHash(alg).substring(0, 7));
		File out = MaterialiseDceRecombinations.ROOT.resolve("derived").resolve("section" + maxDim).resolve(fn).toFile();
		out.getParentFile().mkdirs();
		List<String> stamped = SchemeIO.writeStub(alg, out, lineage, fields);
		FieldAwareLookup.seedReplayed(out, alg);
		if (issue != null && alg.r <= posted) OrlyCredit.stamp(out, alg.r, posted, Integer.parseInt(issue));
		System.out.printf("   WROTE %s fields=%s%n", out, stamped);
		return out;
	}
}
