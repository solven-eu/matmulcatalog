package eu.solven.matmul.docs.explore;

import java.io.PrintWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Random;
import java.util.concurrent.ConcurrentHashMap;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.concurrent.atomic.AtomicInteger;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.docs.migrate.MaterialiseMergeRecombinations;
import eu.solven.matmul.search.LineageReplayer;
import eu.solven.matmul.search.flip.FlipGraphWalk;
import eu.solven.matmul.search.flip.FlipObjective;
import eu.solven.matmul.search.flip.FlipObjectives;
import eu.solven.matmul.search.flip.FlipScheme;

/**
 * Does steering a flip walk by base STRUCTURE (bud classes, kin-row merge room) produce outer bases
 * whose merge-priced recombinations beat the ones built on rank-only variants? Design and results:
 * {@code research/BUD_SCORED_FLIPS_2027-01.md}.
 *
 * <p>Arms, equal step budget per walk, same seeds: {@code rank} (plateau walk at the seed's rank, the
 * variant is where the walk ends), {@code bud} ({@link FlipObjectives#maxBudScore}), {@code kin}
 * ({@link FlipObjectives#maxKinPairs}); plus {@code catalog} (the seeds themselves). Every distinct
 * variant is priced on every target by {@link MaterialiseMergeRecombinations#searchWithBase} (all
 * orientations, the {@code --top} cheapest tilings re-priced by the kin-row planner). Every number is a
 * <b>bound</b>.</p>
 *
 * <p>Args: {@code --base=2x3x3 --targets=9x17x5,… [--field=Q] [--walks=24] [--steps=4000] [--top=12]
 * [--restarts=4] [--threads=3] [--out=target/bud-flips.tsv]}.</p>
 */
public final class ProbeBudScoredFlips {
	private ProbeBudScoredFlips() {}

	record Variant(String arm, int walk, FlipScheme scheme, String key) {}

	public static void main(String[] args) throws Exception {
		String baseArg = "2x3x3", targetsArg = null, field = "Q", out = "target/bud-flips.tsv";
		int walks = 24, steps = 4000, top = 12, restarts = 4, threads = 3, directWalks = 0, directSteps = 150;
		for (String a : args) {
			if (a.startsWith("--base=")) baseArg = a.substring(7);
			else if (a.startsWith("--targets=")) targetsArg = a.substring(10);
			else if (a.startsWith("--field=")) field = a.substring(8);
			else if (a.startsWith("--walks=")) walks = Integer.parseInt(a.substring(8));
			else if (a.startsWith("--steps=")) steps = Integer.parseInt(a.substring(8));
			else if (a.startsWith("--top=")) top = Integer.parseInt(a.substring(6));
			else if (a.startsWith("--restarts=")) restarts = Integer.parseInt(a.substring(11));
			else if (a.startsWith("--threads=")) threads = Integer.parseInt(a.substring(10));
			else if (a.startsWith("--out=")) out = a.substring(6);
			else if (a.startsWith("--direct-walks=")) directWalks = Integer.parseInt(a.substring(15));
			else if (a.startsWith("--direct-steps=")) directSteps = Integer.parseInt(a.substring(15));
		}
		if (targetsArg == null) throw new IllegalArgumentException("--targets is required");
		int[] bd = parse(baseArg);
		List<int[]> targets = new ArrayList<>();
		for (String t : targetsArg.split(",")) targets.add(parse(t.trim()));

		MaterialiseMergeRecombinations.useField(field);
		FieldAwareLookup lookup = new FieldAwareLookup(eu.solven.matmul.algebra.Field.valueOf(field));
		LineageReplayer replayer = LineageReplayer.withDefaultPool(lookup);

		List<FlipScheme> seeds = seeds(lookup, replayer, bd);
		System.out.printf("[setup] base %s: %d integer seeds at rank %d; %d targets; walks=%d steps=%d%n", baseArg,
				seeds.size(), seeds.isEmpty() ? -1 : seeds.get(0).rank(), targets.size(), walks, steps);
		for (FlipScheme s : seeds) {
			int piv = 0;
			for (FlipScheme.Slot sl : FlipScheme.Slot.values()) piv += s.signClasses(sl).size();
			System.out.printf("[seed] %s rank=%d flip pivots (sign classes)=%d budScore=%d kinPairs=%d maxCoef=%d%n",
					key(s), s.rank(), piv, FlipObjectives.budScore(s), FlipObjectives.kinPairs(s),
					s.maxAbsCoefficient());
		}
		if (seeds.isEmpty()) return;

		// 1. walks
		Map<String, Variant> variants = new LinkedHashMap<>();
		for (int i = 0; i < seeds.size(); i++) addVariant(variants, new Variant("catalog", i, seeds.get(i), key(seeds.get(i))));
		long t0 = System.currentTimeMillis();
		ExecutorService pool = Executors.newFixedThreadPool(threads);
		List<Future<Variant>> walkJobs = new ArrayList<>();
		for (String arm : List.of("rank", "bud", "kin")) {
			for (int w = 0; w < walks; w++) {
				final int ww = w;
				final int st = steps;
				FlipScheme seed = seeds.get(w % seeds.size());
				walkJobs.add(pool.submit(() -> walkOnce(arm, ww, seed, st)));
			}
		}
		// direct arm: the walk minimizes the currency itself (Σ merge-priced target ranks), memoized per vertex
		ThreadLocal<MaterialiseMergeRecombinations.LeafMemo> walkMemo = ThreadLocal
				.withInitial(MaterialiseMergeRecombinations.LeafMemo::new);
		Map<String, Long> costMemo = new ConcurrentHashMap<>();
		FlipObjective direct = new FlipObjective() {
			@Override
			public long cost(FlipScheme s) {
				return costMemo.computeIfAbsent(key(s), k -> {
					NonCubicBilinearAlgorithm alg = s.toAlgorithm();
					Lineage.Node node = new Lineage.Atom(alg.n + "x" + alg.m + "x" + alg.p + "@direct");
					long c = (long) s.rank() * 1_000_000_000L;
					for (int[] t : targets) {
						MaterialiseMergeRecombinations.Found f;
						try {
							f = MaterialiseMergeRecombinations.searchWithBase(replayer, alg, node, walkMemo.get(), t, 6, 2);
						} catch (RuntimeException e) {
							f = null;
						}
						c += f == null ? 1_000_000 : f.rank();
					}
					return c;
				});
			}

			@Override
			public String describe() {
				return "rank↓ then Σ merge-priced target ranks↓";
			}
		};
		for (int w = 0; w < directWalks; w++) {
			final int ww = w;
			final int st = directSteps;
			FlipScheme seed = seeds.get(w % seeds.size());
			walkJobs.add(pool.submit(() -> {
				FlipGraphWalk.Config cfg = new FlipGraphWalk.Config(st, 7_000L * ww + 17, Math.max(1, seed.maxAbsCoefficient()),
						0.0, Math.max(30, st / 5), 0, 0, 0.0, true);
				FlipScheme res = FlipGraphWalk.walk(seed, direct, cfg).best();
				System.out.printf("[direct] walk %d done: cost %d (seed %d)%n", ww, direct.cost(res), direct.cost(seed));
				return new Variant("direct", ww, res, key(res));
			}));
		}
		for (Future<Variant> f : walkJobs) addVariant(variants, f.get());
		System.out.printf("[walks] %d distinct variants in %ds%n", variants.size(), (System.currentTimeMillis() - t0) / 1000);

		// 2. price every variant on every target
		int catBest[] = new int[targets.size()];
		for (int i = 0; i < targets.size(); i++) catBest[i] = MaterialiseMergeRecombinations.catalogBest(targets.get(i));
		ThreadLocal<MaterialiseMergeRecombinations.LeafMemo> memo = ThreadLocal
				.withInitial(MaterialiseMergeRecombinations.LeafMemo::new);
		List<Variant> vs = new ArrayList<>(variants.values());
		int[][] plain = new int[vs.size()][targets.size()];
		int[][] rank = new int[vs.size()][targets.size()];
		Map<String, NonCubicBilinearAlgorithm> winners = new ConcurrentHashMap<>();
		AtomicInteger done = new AtomicInteger();
		long t1 = System.currentTimeMillis();
		final int fTop = top, fRestarts = restarts;
		List<Future<?>> jobs = new ArrayList<>();
		for (int vi = 0; vi < vs.size(); vi++) {
			final int v = vi;
			jobs.add(pool.submit(() -> {
				NonCubicBilinearAlgorithm alg = vs.get(v).scheme().toAlgorithm();
				Lineage.Node node = new Lineage.Atom(alg.n + "x" + alg.m + "x" + alg.p + "@" + SchemeIO.contentHash(alg));
				for (int t = 0; t < targets.size(); t++) {
					MaterialiseMergeRecombinations.Found f;
					try {
						f = MaterialiseMergeRecombinations.searchWithBase(replayer, alg, node, memo.get(), targets.get(t), fTop,
								fRestarts);
					} catch (RuntimeException e) {
						f = null;
					}
					plain[v][t] = f == null ? Integer.MAX_VALUE : f.plain();
					rank[v][t] = f == null ? Integer.MAX_VALUE : f.rank();
					if (f != null && f.rank() < catBest[t]) winners.put(vs.get(v).key() + "|" + t, alg);
				}
				int d = done.incrementAndGet();
				if (d % 5 == 0 || d == vs.size()) {
					long el = System.currentTimeMillis() - t1;
					System.out.printf("[progress] %d/%d variants priced, %ds elapsed, ~%ds remaining%n", d, vs.size(), el / 1000,
							el * (vs.size() - d) / d / 1000);
				}
				return null;
			}));
		}
		for (Future<?> f : jobs) f.get();
		pool.shutdown();

		// 3. report
		Path op = Path.of(out);
		if (op.getParent() != null) Files.createDirectories(op.getParent());
		try (PrintWriter pw = new PrintWriter(Files.newBufferedWriter(op))) {
			StringBuilder h = new StringBuilder("arm\twalk\tkey\trank\tbudScore\tkinPairs");
			for (int[] t : targets) h.append('\t').append(shape(t)).append(":plain\t").append(shape(t)).append(":rank");
			pw.println(h);
			for (int v = 0; v < vs.size(); v++) {
				Variant x = vs.get(v);
				StringBuilder sb = new StringBuilder().append(x.arm()).append('\t').append(x.walk()).append('\t')
						.append(x.key()).append('\t').append(x.scheme().rank()).append('\t')
						.append(FlipObjectives.budScore(x.scheme())).append('\t').append(FlipObjectives.kinPairs(x.scheme()));
				for (int t = 0; t < targets.size(); t++) sb.append('\t').append(plain[v][t]).append('\t').append(rank[v][t]);
				pw.println(sb);
			}
		}
		System.out.println("[report] " + op.toAbsolutePath());
		System.out.printf("%-10s", "target");
		System.out.printf("%8s", "catalog*");
		for (String arm : List.of("catalog", "rank", "bud", "kin", "direct")) System.out.printf("%10s", arm);
		System.out.println("   (* catalog-best over all mechanisms; columns = best merge-priced rank over that arm's variants)");
		for (int t = 0; t < targets.size(); t++) {
			System.out.printf("%-10s%8d", shape(targets.get(t)), catBest[t]);
			for (String arm : List.of("catalog", "rank", "bud", "kin", "direct")) {
				int b = Integer.MAX_VALUE;
				for (int v = 0; v < vs.size(); v++) if (vs.get(v).arm().equals(arm)) b = Math.min(b, rank[v][t]);
				System.out.printf("%10s", b == Integer.MAX_VALUE ? "-" : b);
			}
			System.out.println();
		}
		for (String arm : List.of("catalog", "rank", "bud", "kin", "direct")) {
			List<double[]> pts = new ArrayList<>();
			long savings = 0, n = 0;
			for (int v = 0; v < vs.size(); v++) {
				if (!vs.get(v).arm().equals(arm)) continue;
				for (int t = 0; t < targets.size(); t++) {
					if (rank[v][t] == Integer.MAX_VALUE) continue;
					savings += plain[v][t] - rank[v][t];
					n++;
				}
			}
			System.out.printf("[arm] %-8s variants=%d mean planner saving per (variant,target)=%.2f%n", arm,
					vs.stream().filter(x -> x.arm().equals(arm)).count(), n == 0 ? 0.0 : (double) savings / n);
		}
		// proxy vs realized saving, over all variants
		for (String score : List.of("budScore", "kinPairs")) {
			double[] xs = new double[vs.size()], ys = new double[vs.size()];
			for (int v = 0; v < vs.size(); v++) {
				xs[v] = score.equals("budScore") ? FlipObjectives.budScore(vs.get(v).scheme())
						: FlipObjectives.kinPairs(vs.get(v).scheme());
				long s = 0;
				for (int t = 0; t < targets.size(); t++)
					if (rank[v][t] != Integer.MAX_VALUE) s += plain[v][t] - rank[v][t];
				ys[v] = s;
			}
			System.out.printf("[corr] Spearman(%s, total planner saving) = %.3f over %d variants%n", score, spearman(xs, ys),
					vs.size());
		}
		System.out.printf("[winners] %d (variant,target) pairs below the catalog-best%n", winners.size());
		for (String k : winners.keySet()) System.out.println("   " + k);
	}

	static Variant walkOnce(String arm, int w, FlipScheme seed, int steps) {
		long rngSeed = 1_000L * w + arm.hashCode();
		FlipScheme res;
		if (arm.equals("rank")) {
			// plateau walk: random flips at fixed (or dropping) rank; the variant is where it ends
			Random rng = new Random(rngSeed);
			FlipScheme cur = seed.copy();
			int cap = Math.max(1, seed.maxAbsCoefficient());
			for (int i = 0; i < steps; i++) {
				FlipScheme trial = cur.copy();
				if (!FlipGraphWalk.applyRandomFlip(trial, rng, cap)) break;
				trial.reduce();
				if (trial.rank() <= cur.rank()) cur = trial;
			}
			res = cur;
		} else {
			FlipObjective obj = arm.equals("bud") ? FlipObjectives.maxBudScore() : FlipObjectives.maxKinPairs();
			FlipGraphWalk.Config cfg = new FlipGraphWalk.Config(steps, rngSeed, Math.max(1, seed.maxAbsCoefficient()), 0.0,
					Math.max(200, steps / 10), 0, 0, 0.0, true);
			res = FlipGraphWalk.walk(seed, obj, cfg).best();
		}
		if (!res.isExactIntTensor()) throw new IllegalStateException("walk left the matmul tensor: " + arm + " " + w);
		return new Variant(arm, w, res, key(res));
	}

	static void addVariant(Map<String, Variant> m, Variant v) {
		m.putIfAbsent(v.key(), v);
	}

	/** Exact content key: the sorted multiset of products (order-free; not isotropy-canonical). */
	static String key(FlipScheme s) {
		List<String> ps = new ArrayList<>();
		for (int l = 0; l < s.rank(); l++)
			ps.add(Arrays.toString(s.u(l)) + Arrays.toString(s.v(l)) + Arrays.toString(s.w(l)));
		ps.sort(null);
		return Integer.toHexString(String.join("|", ps).hashCode()) + Long.toHexString(String.join("|", ps).length() * 31L
				+ ps.size());
	}

	static List<FlipScheme> seeds(FieldAwareLookup lookup, LineageReplayer replayer, int[] d) {
		int best = MaterialiseMergeRecombinations.catalogBest(d);
		List<FlipScheme> out = new ArrayList<>();
		java.util.Set<String> seen = new java.util.HashSet<>();
		for (Path f : MaterialiseMergeRecombinations.catalogFiles(d)) {
			try {
				NonCubicBilinearAlgorithm a = replayer.replayFromFile(f.toFile());
				if (a.r != best || a.n != d[0] || a.m != d[1] || a.p != d[2]) continue;
				FlipScheme s = FlipScheme.of(a);
				if (seen.add(key(s))) out.add(s);
			} catch (RuntimeException e) {
				// non-integer or unreplayable: not a flip seed
			}
		}
		return out;
	}

	static double spearman(double[] x, double[] y) {
		double[] rx = ranks(x), ry = ranks(y);
		int n = x.length;
		double mx = 0, my = 0;
		for (int i = 0; i < n; i++) { mx += rx[i]; my += ry[i]; }
		mx /= n;
		my /= n;
		double sxy = 0, sxx = 0, syy = 0;
		for (int i = 0; i < n; i++) {
			sxy += (rx[i] - mx) * (ry[i] - my);
			sxx += (rx[i] - mx) * (rx[i] - mx);
			syy += (ry[i] - my) * (ry[i] - my);
		}
		return sxx == 0 || syy == 0 ? 0 : sxy / Math.sqrt(sxx * syy);
	}

	private static double[] ranks(double[] a) {
		Integer[] idx = new Integer[a.length];
		for (int i = 0; i < a.length; i++) idx[i] = i;
		Arrays.sort(idx, (p, q) -> Double.compare(a[p], a[q]));
		double[] r = new double[a.length];
		for (int i = 0; i < a.length;) {
			int j = i;
			while (j + 1 < a.length && a[idx[j + 1]] == a[idx[i]]) j++;
			double avg = (i + j) / 2.0;
			for (int k = i; k <= j; k++) r[idx[k]] = avg;
			i = j + 1;
		}
		return r;
	}

	static int[] parse(String s) {
		String[] p = s.split("x");
		return new int[] { Integer.parseInt(p[0]), Integer.parseInt(p[1]), Integer.parseInt(p[2]) };
	}

	static String shape(int[] d) {
		return d[0] + "x" + d[1] + "x" + d[2];
	}
}
