package eu.solven.matmul.docs.migrate;

import java.io.File;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.recombination.AnalyticalMaskSearch;
import eu.solven.matmul.recombination.BlockSplitSearch;
import eu.solven.matmul.recombination.RecombinationDce;
import eu.solven.matmul.search.LineageReplayer;
import eu.solven.matmul.verifiers.Verifier;
import tools.jackson.databind.JsonNode;

/**
 * Uneven block recombinations <em>with dead-product elimination</em>, materialised as stubs
 * {@code DCE(Recombination(base, allocs, leaves=[AxisPermute(leaf@pin, …)]))}.
 *
 * <p>The sweep's recombination prices a sub-block at its leaf's full rank. On uneven blocks some leaf
 * products only read cells no block reaches (Strassen's {@code A11 + A22}, 6×5 + 5×6, leaves (5,5) of the
 * 6×6 operand empty): they embed as zero products. {@link RecombinationDce} relabels each leaf so as many
 * products as it can land there; {@code Lineage.Dce} drops them at replay. This is the construction
 * behind Aviv Orly's ⟨11,11,20⟩:1510 (issue #32: "one product that reads an identically zero padded
 * entry is removed").</p>
 *
 * <p>Per target: every outer base representative of {@code --bases} in every orientation, every
 * allocation into positive parts priced with the catalog-best of {@code --field}; the {@code --top}
 * cheapest are re-priced with the dead products of every leaf representative within {@code +2} of the
 * shape's best; the best is built, replayed from its lineage, verified exactly and written when it beats
 * the catalog. {@code --credit=issue:N} stamps the rank's first publication (Aviv Orly, the issue,
 * CC BY 4.0) when the written rank equals the posted one ({@code NxMxP:posted} targets).</p>
 *
 * <p>Args: {@code --field=Q --targets=NxMxP:posted[:issue],… [--bases=2x2x2,2x2x3,2x3x4] [--top=40]
 * [--execute]}. Dry-run by default. Every count is a <b>bound</b> (greedy relabelling, bounded
 * candidate list).</p>
 */
public final class MaterialiseDceRecombinations {
	private MaterialiseDceRecombinations() {}

	static final Path ROOT = Path.of("src/main/resources/catalog/schemes");

	/** The catalog seen over the run's field (set by {@link #main}; tests: {@link #useField}). */
	static FieldCatalog CAT = new FieldCatalog("Q");

	static void useField(String field) {
		CAT = new FieldCatalog(field);
	}

	/**
	 * The non-commutative files valid over a field, and their best rank. A characteristic-0 field or Z is
	 * {@link FieldAwareLookup}'s own chain. A prime field is not: the lookup indexes a file under its
	 * narrowest characteristic-0 tag, so an F₃ lookup sees only the F₃-only files, not the ⟨…⟩ schemes
	 * whose {@code fields[]} hold F₃ next to Q. Here F₃ (F₂) = every Q-chain or F₃-indexed file whose
	 * {@code fields[]} names it.
	 */
	static final class FieldCatalog {
		final String tag;
		final FieldAwareLookup own;
		final FieldAwareLookup charZero;
		final Map<String, List<Path>> filesMemo = new java.util.concurrent.ConcurrentHashMap<>();
		final Map<String, Integer> bestMemo = new java.util.concurrent.ConcurrentHashMap<>();

		FieldCatalog(String tag) {
			this.tag = tag;
			this.own = new FieldAwareLookup(tag);
			boolean prime = tag.equals("F2") || tag.equals("F3") || tag.equals("Z2") || tag.equals("Z3");
			this.charZero = prime ? new FieldAwareLookup("Q") : null;
		}

		/** The lookup replays and field inference go through (pins resolve by hash under any field). */
		FieldAwareLookup resolver() {
			return charZero != null ? charZero : own;
		}

		List<Path> files(int n, int m, int p) {
			if (charZero == null) return own.findFilesNonCommutative(n, m, p);
			return filesMemo.computeIfAbsent(n + "x" + m + "x" + p, k -> {
				List<Path> out = new ArrayList<>();
				Set<Path> seen = new LinkedHashSet<>();
				seen.addAll(charZero.findFilesNonCommutative(n, m, p));
				seen.addAll(own.findFilesNonCommutative(n, m, p));
				for (Path f : seen) {
					if (fieldsOf(f).contains(tag)) out.add(f);
				}
				return out;
			});
		}

		int best(int n, int m, int p) {
			if (charZero == null) return own.findRank(n, m, p);
			return bestMemo.computeIfAbsent(n + "x" + m + "x" + p, k -> {
				int best = n * m * p;
				for (Path f : files(n, m, p)) best = Math.min(best, rankOf(f));
				return best;
			});
		}
	}

	record Header(int rank, List<String> fields) {}

	private static final Map<Path, Header> HEADERS = new java.util.concurrent.ConcurrentHashMap<>();

	private static Header header(Path f) {
		return HEADERS.computeIfAbsent(f, k -> {
			try {
				JsonNode root = SchemeIO.parseJson(k.toFile());
				return new Header(root.path("m").asInt(Integer.MAX_VALUE), SchemeIO.fieldTags(root));
			} catch (Exception e) {
				return new Header(Integer.MAX_VALUE, List.of());
			}
		});
	}

	static List<String> fieldsOf(Path f) {
		return header(f).fields();
	}

	static int rankOf(Path f) {
		return header(f).rank();
	}

	record Base(String label, NonCubicBilinearAlgorithm alg, Lineage.Node node,
			AnalyticalMaskSearch.SchemeSupports sup) {}

	record Leaf(NonCubicBilinearAlgorithm alg, Lineage.Node node) {}

	/** One planned leaf for an oriented sub-block shape. */
	record LeafChoice(Leaf leaf, RecombinationDce.Plan plan, int count) {
		int cost() {
			return leaf.alg.r * count - plan.dead();
		}
	}

	public static void main(String[] args) throws Exception {
		String field = "Q";
		String targets = null;
		String basesArg = "2x2x2,2x2x3,2x3x4";
		int top = 40;
		boolean execute = false;
		for (String a : args) {
			if (a.startsWith("--field=")) field = a.substring(8);
			else if (a.startsWith("--targets=")) targets = a.substring(10);
			else if (a.startsWith("--targets-file=")) targets = String.join(",", Files.readAllLines(Path.of(a.substring(15))));
			else if (a.startsWith("--bases=")) basesArg = a.substring(8);
			else if (a.startsWith("--top=")) top = Integer.parseInt(a.substring(6));
			else if (a.equals("--execute")) execute = true;
		}
		if (targets == null) throw new IllegalArgumentException("--targets=NxMxP:posted[:issue],… is required");
		CAT = new FieldCatalog(field);
		FieldAwareLookup lookup = CAT.resolver();
		LineageReplayer replayer = LineageReplayer.withDefaultPool(lookup);
		List<Base> bases = loadBases(lookup, replayer, basesArg);
		System.out.printf("%d outer base orientations%n", bases.size());
		int[][][] memo = new int[40][40][40];
		Map<String, List<Leaf>> leafMemo = new HashMap<>();
		long t0 = System.currentTimeMillis();
		int done = 0;
		String[] toks = targets.split(",");
		for (String t : toks) {
			t = t.trim();
			if (t.isEmpty()) continue;
			String[] tp = t.split(":");
			int[] d = parse(tp[0]);
			int posted = Integer.parseInt(tp[1]);
			String issue = tp.length > 2 ? tp[2] : null;
			int ours = CAT.best(d[0], d[1], d[2]);
			Candidate best = search(lookup, replayer, bases, memo, leafMemo, d, top);
			done++;
			System.out.printf("[progress] %d/%d %s posted=%d ours=%d → %s (%ds elapsed)%n", done, toks.length, tp[0],
					posted, ours, best == null ? "none" : best.price + " (plain " + best.plain + ", dead "
							+ (best.plain - best.price) + ") " + best.describe(),
					(System.currentTimeMillis() - t0) / 1000);
			if (best == null || best.price >= ours) continue;
			Lineage.Node lineage = best.lineage();
			NonCubicBilinearAlgorithm alg = replayer.replay(lineage);
			boolean exact = alg.n == d[0] && alg.m == d[1] && alg.p == d[2] && Verifier.isExactNonCubic(alg);
			System.out.printf("   built r=%d (predicted %d) exact=%s%n", alg.r, best.price, exact);
			if (!exact || alg.r > best.price || alg.r >= ours) continue;
			if (execute) write(lookup, alg, lineage, d, posted, issue);
		}
	}

	/** Every file of each base shape, in every orientation, deduped by product supports. */
	static List<Base> loadBases(FieldAwareLookup lookup, LineageReplayer replayer, String basesArg) {
		List<Base> out = new ArrayList<>();
		Set<String> seen = new LinkedHashSet<>();
		for (String b : basesArg.split(",")) {
			int[] d = parse(b);
			int bestR = CAT.best(d[0], d[1], d[2]);
			for (Path f : CAT.files(d[0], d[1], d[2])) {
				NonCubicBilinearAlgorithm alg;
				try {
					alg = replayer.replayFromFile(f.toFile());
				} catch (RuntimeException e) {
					continue;
				}
				if (alg.r != bestR) continue;
				Lineage.Node pin = new Lineage.Atom(alg.n + "x" + alg.m + "x" + alg.p + "@" + SchemeIO.contentHash(alg));
				for (int[] perm : NonCubicBilinearAlgorithm.ORIENT_PERMS) {
					NonCubicBilinearAlgorithm o = alg.orientByPerm(perm);
					String key = BlockSplitSearch.poolContentKey(o);
					if (!seen.add(key)) continue;
					Lineage.Node node = Arrays.equals(perm, new int[] { 0, 1, 2 }) ? pin
							: new Lineage.OrientAs(pin, o.n, o.m, o.p, perm.clone());
					out.add(new Base(o.n + "x" + o.m + "x" + o.p + "<" + f.getFileName() + "/" + Lineage.axisMapToStr(perm)
							+ ">", o, node, AnalyticalMaskSearch.SchemeSupports.extract(o)));
				}
			}
		}
		return out;
	}

	static final class Candidate {
		Base base;
		int[] a, b, c;
		int plain;
		int price;
		Map<String, LeafChoice> leaves = new LinkedHashMap<>();

		String describe() {
			return base.label + " " + Arrays.toString(a) + "|" + Arrays.toString(b) + "|" + Arrays.toString(c);
		}

		Lineage.Node lineage() {
			List<Lineage.Node> lv = new ArrayList<>();
			boolean anyDead = false;
			for (LeafChoice lc : leaves.values()) {
				Lineage.Node n = lc.leaf.node;
				for (long[][][] iso : lc.plan.isos()) {
					n = new Lineage.Isotropy(n, iso[0], iso[1], iso[2]);
				}
				if (!lc.plan.identity()) {
					n = new Lineage.AxisPermute(n, lc.plan.permN(), lc.plan.permM(), lc.plan.permP());
				}
				anyDead |= lc.plan.dead() > 0;
				lv.add(n);
			}
			Lineage.Node r = new Lineage.RecombinationN(base.node, a, b, c, lv);
			return anyDead ? new Lineage.Dce(r) : r;
		}
	}

	/** Price every allocation, keep the {@code top} cheapest, re-price them with dead products. */
	static Candidate search(FieldAwareLookup lookup, LineageReplayer replayer, List<Base> bases, int[][][] memo,
			Map<String, List<Leaf>> leafMemo, int[] d, int top) {
		record Alloc(int price, int bi, int[] a, int[] b, int[] c) {}
		java.util.PriorityQueue<Alloc> heap = new java.util.PriorityQueue<>((x, y) -> Integer.compare(y.price, x.price));
		for (int bi = 0; bi < bases.size(); bi++) {
			Base base = bases.get(bi);
			List<int[]> ca = comps(d[0], base.alg.n), cb = comps(d[1], base.alg.m), cc = comps(d[2], base.alg.p);
			for (int[] a : ca)
				for (int[] b : cb)
					for (int[] c : cc) {
						int[][] sh = AnalyticalMaskSearch.shapesAt(base.sup, a, b, c);
						int tot = 0;
						for (int[] s : sh) tot += rank(lookup, memo, s[0], s[1], s[2]);
						if (heap.size() < top || tot < heap.peek().price) {
							heap.add(new Alloc(tot, bi, a, b, c));
							if (heap.size() > top) heap.poll();
						}
					}
		}
		List<Alloc> cands = new ArrayList<>(heap);
		cands.sort((x, y) -> Integer.compare(x.price, y.price));
		Candidate best = null;
		for (Alloc al : cands) {
			Base base = bases.get(al.bi);
			RecombinationDce.BlockMasks[] masks = RecombinationDce.masks(base.alg, al.a, al.b, al.c);
			Map<String, List<RecombinationDce.BlockMasks>> byShape = new LinkedHashMap<>();
			for (RecombinationDce.BlockMasks bm : masks) {
				if (bm != null) byShape.computeIfAbsent(bm.shapeKey(), k -> new ArrayList<>()).add(bm);
			}
			Candidate c = new Candidate();
			c.base = base;
			c.a = al.a;
			c.b = al.b;
			c.c = al.c;
			c.plain = al.price;
			int price = 0;
			boolean ok = true;
			for (Map.Entry<String, List<RecombinationDce.BlockMasks>> e : byShape.entrySet()) {
				int[] s = parse(e.getKey());
				List<Leaf> reps = leaves(lookup, replayer, leafMemo, s);
				if (reps.isEmpty()) {
					ok = false;
					break;
				}
				LeafChoice pick = null;
				for (Leaf lf : reps) {
					RecombinationDce.Plan plan = RecombinationDce.planWithIsotropy(lf.alg, e.getValue(), 24, 1L);
					LeafChoice lc = new LeafChoice(lf, plan, e.getValue().size());
					if (pick == null || lc.cost() < pick.cost()) pick = lc;
				}
				if (DEBUG) {
					StringBuilder sb = new StringBuilder();
					for (RecombinationDce.BlockMasks bm : e.getValue()) {
						sb.append(" k").append(bm.k()).append(":").append(countFalse(bm.liveU())).append("/")
								.append(countFalse(bm.liveV())).append("/").append(countFalse(bm.liveW()));
					}
					System.out.printf("      %s x%d reps=%d bestDead=%d r=%d deadCells%s%n", e.getKey(), e.getValue().size(),
							reps.size(), pick.plan().dead(), pick.leaf().alg().r, sb);
				}
				c.leaves.put(e.getKey(), pick);
				price += pick.cost();
			}
			if (!ok) continue;
			c.price = price;
			if (DEBUG) System.out.printf("    cand %s plain=%d dce=%d%n", c.describe(), c.plain, c.price);
			if (best == null || c.price < best.price) best = c;
		}
		return best;
	}

	/** The leaf representatives of an oriented shape: every NC file of the field within +2 of the best
	 *  rank, re-oriented, each pinned by content hash. Width-1 shapes: the naive scheme. */
	static List<Leaf> leaves(FieldAwareLookup lookup, LineageReplayer replayer, Map<String, List<Leaf>> memo, int[] s) {
		String key = s[0] + "x" + s[1] + "x" + s[2];
		return memo.computeIfAbsent(key, k -> {
			List<Leaf> out = new ArrayList<>();
			if (s[0] == 1 || s[1] == 1 || s[2] == 1) {
				out.add(new Leaf(NonCubicBilinearAlgorithm.naive(s[0], s[1], s[2]),
						new Lineage.Atom("naive-" + key)));
				return out;
			}
			int bestR = CAT.best(s[0], s[1], s[2]);
			Set<String> seen = new LinkedHashSet<>();
			for (Path f : CAT.files(s[0], s[1], s[2])) {
				try {
					int r = rankOf(f);
					if (r > bestR + 2) continue;
					NonCubicBilinearAlgorithm alg = replayer.replayFromFile(f.toFile());
					int[] perm = NonCubicBilinearAlgorithm.orientPermForShapes(alg.n, alg.m, alg.p, s[0], s[1], s[2])
							.orElse(null);
					if (perm == null) continue;
					Lineage.Node pin = new Lineage.Atom(alg.n + "x" + alg.m + "x" + alg.p + "@"
							+ SchemeIO.contentHash(alg));
					// every orientation that lands on the shape (several when dims repeat)
					for (int[] pm : NonCubicBilinearAlgorithm.ORIENT_PERMS) {
						NonCubicBilinearAlgorithm o = alg.orientByPerm(pm);
						if (o.n != s[0] || o.m != s[1] || o.p != s[2]) continue;
						if (!seen.add(SchemeIO.contentHash(o))) continue;
						Lineage.Node node = Arrays.equals(pm, new int[] { 0, 1, 2 }) ? pin
								: new Lineage.OrientAs(pin, s[0], s[1], s[2], pm.clone());
						out.add(new Leaf(o, node));
						if (DEBUG) System.out.printf("        leaf %s r=%d minSupp U/V/W=%d/%d/%d  %s%n", key, o.r,
								minSupp(o.u()), minSupp(o.v()), minSupp(o.w()), f.getFileName());
					}
				} catch (Exception e) {
					// unreadable / unreplayable representative: skip
				}
			}
			return out;
		});
	}

	static void write(FieldAwareLookup lookup, NonCubicBilinearAlgorithm alg, Lineage.Node lineage, int[] d,
			int posted, String issue) throws Exception {
		List<String> fields = lookup.fieldNamesFromLineage(lineage);
		if (fields.isEmpty()) throw new IllegalStateException("empty field inference for " + Arrays.toString(d));
		fields = SchemeIO.narrowFieldsToCoefficients(alg, fields);
		if (!SchemeIO.withCoefficientProvenFields(alg, fields).contains(CAT.tag)) {
			System.out.printf("   SKIP %s: the build does not hold over %s (fields %s)%n", Arrays.toString(d), CAT.tag,
					fields);
			return;
		}
		int maxDim = Math.max(d[0], Math.max(d[1], d[2]));
		String fn = String.format("%dx%dx%d-r%d-derived_dce-%s.json", d[0], d[1], d[2], alg.r,
				SchemeIO.contentHash(alg).substring(0, 7));
		File out = ROOT.resolve("derived").resolve("section" + maxDim).resolve(fn).toFile();
		out.getParentFile().mkdirs();
		List<String> stamped = SchemeIO.writeStub(alg, out, lineage, fields);
		FieldAwareLookup.seedReplayed(out, alg);
		if (issue != null && alg.r <= posted) OrlyCredit.stamp(out, alg.r, posted, Integer.parseInt(issue));
		System.out.printf("   WROTE %s fields=%s%n", out, stamped);
	}

	static int minSupp(eu.solven.matmul.FactorMatrix f) {
		int best = Integer.MAX_VALUE;
		for (int q = 0; q < f.cols(); q++) {
			int[] n = { 0 };
			f.forEachInColumn(q, (r, v) -> { if (v != 0) n[0]++; });
			best = Math.min(best, n[0]);
		}
		return best;
	}

	static final boolean DEBUG = Boolean.getBoolean("dce.debug");

	private static int countFalse(boolean[] b) {
		int n = 0;
		for (boolean x : b) if (!x) n++;
		return n;
	}

	private static int rank(FieldAwareLookup lookup, int[][][] memo, int a, int b, int c) {
		if (a == 0 || b == 0 || c == 0) return 0;
		if (a == 1) return b * c;
		if (b == 1) return a * c;
		if (c == 1) return a * b;
		int v = memo[a][b][c];
		if (v == 0) {
			v = CAT.best(a, b, c);
			if (v <= 0 || v > a * b * c) v = a * b * c;
			memo[a][b][c] = v;
		}
		return v;
	}

	static int[] parse(String s) {
		String[] t = s.trim().split("x");
		return new int[] { Integer.parseInt(t[0]), Integer.parseInt(t[1]), Integer.parseInt(t[2]) };
	}

	static List<int[]> comps(int d, int k) {
		List<int[]> out = new ArrayList<>();
		if (d < k) return out;
		comp(d, 0, k, new int[k], out);
		return out;
	}

	private static void comp(int rem, int idx, int k, int[] cur, List<int[]> out) {
		if (idx == k - 1) {
			cur[idx] = rem;
			out.add(cur.clone());
			return;
		}
		for (int v = 1; v <= rem - (k - idx - 1); v++) {
			cur[idx] = v;
			comp(rem - v, idx + 1, k, cur, out);
		}
	}
}
