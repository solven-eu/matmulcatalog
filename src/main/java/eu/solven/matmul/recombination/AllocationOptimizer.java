package eu.solven.matmul.recombination;

import eu.solven.matmul.search.SearchBudget;

import java.util.ArrayList;
import java.util.List;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.recombination.Recombination.SotaResolver;
import eu.solven.matmul.recombination.AnalyticalMaskSearch.SchemeSupports;

/**
 * Finds the allocation (block-split of a target ⟨N,M,P⟩ along a base scheme
 * ⟨bn,bm,bp⟩) that MINIMISES the recombination rank — exactly, but without the
 * full {@code (N-1 choose bn-1)·…} exhaustive sweep.
 *
 * <p>Per the 2026-06-03 theory discussion: the objective
 * {@code f(alloc) = Σ_k R(shapeₖ(alloc))} is NOT unimodal (R is a
 * number-theoretic function with dips/bumps → many spurious local minima at
 * scale: ⟨24,24,24⟩ has 413 of them), so gradient/coordinate descent gives no
 * global guarantee. Instead we use <b>branch-and-bound</b>:</p>
 * <ol>
 *   <li><b>Incumbent seed</b> = the balanced split (round-robin into bn/bm/bp
 *       equal-ish parts). Empirically the global optimum sits at (or next to)
 *       the balanced split, so this is an excellent, usually-optimal upper
 *       bound that makes almost every subtree prune immediately.</li>
 *   <li><b>Admissible lower bound</b> at a partial node (allocA fixed, allocB/C
 *       free): {@code Σ_k R(aDimₖ, bForcedₖ, cForcedₖ)} where a free axis dim is
 *       its forced minimum — {@code ⌈M/bm⌉} when product k touches ALL base
 *       blocks on that axis (so its {@code max} is unavoidably that big),
 *       else 1. R is monotone, so this never overestimates → safe to prune
 *       any subtree whose LB ≥ incumbent.</li>
 * </ol>
 *
 * <p>Result: the SAME global optimum as exhaustive search (B&amp;B is exact),
 * while visiting far fewer allocations. {@link Result#nodes} vs
 * {@link Result#fullSpace} reports the reduction.</p>
 */
public final class AllocationOptimizer {

	private AllocationOptimizer() {}

	/** The optimal allocation, its recombination rank, and the induced
	 *  per-product shape multiset. {@code nodes} = allocations actually
	 *  evaluated/visited; {@code fullSpace} = size of the exhaustive grid;
	 *  {@code improvedOnBound} = the best recombination strictly beats the
	 *  {@code upperBound} passed in (e.g. the Kronecker rank). When false, the
	 *  base does not improve on the bound and the caller should keep the bound's
	 *  construction. {@code nodes == 0} signals an early drop (the root lower
	 *  bound already met the bound, so the allocation sweep was skipped).
	 *  {@code exhaustive} = the search ran to completion (proven optimum within
	 *  {@code upperBound}); {@code false} means a {@code maxNodes} budget was hit
	 *  and {@code rank} is only an upper bound (best-found, anytime). */
	public record Result(int[] allocA, int[] allocB, int[] allocC, long rank,
			int[][] multiset, long nodes, long fullSpace, boolean improvedOnBound,
			boolean exhaustive) {}

	/** Notified each time the branch-and-bound incumbent strictly improves —
	 *  the "run 1 / run 2 / …" trajectory. {@code nodes} = allocations visited
	 *  when the improvement landed; {@code cost} = the new incumbent rank. */
	public interface IncumbentTrace {
		void onIncumbent(long nodes, long cost, int[] a, int[] b, int[] c);
	}

	/** Unbounded optimisation (returns the exact rank-minimising allocation). */
	public static Result optimize(NonCubicBilinearAlgorithm base, SotaResolver sota, int N, int M, int P) {
		return optimize(base, sota, N, M, P, SearchBudget.EXACT, null);
	}

	/**
	 * Optimise with a known {@code upperBound} for the target — typically the
	 * Kronecker rank of a factorisation, so the search can prove a base useless
	 * and stop.
	 */
	public static Result optimize(NonCubicBilinearAlgorithm base, SotaResolver rawSota,
			int N, int M, int P, long upperBound) {
		return optimize(base, rawSota, N, M, P, SearchBudget.upTo(upperBound), null);
	}

	/**
	 * Anytime / instrumented optimisation under a {@link SearchBudget} (upper
	 * bound + absolute and stagnation node caps). Hitting a node cap returns the
	 * best allocation found so far (an upper bound — {@link Result#exhaustive} is
	 * {@code false}). {@code trace} (nullable) is notified on every incumbent
	 * improvement, exposing the "how fast does the incumbent drop" trajectory.
	 */
	public static Result optimize(NonCubicBilinearAlgorithm base, SotaResolver rawSota,
			int N, int M, int P, SearchBudget budget, IncumbentTrace trace) {
		return optimize(SchemeSupports.extract(base), rawSota, N, M, P, budget, trace);
	}

	/**
	 * Optimise the allocation for an explicit {@link SchemeSupports} — the seam that lets a
	 * recombination-multiset (from {@link RecombinationMultisetOrbit}, via
	 * {@link SchemeSupports#fromResolvedIndices}) be costed and allocation-minimised without an
	 * actual scheme, so a caller can sweep the whole GL-orbit dominance FRONTIER of supports
	 * (not just a base's native one) and keep the cheapest.
	 */
	public static Result optimize(SchemeSupports sup, SotaResolver rawSota,
			int N, int M, int P, SearchBudget budget, IncumbentTrace trace) {
		long upperBound = budget.upperBound();
		long maxNodes = budget.maxNodes();
		long maxNodesWithoutImprovement = budget.maxNodesWithoutImprovement();
		// Memoise sub-shape ranks: across the millions of allocations explored in
		// one call there are only O(maxDim³) DISTINCT sub-shapes, so caching
		// getRank(a,b,c) turns repeated catalog lookups into a hash hit. This is
		// the "subproblems recur" sharing — safe because getRank is a pure
		// function of (a,b,c). Key packs a,b,c (each ≤ target dim) in base-1024, then
		// scrambles it by an odd constant (a bijection on 64 bits, so distinct shapes
		// keep distinct keys): the bare packing hashed so badly that, after HashMap's
		// spreading, the bucket ignored b - every (a,·,c) collided into one tree bin and
		// Long.equals was 18% of a sweep's CPU (JFR, 2026-12-12).
		java.util.HashMap<Long, Integer> rankMemo = new java.util.HashMap<>();
		SotaResolver sota = (a, b, c) -> {
			long key = (((long) a * 1024 + b) * 1024 + c) * 0x9E3779B97F4A7C15L;
			Integer v = rankMemo.get(key);
			if (v != null) return v;
			int rr = rawSota.getRank(a, b, c);
			rankMemo.put(key, rr);
			return rr;
		};
		int bn = sup.n, bm = sup.m, bp = sup.p, r = sup.r;

		// Balance-first node ordering: visit near-balanced allocations first, so
		// the incumbent drops fast in the zone that almost always holds the
		// optimum. This makes pruning bite early (every later subtree is compared
		// against an already-tight bound) AND makes the anytime / stagnation cut
		// land on a good answer instead of a lex-prefix artefact. Pure ordering
		// change — the branch-and-bound stays exact. Key = Σ aᵢ² (minimised at
		// balanced for a fixed sum, monotone in imbalance). The sorted lists depend
		// only on (total, parts), so they are built once and shared read-only across
		// calls and threads ({@link #sortedCompositions}).
		Compositions allocAs = sortedCompositions(N, bn);
		Compositions allocBs = sortedCompositions(M, bm);
		Compositions allocCs = sortedCompositions(P, bp);
		long fullSpace = (long) allocAs.size() * allocBs.size() * allocCs.size();
		// Memory gate (2026-12-22 heap dump: ~7 GB of per-call axis classes live at once,
		// this method running per base on the common ForkJoin pool under every sweep
		// thread). The axis-class tables below are the call's big transient; reserve an
		// estimate of them before building, release on exit.
		// Re-entrant: a SotaResolver may itself recurse into this optimizer
		// (RecursiveClosureSota → BlockSplitSearch → here). A nested call on a thread that
		// already holds permits never waits on the gate — so no permit holder ever blocks
		// on it and the gate cannot deadlock — and BlockSplitSearch runs nested base loops
		// sequentially (see insideGate) so the nesting stays on this thread.
		int[] depth = GATE_DEPTH.get();
		int permits = depth[0] > 0 ? 0
				: gatePermits(estimateTransientBytes(allocAs, allocBs, allocCs, r));
		if (permits > 0) GATE.acquireUninterruptibly(permits);
		depth[0]++;
		try {
			return search(sup, sota, N, M, P, upperBound, maxNodes, maxNodesWithoutImprovement, trace,
					allocAs, allocBs, allocCs);
		} finally {
			depth[0]--;
			if (permits > 0) GATE.release(permits);
		}
	}

	private static final ThreadLocal<int[]> GATE_DEPTH = ThreadLocal.withInitial(() -> new int[1]);

	/** True when the current thread is inside an {@link #optimize} call (it holds gate
	 *  permits). Callers that would fan out nested optimize calls to other threads must
	 *  stay sequential then: a pool worker waiting on the gate while this thread joins it
	 *  would make the gate's progress depend on a holder. */
	public static boolean insideGate() {
		return GATE_DEPTH.get()[0] > 0;
	}

	private static Result search(SchemeSupports sup, SotaResolver sota, int N, int M, int P,
			long upperBound, long maxNodes, long maxNodesWithoutImprovement, IncumbentTrace trace,
			Compositions allocAs, Compositions allocBs, Compositions allocCs) {
		int bn = sup.n, bm = sup.m, bp = sup.p, r = sup.r;
		boolean[] aFull = new boolean[r], bFull = new boolean[r], cFull = new boolean[r];
		for (int k = 0; k < r; k++) {
			aFull[k] = sup.uRowSupport[k].length == bn && sup.wRowSupport[k].length == bn;
			bFull[k] = sup.uColSupport[k].length == bm && sup.vRowSupport[k].length == bm;
			cFull[k] = sup.vColSupport[k].length == bp && sup.wColSupport[k].length == bp;
		}
		int ceilA = (N + bn - 1) / bn, ceilB = (M + bm - 1) / bm, ceilC = (P + bp - 1) / bp;
		// Collapse each axis to its DISTINCT per-product effective-dim vectors. The
		// recombination cost depends ONLY on those vectors (cost = Σ R(aDimₖ,bDimₖ,cDimₖ)),
		// so two allocations with the same vector are interchangeable for ANY completion.
		// This exactly canonicalises the base's allocation symmetry + structural degeneracy
		// (the ⟨2,3,3⟩ 3!-orderings collapse) WITHOUT needing the base stabiliser, AND
		// precomputes the dim vectors so the hot loop never recomputes axisDims. Balance-first
		// order is preserved (first representative kept). Exact — same optimum.
		AxisClasses uA = uniqueAxis(allocAs, sup.uRowSupport, sup.wRowSupport);
		AxisClasses uB = uniqueAxis(allocBs, sup.uColSupport, sup.vRowSupport);
		AxisClasses uC = uniqueAxis(allocCs, sup.vColSupport, sup.wColSupport);
		long reducedSpace = (long) uA.size() * uB.size() * uC.size();

		// Best recombination known so far = balanced split (the incumbent seed).
		int[] balA = balanced(N, bn), balB = balanced(M, bm), balC = balanced(P, bp);
		long bestCost = cost(sup, sota, balA, balB, balC);
		int[] bestA = balA, bestB = balB, bestC = balC;

		// Coordinate-descent seeding: evaluate every ONE-AXIS deviation from the
		// (greedily updated) incumbent — |uA|+|uB|+|uC| cheap evaluations — BEFORE
		// the nested sweep. Purpose: the nested loop burns its whole stagnation
		// window inside the FIRST A-subtree whenever an axis's completion space
		// exceeds the window (⟨14,27,27⟩ over ⟨2,3,3⟩: |uB|·|uC| ≈ 105k > the 100k
		// cap), so an optimum that differs from balanced on ONE axis — FMM's
		// bread-and-butter grid, e.g. [8,6 | 9,9,9 | 9,9,9] = 5862 — was NEVER
		// reached and the anytime cut returned the balanced 5940. Seeding finds
		// every single-axis optimum within the first few hundred nodes and
		// tightens the prune threshold for the exact sweep that follows. Pure
		// seeding — the B&B below stays exact when it runs to completion.
		for (int pass = 0; pass < 3; pass++) {
			AxisClasses classes = pass == 0 ? uA : pass == 1 ? uB : uC;
			for (int ci = 0; ci < classes.size(); ci++) {
				int[] cand = classes.alloc(ci);
				int[] a = pass == 0 ? cand : bestA;
				int[] b = pass == 1 ? cand : bestB;
				int[] c = pass == 2 ? cand : bestC;
				long cc = cost(sup, sota, a, b, c);
				if (cc < bestCost) {
					bestCost = cc;
					bestA = a; bestB = b; bestC = c;
				}
			}
		}

		// Root lower bound: the most optimistic recombination — every free axis
		// at its forced minimum (⌈T/b⌉ for a full-support product, else 1).
		long rootLB = 0;
		for (int k = 0; k < r; k++) {
			rootLB += sota.getRank(aFull[k] ? ceilA : 1, bFull[k] ? ceilB : 1, cFull[k] ? ceilC : 1);
		}
		// Kronecker-bound drop: if even the optimistic root LB cannot beat the
		// known bound, no allocation can — skip the sweep entirely (nodes = 0).
		if (rootLB >= upperBound) {
			int[][] ms0 = AnalyticalMaskSearch.shapesAt(sup, bestA, bestB, bestC);
			return new Result(bestA.clone(), bestB.clone(), bestC.clone(), bestCost, ms0,
					0, reducedSpace, bestCost < upperBound, true);
		}
		// Report the initial (balanced) incumbent as the first trace point.
		if (trace != null) trace.onIncumbent(0, bestCost, bestA, bestB, bestC);

		// Prune threshold = the tighter of (best recombination found, the bound).
		long thr = Math.min(bestCost, upperBound);
		long[] nodes = { 0 };
		long lastImproveNode = 0; // node index of the most recent incumbent drop
		boolean budgetHit = false;
		final byte[] aDims = uA.dims, bDims = uB.dims, cDims = uC.dims;
		final int nA = uA.size(), nB = uB.size(), nC = uC.size();
		outer:
		for (int iA = 0; iA < nA; iA++) {
			nodes[0]++;
			if (nodes[0] >= maxNodes
					|| nodes[0] - lastImproveNode >= maxNodesWithoutImprovement) { budgetHit = true; break outer; }
			// aDim per product is fixed; b/c at their forced minima (precomputed vector).
			final int aOff = iA * r;
			long lbA = 0;
			for (int k = 0; k < r; k++) {
				lbA += sota.getRank(aDims[aOff + k] & 0xFF, bFull[k] ? ceilB : 1, cFull[k] ? ceilC : 1);
				if (lbA >= thr) break;
			}
			if (lbA >= thr) continue; // prune ALL (B,C) completions under this A

			for (int iB = 0; iB < nB; iB++) {
				nodes[0]++;
				if (nodes[0] >= maxNodes
						|| nodes[0] - lastImproveNode >= maxNodesWithoutImprovement) { budgetHit = true; break outer; }
				final int bOff = iB * r;
				long lbAB = 0;
				for (int k = 0; k < r; k++) {
					lbAB += sota.getRank(aDims[aOff + k] & 0xFF, bDims[bOff + k] & 0xFF, cFull[k] ? ceilC : 1);
					if (lbAB >= thr) break;
				}
				if (lbAB >= thr) continue; // prune all C completions under this (A,B)

				for (int iC = 0; iC < nC; iC++) {
					nodes[0]++;
					if (nodes[0] >= maxNodes
							|| nodes[0] - lastImproveNode >= maxNodesWithoutImprovement) { budgetHit = true; break outer; }
					final int cOff = iC * r;
					long c = 0;
					for (int k = 0; k < r; k++) {
						c += sota.getRank(aDims[aOff + k] & 0xFF, bDims[bOff + k] & 0xFF, cDims[cOff + k] & 0xFF);
						if (c >= bestCost) break; // can't beat the incumbent — stop summing
					}
					if (c < bestCost) {
						bestCost = c; bestA = uA.alloc(iA); bestB = uB.alloc(iB); bestC = uC.alloc(iC);
						thr = Math.min(bestCost, upperBound);
						lastImproveNode = nodes[0];
						if (trace != null) trace.onIncumbent(nodes[0], bestCost, bestA, bestB, bestC);
					}
				}
			}
		}
		int[][] ms = AnalyticalMaskSearch.shapesAt(sup, bestA, bestB, bestC);
		return new Result(bestA.clone(), bestB.clone(), bestC.clone(), bestCost, ms,
				nodes[0], reducedSpace, bestCost < upperBound, !budgetHit);
	}

	/**
	 * The DISTINCT per-product effective-dim vectors of one axis, in balance-first order
	 * (first representative kept). Stored flat: vector {@code i} is
	 * {@code dims[i·r .. i·r+r)} as unsigned bytes (an effective dim never exceeds the
	 * target dim, ≤ 255), and {@code rep[i]} is the index of its representative allocation
	 * in the shared {@link Compositions}. Replaces a {@code List<record(int[] dim, int[]
	 * alloc)>} + {@code HashSet<String>} dedup — the ~7 GB suspect of the 2026-12-22 sweep
	 * heap dump (an {@code int[r]}, an {@code Arrays.toString} key of ~4r chars and an
	 * alloc clone per allocation).
	 */
	static final class AxisClasses {
		final int r;
		final Compositions comps;
		byte[] dims;
		int[] rep;
		int[] hash;
		int size;

		AxisClasses(int r, Compositions comps, int capacity) {
			this.r = r;
			this.comps = comps;
			int cap = Math.max(1, capacity);
			this.dims = new byte[Math.multiplyExact(cap, Math.max(1, r))];
			this.rep = new int[cap];
			this.hash = new int[cap];
		}

		int size() {
			return size;
		}

		/** Effective dim of product {@code k} in class {@code i}. */
		int dim(int i, int k) {
			return dims[i * r + k] & 0xFF;
		}

		/** A fresh copy of class {@code i}'s representative allocation. */
		int[] alloc(int i) {
			return comps.toArray(rep[i]);
		}
	}

	/** The DISTINCT per-product dim vectors over {@code allocs} (balance-first order
	 *  preserved; first representative kept). Collapses base symmetry + structural
	 *  degeneracy exactly — two allocations with the same vector are interchangeable
	 *  for any completion — and precomputes the vectors for the hot loop. Dedup is an
	 *  open-addressing table of class indices over the flat byte vectors (equality is
	 *  byte-wise, so the class set is exactly the one the former String-keyed set
	 *  produced). */
	static AxisClasses uniqueAxis(Compositions allocs, int[][] supA, int[][] supB) {
		int r = supA.length;
		int count = allocs.size();
		AxisClasses out = new AxisClasses(r, allocs, Math.min(count, 1024));
		int[] table = new int[tableSizeFor(out.rep.length)];
		java.util.Arrays.fill(table, -1);
		int mask = table.length - 1;
		byte[] scratch = new byte[r];
		int[] alloc = new int[allocs.parts()];
		for (int i = 0; i < count; i++) {
			allocs.copyInto(i, alloc);
			for (int k = 0; k < r; k++) {
				scratch[k] = (byte) Math.min(maxIndexed(alloc, supA[k]), maxIndexed(alloc, supB[k]));
			}
			int h = mix(java.util.Arrays.hashCode(scratch));
			int slot = h & mask;
			boolean found = false;
			for (int idx; (idx = table[slot]) >= 0; slot = (slot + 1) & mask) {
				if (out.hash[idx] == h && java.util.Arrays.equals(
						out.dims, idx * r, idx * r + r, scratch, 0, r)) {
					found = true;
					break;
				}
			}
			if (found) continue;
			int idx = out.size;
			if (idx == out.rep.length) {
				int cap = Math.min(count, Math.max(idx + 1, idx * 2));
				out.dims = java.util.Arrays.copyOf(out.dims, Math.multiplyExact(cap, Math.max(1, r)));
				out.rep = java.util.Arrays.copyOf(out.rep, cap);
				out.hash = java.util.Arrays.copyOf(out.hash, cap);
			}
			System.arraycopy(scratch, 0, out.dims, idx * r, r);
			out.rep[idx] = i;
			out.hash[idx] = h;
			out.size++;
			table[slot] = idx;
			if (out.size * 2 > table.length) {
				table = new int[table.length * 2];
				java.util.Arrays.fill(table, -1);
				mask = table.length - 1;
				for (int j = 0; j < out.size; j++) {
					int sl = out.hash[j] & mask;
					while (table[sl] >= 0) sl = (sl + 1) & mask;
					table[sl] = j;
				}
			}
		}
		return out;
	}

	private static int tableSizeFor(int n) {
		int t = Integer.highestOneBit(Math.max(2, n) * 2 - 1) << 1;
		return Math.max(16, t);
	}

	private static int mix(int h) {
		h *= 0x9E3779B9;
		return h ^ (h >>> 16);
	}

	// ── Shared compositions ────────────────────────────────────────────────────────────

	/**
	 * All compositions of {@code total} into {@code parts} positive parts, sorted
	 * balance-first (stable on lex order, exactly as {@link #compositions} +
	 * {@code List.sort(imbalanceKey)} produce), stored flat as unsigned bytes. Immutable
	 * once built, so one instance is shared by every call and thread.
	 */
	static final class Compositions {
		private final int parts;
		private final byte[] flat;

		private Compositions(int parts, byte[] flat) {
			this.parts = parts;
			this.flat = flat;
		}

		int parts() {
			return parts;
		}

		int size() {
			return parts == 0 ? 0 : flat.length / parts;
		}

		int get(int i, int j) {
			return flat[i * parts + j] & 0xFF;
		}

		void copyInto(int i, int[] out) {
			int off = i * parts;
			for (int j = 0; j < parts; j++) out[j] = flat[off + j] & 0xFF;
		}

		int[] toArray(int i) {
			int[] out = new int[parts];
			copyInto(i, out);
			return out;
		}

		long bytes() {
			return flat.length;
		}
	}

	/** Max total storable as an unsigned byte part. */
	static final int MAX_COMPOSITION_TOTAL = 255;

	/** Byte budget of the shared composition cache (largest sweep entry, C(31,6)·7 ≈ 5 MB). */
	static final long COMPOSITIONS_CACHE_BYTES = 256L << 20;

	private static final com.google.common.cache.LoadingCache<Long, Compositions> COMPOSITIONS_CACHE =
			com.google.common.cache.CacheBuilder.newBuilder()
					.maximumWeight(COMPOSITIONS_CACHE_BYTES)
					.weigher((Long k, Compositions v) -> (int) Math.min(Integer.MAX_VALUE, v.bytes()))
					.build(com.google.common.cache.CacheLoader.from(
							(Long k) -> buildSortedCompositions((int) (k >>> 32), (int) (long) k)));

	/** The shared, balance-first-sorted compositions of {@code total} into {@code parts}. */
	static Compositions sortedCompositions(int total, int parts) {
		if (total > MAX_COMPOSITION_TOTAL) {
			throw new IllegalArgumentException("Axis total " + total + " > " + MAX_COMPOSITION_TOTAL
					+ ": allocations are stored as unsigned bytes");
		}
		return COMPOSITIONS_CACHE.getUnchecked(((long) total << 32) | (parts & 0xFFFFFFFFL));
	}

	private static Compositions buildSortedCompositions(int total, int parts) {
		List<int[]> list = compositions(total, parts);
		list.sort(java.util.Comparator.comparingLong(AllocationOptimizer::imbalanceKey));
		byte[] flat = new byte[Math.multiplyExact(list.size(), parts)];
		int off = 0;
		for (int[] a : list) {
			for (int v : a) flat[off++] = (byte) v;
		}
		return new Compositions(parts, flat);
	}

	// ── Memory gate ────────────────────────────────────────────────────────────────────

	private static final long GATE_UNIT_BYTES = 1L << 20;

	/** Gate capacity, in MiB: 40% of the max heap. Calls whose transient estimate exceeds
	 *  it still run, alone (their request is clamped to the whole gate). */
	static final int GATE_PERMITS = (int) Math.max(1,
			Math.min(Integer.MAX_VALUE, Runtime.getRuntime().maxMemory() / 5 * 2 / GATE_UNIT_BYTES));

	/** Fair, so one large call is not starved by a stream of small ones. Bounds the
	 *  axis-class tables live at once across ALL callers (sweep threads × the per-base
	 *  parallel stream on the common pool), whatever the thread count. */
	static final java.util.concurrent.Semaphore GATE = new java.util.concurrent.Semaphore(GATE_PERMITS, true);

	/** Upper estimate of the axis-class tables one call builds: per allocation, an
	 *  {@code r}-byte vector, a representative index, a hash and two table slots. */
	static long estimateTransientBytes(Compositions a, Compositions b, Compositions c, int r) {
		long perClass = (long) r + 4 + 4 + 8;
		return ((long) a.size() + b.size() + c.size()) * perClass;
	}

	static int gatePermits(long bytes) {
		long p = bytes / GATE_UNIT_BYTES + (bytes % GATE_UNIT_BYTES != 0 ? 1 : 0); // no overflow
		return (int) Math.max(1, Math.min(GATE_PERMITS, p));
	}

	private static int maxIndexed(int[] alloc, int[] indices) {
		int max = 0;
		for (int i : indices) if (alloc[i] > max) max = alloc[i];
		return max;
	}

	private static long cost(SchemeSupports sup, SotaResolver sota, int[] aA, int[] aB, int[] aC) {
		int[][] shapes = AnalyticalMaskSearch.shapesAt(sup, aA, aB, aC);
		long tot = 0;
		for (int[] s : shapes) tot += sota.getRank(s[0], s[1], s[2]);
		return tot;
	}

	/** Round-robin split of {@code total} into {@code parts} positive, as-equal-
	 *  as-possible blocks (the first {@code total mod parts} get the extra +1). */
	static int[] balanced(int total, int parts) {
		int[] a = new int[parts];
		int base = total / parts, rem = total % parts;
		for (int i = 0; i < parts; i++) a[i] = base + (i < rem ? 1 : 0);
		return a;
	}

	/** Imbalance proxy: Σ aᵢ². For a fixed sum this is minimised exactly at the
	 *  balanced split and grows monotonically with imbalance — so sorting
	 *  compositions ascending by this key is "balance-first". */
	static long imbalanceKey(int[] a) {
		long s = 0;
		for (int v : a) s += (long) v * v;
		return s;
	}

	/** All compositions of {@code total} into exactly {@code parts} positive
	 *  integers (ordered, so (1,4) ≠ (4,1)). Count = C(total-1, parts-1). */
	static List<int[]> compositions(int total, int parts) {
		List<int[]> out = new ArrayList<>();
		compose(total, parts, new int[parts], 0, out);
		return out;
	}

	private static void compose(int remaining, int partsLeft, int[] cur, int idx, List<int[]> out) {
		if (partsLeft == 1) {
			if (remaining >= 1) { cur[idx] = remaining; out.add(cur.clone()); }
			return;
		}
		for (int v = 1; v <= remaining - (partsLeft - 1); v++) {
			cur[idx] = v;
			compose(remaining - v, partsLeft - 1, cur, idx + 1, out);
		}
	}
}
