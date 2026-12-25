package eu.solven.matmul.recombination;

import static org.assertj.core.api.Assertions.assertThat;
import static org.junit.jupiter.api.Assertions.assertTimeoutPreemptively;

import java.time.Duration;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Set;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.recombination.AnalyticalMaskSearch.SchemeSupports;
import eu.solven.matmul.recombination.Recombination.SotaResolver;
import eu.solven.matmul.search.SearchBudget;

/**
 * Guards the 2026-12-22 heap fix of {@link AllocationOptimizer} (a sweep OOM'd at -Xmx20g with
 * ~7 GB of per-call axis-class structures live at once): compositions are shared read-only, the
 * per-axis dedup is a compact byte table instead of {@code HashSet<String>}, and concurrent calls
 * are bounded by a re-entrant memory gate. The search must visit and return exactly what the
 * former representation did.
 */
public class TestAllocationOptimizerHeap {

	/** Small root-pool bases (real supports, incl. Strassen-class) plus a naive grid. */
	private static List<SchemeSupports> bases() {
		List<SchemeSupports> out = new ArrayList<>();
		for (BlockSplitSearch.NamedBase nb : BlockSplitSearch.rootPool()) {
			NonCubicBilinearAlgorithm b = nb.base();
			if (b.n * b.m * b.p <= 32) out.add(SchemeSupports.extract(b));
		}
		out.add(SchemeSupports.extract(NonCubicBilinearAlgorithm.naive(2, 3, 4)));
		return out;
	}

	@Test
	public void shared_compositions_match_sorted_legacy_lists_and_are_reused() {
		for (int[] tp : new int[][] { { 1, 1 }, { 5, 1 }, { 9, 2 }, { 13, 3 }, { 17, 4 }, { 21, 5 } }) {
			List<int[]> legacy = AllocationOptimizer.compositions(tp[0], tp[1]);
			legacy.sort(java.util.Comparator.comparingLong(AllocationOptimizer::imbalanceKey));
			AllocationOptimizer.Compositions shared = AllocationOptimizer.sortedCompositions(tp[0], tp[1]);
			assertThat(shared.size()).isEqualTo(legacy.size());
			for (int i = 0; i < legacy.size(); i++) {
				assertThat(shared.toArray(i)).as("composition %d of %s", i, Arrays.toString(tp))
						.isEqualTo(legacy.get(i));
			}
			assertThat(AllocationOptimizer.sortedCompositions(tp[0], tp[1]))
					.as("one shared instance per (total, parts)").isSameAs(shared);
		}
	}

	@Test
	public void compact_dedup_gives_the_string_keyed_axis_classes() {
		for (SchemeSupports sup : bases()) {
			for (int total : new int[] { 7, 12, 17 }) {
				int[][] supA0 = sup.uRowSupport, supB0 = sup.wRowSupport;
				int[][] supA1 = sup.uColSupport, supB1 = sup.vRowSupport;
				int[][] supA2 = sup.vColSupport, supB2 = sup.wColSupport;
				int[] parts = { sup.n, sup.m, sup.p };
				int[][][] supAs = { supA0, supA1, supA2 }, supBs = { supB0, supB1, supB2 };
				for (int ax = 0; ax < 3; ax++) {
					if (parts[ax] > total) continue;
					AllocationOptimizer.Compositions comps = AllocationOptimizer.sortedCompositions(total, parts[ax]);
					// Former implementation: List<int[]> + HashSet<String>(Arrays.toString(dim)).
					List<int[]> legacyDims = new ArrayList<>();
					List<int[]> legacyReps = new ArrayList<>();
					Set<String> seen = new HashSet<>();
					for (int i = 0; i < comps.size(); i++) {
						int[] alloc = comps.toArray(i);
						int[] dim = new int[sup.r];
						for (int k = 0; k < sup.r; k++) {
							dim[k] = Math.min(max(alloc, supAs[ax][k]), max(alloc, supBs[ax][k]));
						}
						if (seen.add(Arrays.toString(dim))) {
							legacyDims.add(dim);
							legacyReps.add(alloc);
						}
					}
					AllocationOptimizer.AxisClasses classes =
							AllocationOptimizer.uniqueAxis(comps, supAs[ax], supBs[ax]);
					assertThat(classes.size()).isEqualTo(legacyDims.size());
					for (int c = 0; c < classes.size(); c++) {
						int[] dim = new int[sup.r];
						for (int k = 0; k < sup.r; k++) dim[k] = classes.dim(c, k);
						assertThat(dim).isEqualTo(legacyDims.get(c));
						assertThat(classes.alloc(c)).isEqualTo(legacyReps.get(c));
					}
				}
			}
		}
	}

	private static int max(int[] alloc, int[] idx) {
		int m = 0;
		for (int i : idx) m = Math.max(m, alloc[i]);
		return m;
	}

	private static SotaResolver naiveSota() {
		return (a, b, c) -> a * b * c;
	}

	@Test
	public void gate_permits_are_returned_and_clamped() {
		SchemeSupports sup = SchemeSupports.extract(NonCubicBilinearAlgorithm.naive(2, 2, 2));
		int before = AllocationOptimizer.GATE.availablePermits();
		AllocationOptimizer.optimize(sup, naiveSota(), 9, 10, 11, SearchBudget.EXACT, null);
		assertThat(AllocationOptimizer.GATE.availablePermits()).isEqualTo(before);
		assertThat(AllocationOptimizer.gatePermits(0)).isEqualTo(1);
		assertThat(AllocationOptimizer.gatePermits(Long.MAX_VALUE)).isEqualTo(AllocationOptimizer.GATE_PERMITS);
		assertThat((long) AllocationOptimizer.GATE_PERMITS << 20).isLessThan(Runtime.getRuntime().maxMemory());
		assertThat(AllocationOptimizer.insideGate()).isFalse();
	}

	/**
	 * A SotaResolver may recurse into the optimizer (RecursiveClosureSota → BlockSplitSearch).
	 * The nested call must not wait on the gate: here every remaining permit is drained before
	 * the nested call, which would then block forever if it tried to acquire.
	 */
	@Test
	public void nested_optimize_does_not_wait_on_the_gate() {
		SchemeSupports outer = SchemeSupports.extract(NonCubicBilinearAlgorithm.naive(2, 2, 2));
		SchemeSupports inner = SchemeSupports.extract(NonCubicBilinearAlgorithm.naive(1, 2, 2));
		long expectedInner = AllocationOptimizer.optimize(inner, naiveSota(), 4, 5, 6, SearchBudget.EXACT, null).rank();
		boolean[] nestedRan = { false };
		SotaResolver recursive = (a, b, c) -> {
			if (!nestedRan[0]) {
				nestedRan[0] = true;
				assertThat(AllocationOptimizer.insideGate()).isTrue();
				int drained = AllocationOptimizer.GATE.drainPermits();
				try {
					long r = AllocationOptimizer.optimize(inner, naiveSota(), 4, 5, 6, SearchBudget.EXACT, null).rank();
					assertThat(r).isEqualTo(expectedInner);
				} finally {
					AllocationOptimizer.GATE.release(drained);
				}
			}
			return a * b * c;
		};
		int before = AllocationOptimizer.GATE.availablePermits();
		assertTimeoutPreemptively(Duration.ofSeconds(30),
				() -> AllocationOptimizer.optimize(outer, recursive, 6, 6, 6, SearchBudget.EXACT, null));
		assertThat(nestedRan[0]).isTrue();
		assertThat(AllocationOptimizer.GATE.availablePermits()).isEqualTo(before);
	}

	/** The B&amp;B on the compact representation still returns the exhaustive optimum. */
	@Test
	public void optimum_matches_exhaustive_on_small_targets() {
		SotaResolver sota = (a, b, c) -> {
			// Naive minus a discount for all-odd sub-shapes, so unbalanced splits can win.
			long v = (long) a * b * c - ((a % 2 == 1 && b % 2 == 1 && c % 2 == 1) ? 1 : 0);
			return (int) v;
		};
		for (SchemeSupports sup : bases()) {
			int[] t = { 7, 8, 9 };
			if (sup.n > t[0] || sup.m > t[1] || sup.p > t[2]) continue;
			long brute = Long.MAX_VALUE;
			for (int[] a : AllocationOptimizer.compositions(t[0], sup.n)) {
				for (int[] b : AllocationOptimizer.compositions(t[1], sup.m)) {
					for (int[] c : AllocationOptimizer.compositions(t[2], sup.p)) {
						long tot = 0;
						for (int[] s : AnalyticalMaskSearch.shapesAt(sup, a, b, c)) tot += sota.getRank(s[0], s[1], s[2]);
						brute = Math.min(brute, tot);
					}
				}
			}
			assertThat(AllocationOptimizer.optimize(sup, sota, t[0], t[1], t[2], SearchBudget.EXACT, null).rank())
					.isEqualTo(brute);
		}
	}
}
