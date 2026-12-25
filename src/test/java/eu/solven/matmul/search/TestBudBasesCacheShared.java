package eu.solven.matmul.search;

import static org.assertj.core.api.Assertions.assertThat;
import static org.assertj.core.api.Assertions.assertThatThrownBy;

import java.util.ArrayList;
import java.util.List;
import java.util.concurrent.Callable;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.recombination.BlockSplitSearch;

/**
 * Guards the 2026-12-22 heap fix: the bud-base cache used to be per {@link RecursiveMaterialiser}
 * instance and unbounded, and the sweep builds one materialiser per thread — the OOM heap dump
 * (8 threads, -Xmx20g) held 10,655 BudBase copies. It must be ONE weight-bounded cache shared by
 * every materialiser over the same lookup, loading each shape once even under contention.
 */
public class TestBudBasesCacheShared {

	private static RecursiveMaterialiser materialiser(FieldAwareLookup lookup) {
		List<BlockSplitSearch.NamedBase> pool = BlockSplitSearch.defaultPool();
		return new RecursiveMaterialiser(lookup, pool, (a, b, c) -> lookup.findRank(a, b, c), null, false, true);
	}

	/** A small shape with at least one bud-bearing scheme on disk. */
	private static int[] budShape(RecursiveMaterialiser mat) {
		for (int[] s : new int[][] { { 2, 2, 3 }, { 2, 3, 3 }, { 3, 3, 3 }, { 2, 3, 4 }, { 3, 3, 4 }, { 3, 4, 4 },
				{ 4, 4, 4 }, { 3, 4, 5 }, { 4, 4, 5 } }) {
			if (!mat.budBasesAt(s[0], s[1], s[2]).isEmpty()) return s;
		}
		throw new AssertionError("no bud-bearing base found on small shapes - catalog submodule missing?");
	}

	@Test
	public void bud_bases_are_shared_across_materialisers_and_threads() throws Exception {
		FieldAwareLookup lookup = new FieldAwareLookup("Q");
		RecursiveMaterialiser m1 = materialiser(lookup);
		RecursiveMaterialiser m2 = materialiser(lookup);
		int[] s = budShape(m1);
		List<RecursiveMaterialiser.BudBase> fromM1 = m1.budBasesAt(s[0], s[1], s[2]);
		assertThat(m2.budBasesAt(s[0], s[1], s[2])).as("second materialiser reuses the decoded bases")
				.isSameAs(fromM1);
		assertThatThrownBy(() -> fromM1.add(fromM1.get(0))).as("shared list is immutable")
				.isInstanceOf(UnsupportedOperationException.class);

		// Concurrent first loads of a fresh key from 4 materialisers (one per sweep thread)
		// resolve to ONE instance.
		RecursiveMaterialiser.BUD_BASES_CACHE.invalidateAll();
		ExecutorService exec = Executors.newFixedThreadPool(4);
		try {
			List<Callable<List<RecursiveMaterialiser.BudBase>>> calls = new ArrayList<>();
			for (int t = 0; t < 4; t++) {
				RecursiveMaterialiser mt = materialiser(lookup);
				calls.add(() -> mt.budBasesAt(s[0], s[1], s[2]));
			}
			List<Future<List<RecursiveMaterialiser.BudBase>>> fs = exec.invokeAll(calls);
			List<RecursiveMaterialiser.BudBase> first = fs.get(0).get();
			assertThat(first).isNotEmpty();
			for (Future<List<RecursiveMaterialiser.BudBase>> f : fs) assertThat(f.get()).isSameAs(first);
			// Same content as the pre-invalidation load (results unchanged by sharing).
			assertThat(first).hasSameSizeAs(fromM1);
			for (int i = 0; i < first.size(); i++) {
				assertThat(first.get(i).path()).isEqualTo(fromM1.get(i).path());
				assertThat(first.get(i).perm()).isEqualTo(fromM1.get(i).perm());
				assertThat(first.get(i).alg().r).isEqualTo(fromM1.get(i).alg().r);
			}
		} finally {
			exec.shutdownNow();
		}
	}

	@Test
	public void cache_is_keyed_by_lookup_and_weight_bounded() {
		FieldAwareLookup l1 = new FieldAwareLookup("Q");
		FieldAwareLookup l2 = new FieldAwareLookup("Q");
		RecursiveMaterialiser m1 = materialiser(l1);
		int[] s = budShape(m1);
		List<RecursiveMaterialiser.BudBase> a = m1.budBasesAt(s[0], s[1], s[2]);
		List<RecursiveMaterialiser.BudBase> b = materialiser(l2).budBasesAt(s[0], s[1], s[2]);
		assertThat(b).as("distinct lookups are distinct catalog views").isNotSameAs(a);

		assertThat(RecursiveMaterialiser.BUD_BASES_CACHE_BYTES).isLessThan(Runtime.getRuntime().maxMemory());
		assertThat(RecursiveMaterialiser.budBasesWeight(List.of())).isPositive();
		assertThat(RecursiveMaterialiser.budBasesWeight(a)).isGreaterThan(RecursiveMaterialiser.budBasesWeight(List.of()));
	}
}
