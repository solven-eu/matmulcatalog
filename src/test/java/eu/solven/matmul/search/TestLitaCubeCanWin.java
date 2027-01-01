package eu.solven.matmul.search;

import static org.assertj.core.api.Assertions.assertThat;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.papers.khoruzhii2026.LitaTrilinearAggregation;

/**
 * The engine builds the LITA cube only when its closed-form rank can win. Building it unconditionally ran
 * {@code ⟨64,64,64⟩} out of an 8 GB heap although ⟨2,2,2⟩ ⊗ ⟨32,32,32⟩ (7 · 14180 = 99260) already beats its
 * 103367 (2027-01-01, coverage to 64).
 */
public class TestLitaCubeCanWin {

	@Test
	public void lita_is_skipped_when_a_better_rank_is_already_known() {
		assertThat(LitaTrilinearAggregation.cubicRank(64)).isEqualTo(103_367L);
		assertThat(RecursiveMaterialiser.litaCubeCanWin(64, 99_260L)).isFalse();
		// Tie: a LITA cube must beat strictly (the Kronecker product is cheaper to replay).
		assertThat(RecursiveMaterialiser.litaCubeCanWin(64, 103_367L)).isFalse();
	}

	@Test
	public void lita_is_tried_when_it_can_win_or_nothing_is_known() {
		assertThat(RecursiveMaterialiser.litaCubeCanWin(33, Long.MAX_VALUE)).isTrue();
		assertThat(RecursiveMaterialiser.litaCubeCanWin(40, 27_888L)).isTrue();
		assertThat(RecursiveMaterialiser.litaCubeCanWin(LitaTrilinearAggregation.MIN_N - 1, Long.MAX_VALUE)).isFalse();
	}
}
