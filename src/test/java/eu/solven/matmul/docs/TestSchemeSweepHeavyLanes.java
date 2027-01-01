package eu.solven.matmul.docs;

import static org.assertj.core.api.Assertions.assertThat;

import org.junit.jupiter.api.AfterEach;
import org.junit.jupiter.api.Test;

/**
 * The materialize sweep runs heavy shapes on a lane sized by memory, not by {@code --threads}: three
 * heavy 33..40 shapes at once ran an 8 GB heap out of memory (261 shapes lost in the 2027-01-01 pilot).
 */
class TestSchemeSweepHeavyLanes {
	@AfterEach
	void reset() {
		SchemeSweep.HEAVY_LANES = null;
	}

	@Test
	void one_heavy_lane_per_8_gb_never_zero_never_above_threads() {
		long gb = 1L << 30;
		assertThat(SchemeSweep.heavyLanes(3, 4 * gb)).isEqualTo(1);
		assertThat(SchemeSweep.heavyLanes(3, 8 * gb)).isEqualTo(1);
		assertThat(SchemeSweep.heavyLanes(4, 10 * gb)).isEqualTo(1);
		assertThat(SchemeSweep.heavyLanes(4, 17 * gb)).isEqualTo(2);
		assertThat(SchemeSweep.heavyLanes(2, 64 * gb)).isEqualTo(2);
	}

	@Test
	void explicit_lanes_win_but_stay_within_threads() {
		SchemeSweep.HEAVY_LANES = 3;
		assertThat(SchemeSweep.heavyLanes(2, 1L << 30)).isEqualTo(2);
		SchemeSweep.HEAVY_LANES = 0;
		assertThat(SchemeSweep.heavyLanes(4, 1L << 30)).isEqualTo(1);
	}
}
