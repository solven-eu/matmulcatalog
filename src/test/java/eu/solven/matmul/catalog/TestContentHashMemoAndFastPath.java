package eu.solven.matmul.catalog;

import static org.assertj.core.api.Assertions.assertThat;

import java.util.Random;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.Rational;
import eu.solven.matmul.SparseFactorMatrix;

/**
 * Guards the 2027-01 speed-ups of {@link SchemeIO#contentHash}: the per-instance memo and the
 * int fast path must give, byte for byte, the hash of the legacy double path (the hash names files and
 * pins lineage refs: a silent change would orphan every ref).
 */
class TestContentHashMemoAndFastPath {

	private static double[][] randomFactor(Random rnd, int rows, int cols, boolean withFractions) {
		double[][] f = new double[rows][cols];
		for (int i = 0; i < rows; i++) {
			for (int j = 0; j < cols; j++) {
				int pick = rnd.nextInt(10);
				if (pick < 6) continue;
				int v = pick == 9 ? rnd.nextInt(2001) - 1000 : rnd.nextInt(5) - 2; // some |v| > 128 too
				f[i][j] = withFractions && pick == 8 ? v / 4.0 : v;
			}
		}
		return f;
	}

	private static NonCubicBilinearAlgorithm random(long seed, boolean withFractions) {
		Random rnd = new Random(seed);
		int n = 2 + rnd.nextInt(3), m = 2 + rnd.nextInt(3), p = 2 + rnd.nextInt(3), r = 3 + rnd.nextInt(20);
		return NonCubicBilinearAlgorithm.fromFactors(n, m, p,
				SparseFactorMatrix.fromDense(randomFactor(rnd, n * m, r, withFractions)),
				SparseFactorMatrix.fromDense(randomFactor(rnd, m * p, r, withFractions)),
				SparseFactorMatrix.fromDense(randomFactor(rnd, n * p, r, withFractions)));
	}

	@Test
	void integer_fast_path_matches_the_legacy_hash() {
		for (long seed = 0; seed < 200; seed++) {
			NonCubicBilinearAlgorithm a = random(seed, false);
			assertThat(SchemeIO.contentHash(a)).as("seed %s", seed).isEqualTo(SchemeIO.legacyDoubleContentHash(a));
		}
	}

	@Test
	void fractional_schemes_still_match_the_legacy_hash() {
		for (long seed = 0; seed < 200; seed++) {
			NonCubicBilinearAlgorithm a = random(seed, true);
			assertThat(SchemeIO.contentHash(a)).as("seed %s", seed).isEqualTo(SchemeIO.legacyDoubleContentHash(a));
		}
	}

	@Test
	void hash_is_memoised_per_instance_and_equal_across_instances() {
		NonCubicBilinearAlgorithm a = random(7, true);
		String first = SchemeIO.contentHash(a);
		assertThat(SchemeIO.contentHash(a)).isSameAs(first);
		NonCubicBilinearAlgorithm twin = random(7, true);
		assertThat(SchemeIO.contentHash(twin)).isEqualTo(first);
	}

	@Test
	void shared_small_rationals_equal_fresh_ones() {
		for (long v = -300; v <= 300; v++) {
			assertThat(Rational.ofInt(v)).isEqualTo(Rational.of(v));
		}
	}
}
