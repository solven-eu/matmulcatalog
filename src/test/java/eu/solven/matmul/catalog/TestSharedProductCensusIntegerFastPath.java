package eu.solven.matmul.catalog;

import static org.assertj.core.api.Assertions.assertThat;

import java.util.Random;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.DenseFactorMatrix;
import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.SparseFactorMatrix;

/**
 * The census's int fast path (2027-01) must group columns exactly as the general Rational path: the
 * write-time metrics ({@code shared_savings}) are stamped from it, so a divergence would silently restamp
 * every integer scheme. The dense factors force the general path on the same coefficients.
 */
class TestSharedProductCensusIntegerFastPath {

	@Test
	void integer_fast_path_gives_the_general_path_census() {
		for (long seed = 0; seed < 100; seed++) {
			Random rnd = new Random(seed);
			int n = 2 + rnd.nextInt(2), m = 2 + rnd.nextInt(2), p = 2 + rnd.nextInt(2), r = 4 + rnd.nextInt(12);
			double[][] u = factor(rnd, n * m, r), v = factor(rnd, m * p, r), w = factor(rnd, n * p, r);
			NonCubicBilinearAlgorithm sparse = NonCubicBilinearAlgorithm.fromFactors(n, m, p,
					SparseFactorMatrix.fromDense(u), SparseFactorMatrix.fromDense(v), SparseFactorMatrix.fromDense(w));
			NonCubicBilinearAlgorithm dense = NonCubicBilinearAlgorithm.fromFactors(n, m, p,
					new DenseFactorMatrix(u), new DenseFactorMatrix(v), new DenseFactorMatrix(w));
			assertThat(SharedProductCensus.of(sparse)).as("seed %s", seed)
					.usingRecursiveComparison().isEqualTo(SharedProductCensus.of(dense));
		}
	}

	/** Few distinct columns (so groups and pairs exist), leads in {±1, ±2, 3}. */
	private static double[][] factor(Random rnd, int rows, int cols) {
		double[][] base = new double[rows][4];
		for (int i = 0; i < rows; i++) for (int j = 0; j < 4; j++) base[i][j] = rnd.nextInt(3) == 0 ? rnd.nextInt(5) - 2 : 0;
		int[] scale = { 1, -1, 2, -2, 3 };
		double[][] f = new double[rows][cols];
		for (int c = 0; c < cols; c++) {
			int src = rnd.nextInt(4), k = scale[rnd.nextInt(scale.length)];
			for (int i = 0; i < rows; i++) f[i][c] = base[i][src] * k;
		}
		return f;
	}
}
