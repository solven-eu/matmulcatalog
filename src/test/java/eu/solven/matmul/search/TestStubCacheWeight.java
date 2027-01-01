package eu.solven.matmul.search;

import static org.assertj.core.api.Assertions.assertThat;

import java.math.BigInteger;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.Rational;
import eu.solven.matmul.SparseFactorMatrix;
import eu.solven.matmul.catalog.CompactScheme;

/**
 * The replayer's stub cache must be bounded by what its entries really retain. Until 2027-01-01 it was weighed in
 * dense cells ({@code r·(nm+mp+np)}, assumed 8 bytes each) while a sparse exact rational scheme costs a
 * {@code BigInteger} per non-zero: dense-ish rational replays (the dim-30+ serendipitous stubs standing on He /
 * Sidebottom pins) made the cache hold several times its budget, and whole-catalog drivers filled 4 GB and 6 GB
 * heaps alike after ~1,600 files. Silent until the OOM: the fix is the weight, so the weight is what is guarded.
 */
public class TestStubCacheWeight {

	/** ⟨2,2,2⟩ rank 8, every factor entry a distinct ~200-bit rational (no shared long denominator). */
	private static NonCubicBilinearAlgorithm denseRational() {
		BigInteger big = BigInteger.TWO.pow(200);
		int r = 8;
		SparseFactorMatrix[] f = new SparseFactorMatrix[3];
		int salt = 0;
		for (int k = 0; k < 3; k++) {
			int[][] rows = new int[r][4];
			Rational[][] vals = new Rational[r][4];
			for (int c = 0; c < r; c++) {
				for (int i = 0; i < 4; i++) {
					rows[c][i] = i;
					vals[c][i] = new Rational(big.add(BigInteger.valueOf(++salt)), big.nextProbablePrime().add(BigInteger.valueOf(2L * salt)));
				}
			}
			f[k] = SparseFactorMatrix.fromExactColumns(4, rows, vals);
		}
		return NonCubicBilinearAlgorithm.fromFactors(2, 2, 2, f[0], f[1], f[2]);
	}

	@Test
	void a_rational_replay_weighs_its_bytes_not_its_dense_cells() {
		NonCubicBilinearAlgorithm a = denseRational();
		long cells = (long) a.r * (a.n * a.m + a.m * a.p + a.n * a.p);
		assertThat(CompactScheme.approxBytes(a)).as("BigInteger storage costs more than 8 bytes a cell")
				.isGreaterThan(8 * cells);
		assertThat((long) LineageReplayer.weighBytes(null, a)).isEqualTo(CompactScheme.approxBytes(a))
				.isGreaterThan(cells);
	}

	@Test
	void the_budget_is_a_byte_budget_of_an_eighth_of_the_heap() {
		assertThat(LineageReplayer.STUB_CACHE_BYTE_BUDGET)
				.isEqualTo(Math.max(64L << 20, Runtime.getRuntime().maxMemory() / 8));
	}
}
