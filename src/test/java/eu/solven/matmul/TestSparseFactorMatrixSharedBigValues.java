package eu.solven.matmul;

import static org.assertj.core.api.Assertions.assertThat;

import java.math.BigInteger;

import org.junit.jupiter.api.Test;

/**
 * A big-layout factor (a denominator beyond a long) holds one numerator per non-zero but few distinct values;
 * equal values now share one BigInteger. Unshared, a 33..40 Q sweep held 9.6 GB of them and ran out of memory
 * on every heavy shape (2027-01-01). The values must read back exactly.
 */
class TestSparseFactorMatrixSharedBigValues {

	@Test
	void equal_big_numerators_are_shared_and_read_back_exactly() {
		BigInteger den = BigInteger.valueOf(3).pow(45); // beyond a long: big layout
		int rows = 50, cols = 40;
		int[][] colRows = new int[cols][];
		Rational[][] colVals = new Rational[cols][];
		for (int c = 0; c < cols; c++) {
			colRows[c] = new int[rows];
			colVals[c] = new Rational[rows];
			for (int r = 0; r < rows; r++) {
				colRows[c][r] = r;
				colVals[c][r] = new Rational(BigInteger.valueOf(1 + (r + c) % 3), den); // 3 distinct values
			}
		}
		SparseFactorMatrix s = SparseFactorMatrix.fromExactColumns(rows, colRows, colVals);
		assertThat(s.isBig()).isTrue();
		java.util.Set<Rational> seen = new java.util.HashSet<>();
		for (int c = 0; c < cols; c++) {
			final int col = c;
			s.forEachExactInColumn(c, (row, q) -> {
				assertThat(q).isEqualTo(colVals[col][row]);
				seen.add(q);
			});
		}
		assertThat(seen).hasSize(3);
		// 2,000 non-zeros: references + 3 distinct BigIntegers, not 2,000 of them.
		assertThat(s.estimatedBytes()).isLessThan(4L * rows * cols + 8L * rows * cols + 4L * (cols + 1) + 48 + 3 * 200);
	}
}
