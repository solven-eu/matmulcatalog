package eu.solven.matmul;

import static org.assertj.core.api.Assertions.assertThat;

import java.math.BigDecimal;
import java.math.BigInteger;
import java.util.Random;

import org.junit.jupiter.api.Test;

/**
 * The double view of an exact rational must be rounded ONCE, to the nearest double. Until 2027-01-01
 * {@link SparseFactorMatrix} computed {@code (double) num / (double) den} for its long-scaled storage, which rounds
 * each operand first when it exceeds 2^53: a value one double identifies came back as its neighbour, re-read as
 * another fraction by {@link Rational#ofDouble}, and Orly's rational pins changed content hash through a double view
 * ({@code TestContentHashExact.replayed_stubs_round_trip_through_double_views}, red on master).
 */
public class TestRationalDoubleRounding {

	/** Coprime fractions whose double-rounded quotient is one ulp off (found by search; expected = Python's a/b). */
	private static final long[][] CASES = { { 162314704272370369L, 173235299512386992L },
			{ 154091423806950683L, 1377581609590043740L }, { 98704128832260886L, 113922332308947997L } };
	private static final double[] EXPECTED = { 0.9369609122923832, 0.11185647567755129, 0.8664159768480109 };

	@Test
	public void sparse_dense_view_of_a_long_scaled_value_is_correctly_rounded() {
		for (int c = 0; c < CASES.length; c++) {
			Rational q = Rational.of(CASES[c][0], CASES[c][1]);
			SparseFactorMatrix m = SparseFactorMatrix.fromExactColumns(1, new int[][] { { 0 } },
					new Rational[][] { { q } });
			assertThat((double) CASES[c][0] / (double) CASES[c][1]).as("the old formula misrounds case %d", c)
					.isNotEqualTo(EXPECTED[c]);
			assertThat(m.toDense()[0][0]).as("case %d", c).isEqualTo(EXPECTED[c]);
			assertThat(q.doubleValue()).as("case %d", c).isEqualTo(EXPECTED[c]);
		}
	}

	@Test
	public void correctly_rounded_is_the_nearest_double_on_random_big_fractions() {
		Random rnd = new Random(2027);
		for (int t = 0; t < 2_000; t++) {
			BigInteger b = new BigInteger(60 + rnd.nextInt(300), rnd).add(BigInteger.ONE);
			BigInteger a = new BigInteger(1 + rnd.nextInt(360), rnd).multiply(rnd.nextBoolean() ? BigInteger.ONE
					: BigInteger.ONE.negate());
			double d = Rational.correctlyRounded(a, b);
			if (a.signum() == 0) {
				assertThat(d).isZero();
				continue;
			}
			// |a/b - d| ≤ |a/b - neighbour| for both neighbours, compared exactly: |a - d·b| vs |a - d'·b|.
			BigDecimal ad = new BigDecimal(a), bd = new BigDecimal(b);
			BigDecimal err = ad.subtract(new BigDecimal(d).multiply(bd)).abs();
			for (double nb : new double[] { Math.nextUp(d), Math.nextDown(d) }) {
				BigDecimal other = ad.subtract(new BigDecimal(nb).multiply(bd)).abs();
				assertThat(err.compareTo(other)).as("%s/%s -> %s vs %s", a, b, d, nb).isLessThanOrEqualTo(0);
			}
		}
	}

	@Test
	public void exactly_representable_values_are_unchanged() {
		assertThat(Rational.of(3, 8).doubleValue()).isEqualTo(0.375);
		assertThat(Rational.of(-1, 3).doubleValue()).isEqualTo(-1.0 / 3);
		assertThat(Rational.of(7, 1).doubleValue()).isEqualTo(7.0);
		assertThat(Rational.correctlyRounded(BigInteger.ONE, BigInteger.TWO.pow(1000))).isEqualTo(Math.scalb(1.0, -1000));
	}
}
