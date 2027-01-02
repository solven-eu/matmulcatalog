package eu.solven.matmul;

import static org.assertj.core.api.Assertions.assertThat;

import java.math.BigInteger;

import org.junit.jupiter.api.Test;

/**
 * {@link Rational}'s constructor reduces in longs and {@link Rational#toString} prints longs when both parts fit
 * (2027-01-02, a sweep's hottest paths): same normal form and same text as the BigInteger route, around the long
 * boundary too.
 */
class TestRationalLongFastPath {

	private static Rational viaBig(BigInteger num, BigInteger den) {
		if (den.signum() < 0) {
			num = num.negate();
			den = den.negate();
		}
		BigInteger g = num.gcd(den);
		if (g.signum() != 0 && !g.equals(BigInteger.ONE)) {
			num = num.divide(g);
			den = den.divide(g);
		}
		if (num.signum() == 0) den = BigInteger.ONE;
		return new Rational(num, den);
	}

	@Test
	void reduces_and_prints_like_the_bigint_route() {
		long[][] cases = { { 6, -4 }, { -6, 4 }, { 0, -7 }, { 0, 5 }, { 12, 3 }, { 7, 1 }, { -1, 1 },
				{ 1L << 61, 3L << 59 }, { (1L << 62) - 1, (1L << 62) - 3 }, { Long.MAX_VALUE, 2 }, { Long.MIN_VALUE, 4 },
				{ Long.MIN_VALUE, -8 }, { 3, Long.MAX_VALUE } };
		for (long[] c : cases) {
			BigInteger n = BigInteger.valueOf(c[0]), d = BigInteger.valueOf(c[1]);
			Rational q = new Rational(n, d);
			Rational ref = viaBig(n, d);
			assertThat(q.num()).as("num of %s/%s", c[0], c[1]).isEqualTo(ref.num());
			assertThat(q.den()).as("den of %s/%s", c[0], c[1]).isEqualTo(ref.den());
			String text = ref.den().equals(BigInteger.ONE) ? ref.num().toString() : ref.num() + "/" + ref.den();
			assertThat(q.toString()).isEqualTo(text);
		}
	}

	@Test
	void beyond_a_long_still_exact() {
		BigInteger big = BigInteger.ONE.shiftLeft(100);
		Rational q = new Rational(big.multiply(BigInteger.valueOf(6)), big.multiply(BigInteger.valueOf(-4)));
		assertThat(q).isEqualTo(Rational.of(-3, 2));
		assertThat(new Rational(big, BigInteger.valueOf(3)).toString()).isEqualTo(big + "/3");
	}
}
