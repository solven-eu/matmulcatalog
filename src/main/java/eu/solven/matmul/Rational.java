package eu.solven.matmul;

import java.math.BigDecimal;
import java.math.BigInteger;

/**
 * An exact rational coefficient {@code num/den}, always in lowest terms with {@code den > 0}.
 *
 * <p>Scheme coefficients are exact rationals: integers for Z schemes, fractions for Q schemes.
 * They used to be stored as {@code double}, which is exact only for integers and dyadic fractions
 * (½, ¼, …) and silently rounds ⅓, or a 100-digit denominator (issue #73). This type is the
 * interchange value of the exact path; the factor matrices themselves store numerators over one
 * shared denominator ({@link SparseFactorMatrix}).</p>
 *
 * <p>The few numerical schemes (complex-field approximations) have no exact rational form: their
 * {@code double} coefficients are kept as their exact binary value ({@link #ofDouble}), and their
 * {@link #hashToken} reproduces the legacy {@code Double.toString} token, so their content hashes
 * do not move.</p>
 */
public record Rational(BigInteger num, BigInteger den) implements Comparable<Rational> {
	public static final Rational ZERO = new Rational(BigInteger.ZERO, BigInteger.ONE);
	public static final Rational ONE = new Rational(BigInteger.ONE, BigInteger.ONE);

	/** Tolerance under which a {@code double} is read as the nearest integer (legacy {@code INTEGER_TOL}). */
	static final double INTEGER_TOL = 1e-9;
	/** Largest denominator {@link #ofDouble} recovers from a rounded {@code double} (legacy cap). */
	public static final long RATIONALIZE_DEN_CAP = 1_000_000L;
	/** Relative tolerance of that recovery (legacy {@code RATIONALIZE_TOL}). */
	static final double RATIONALIZE_TOL = 1e-12;

	public Rational {
		if (den.signum() == 0) throw new ArithmeticException("zero denominator");
		if (den.signum() < 0) {
			num = num.negate();
			den = den.negate();
		}
		if (num.bitLength() < 63 && den.bitLength() < 63) {
			// Both fit a long: reduce in longs (same result as the BigInteger gcd below). Every coefficient a
			// sweep reads or multiplies is built here, and the BigInteger gcd was 29% of a 49..56 Q materialize
			// sweep's CPU (JFR, 2027-01-02).
			long a = num.longValue(), b = den.longValue();
			long g = gcdLong(Math.abs(a), b);
			if (g > 1L) {
				num = BigInteger.valueOf(a / g);
				den = BigInteger.valueOf(b / g);
			}
		} else {
			BigInteger g = num.gcd(den);
			if (!g.equals(BigInteger.ONE) && g.signum() != 0) {
				num = num.divide(g);
				den = den.divide(g);
			}
		}
		if (num.signum() == 0) den = BigInteger.ONE;
	}

	/** gcd of {@code a ≥ 0} and {@code b > 0} (binary-free Euclid; both below 2^62). */
	private static long gcdLong(long a, long b) {
		while (b != 0L) {
			long t = a % b;
			a = b;
			b = t;
		}
		return a;
	}

	public static Rational of(long num, long den) {
		return new Rational(BigInteger.valueOf(num), BigInteger.valueOf(den));
	}

	public static Rational of(long integer) {
		return new Rational(BigInteger.valueOf(integer), BigInteger.ONE);
	}

	private static final int SMALL_CACHE = 128;
	private static final Rational[] SMALL = new Rational[2 * SMALL_CACHE + 1];
	static {
		for (int i = -SMALL_CACHE; i <= SMALL_CACHE; i++) SMALL[i + SMALL_CACHE] = new Rational(BigInteger.valueOf(i), BigInteger.ONE);
	}

	/**
	 * {@code integer} as a Rational, shared for |integer| ≤ 128 (records are immutable): a large
	 * integral scheme reads millions of {-1, 0, 1, 2} coefficients, each a gcd before this.
	 */
	public static Rational ofInt(long integer) {
		if (integer >= -SMALL_CACHE && integer <= SMALL_CACHE) return SMALL[(int) integer + SMALL_CACHE];
		return of(integer);
	}

	/**
	 * Parse a coefficient literal exactly: an integer ({@code "-3"}), a fraction ({@code "1/3"},
	 * any size), or a decimal ({@code "0.5"}, {@code "1e-3"}), the latter at its exact decimal value.
	 */
	public static Rational parse(String s) {
		String t = s.trim();
		int slash = t.indexOf('/');
		if (slash >= 0) {
			return new Rational(new BigInteger(t.substring(0, slash).trim()), new BigInteger(t.substring(slash + 1).trim()));
		}
		if (t.indexOf('.') < 0 && t.indexOf('e') < 0 && t.indexOf('E') < 0) {
			return new Rational(new BigInteger(t), BigInteger.ONE);
		}
		return ofBigDecimal(new BigDecimal(t));
	}

	public static Rational ofBigDecimal(BigDecimal d) {
		if (d.scale() <= 0) return new Rational(d.toBigIntegerExact(), BigInteger.ONE);
		return new Rational(d.unscaledValue(), BigInteger.TEN.pow(d.scale()));
	}

	/**
	 * A {@code double} read with the catalog's historical semantics: within {@code 1e-9} of an
	 * integer → that integer; else the smallest-denominator fraction (≤ {@value #RATIONALIZE_DEN_CAP})
	 * within a relative {@code 1e-12}, i.e. a rounded {@code 1/3} → ⅓; else its exact binary value
	 * (a numerical coefficient). This is the bridge for producers that still compute in
	 * {@code double}; exact producers build a {@code Rational} directly.
	 */
	public static Rational ofDouble(double v) {
		if (v == 0.0) return ZERO;
		if (Double.isNaN(v) || Double.isInfinite(v)) throw new ArithmeticException("not a finite coefficient: " + v);
		double rounded = Math.rint(v);
		if (Math.abs(v - rounded) < INTEGER_TOL) {
			return Math.abs(rounded) < 9.0e15 ? of((long) rounded)
					: new Rational(new BigDecimal(rounded).toBigIntegerExact(), BigInteger.ONE);
		}
		// 1. The fraction whose correctly rounded double IS v: unique below exactDoubleDenCap(v)
		// (Legendre), so nothing is invented. It must come first: the loose continued fraction
		// below accepts a WRONG nearby convergent within its 1e-12 window (He's 2125597/3226944
		// read as 447082/678731), which under exact storage changes the scheme (2026-12-22: large
		// Q pins stopped decoding).
		long[] pq = eu.solven.matmul.verifiers.SymbolicVerifier.fractionOfExactDouble(v);
		if (pq != null) return of(pq[0], pq[1]);
		// 2. A noisy double (a product of doubles during a double-based composition): the small
		// fraction within 1e-12, the historical recovery.
		long[] hk = rationalize(v);
		if (hk != null) return of(hk[0], hk[1]);
		return ofBigDecimal(new BigDecimal(v));
	}

	/** Continued-fraction recovery of a rounded rational (the legacy {@code SchemeIO.rationalize}), or null. */
	static long[] rationalize(double v) {
		boolean neg = v < 0;
		double x = Math.abs(v);
		long hPrev = 0, h = 1;
		long kPrev = 1, k = 0;
		double frac = x;
		for (int iter = 0; iter < 64; iter++) {
			long a = (long) Math.floor(frac);
			long hNext = a * h + hPrev;
			long kNext = a * k + kPrev;
			if (kNext > RATIONALIZE_DEN_CAP || kNext <= 0) break;
			hPrev = h;
			h = hNext;
			kPrev = k;
			k = kNext;
			if (k > 0 && Math.abs((double) h / (double) k - x) <= RATIONALIZE_TOL * Math.max(1.0, x)) {
				if (k == 1) return null;
				return new long[] { neg ? -h : h, k };
			}
			double rem = frac - a;
			if (rem <= 1e-15) break;
			frac = 1.0 / rem;
		}
		return null;
	}

	public boolean isInteger() {
		return den.equals(BigInteger.ONE);
	}

	public boolean isZero() {
		return num.signum() == 0;
	}

	public int signum() {
		return num.signum();
	}

	/** Nearest {@code double} (exact for integers and dyadic fractions within range). */
	public double doubleValue() {
		if (isInteger()) return num.doubleValue();
		return correctlyRounded(num, den);
	}

	/**
	 * {@code a / b} rounded ONCE to the nearest double (ties to even), {@code b > 0}. The quotient is computed to
	 * 55+ bits plus a sticky bit, whose conversion by {@link BigInteger#doubleValue} (correctly rounded) is then the
	 * correctly rounded quotient. The previous decimal route (34 digits, then to double) rounded twice, so a value a
	 * double identifies could come back as its neighbour and re-read as another fraction: Orly's rational pins moved
	 * their content hash through a double view (TestContentHashExact, 2027-01-01).
	 */
	public static double correctlyRounded(BigInteger a, BigInteger b) {
		if (a.signum() == 0) return 0.0;
		if (a.signum() < 0) return -correctlyRounded(a.negate(), b);
		int s = 55 - (a.bitLength() - b.bitLength());
		BigInteger n = s >= 0 ? a.shiftLeft(s) : a;
		BigInteger d = s >= 0 ? b : b.shiftLeft(-s);
		BigInteger[] qr = n.divideAndRemainder(d);
		BigInteger q = qr[0];
		if (qr[1].signum() != 0) {
			q = q.shiftLeft(1).setBit(0); // sticky bit: the quotient is strictly above q·2^-s
			s++;
		}
		return Math.scalb(q.doubleValue(), -s);
	}

	public Rational add(Rational o) {
		return new Rational(num.multiply(o.den).add(o.num.multiply(den)), den.multiply(o.den));
	}

	public Rational subtract(Rational o) {
		return add(o.negate());
	}

	public Rational multiply(Rational o) {
		return new Rational(num.multiply(o.num), den.multiply(o.den));
	}

	public Rational divide(Rational o) {
		if (o.num.signum() == 0) throw new ArithmeticException("division by zero");
		return new Rational(num.multiply(o.den), den.multiply(o.num));
	}

	public Rational negate() {
		return new Rational(num.negate(), den);
	}

	/** {@code "-3"}, {@code "1/3"}: the canonical on-disk literal. */
	@Override
	public String toString() {
		// Long.toString prints exactly what BigInteger.toString does; BigInteger's path was 9.5% of a sweep.
		if (num.bitLength() < 64 && den.bitLength() < 64) {
			return isInteger() ? Long.toString(num.longValue()) : num.longValue() + "/" + den.longValue();
		}
		return isInteger() ? num.toString() : num + "/" + den;
	}

	/**
	 * The token the content hash uses for this coefficient in a scheme with a non-integer entry —
	 * byte-identical to the legacy {@code canonicalToken(double)}: the reduced fraction when its
	 * denominator is at most {@value #RATIONALIZE_DEN_CAP} (what the legacy continued fraction
	 * recovered), and {@code Double.toString} for a numerical coefficient that was never a short
	 * fraction. A large exact fraction that is not a {@code double} (issue #73) hashes exactly.
	 */
	public String hashToken() {
		if (isInteger()) return toString();
		// Whenever a double identifies this value (a dyadic, or a denominator below the
		// magnitude's exactDoubleDenCap), the token is the one the pre-exact code computed from
		// that double: its continued-fraction string within the 10⁶ cap, else Double.toString.
		// Computed from the double itself, so every stamped hash is reproduced, even where that
		// historical string was a wrong nearby fraction. Beyond (Aviv's 100-digit denominators)
		// a double is ambiguous: the exact fraction is the token.
		if (isExactDouble() || (den.bitLength() < 63
				&& den.longValue() <= eu.solven.matmul.verifiers.SymbolicVerifier.exactDoubleDenCap(doubleValue()))) {
			double d = doubleValue();
			if (Math.abs(d - Math.rint(d)) < INTEGER_TOL) return Long.toString(Math.round(d));
			long[] hk = rationalize(d);
			if (hk != null) return hk[1] == 1 ? Long.toString(hk[0]) : hk[0] + "/" + hk[1];
			return Double.toString(d);
		}
		return toString();
	}

	/** Is this value exactly a finite {@code double} (dyadic, 53-bit numerator)? */
	public boolean isExactDouble() {
		if (den.bitCount() != 1) return false; // not a power of two
		if (num.abs().bitLength() > 53) return false;
		return den.bitLength() - 1 <= 1074;
	}

	@Override
	public int compareTo(Rational o) {
		return num.multiply(o.den).compareTo(o.num.multiply(den));
	}
}
