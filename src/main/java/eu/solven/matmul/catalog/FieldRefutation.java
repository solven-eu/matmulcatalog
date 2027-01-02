package eu.solven.matmul.catalog;

import java.math.BigInteger;
import java.util.ArrayList;
import java.util.Collection;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import eu.solven.matmul.ComplexNonCubicBilinearAlgorithm;
import eu.solven.matmul.FactorMatrix;
import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.Rational;
import eu.solven.matmul.SparseFactorMatrix;
import eu.solven.matmul.verifiers.Verifier;

/**
 * The one rule behind a scheme's {@code fields_not[]}: the fields its OWN coefficients are proven
 * not to compute matmul over. A field in {@code fields_not} is a proof of invalidity; a field in
 * neither {@code fields} nor {@code fields_not} is "not established". {@code fields_not} is never
 * the complement of {@code fields} by default.
 *
 * <p>Universe: {@code F2, F3, Z, Q, R, C} ({@code ZT} is not a field, it is the {@code zt}
 * boolean). For a real (rational-coefficient) scheme:</p>
 * <ul>
 *   <li>{@code Z} — refuted when a coefficient is not an integer (exact rationals, never doubles),
 *       or when the coefficients are integers and the exact characteristic-0 residual is nonzero;</li>
 *   <li>{@code F2}, {@code F3} — refuted when a coefficient's reduced denominator is divisible by
 *       {@code p} (the scheme cannot be reduced mod p as written), or when every coefficient reduces
 *       and the exact residual mod p ({@link Verifier#residualNonCubicFp}) is nonzero;</li>
 *   <li>{@code Q}, {@code R}, {@code C} — refuted together when the exact characteristic-0 residual
 *       is nonzero: the identity is a polynomial identity with rational coefficients, so it holds
 *       over Q iff over R iff over C. Never refuted otherwise (an irrational real coefficient
 *       cannot be told from a rational with a large denominator, so it refutes nothing).</li>
 * </ul>
 * <p>For a complex scheme: a coefficient with a nonzero imaginary part refutes {@code Z, Q, R} (it
 * is in none of them); a purely real coefficient whose rational denominator is divisible by p
 * refutes F_p (no ring map to F_p inverts p). {@code C} is never refuted for a complex scheme.</p>
 *
 * <p>Residuals are only run when asked ({@code verifyClaims}) or when they can refute something not
 * already claimed: a claimed field is the caller's statement, and checking it costs the same as
 * the residual that established it. Once characteristic-0 validity is known (claimed, or verified),
 * no residual mod p is needed at all: the identity then holds over {@code Z_(p)} whenever every
 * denominator is coprime to p, so the denominator test is the whole F_p rule. A refuted field the scheme claims is an <b>over-claim</b>: it is
 * reported ({@link Verdict#overclaims()}), never silently resolved here.</p>
 *
 * <p>Inexact coefficients: a double that rationalises to nothing reaches the exact layer as its
 * binary expansion (denominator {@code 2^k}, k ≥ {@value #NUMERICAL_DYADIC_BITS}); such a "numerical"
 * entry refutes nothing modular and blocks the residual verdicts (they would decide on a rounding).</p>
 */
public final class FieldRefutation {

	/** The field universe, in the catalog's canonical order. */
	public static final List<String> UNIVERSE = List.of("F2", "F3", "Z", "Q", "R", "C");

	/** A power-of-two denominator this large is a raw double's binary expansion, not a scheme's rational. */
	static final int NUMERICAL_DYADIC_BITS = 40;

	private FieldRefutation() {}

	/**
	 * Exact denominator evidence over every coefficient: some non-integer; some denominator
	 * divisible by 2 / by 3; some coefficient that is a raw (numerical) double.
	 */
	public record Denominators(boolean nonInteger, boolean den2, boolean den3, boolean numerical) {}

	/**
	 * @param refuted   the refuted fields, canonical order
	 * @param reasons   field → one-line proof
	 * @param overclaims claimed fields that are refuted (a bug to surface)
	 */
	public record Verdict(List<String> refuted, Map<String, String> reasons, List<String> overclaims) {
		/** The refuted fields the scheme does not claim: what {@code fields_not} may hold. */
		public List<String> fieldsNot(Collection<String> claimed) {
			List<String> out = new ArrayList<>();
			for (String f : refuted) if (!claimed.contains(f)) out.add(f);
			return out;
		}
	}

	/** Scan every coefficient's exact value (the factors hold exact rationals since #73). */
	public static Denominators denominators(NonCubicBilinearAlgorithm alg) {
		boolean[] f = new boolean[4];
		for (FactorMatrix m : List.of(alg.u(), alg.v(), alg.w())) {
			if (m instanceof SparseFactorMatrix s) {
				if (s.isIntegral()) continue;
				if (!s.isBig()) {
					// Small layout: numerators over one shared long denominator — reduce in longs,
					// no Rational per entry (a ⟨32,32,32⟩ factor holds ~10⁵ non-zeros).
					long den = s.smallDenominator();
					for (int k = 0; k < s.cols(); k++) {
						for (long num : s.columnNumerators(k)) {
							long d = den / gcd(Math.abs(num), den);
							if (d != 1L) noteLong(d, f);
						}
					}
					continue;
				}
				for (int k = 0; k < s.cols(); k++) s.forEachExactInColumn(k, (row, q) -> note(q.den(), f));
			} else {
				for (int k = 0; k < m.cols(); k++) m.forEachInColumn(k, (row, v) -> note(Rational.ofDouble(v).den(), f));
			}
		}
		return new Denominators(f[0], f[1], f[2], f[3]);
	}

	private static long gcd(long a, long b) {
		while (b != 0L) {
			long t = a % b;
			a = b;
			b = t;
		}
		return a;
	}

	/** Record one coefficient's reduced denominator. */
	private static void note(BigInteger den, boolean[] f) {
		if (den.equals(BigInteger.ONE)) return;
		f[0] = true;
		if (isNumerical(den)) {
			f[3] = true;
			return;
		}
		if (!den.testBit(0)) f[1] = true;
		if (den.mod(BigInteger.valueOf(3)).signum() == 0) f[2] = true;
	}

	/** {@link #note} for a reduced denominator {@code d > 1} that fits a long, without a BigInteger. */
	private static void noteLong(long d, boolean[] f) {
		f[0] = true;
		if (Long.bitCount(d) == 1 && 64 - Long.numberOfLeadingZeros(d) > NUMERICAL_DYADIC_BITS) {
			f[3] = true;
			return;
		}
		if ((d & 1L) == 0L) f[1] = true;
		if (d % 3L == 0L) f[2] = true;
	}

	static boolean isNumerical(BigInteger den) {
		return den.bitCount() == 1 && den.bitLength() > NUMERICAL_DYADIC_BITS;
	}

	/**
	 * The fields a real scheme's coefficients prove <b>given</b> that it is exactly valid in
	 * characteristic 0 (over Q, equivalently R or C: the identity is a polynomial identity with
	 * rational coefficients). Exact, no residual — the premise is the caller's:
	 * <ul>
	 *   <li>{@code Q, R, C} — the premise itself;</li>
	 *   <li>{@code Z} — every coefficient is an integer: the identity is then an identity between
	 *       integer polynomials, so it holds over Z;</li>
	 *   <li>{@code F_p} — no reduced denominator is divisible by p: the identity then lives in
	 *       {@code Z_(p)} (rationals with denominators coprime to p), which maps onto F_p.</li>
	 * </ul>
	 * <p>A numerical (raw-double) coefficient proves nothing beyond the premise (its denominator is a
	 * rounding), so only {@code Q, R, C} come back then. The answer is exactly as strong as the
	 * premise: a writer that passes a char-0 claim resting on its lineage (a composition of valid
	 * leaves) transfers that claim to Z / F_p, it does not re-prove it.</p>
	 */
	public static List<String> provenGivenChar0(Denominators d) {
		List<String> out = new ArrayList<>();
		for (String f : UNIVERSE) {
			boolean proven = switch (f) {
				case "F2" -> !d.numerical() && !d.den2();
				case "F3" -> !d.numerical() && !d.den3();
				case "Z" -> !d.nonInteger();
				default -> true;
			};
			if (proven) out.add(f);
		}
		return List.copyOf(out);
	}

	/** Whether {@code fields} names a characteristic-0 field ({@code Z, Q, R} or {@code C}). */
	public static boolean claimsChar0(Collection<String> fields) {
		return fields.contains("Z") || fields.contains("Q") || fields.contains("R") || fields.contains("C");
	}

	/**
	 * Refutation verdict of a real scheme.
	 *
	 * @param claimed      the scheme's {@code fields[]}
	 * @param verifyClaims also run the residuals that can only refute a CLAIMED field (over-claim
	 *                     hunting); otherwise a residual runs only when it may refute an unclaimed one
	 */
	public static Verdict refute(NonCubicBilinearAlgorithm alg, Collection<String> claimed, boolean verifyClaims) {
		Denominators d = denominators(alg);
		Map<String, String> why = new LinkedHashMap<>();
		if (d.nonInteger()) why.put("Z", "a coefficient is not an integer");
		if (d.den2()) why.put("F2", "a coefficient's denominator is even: not reducible mod 2");
		if (d.den3()) why.put("F3", "a coefficient's denominator is divisible by 3: not reducible mod 3");

		boolean char0Claimed = claimed.contains("Z") || claimed.contains("Q") || claimed.contains("R")
				|| claimed.contains("C");
		// Characteristic-0 validity, as far as it is known: the claim, or the exact residual.
		boolean char0Valid = char0Claimed && !verifyClaims;
		if (!d.numerical() && (verifyClaims || !char0Claimed)) {
			char0Valid = Verifier.isExactNonCubic(alg);
			if (!char0Valid) {
				String r = "the exact characteristic-0 residual is nonzero";
				why.putIfAbsent("Z", r);
				why.put("Q", r);
				why.put("R", r);
				why.put("C", r);
			}
		}
		for (int p : new int[] { 2, 3 }) {
			String f = "F" + p;
			if (why.containsKey(f) || d.numerical()) continue;
			// A scheme exact over Q whose denominators are all coprime to p is exact mod p (the
			// identity lives in Z_(p), which maps onto F_p): only a denominator can refute F_p then.
			if (char0Valid) continue;
			if (!verifyClaims && claimed.contains(f)) continue;
			Verifier.FpReduction red = Verifier.residualNonCubicFp(alg, p);
			// Not representable here although no denominator is divisible by p: the double-based
			// reduction gave up (a denominator past its cap) — nothing established.
			if (red.representable() && red.wrong() > 0) {
				why.put(f, "the exact residual mod " + p + " is nonzero (" + red.wrong() + " wrong terms)");
			}
		}
		return verdict(why, claimed);
	}

	/** Refutation verdict of a complex scheme (no residual: the rule only reads coefficients). */
	public static Verdict refute(ComplexNonCubicBilinearAlgorithm alg, Collection<String> claimed) {
		boolean nonReal = false, den2 = false, den3 = false;
		double[][][][] pairs = { { alg.uRe, alg.uIm }, { alg.vRe, alg.vIm }, { alg.wRe, alg.wIm } };
		for (double[][][] pair : pairs) {
			for (int i = 0; i < pair[0].length; i++) {
				for (int k = 0; k < pair[0][i].length; k++) {
					if (pair[1][i][k] != 0.0) {
						nonReal = true;
						continue;
					}
					double re = pair[0][i][k];
					if (re == 0.0) continue;
					BigInteger den = Rational.ofDouble(re).den();
					if (den.equals(BigInteger.ONE) || isNumerical(den)) continue;
					if (!den.testBit(0)) den2 = true;
					if (den.mod(BigInteger.valueOf(3)).signum() == 0) den3 = true;
				}
			}
		}
		Map<String, String> why = new LinkedHashMap<>();
		if (den2) why.put("F2", "a real coefficient's denominator is even: not reducible mod 2");
		if (den3) why.put("F3", "a real coefficient's denominator is divisible by 3: not reducible mod 3");
		if (nonReal) {
			for (String f : List.of("Z", "Q", "R")) why.put(f, "a coefficient has a nonzero imaginary part");
		}
		return verdict(why, claimed);
	}

	private static Verdict verdict(Map<String, String> why, Collection<String> claimed) {
		List<String> refuted = new ArrayList<>();
		Map<String, String> reasons = new LinkedHashMap<>();
		List<String> over = new ArrayList<>();
		for (String f : UNIVERSE) {
			if (!why.containsKey(f)) continue;
			refuted.add(f);
			reasons.put(f, why.get(f));
			if (claimed.contains(f)) over.add(f);
		}
		return new Verdict(List.copyOf(refuted), reasons, List.copyOf(over));
	}
}
