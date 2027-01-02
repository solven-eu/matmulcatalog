package eu.solven.matmul.algebra;

import java.util.ArrayList;
import java.util.List;

import eu.solven.matmul.FactorMatrix;
import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.Rational;
import eu.solven.matmul.SparseFactorMatrix;

/**
 * Checks whether the coefficients of a scheme's factor matrices
 * actually live in the claimed {@link Field}. Complements
 * {@code Verifier.passesRandomMatmulSpotCheck} (which checks the
 * scheme COMPUTES matmul) by validating the FIELD CLAIM independently.
 *
 * <p>This is the missing check that would have prevented the
 * AT-Z mis-tagging at import time: a scheme using {@code 1/2}
 * coefficients claiming to be {@code Z} would fail
 * {@link #checkAllInField} with a {@link Discrepancy} pointing at the
 * specific (matrix, row, column) where the violation lives.</p>
 *
 * <p>Caveat: a scheme that USES integer coefficients but is
 * algorithmically wrong (the brokenness our denylist catches) will
 * <em>pass</em> the field-compliance check — that's only caught by
 * the matmul verifier. The two checks are complementary.</p>
 */
public final class FieldCompliance {

	private FieldCompliance() {}

	/**
	 * Where in the scheme a field-compliance violation occurs.
	 *
	 * @param factor   "U", "V", or "W"
	 * @param row      row index in the flat factor matrix
	 * @param col      column index (= product index)
	 * @param value    the offending coefficient
	 * @param reason   short human-readable reason
	 */
	public record Discrepancy(String factor, int row, int col, double value, String reason) {
		@Override public String toString() {
			return String.format("%s[%d][%d] = %s — %s", factor, row, col, value, reason);
		}
	}

	/**
	 * Returns the list of coefficient-field violations in
	 * {@code scheme} for the claimed {@code field}. Empty list means
	 * every coefficient is consistent with the claim.
	 *
	 * @param scheme       the algorithm to inspect
	 * @param claimedField what the scheme claims to be valid over
	 * @param maxReport    cap the result list at this many discrepancies
	 *                     (set Integer.MAX_VALUE for full enumeration)
	 */
	public static List<Discrepancy> checkAllInField(
			NonCubicBilinearAlgorithm scheme, Field claimedField, int maxReport) {
		List<Discrepancy> out = new ArrayList<>();
		scan(scheme.u(), "U", claimedField, out, maxReport);
		if (out.size() < maxReport) scan(scheme.v(), "V", claimedField, out, maxReport);
		if (out.size() < maxReport) scan(scheme.w(), "W", claimedField, out, maxReport);
		return out;
	}

	/** Convenience: first 20 violations. */
	public static List<Discrepancy> checkAllInField(
			NonCubicBilinearAlgorithm scheme, Field claimedField) {
		return checkAllInField(scheme, claimedField, 20);
	}

	/** True iff the scheme has zero coefficient-field violations. */
	public static boolean isCompliant(NonCubicBilinearAlgorithm scheme, Field claimedField) {
		return checkAllInField(scheme, claimedField, 1).isEmpty();
	}

	/** Scan the EXACT coefficients (TestExactOnlyDecisions): the double view rounds {@code 1 + 1/d} to {@code 1.0}. */
	private static void scan(FactorMatrix M, String label, Field f, List<Discrepancy> out, int maxReport) {
		for (int col = 0; col < M.cols() && out.size() < maxReport; col++) {
			final int k = col;
			if (M instanceof SparseFactorMatrix s) {
				s.forEachExactInColumn(k, (row, q) -> {
					if (out.size() >= maxReport) return;
					String reason = violation(q, f);
					if (reason != null) out.add(new Discrepancy(label, row, k, q.doubleValue(), reason));
				});
			} else {
				M.forEachInColumn(k, (row, v) -> {
					if (out.size() >= maxReport) return;
					String reason = Double.isFinite(v) ? violation(Rational.ofDouble(v), f) : "NaN or infinite";
					if (reason != null) out.add(new Discrepancy(label, row, k, v, reason));
				});
			}
		}
	}

	/** Returns a violation reason if {@code q} is not in {@code f}, else null. Exact: no tolerance. */
	private static String violation(Rational q, Field f) {
		switch (f) {
			case Z:
				return q.isInteger() ? null : "not integer (" + q + ")";
			case Q:
			case R:
			case C:
				// Any value is acceptable here; complex schemes use ComplexNonCubicBilinearAlgorithm.
				return null;
			case F2:
				// {0, ±1}: canonical F₂ schemes use {0, 1}; some imports leave the sign in.
				return q.isInteger() && q.num().abs().compareTo(java.math.BigInteger.ONE) <= 0 ? null
						: "value " + q + " is not in {-1, 0, 1} (would not reduce cleanly mod 2)";
			case F3:
				return q.isInteger() && q.num().abs().compareTo(java.math.BigInteger.TWO) <= 0 ? null
						: "value " + q + " is not in {-2, -1, 0, 1, 2}";
			default:
				return "unsupported field " + f;
		}
	}
}
