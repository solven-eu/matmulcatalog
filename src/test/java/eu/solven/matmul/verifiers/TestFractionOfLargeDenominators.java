package eu.solven.matmul.verifiers;

import static org.assertj.core.api.Assertions.assertThat;

import java.io.File;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.SchemeIO;

/**
 * The exact gate recovers each coefficient's fraction from its double. Up to 2026-11-28 the
 * recovery stopped at denominators of 10⁶, so He's {@code _Q} records (denominators such as
 * 1 075 648) were refused as "not exact" while his CRT certificate and our random spot-check
 * both passed — 14 valid schemes silently dropped by {@code ImportUpstreamSchemeRepos}.
 */
public class TestFractionOfLargeDenominators {

	@Test
	public void recovers_fractions_beyond_the_historical_window() {
		// Includes values of order 1, which the float loop's 1e-12 window used to match with a
		// wrong convergent (He's 2125597/3226944 → 447082/678731; 1135135/7340032).
		long[][] cases = { { 25, 1_075_648 }, { -25, 153_664 }, { 59, 5_488 }, { 7, 1_000_003 }, { 1, 67_108_859 },
				{ 2_125_597, 3_226_944 }, { -1_135_135, 7_340_032 }, { -1_605, 102_760_448 }, { -1_125, 102_760_448 },
				{ -33, 2_744_000 }, { 59, 9_680_832 } }; // 9 680 832: the largest per-coefficient denominator in He's _Q files
		for (long[] c : cases) {
			assertThat(SymbolicVerifier.fractionOf((double) c[0] / (double) c[1])).as("%d/%d", c[0], c[1])
					.containsExactly(c[0], c[1]);
		}
	}

	@Test
	public void historical_recoveries_are_unchanged() {
		assertThat(SymbolicVerifier.fractionOf(1.0 / 3)).containsExactly(1, 3);
		assertThat(SymbolicVerifier.fractionOf(3866.0 / 3705)).containsExactly(3866, 3705);
		assertThat(SymbolicVerifier.fractionOf(-0.5)).containsExactly(-1, 2);
		assertThat(SymbolicVerifier.fractionOf(0.0)).containsExactly(0, 1);
	}

	@Test
	public void the_cap_follows_what_a_double_can_identify() {
		// 123456789/50000017 ≈ 2.47: q² exceeds 1/ulp, so no recovery may be claimed from the
		// double alone (several fractions with q ≤ 5·10⁷ round to it).
		assertThat(SymbolicVerifier.exactDoubleDenCap(2.47)).isLessThan(50_000_017L);
		assertThat(SymbolicVerifier.exactDoubleDenCap(1.6e-5)).isGreaterThan(102_760_448L);
	}

	@Test
	public void a_noisy_product_still_reaches_the_tolerance_loop() {
		// Composition multiplies doubles: the result can be an ulp off the rounded fraction.
		// The exact expansion must not invent a large-denominator fraction for it.
		double noisy = Math.nextUp(2.0 / 21);
		assertThat(SymbolicVerifier.fractionOfExactDouble(noisy)).isNull();
		assertThat(SymbolicVerifier.fractionOf(noisy)).containsExactly(2, 21);
	}

	@Test
	public void an_irrational_is_still_refused() {
		assertThat(SymbolicVerifier.fractionOf(Math.sqrt(2))).isNull();
		// (π is not asserted: the float loop's 1e-12 window has always matched 1146408/364913.)
	}

	@Test
	@SuppressWarnings("deprecation")
	public void exact_gate_accepts_a_scheme_with_a_large_denominator() throws Exception {
		NonCubicBilinearAlgorithm strassen = SchemeIO
				.readBilinear(new File("src/main/resources/catalog/schemes/known/section2/2x2x2-r7-strassen-db11bcc.json"));
		for (long[] a : new long[][] { { 1_075_648, 25 }, { 1_000_003, 7 } }) {
			double[][] u = strassen.denseU(), v = strassen.denseV(), w = strassen.denseW();
			// Product 0 scaled by a in U and 1/a in W: the same bilinear map, still exact.
			for (double[] row : u) row[0] = row[0] * a[0] / a[1];
			for (double[] row : w) row[0] = row[0] * a[1] / a[0];
			NonCubicBilinearAlgorithm scaled = new NonCubicBilinearAlgorithm(2, 2, 2, u, v, w);
			assertThat(Verifier.isExactNonCubic(scaled)).as("Strassen with a = %d/%d", a[0], a[1]).isTrue();

			w[0][0] += 1e-3; // and a genuinely wrong scheme is still refused
			assertThat(Verifier.isExactNonCubic(new NonCubicBilinearAlgorithm(2, 2, 2, u, v, w))).isFalse();
		}
	}
}
