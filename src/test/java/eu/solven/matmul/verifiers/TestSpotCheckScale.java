package eu.solven.matmul.verifiers;

import static org.assertj.core.api.Assertions.assertThat;

import java.io.File;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.SchemeIO;

/**
 * The random spot-check's tolerance scales with the magnitude of the terms summed into each
 * output entry. With only the absolute ε, a correct scheme whose products cancel at large
 * magnitude failed under both output conventions, so {@code RankRowSchemeJson} refused five of
 * He 2026's valid ⟨17..22⟩ records as "not a scheme we can read" (2026-11-29).
 */
public class TestSpotCheckScale {

	/** Strassen plus two products {@code (s·u, v, ±w)} that cancel exactly. */
	@SuppressWarnings("deprecation")
	private static NonCubicBilinearAlgorithm padded(double s, boolean breakIt) throws Exception {
		NonCubicBilinearAlgorithm st = SchemeIO
				.readBilinear(new File("src/main/resources/catalog/schemes/known/section2/2x2x2-r7-strassen-db11bcc.json"));
		double[][] u0 = st.denseU(), v0 = st.denseV(), w0 = st.denseW();
		int r = st.r + 2;
		double[][] u = new double[4][r], v = new double[4][r], w = new double[4][r];
		for (int i = 0; i < 4; i++) {
			System.arraycopy(u0[i], 0, u[i], 0, st.r);
			System.arraycopy(v0[i], 0, v[i], 0, st.r);
			System.arraycopy(w0[i], 0, w[i], 0, st.r);
			u[i][st.r] = u[i][st.r + 1] = s * (i + 1); // a dense, large U column
			v[i][st.r] = v[i][st.r + 1] = 1;
			w[i][st.r] = 1.0 / 3;
			w[i][st.r + 1] = -1.0 / 3;
		}
		if (breakIt) w[0][0] += 1;
		return new NonCubicBilinearAlgorithm(2, 2, 2, u, v, w);
	}

	@Test
	public void correct_scheme_with_large_cancelling_products_passes() throws Exception {
		assertThat(Verifier.passesRandomMatmulSpotCheck(padded(1e10, false))).isTrue();
	}

	@Test
	public void wrong_scheme_with_the_same_padding_still_fails() throws Exception {
		assertThat(Verifier.passesRandomMatmulSpotCheck(padded(1e10, true))).isFalse();
		assertThat(Verifier.passesRandomMatmulSpotCheck(padded(1, true))).isFalse();
	}
}
