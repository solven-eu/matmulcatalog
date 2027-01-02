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

	/**
	 * {@code passesRandomMatmulSpotCheck(alg, samples, epsilon)}: the third argument is an absolute
	 * tolerance, not a seed. Three callers passed {@code (alg, 2_000, 42L)} (RestampStubRanks,
	 * RepinDanglingLineageRefs, GenerateHk2npConstructed), i.e. ε = 42: a check that accepts a wrong
	 * scheme, and 2 000 samples that made RestampStubRanks' staging of ⟨20..32⟩ stubs take hours under
	 * load (2026-12-25). Guard: a wrong scheme passes at ε = 42 (the trap), the default overload rejects
	 * it, and no production source calls the 3-argument overload with a {@code long} literal.
	 */
	@Test
	public void the_epsilon_argument_is_not_a_seed() throws Exception {
		NonCubicBilinearAlgorithm broken = padded(1, true);
		assertThat(Verifier.passesRandomMatmulSpotCheckNumerical(broken, 2_000, 42L)).as("ε = 42 accepts a wrong scheme")
				.isTrue();
		assertThat(Verifier.passesRandomMatmulSpotCheck(broken)).isFalse();

		java.util.regex.Pattern misuse = java.util.regex.Pattern
				.compile("passesRandomMatmulSpotCheck\\([^;]*,\\s*[0-9_]+,\\s*[0-9_]+L\\)");
		java.util.List<String> offenders = new java.util.ArrayList<>();
		try (var files = java.nio.file.Files.walk(java.nio.file.Path.of("src/main/java"))) {
			for (java.nio.file.Path f : (Iterable<java.nio.file.Path>) files.filter(x -> x.toString().endsWith(".java"))::iterator) {
				if (misuse.matcher(java.nio.file.Files.readString(f)).find()) offenders.add(f.toString());
			}
		}
		assertThat(offenders).as("callers passing a seed-like long as ε").isEmpty();
	}
}
