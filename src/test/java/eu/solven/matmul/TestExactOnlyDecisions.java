package eu.solven.matmul;

import static org.assertj.core.api.Assertions.assertThat;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.regex.Pattern;
import java.util.stream.Stream;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.verifiers.Verifier;

/**
 * Exact-only decisions (2027-01-02): a floating-point result never decides anything the catalog records — accepting
 * or rejecting a scheme, stamping its field (Z vs Q, F2/F3, ZT), calling a coefficient an integer, its rank or hash.
 * Not even as a first check: a floating-point rejection is untrustworthy (the valid Z⟨22,24,26⟩, coefficients up to
 * 3.8·10⁵³, was rejected on every pass, #150) and the exact check mod a prime costs the same. Integer tests read the
 * exact coefficients ({@link NonCubicBilinearAlgorithm#isIntegral}); validity is {@link Verifier#passesRandomMatmulSpotCheck}
 * (exact residues), {@link Verifier#isExactNonCubic}, {@link Verifier#spotCheckFailuresOverFields}.
 *
 * <p>Floating point stays legitimate in numerical searches (their candidates are gated exactly before being kept), for
 * R-only and C-only schemes, in the one double→rational bridge ({@link Rational#ofDouble}), and in displays. This guard
 * scans the production sources: every tolerance comparison and every call of a {@code …Numerical} check must sit in
 * {@code docs.explore} or in a file of {@link #ALLOWED}, each with the reason it cannot reach a catalog write. A new
 * site fails here until it is made exact or classified.</p>
 */
class TestExactOnlyDecisions {

	private static final Path MAIN = Path.of("src/main/java/eu/solven/matmul");

	/** Files allowed a tolerance comparison or a numerical check, with the reason. Keys relative to {@link #MAIN}. */
	static final Map<String, String> ALLOWED = Map.ofEntries(
			Map.entry("Rational.java", "the one double→rational bridge (ofDouble) for double producers; what it returns is"
					+ " what is written, and written schemes are validated exactly"),
			Map.entry("verifiers/Verifier.java", "defines the labelled numerical checks (…Numerical, residual*, complex):"
					+ " R / C schemes and display numbers"),
			Map.entry("verifiers/SymbolicVerifier.java", "fractionOf: the scaling bridge of the complex (C) verifier"),
			Map.entry("catalog/SchemeIO.java", "legacy double content hash (deprecated reference for TestContentHashExact),"
					+ " complex [re,im] coefficient writer"),
			Map.entry("catalog/StabilizerDetector.java", "display key formatting"),
			Map.entry("catalog/VectorProjection.java", "numerical projection search; MaterialiseVectorProjections gates its"
					+ " output exactly"),
			Map.entry("recombination/RecombinationDce.java", "numerical rank-1 factorisation inside a search; gated exactly"
					+ " downstream"),
			Map.entry("isotropy/Isotropy222.java", "orbit / isotropy research, no catalog write"),
			Map.entry("isotropy/RecombinationMultisetOrbit.java", "orbit research, no catalog write"),
			Map.entry("LinAlg.java", "floating-point linear algebra for searches"),
			Map.entry("docs/migrate/FieldWideningSweep.java", "report only (references/field-widening-proposals.md), no"
					+ " catalog write; its re-verification is exact"),
			Map.entry("papers/dis2009/PanTrilinearAggregationBuilder.java", "construction-internal zero test on a linear"
					+ " form; TestPanTrilinearAggregationBuild checks the built schemes"),
			Map.entry("papers/hopcroftkerr1971/HopcroftKerr2bc.java", "construction-internal cancellation; the emitted"
					+ " schemes are checked over Q with BigFraction (GenerateHk2npConstructed)"));

	/** A tolerance comparison: {@code Math.abs(…) < 1e-9 / EPS / TOL}, or a residual compared with one. */
	static final Pattern TOLERANCE = Pattern.compile(
			"Math\\.abs\\([^;]*\\)\\s*[<>]=?\\s*([0-9.]*e-[0-9]+|[A-Z_]*(EPS|TOL)[A-Z_]*)"
					+ "|residual\\w*\\([^)]*\\)\\s*[<>]=?\\s*([0-9.]*e-|[A-Z_]*(TOL|EPS))");
	/** A call of a floating-point matmul check. */
	static final Pattern NUMERICAL_CHECK = Pattern.compile("passesRandomMatmulSpotCheck(NB)?Numerical\\(");

	@Test
	void no_floating_point_decision_outside_the_allowlist() throws IOException {
		List<String> offenders = new ArrayList<>();
		try (Stream<Path> files = Files.walk(MAIN)) {
			for (Path f : files.filter(p -> p.toString().endsWith(".java")).sorted().toList()) {
				String rel = MAIN.relativize(f).toString().replace('\\', '/');
				if (rel.startsWith("docs/explore/") || ALLOWED.containsKey(rel)) continue;
				List<String> lines = Files.readAllLines(f);
				for (int i = 0; i < lines.size(); i++) {
					String line = lines.get(i).trim();
					if (line.startsWith("*") || line.startsWith("//") || line.startsWith("/*")) continue;
					if (TOLERANCE.matcher(line).find() || NUMERICAL_CHECK.matcher(line).find()) {
						offenders.add(rel + ":" + (i + 1) + "  " + line);
					}
				}
			}
		}
		assertThat(offenders).as("a floating-point tolerance or numerical check outside docs.explore and the allowlist:"
				+ " decide on exact coefficients (NonCubicBilinearAlgorithm.isIntegral, Verifier.passesRandomMatmulSpotCheck)"
				+ " or add the file to ALLOWED with the reason it cannot reach a catalog write").isEmpty();
	}

	@Test
	void every_allowlisted_file_still_exists() {
		assertThat(ALLOWED.keySet()).allSatisfy(rel -> assertThat(MAIN.resolve(rel)).exists());
	}

	private static NonCubicBilinearAlgorithm strassen() {
		return NonCubicBilinearAlgorithm.fromCubic(eu.solven.matmul.papers.strassen1969.Strassen7.get());
	}

	/** {@code 1 + 1/d}: a rational the double view rounds to {@code 1.0}. */
	private static NonCubicBilinearAlgorithm strassenWithOnePlusTiny(java.math.BigInteger d) {
		NonCubicBilinearAlgorithm s = strassen();
		Rational[][] u = grid(s.u()), v = grid(s.v()), w = grid(s.w());
		// Perturb one U coefficient that is 1 into 1 + 1/d: no longer integral, no longer a valid scheme.
		outer: for (Rational[] row : u) {
			for (int k = 0; k < row.length; k++) {
				if (Rational.ONE.equals(row[k])) {
					row[k] = Rational.ONE.add(new Rational(java.math.BigInteger.ONE, d));
					break outer;
				}
			}
		}
		return NonCubicBilinearAlgorithm.fromExactDense(s.n, s.m, s.p, u, v, w);
	}

	private static Rational[][] grid(FactorMatrix f) {
		Rational[][] g = new Rational[f.rows()][f.cols()];
		for (int k = 0; k < f.cols(); k++) {
			final int col = k;
			((SparseFactorMatrix) f).forEachExactInColumn(k, (row, q) -> g[row][col] = q);
		}
		for (Rational[] row : g) for (int k = 0; k < row.length; k++) if (row[k] == null) row[k] = Rational.ZERO;
		return g;
	}

	/** The mechanism behind Aviv Orly's 17 schemes pinned as Z (2026-12-31): a large denominator hides in the double view. */
	@Test
	void integer_test_sees_a_large_denominator_the_double_view_rounds_away() {
		NonCubicBilinearAlgorithm alg = strassenWithOnePlusTiny(java.math.BigInteger.TEN.pow(30));
		assertThat(java.util.Arrays.stream(alg.denseU()).flatMapToDouble(java.util.Arrays::stream).allMatch(x -> x == Math.rint(x)))
				.as("precondition: the double view shows only integers").isTrue();
		assertThat(alg.isIntegral()).isFalse();
		assertThat(strassen().isIntegral()).isTrue();
	}

	/** The default spot check decides on exact residues: a scheme wrong by 10⁻³⁰ fails (the double check passed it). */
	@Test
	void default_spot_check_rejects_a_scheme_wrong_below_double_precision() {
		NonCubicBilinearAlgorithm wrong = strassenWithOnePlusTiny(java.math.BigInteger.TEN.pow(30));
		assertThat(Verifier.passesRandomMatmulSpotCheckNumerical(wrong)).as("precondition: doubles cannot see it").isTrue();
		assertThat(Verifier.passesRandomMatmulSpotCheck(wrong)).isFalse();
		assertThat(Verifier.passesRandomMatmulSpotCheck(strassen())).isTrue();
	}

	/** A non-bilinear scheme is checked in rationals, not by a residual under 1e-10. */
	@Test
	void non_bilinear_check_is_exact() {
		NonBilinearAlgorithm ok = NonBilinearAlgorithm.fromBilinear(strassen());
		assertThat(Verifier.isExactNonBilinear(ok)).isTrue();
		// Product 0: left form ×2, W column ×1/2 — still exact, and W now carries a 1/2.
		int k = 0;
		for (double[] row : ok.Ua) row[k] *= 2;
		for (double[] row : ok.Ub) row[k] *= 2;
		int hit = -1;
		for (int c = 0; c < ok.W.length; c++) {
			ok.W[c][k] *= 0.5;
			if (hit < 0 && ok.W[c][k] != 0.0) hit = c;
		}
		assertThat(Verifier.isExactNonBilinear(ok)).as("rescaled, still exact").isTrue();
		// 1/2 + 3·10⁻¹²: not a rational a writer would record, and far below the old 1e-10 residual tolerance.
		ok.W[hit][k] += Math.signum(ok.W[hit][k]) * 3e-12;
		assertThat(Verifier.residualNonBilinear(ok)).as("precondition: below the old 1e-10 tolerance").isLessThan(1e-10);
		assertThat(Verifier.isExactNonBilinear(ok)).isFalse();
	}
}
