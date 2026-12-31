package eu.solven.matmul.docs.migrate;

import static org.assertj.core.api.Assertions.assertThat;

import java.math.BigInteger;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.Rational;
import eu.solven.matmul.SparseFactorMatrix;
import eu.solven.matmul.catalog.Compositions;
import eu.solven.matmul.io.RankRowSchemeJson;
import eu.solven.matmul.verifiers.Verifier;
import tools.jackson.databind.JsonNode;
import tools.jackson.databind.ObjectMapper;

/**
 * The upstream import gate decides on EXACT coefficients, both legs.
 *
 * <p>668 Aviv Orly files sat in {@code upstream-refusals.json} for precision (exact rational
 * schemes with denominators of up to ~100 digits, refused while coefficients were doubles). Since
 * the exact storage (#73) the identity proof was exact, but the gate's second leg, the random
 * spot-check, still ran on the {@code double} view: it cannot tell {@code 1/d} from
 * {@code 1/(d+1)} for a 100-digit {@code d}, and beyond the double range its residual is NaN and
 * it passes anything. The rank-row and dense-row readers used it to choose the {@code W}
 * orientation, so a scheme whose values leave the double range was read in the first orientation
 * tried, right or wrong, and then refused by the exact proof.</p>
 *
 * <p>Fixture: Strassen ⟨2,2,2⟩ with product 0 scaled by {@code d} in U and {@code 1/d} in W, for
 * a non-dyadic {@code d} (a power of 3 times a power of 7). Exact, of course; and the same with
 * {@code 1/(d+1)} is wrong.</p>
 */
public class TestImportGateExactCoefficients {

	/** ~110 digits: inside the double range, far beyond its 53-bit mantissa. */
	static final BigInteger D_100 = BigInteger.valueOf(3).pow(150).multiply(BigInteger.valueOf(7).pow(50));
	/** ~530 digits: beyond 1e308, a double reads it as infinity. */
	static final BigInteger D_HUGE = BigInteger.valueOf(3).pow(700).multiply(BigInteger.valueOf(7).pow(233));

	static NonCubicBilinearAlgorithm scaledStrassen(BigInteger up, BigInteger downDen) {
		NonCubicBilinearAlgorithm s = strassen();
		return NonCubicBilinearAlgorithm.fromFactors(2, 2, 2,
				scaleColumn((SparseFactorMatrix) s.u(), 0, new Rational(up, BigInteger.ONE)), (SparseFactorMatrix) s.v(),
				scaleColumn((SparseFactorMatrix) s.w(), 0, new Rational(BigInteger.ONE, downDen)));
	}

	static NonCubicBilinearAlgorithm strassen() {
		try {
			return Compositions.loadScheme("strassen-2x2x2_m7.json");
		} catch (java.io.IOException e) {
			throw new java.io.UncheckedIOException(e);
		}
	}

	static SparseFactorMatrix scaleColumn(SparseFactorMatrix f, int col, Rational by) {
		int[][] rows = new int[f.cols()][];
		Rational[][] vals = new Rational[f.cols()][];
		for (int k = 0; k < f.cols(); k++) {
			List<Integer> r = new ArrayList<>();
			List<Rational> v = new ArrayList<>();
			final int kk = k;
			f.forEachExactInColumn(k, (row, q) -> {
				r.add(row);
				v.add(kk == col ? q.multiply(by) : q);
			});
			rows[k] = r.stream().mapToInt(Integer::intValue).toArray();
			vals[k] = v.toArray(new Rational[0]);
		}
		return SparseFactorMatrix.fromExactColumns(f.rows(), rows, vals);
	}

	@Test
	public void an_exact_scheme_with_large_non_dyadic_denominators_passes_the_gate() {
		for (BigInteger d : new BigInteger[] { D_100, D_HUGE }) {
			ImportContributedSchemes.Gate g = ImportContributedSchemes.gate(scaledStrassen(d, d), null);
			assertThat(g.exactSymbolic()).as("exact, %s digits", d.toString().length()).isTrue();
			assertThat(g.spotCheck()).as("spot-check, %s digits", d.toString().length()).isTrue();
			assertThat(g.passed()).isTrue();
			// d is odd: the scheme reduces mod 2; it is a multiple of 3: not mod 3.
			assertThat(g.fields()).contains("F2", "Q").doesNotContain("F3", "Z");
		}
	}

	@Test
	public void the_same_scheme_off_by_one_in_a_denominator_is_refused_by_both_legs() {
		for (BigInteger d : new BigInteger[] { D_100, D_HUGE }) {
			ImportContributedSchemes.Gate g = ImportContributedSchemes.gate(scaledStrassen(d, d.add(BigInteger.ONE)), null);
			assertThat(g.passed()).isFalse();
			assertThat(g.exactSymbolic()).isFalse();
			// The double spot-check passes both (equal doubles; NaN beyond the range): the exact one does not.
			assertThat(g.spotCheck()).as("exact spot-check, %s digits", d.toString().length()).isFalse();
		}
	}

	/**
	 * The gate's integer / ternary class decided on doubles within 1e-9: a coefficient {@code 1 + 1/d}
	 * reads as 1.0, so 17 of Aviv Orly's rational schemes were pinned as {@code class=Z} while their
	 * exact fields said Q only. Product 0 scaled by {@code t = 1 + 1/d} in U and {@code 1/t} in W.
	 */
	@Test
	public void near_integer_rationals_are_not_classed_integer_or_ternary() {
		BigInteger d = D_100;
		Rational t = new Rational(d.add(BigInteger.ONE), d);
		NonCubicBilinearAlgorithm s = strassen();
		NonCubicBilinearAlgorithm a = NonCubicBilinearAlgorithm.fromFactors(2, 2, 2,
				scaleColumn((SparseFactorMatrix) s.u(), 0, t), (SparseFactorMatrix) s.v(),
				scaleColumn((SparseFactorMatrix) s.w(), 0, new Rational(d, d.add(BigInteger.ONE))));
		ImportContributedSchemes.Gate g = ImportContributedSchemes.gate(a, null);
		assertThat(g.passed()).isTrue();
		assertThat(g.integer()).isFalse();
		assertThat(g.ternary()).isFalse();
		assertThat(g.fields()).doesNotContain("Z");
		assertThat(eu.solven.matmul.catalog.SchemeIO.isTernary(a)).isFalse();
		// Strassen itself stays integer and ternary.
		assertThat(ImportContributedSchemes.gate(s, null).ternary()).isTrue();
	}

	@Test
	public void the_exact_spot_check_survives_a_denominator_divisible_by_its_first_prime() {
		BigInteger q = BigInteger.valueOf(2_147_483_647L);
		BigInteger d = D_100.multiply(q);
		assertThat(Verifier.passesRandomMatmulSpotCheckExact(scaledStrassen(d, d))).isTrue();
		assertThat(Verifier.passesRandomMatmulSpotCheckExact(scaledStrassen(d, d.add(BigInteger.ONE)))).isFalse();
	}

	/**
	 * The rank-row reader picks the W orientation by spot-check. A file in Perminov's flatten
	 * (position {@code j·n+i} for {@code C[i][j]}) with values beyond the double range was read
	 * row-major (NaN passed the first try), then the exact proof refused the misread scheme.
	 */
	@Test
	public void rank_row_reader_picks_the_right_orientation_beyond_the_double_range(@TempDir Path dir) throws Exception {
		NonCubicBilinearAlgorithm a = scaledStrassen(D_HUGE, D_HUGE);
		StringBuilder sb = new StringBuilder("{\"n\":[2,2,2],\"m\":7");
		for (String key : new String[] { "u", "v", "w" }) {
			SparseFactorMatrix f = (SparseFactorMatrix) (key.equals("u") ? a.u() : key.equals("v") ? a.v() : a.w());
			sb.append(",\"").append(key).append("\":[");
			for (int k = 0; k < 7; k++) {
				List<String> entries = new ArrayList<>();
				f.forEachExactInColumn(k, (row, q) -> {
					// W in Perminov's flatten: our row i·p+j is his j·n+i (n = p = 2).
					int at = key.equals("w") ? (row % 2) * 2 + row / 2 : row;
					entries.add("[" + at + ",\"" + q + "\"]");
				});
				sb.append(k == 0 ? "" : ",").append("[").append(String.join(",", entries)).append("]");
			}
			sb.append("]");
		}
		sb.append("}");
		JsonNode root = new ObjectMapper().readTree(sb.toString());
		assertThat(RankRowSchemeJson.matches(root)).isTrue();
		NonCubicBilinearAlgorithm back = RankRowSchemeJson.read(root);
		assertThat(Verifier.isExactNonCubic(back)).isTrue();
	}

	@Test
	public void an_accepted_file_clears_its_refusals(@TempDir Path dir) throws Exception {
		Path file = dir.resolve("refusals.json");
		UpstreamRefusals ledger = UpstreamRefusals.load(file);
		ledger.refuse("avivorly/matmul-explicit-schemes", "r12/2x13x13-r245.json", "blob1", "gate: exact=false");
		ledger.refuse("avivorly/matmul-explicit-schemes", "r12/2x13x13-r245.json", "blob0", "older version");
		ledger.refuse("avivorly/matmul-explicit-schemes", "r12/2x12x14-r244.json", "blob2", "gate: exact=false");
		ledger.save();

		assertThat(ledger.clear("avivorly/matmul-explicit-schemes", "r12/2x13x13-r245.json")).isTrue();
		assertThat(ledger.clear("avivorly/matmul-explicit-schemes", "r12/2x13x13-r245.json")).isFalse();
		ledger.save();
		UpstreamRefusals reloaded = UpstreamRefusals.load(file);
		assertThat(reloaded.size()).isEqualTo(1);
		assertThat(reloaded.isRefused("avivorly/matmul-explicit-schemes", "r12/2x12x14-r244.json", "blob2")).isTrue();
	}
}
