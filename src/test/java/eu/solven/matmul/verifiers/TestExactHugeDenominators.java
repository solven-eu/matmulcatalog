package eu.solven.matmul.verifiers;

import static org.assertj.core.api.Assertions.assertThat;

import java.io.File;
import java.math.BigInteger;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.Rational;
import eu.solven.matmul.SparseFactorMatrix;
import eu.solven.matmul.catalog.SchemeIO;

/**
 * Issue #73: Aviv Orly's ⟨2,m,n⟩ schemes carry {@code w} coefficients with ~100-digit
 * denominators. With {@code double} storage the exact gate saw rounded values and refused
 * correct schemes. A scheme that needs such a denominator must read, verify, hash and write
 * EXACTLY. This builds one: Strassen ⟨2,2,2⟩ with product 0 scaled by {@code d} in U and by
 * {@code 1/d} in W, for a 100-digit {@code d}. In {@code double}, {@code d·(1/d) ≠ 1}.
 */
public class TestExactHugeDenominators {

	static final BigInteger D = new BigInteger("1992140206517810423693653943727836345510943827562963530651011033139611901925304899132662275410644525294");

	static NonCubicBilinearAlgorithm strassen() {
		try {
			return eu.solven.matmul.catalog.Compositions.loadScheme("strassen-2x2x2_m7.json");
		} catch (java.io.IOException e) {
			throw new java.io.UncheckedIOException(e);
		}
	}

	static NonCubicBilinearAlgorithm scaledStrassen() {
		NonCubicBilinearAlgorithm s = strassen();
		Rational up = new Rational(D, BigInteger.ONE), down = new Rational(BigInteger.ONE, D);
		return NonCubicBilinearAlgorithm.fromFactors(2, 2, 2, scaleColumn((SparseFactorMatrix) s.u(), 0, up),
				(SparseFactorMatrix) s.v(), scaleColumn((SparseFactorMatrix) s.w(), 0, down));
	}

	static SparseFactorMatrix scaleColumn(SparseFactorMatrix f, int col, Rational by) {
		int[][] rows = new int[f.cols()][];
		Rational[][] vals = new Rational[f.cols()][];
		for (int k = 0; k < f.cols(); k++) {
			java.util.List<Integer> r = new java.util.ArrayList<>();
			java.util.List<Rational> v = new java.util.ArrayList<>();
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
	public void a_100_digit_denominator_verifies_exactly() {
		assertThat(Verifier.exactDiscrepancyNonCubic(scaledStrassen(), 0)).isNull();
	}

	@Test
	public void a_100_digit_denominator_round_trips_through_json() throws Exception {
		NonCubicBilinearAlgorithm a = scaledStrassen();
		for (boolean sparse : new boolean[] { false, true }) {
			String json = sparse ? SchemeIO.toJsonSparse(a) : SchemeIO.toJson(a, null, null);
			assertThat(json).contains("\"1/" + D + "\"");
			NonCubicBilinearAlgorithm back = SchemeIO.read(json);
			assertThat(SchemeIO.contentHash(back)).isEqualTo(SchemeIO.contentHash(a));
			assertThat(((SparseFactorMatrix) back.w()).exact(0, 0).den()).isEqualTo(D);
			assertThat(Verifier.exactDiscrepancyNonCubic(back, 0)).isNull();
		}
	}

	@Test
	public void the_same_scheme_off_by_one_in_the_denominator_is_refused() {
		NonCubicBilinearAlgorithm s = strassen();
		NonCubicBilinearAlgorithm wrong = NonCubicBilinearAlgorithm.fromFactors(2, 2, 2,
				scaleColumn((SparseFactorMatrix) s.u(), 0, new Rational(D, BigInteger.ONE)), (SparseFactorMatrix) s.v(),
				scaleColumn((SparseFactorMatrix) s.w(), 0, new Rational(BigInteger.ONE, D.add(BigInteger.ONE))));
		// d/(d+1) and 1 are the same double: only exact storage tells them apart.
		assertThat(Verifier.exactDiscrepancyNonCubic(wrong, 0)).isNotNull();
	}

	/** The five schemes of issue #73, when downloaded to {@code target/aviv73} (not committed: CC BY, ~10 MB). */
	@Test
	public void issue_73_schemes_verify_exactly_when_present() throws Exception {
		File dir = new File("target/aviv73");
		File[] files = dir.listFiles((d, n) -> n.endsWith(".json"));
		org.junit.jupiter.api.Assumptions.assumeTrue(files != null && files.length > 0, "target/aviv73 not downloaded");
		for (File f : files) {
			NonCubicBilinearAlgorithm a = SchemeIO.read(f);
			String why = Verifier.exactDiscrepancyNonCubic(a, 0);
			System.out.println(f.getName() + " ⟨" + a.n + "," + a.m + "," + a.p + "⟩:" + a.r + " exact="
					+ (why == null) + " maxDenDigits=" + maxDenDigits(a) + (why == null ? "" : " " + why));
			assertThat(why).as(f.getName()).isNull();
		}
	}

	static int maxDenDigits(NonCubicBilinearAlgorithm a) {
		int best = 1;
		for (var f : new eu.solven.matmul.FactorMatrix[] { a.u(), a.v(), a.w() }) {
			best = Math.max(best, ((SparseFactorMatrix) f).denominator().toString().length());
		}
		return best;
	}
}
