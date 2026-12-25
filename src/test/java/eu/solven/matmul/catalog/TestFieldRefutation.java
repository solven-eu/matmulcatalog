package eu.solven.matmul.catalog;

import static org.assertj.core.api.Assertions.assertThat;

import java.util.List;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.ComplexNonCubicBilinearAlgorithm;
import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.verifiers.Verifier;

/**
 * The {@code fields_not} rule ({@link FieldRefutation}): a refuted field is a proof from the scheme's
 * own coefficients, never the complement of {@code fields[]}.
 */
public class TestFieldRefutation {

	private static final List<String> ALL = FieldRefutation.UNIVERSE;

	/** Strassen ⟨2,2,2⟩:7, U/V/W as [dim][r], row-major A/B/C flattening. */
	public static double[][][] strassen() {
		// A11=0 A12=1 A21=2 A22=3 (same for B, C).
		double[][] u = new double[4][7], v = new double[4][7], w = new double[4][7];
		// M1=(A11+A22)(B11+B22)
		u[0][0] = 1; u[3][0] = 1; v[0][0] = 1; v[3][0] = 1;
		// M2=(A21+A22)B11
		u[2][1] = 1; u[3][1] = 1; v[0][1] = 1;
		// M3=A11(B12-B22)
		u[0][2] = 1; v[1][2] = 1; v[3][2] = -1;
		// M4=A22(B21-B11)
		u[3][3] = 1; v[2][3] = 1; v[0][3] = -1;
		// M5=(A11+A12)B22
		u[0][4] = 1; u[1][4] = 1; v[3][4] = 1;
		// M6=(A21-A11)(B11+B12)
		u[2][5] = 1; u[0][5] = -1; v[0][5] = 1; v[1][5] = 1;
		// M7=(A12-A22)(B21+B22)
		u[1][6] = 1; u[3][6] = -1; v[2][6] = 1; v[3][6] = 1;
		// C11=M1+M4-M5+M7, C12=M3+M5, C21=M2+M4, C22=M1-M2+M3+M6
		w[0][0] = 1; w[0][3] = 1; w[0][4] = -1; w[0][6] = 1;
		w[1][2] = 1; w[1][4] = 1;
		w[2][1] = 1; w[2][3] = 1;
		w[3][0] = 1; w[3][1] = -1; w[3][2] = 1; w[3][5] = 1;
		return new double[][][] { u, v, w };
	}

	/** Strassen with product 0 rescaled: U column ×(1/s), W column ×s — still exact over Q. */
	public static NonCubicBilinearAlgorithm scaled(double s) {
		double[][][] f = strassen();
		for (double[] row : f[0]) row[0] /= s;
		for (double[] row : f[2]) row[0] *= s;
		return new NonCubicBilinearAlgorithm(2, 2, 2, f[0], f[1], f[2]);
	}

	@Test
	public void strassen_refutes_nothing() {
		NonCubicBilinearAlgorithm alg = scaled(1);
		assertThat(Verifier.isExactNonCubic(alg)).isTrue();
		FieldRefutation.Verdict v = FieldRefutation.refute(alg, ALL, true);
		assertThat(v.refuted()).isEmpty();
		assertThat(v.overclaims()).isEmpty();
		// Even with no claim at all, nothing is refuted (the residuals run and pass).
		assertThat(FieldRefutation.refute(alg, List.of(), false).refuted()).isEmpty();
	}

	@Test
	public void half_scaled_strassen_refutes_Z_and_F2_not_F3() {
		NonCubicBilinearAlgorithm alg = scaled(2);
		assertThat(Verifier.isExactNonCubic(alg)).isTrue();
		FieldRefutation.Verdict v = FieldRefutation.refute(alg, List.of("Q", "R", "C"), false);
		assertThat(v.refuted()).containsExactly("F2", "Z");
		assertThat(v.fieldsNot(List.of("Q", "R", "C"))).containsExactly("F2", "Z");
		// F3 is valid (2⁻¹ ≡ 2 mod 3): verified when claimed, no over-claim.
		assertThat(FieldRefutation.refute(alg, List.of("F3", "Q", "R", "C"), true).overclaims()).isEmpty();
	}

	@Test
	public void third_scaled_strassen_refutes_Z_and_F3_not_F2() {
		NonCubicBilinearAlgorithm alg = scaled(3);
		FieldRefutation.Verdict v = FieldRefutation.refute(alg, List.of("Q", "R", "C"), false);
		assertThat(v.refuted()).containsExactly("F3", "Z");
		assertThat(FieldRefutation.refute(alg, List.of("F2", "Q", "R", "C"), true).overclaims()).isEmpty();
	}

	@Test
	public void overclaim_is_reported_not_hidden() {
		// The orly-style bug: a 1/2-coefficient scheme stamped with every field.
		FieldRefutation.Verdict v = FieldRefutation.refute(scaled(2), ALL, false);
		assertThat(v.overclaims()).containsExactly("F2", "Z");
		// fields_not never repeats a claimed field (fields ∩ fields_not = ∅).
		assertThat(v.fieldsNot(ALL)).isEmpty();
	}

	@Test
	public void mod2_only_scheme_refutes_every_characteristic_0_field_and_F3() {
		// Strassen with every -1 turned into +1: identical mod 2, wrong over Q and mod 3.
		double[][][] f = strassen();
		for (double[][] m : f) for (double[] row : m) for (int k = 0; k < row.length; k++) row[k] = Math.abs(row[k]);
		NonCubicBilinearAlgorithm alg = new NonCubicBilinearAlgorithm(2, 2, 2, f[0], f[1], f[2]);
		FieldRefutation.Verdict v = FieldRefutation.refute(alg, List.of("F2"), false);
		assertThat(v.refuted()).containsExactly("F3", "Z", "Q", "R", "C");
	}

	@Test
	public void claimed_field_is_not_residual_checked_without_verifyClaims() {
		// Same mod-2-only scheme, wrongly claiming F3: without verifyClaims the claim is taken as
		// given (no refutation, no over-claim); with it, the over-claim surfaces.
		double[][][] f = strassen();
		for (double[][] m : f) for (double[] row : m) for (int k = 0; k < row.length; k++) row[k] = Math.abs(row[k]);
		NonCubicBilinearAlgorithm alg = new NonCubicBilinearAlgorithm(2, 2, 2, f[0], f[1], f[2]);
		assertThat(FieldRefutation.refute(alg, List.of("F2", "F3"), false).refuted()).doesNotContain("F3");
		assertThat(FieldRefutation.refute(alg, List.of("F2", "F3"), true).overclaims()).containsExactly("F3");
	}

	@Test
	public void complex_coefficient_refutes_Z_Q_R_but_never_C() {
		double[][][] f = strassen();
		double[][] zeroU = new double[4][7], zeroV = new double[4][7], zeroW = new double[4][7];
		zeroU[0][0] = 0.5; // an imaginary part somewhere
		ComplexNonCubicBilinearAlgorithm alg = new ComplexNonCubicBilinearAlgorithm(2, 2, 2, f[0], zeroU, f[1], zeroV,
				f[2], zeroW);
		FieldRefutation.Verdict v = FieldRefutation.refute(alg, List.of("C"));
		assertThat(v.refuted()).containsExactly("Z", "Q", "R");
	}

	@Test
	public void numerical_double_refutes_no_prime_field() {
		double[][][] f = strassen();
		f[0][0][0] = Math.sqrt(2); // not a rational the catalog can name
		NonCubicBilinearAlgorithm alg = new NonCubicBilinearAlgorithm(2, 2, 2, f[0], f[1], f[2]);
		FieldRefutation.Verdict v = FieldRefutation.refute(alg, List.of(), false);
		assertThat(v.refuted()).containsExactly("Z");
	}
}
