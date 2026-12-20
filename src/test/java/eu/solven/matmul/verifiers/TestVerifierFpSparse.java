package eu.solven.matmul.verifiers;

import static org.assertj.core.api.Assertions.assertThat;

import java.util.Random;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.NonCubicBilinearAlgorithm;

/**
 * The sparse, slabbed F_p check must count exactly the wrong cells the dense quadruple loop counts
 * ({@link Verifier#residualNonCubicFpDense}), for exact schemes, broken ones, and every slab size
 * down to one U-index. It replaced the dense loop on 2026-12-16 (about 100 s per pinned import of a
 * dimension-30 scheme), and it decides which of F₂ / F₃ a scheme is stamped with: a wrong count in
 * either direction is a field over-claim or a hidden scheme.
 */
public class TestVerifierFpSparse {

	/** The naive ⟨n,m,p⟩ scheme, products scaled by rationals whose denominators are 2 and 3. */
	private static double[][][] naive(int n, int m, int p) {
		int r = n * m * p;
		double[][] u = new double[n * m][r], v = new double[m * p][r], w = new double[n * p][r];
		double[] a = { 1, -1, 2, 0.5, -3 }, b = { 1, 1.0 / 3.0, -2, 1 };
		int k = 0;
		for (int i = 0; i < n; i++) {
			for (int j = 0; j < m; j++) {
				for (int l = 0; l < p; l++) {
					double x = a[k % a.length], y = b[k % b.length];
					u[i * m + j][k] = x;
					v[j * p + l][k] = y;
					w[i * p + l][k] = 1.0 / (x * y);
					k++;
				}
			}
		}
		return new double[][][] { u, v, w };
	}

	private static void sameAsDense(int n, int m, int p, double[][][] f) {
		NonCubicBilinearAlgorithm alg = new NonCubicBilinearAlgorithm(n, m, p, f[0], f[1], f[2]);
		for (int prime : new int[] { 2, 3, 5, 7 }) {
			Verifier.FpReduction dense = Verifier.residualNonCubicFpDense(alg, prime);
			for (long slab : new long[] { 1, 37, 1L << 24 }) {
				assertThat(Verifier.residualNonCubicFp(alg, prime, slab)).as("p=%d slab=%d", prime, slab)
						.isEqualTo(dense);
			}
		}
	}

	@Test
	public void exact_and_unrepresentable_schemes_agree_with_the_dense_loop() {
		sameAsDense(3, 4, 5, naive(3, 4, 5));
		// 1/2 is not representable mod 2, 1/3 not mod 3: both paths must say "not representable".
		NonCubicBilinearAlgorithm alg = new NonCubicBilinearAlgorithm(3, 4, 5, naive(3, 4, 5)[0],
				naive(3, 4, 5)[1], naive(3, 4, 5)[2]);
		assertThat(Verifier.residualNonCubicFp(alg, 2).representable()).isFalse();
		assertThat(Verifier.residualNonCubicFp(alg, 3).representable()).isFalse();
		assertThat(Verifier.residualNonCubicFp(alg, 5).exact()).isTrue();
	}

	@Test
	public void broken_schemes_count_the_same_wrong_cells() {
		Random rnd = new Random(20261216);
		for (int trial = 0; trial < 20; trial++) {
			int n = 2 + rnd.nextInt(3), m = 2 + rnd.nextInt(3), p = 2 + rnd.nextInt(3);
			double[][][] f = naive(n, m, p);
			for (int e = 0; e < 1 + rnd.nextInt(4); e++) {
				double[][] mat = f[rnd.nextInt(3)];
				mat[rnd.nextInt(mat.length)][rnd.nextInt(mat[0].length)] = rnd.nextInt(5) - 2;
			}
			sameAsDense(n, m, p, f);
		}
	}
}
