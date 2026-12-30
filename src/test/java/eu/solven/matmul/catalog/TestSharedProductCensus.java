package eu.solven.matmul.catalog;

import static org.assertj.core.api.Assertions.assertThat;

import java.io.IOException;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.verifiers.Verifier;

/**
 * {@link SharedProductCensus} on schemes whose savings are known by construction: Strassen with one
 * product split so that the split halves are kin (same (u,v)), share (u,w), or form a rank-deficient
 * three-term slice with no two-factor coincidence at all; a dead product; a pair that cancels mod 2.
 */
class TestSharedProductCensus {

	private static NonCubicBilinearAlgorithm strassen() throws IOException {
		return SchemeIO.read(SchemeResolver.byHint("src/main/resources/catalog/schemes/known/section2/strassen-2x2x2_m7_a18.json"));
	}

	/** Strassen's product 0 replaced by {@code terms} rank-one terms (u, v, w columns given whole). */
	@SuppressWarnings("deprecation")
	private static NonCubicBilinearAlgorithm replaceProduct0(NonCubicBilinearAlgorithm s, double[][][] terms) {
		double[][] u = s.denseU(), v = s.denseV(), w = s.denseW();
		int r = s.r - 1 + terms.length;
		double[][] U = new double[u.length][r], V = new double[v.length][r], W = new double[w.length][r];
		for (int k = 1; k < s.r; k++) {
			for (int i = 0; i < u.length; i++) U[i][k - 1] = u[i][k];
			for (int i = 0; i < v.length; i++) V[i][k - 1] = v[i][k];
			for (int i = 0; i < w.length; i++) W[i][k - 1] = w[i][k];
		}
		for (int t = 0; t < terms.length; t++) {
			int k = s.r - 1 + t;
			for (int i = 0; i < u.length; i++) U[i][k] = terms[t][0][i];
			for (int i = 0; i < v.length; i++) V[i][k] = terms[t][1][i];
			for (int i = 0; i < w.length; i++) W[i][k] = terms[t][2][i];
		}
		return new NonCubicBilinearAlgorithm(s.n, s.m, s.p, U, V, W);
	}

	@SuppressWarnings("deprecation")
	private static double[] col(double[][] f, int k) {
		double[] c = new double[f.length];
		for (int i = 0; i < f.length; i++) c[i] = f[i][k];
		return c;
	}

	private static double[] lin(double a, double[] x, double b, double[] y) {
		double[] o = new double[x.length];
		for (int i = 0; i < x.length; i++) o[i] = a * x[i] + b * y[i];
		return o;
	}

	/** A unit vector not proportional to {@code x}. */
	private static double[] other(double[] x) {
		for (int i = 0; i < x.length; i++) {
			double[] e = new double[x.length];
			e[i] = 1;
			boolean prop = true;
			for (int j = 0; j < x.length; j++) if (j != i && x[j] != 0) prop = false;
			if (!prop) return e;
		}
		throw new IllegalStateException();
	}

	@Test
	void published_schemes_have_nothing_to_merge() throws IOException {
		assertThat(SharedProductCensus.of(strassen()).mergeable()).isZero();
		assertThat(SharedProductCensus.of(NonCubicBilinearAlgorithm.naive(2, 3, 4)).mergeable()).isZero();
	}

	@SuppressWarnings("deprecation")
	@Test
	void kin_pair_same_u_and_v_saves_one() throws IOException {
		NonCubicBilinearAlgorithm s = strassen();
		double[] u = col(s.denseU(), 0), v = col(s.denseV(), 0), w = col(s.denseW(), 0);
		double[] half = lin(0.5, w, 0, w);
		NonCubicBilinearAlgorithm a = replaceProduct0(s, new double[][][] { { u, v, half }, { u, v, half } });
		assertThat(Verifier.isExactNonCubic(a)).isTrue();
		SharedProductCensus.Result c = SharedProductCensus.of(a);
		assertThat(c.pairsUv()).isEqualTo(1);
		assertThat(c.mergeable()).isEqualTo(1);
		assertThat(a.r - c.mergeable()).isEqualTo(7);
	}

	@SuppressWarnings("deprecation")
	@Test
	void shared_u_and_w_saves_one() throws IOException {
		NonCubicBilinearAlgorithm s = strassen();
		double[] u = col(s.denseU(), 0), v = col(s.denseV(), 0), w = col(s.denseW(), 0);
		double[] e = other(v);
		NonCubicBilinearAlgorithm a = replaceProduct0(s,
				new double[][][] { { u, lin(1, v, -1, e), w }, { u, e, w } });
		assertThat(Verifier.isExactNonCubic(a)).isTrue();
		SharedProductCensus.Result c = SharedProductCensus.of(a);
		assertThat(c.pairsUv()).isZero();
		assertThat(c.pairsUw()).isEqualTo(1);
		assertThat(c.mergeable()).isEqualTo(1);
	}

	/** v⊗w = ½(v+e)⊗(w+f) + ½(v−e)⊗(w−f) − e⊗f: no two terms share a second factor, the slice has rank 1. */
	@SuppressWarnings("deprecation")
	@Test
	void three_term_slice_of_rank_one_saves_two_without_any_pair() throws IOException {
		NonCubicBilinearAlgorithm s = strassen();
		double[] u = col(s.denseU(), 0), v = col(s.denseV(), 0), w = col(s.denseW(), 0);
		double[] e = other(v), f = other(w);
		NonCubicBilinearAlgorithm a = replaceProduct0(s, new double[][][] {
				{ lin(0.5, u, 0, u), lin(1, v, 1, e), lin(1, w, 1, f) },
				{ lin(0.5, u, 0, u), lin(1, v, -1, e), lin(1, w, -1, f) },
				{ lin(-1, u, 0, u), e, f } });
		assertThat(Verifier.isExactNonCubic(a)).isTrue();
		SharedProductCensus.Result c = SharedProductCensus.of(a);
		assertThat(c.pairsUv() + c.pairsUw() + c.pairsVw()).as("no two-factor coincidence").isZero();
		assertThat(c.sliceSaved()[0]).as("the U slice has rank 1: 3 products → 1").isEqualTo(2);
		assertThat(c.mergeable()).isEqualTo(2);
		assertThat(c.bestAxis()).isEqualTo("U");
	}

	@SuppressWarnings("deprecation")
	@Test
	void a_dead_product_is_counted() throws IOException {
		NonCubicBilinearAlgorithm s = strassen();
		double[] u = col(s.denseU(), 0), v = col(s.denseV(), 0), w = col(s.denseW(), 0);
		NonCubicBilinearAlgorithm a = replaceProduct0(s,
				new double[][][] { { u, v, w }, { new double[u.length], v, w } });
		SharedProductCensus.Result c = SharedProductCensus.of(a);
		assertThat(c.dead()).isEqualTo(1);
		assertThat(c.mergeable()).isEqualTo(1);
	}

	/** Two copies of one product sum to 0 mod 2: over F₂ the pair's slice has rank 0, both go. */
	@SuppressWarnings("deprecation")
	@Test
	void over_f2_a_doubled_product_vanishes() throws IOException {
		NonCubicBilinearAlgorithm s = strassen();
		double[] u = col(s.denseU(), 0), v = col(s.denseV(), 0), w = col(s.denseW(), 0);
		double[] u1 = col(s.denseU(), 1), v1 = col(s.denseV(), 1), w1 = col(s.denseW(), 1);
		NonCubicBilinearAlgorithm a = replaceProduct0(s,
				new double[][][] { { u, v, w }, { u1, v1, w1 }, { u1, v1, w1 } });
		assertThat(Verifier.isExactNonCubicF2(a)).isTrue();
		SharedProductCensus.Result f2 = SharedProductCensus.of(a, 2);
		assertThat(f2.charP()).isEqualTo(2);
		assertThat(f2.mergeable()).isEqualTo(2);
	}

	@Test
	void stamped_bud_classes_round_trip_to_the_expanded_profile() throws IOException {
		NonCubicBilinearAlgorithm a = NonCubicBilinearAlgorithm.naive(2, 3, 4);
		tools.jackson.databind.node.ObjectNode root = tools.jackson.databind.json.JsonMapper.builder().build()
				.createObjectNode();
		root.put("m", a.r);
		root.set("bud_classes", tools.jackson.databind.json.JsonMapper.builder().build()
				.valueToTree(ProvenMetrics.budClasses(a)));
		LineageBudInference.Profile stamped = ProvenMetrics.profileOf(root);
		LineageBudInference.Profile expanded = LineageBudInference.fromExpanded(a);
		assertThat(stamped.uClasses()).containsExactly(expanded.uClasses());
		assertThat(stamped.vClasses()).containsExactly(expanded.vClasses());
		assertThat(stamped.wClasses()).containsExactly(expanded.wClasses());
		assertThat(LineageBudInference.naive(2, 3, 4).uClasses()).containsExactly(expanded.uClasses());
		assertThat(LineageBudInference.naive(2, 3, 4).wClasses()).containsExactly(expanded.wClasses());
	}
}
