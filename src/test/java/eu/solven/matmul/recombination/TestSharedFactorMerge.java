package eu.solven.matmul.recombination;

import static org.assertj.core.api.Assertions.assertThat;

import java.io.File;
import java.util.List;
import java.util.Optional;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.verifiers.Verifier;
import org.junit.jupiter.api.Test;
import tools.jackson.databind.json.JsonMapper;

/**
 * Shared-factor compression ({@link SharedFactorMerge}, {@code Lineage.MergeShared}): exact merges of
 * products sharing two factors, slice-rank reduction of a group sharing one, nothing done to a scheme
 * with no shared factor, and the lineage JSON round-trip.
 */
public class TestSharedFactorMerge {

	private static NonCubicBilinearAlgorithm strassen() throws java.io.IOException {
		return SchemeIO.read(new File("src/main/resources/catalog/schemes/known/section2/2x2x2-r7-strassen-db11bcc.json"));
	}

	/** The naive ⟨2,2,2⟩ with product (A00·B00 → C00) split in two halves: (u,v) shared, w halved. */
	@Test
	public void two_products_sharing_u_and_v_merge_into_one() {
		NonCubicBilinearAlgorithm naive = NonCubicBilinearAlgorithm.naive(2, 2, 2);
		double[][] u = naive.denseU(), v = naive.denseV(), w = naive.denseW();
		int r = naive.r;
		double[][] u2 = widen(u), v2 = widen(v), w2 = widen(w);
		// product 0 is u=e0, v=e0, w=e0 (C00 += A00 B00): split its w between columns 0 and r
		for (int i = 0; i < u.length; i++) u2[i][r] = u[i][0];
		for (int i = 0; i < v.length; i++) v2[i][r] = 2 * v[i][0]; // proportional, not equal
		for (int i = 0; i < w.length; i++) {
			w2[i][r] = w[i][0] / 4;
			w2[i][0] = w[i][0] / 2;
		}
		NonCubicBilinearAlgorithm split = new NonCubicBilinearAlgorithm(2, 2, 2, u2, v2, w2);
		assertThat(Verifier.isExactNonCubic(split)).isTrue();
		SharedFactorMerge.Result res = SharedFactorMerge.compressWithStats(split);
		assertThat(res.alg().r).isEqualTo(8);
		assertThat(res.stats().saved()).isEqualTo(1);
		assertThat(Verifier.isExactNonCubic(res.alg())).isTrue();
	}

	/**
	 * Three products sharing u with {@code v3 = v1 + v2}, {@code w3 = −(w1 + w2)}... added on top of a
	 * correct scheme as a zero sum would cancel to rank 0 — instead build a slice of rank 2 written with 3
	 * terms: {@code u⊗(v1⊗w1 + v2⊗w2 + (v1+v2)⊗w3)} = {@code u⊗(v1⊗(w1+w3) + v2⊗(w2+w3))}.
	 */
	@Test
	public void a_group_sharing_one_factor_shrinks_to_its_slice_rank() throws Exception {
		NonCubicBilinearAlgorithm s = strassen();
		// Strassen product 2 is A00·(B01 − B11) → C01 + C11. Rewrite it as three products sharing u.
		double[][] u = s.denseU(), v = s.denseV(), w = s.denseW();
		int r = s.r;
		double[][] u3 = new double[u.length][r + 2], v3 = new double[v.length][r + 2], w3 = new double[w.length][r + 2];
		for (int i = 0; i < u.length; i++) System.arraycopy(u[i], 0, u3[i], 0, r);
		for (int i = 0; i < v.length; i++) System.arraycopy(v[i], 0, v3[i], 0, r);
		for (int i = 0; i < w.length; i++) System.arraycopy(w[i], 0, w3[i], 0, r);
		int k = 2;
		double[] v1 = new double[4], v2 = new double[4], ww = new double[4];
		for (int i = 0; i < 4; i++) ww[i] = w[i][k];
		v1[1] = 1; // B01
		v2[3] = -1; // −B11  (v1 + v2 = Strassen's v)
		// v1⊗(w + x) + v2⊗(w + x) + (v1+v2)⊗(−x) = (v1+v2)⊗w, with x = e_C00
		double[] x = { 1, 0, 0, 0 };
		for (int i = 0; i < 4; i++) {
			v3[i][k] = v1[i];
			w3[i][k] = ww[i] + x[i];
			u3[i][r] = u[i][k];
			v3[i][r] = v2[i];
			w3[i][r] = ww[i] + x[i];
			u3[i][r + 1] = u[i][k];
			v3[i][r + 1] = v1[i] + v2[i];
			w3[i][r + 1] = -x[i];
		}
		NonCubicBilinearAlgorithm nine = new NonCubicBilinearAlgorithm(2, 2, 2, u3, v3, w3);
		assertThat(Verifier.isExactNonCubic(nine)).isTrue();
		// no two of the three share two factors: only the slice rank sees the saving
		NonCubicBilinearAlgorithm c = SharedFactorMerge.compress(nine);
		assertThat(c.r).isEqualTo(7);
		assertThat(Verifier.isExactNonCubic(c)).isTrue();
	}

	@Test
	public void a_scheme_without_shared_factors_is_unchanged() throws Exception {
		NonCubicBilinearAlgorithm s = strassen();
		NonCubicBilinearAlgorithm c = SharedFactorMerge.compress(s);
		assertThat(c.r).isEqualTo(7);
		assertThat(SchemeIO.contentHash(c)).isEqualTo(SchemeIO.contentHash(s));
	}

	@Test
	public void compress_is_deterministic() throws Exception {
		NonCubicBilinearAlgorithm naive = NonCubicBilinearAlgorithm.naive(2, 3, 2);
		assertThat(SchemeIO.contentHash(SharedFactorMerge.compress(naive)))
				.isEqualTo(SchemeIO.contentHash(SharedFactorMerge.compress(naive)));
	}

	/** The two-products case, recorded: the layer names the products, the axis and the exact scalars. */
	private static NonCubicBilinearAlgorithm splitNaive() {
		NonCubicBilinearAlgorithm naive = NonCubicBilinearAlgorithm.naive(2, 2, 2);
		double[][] u = naive.denseU(), v = naive.denseV(), w = naive.denseW();
		int r = naive.r;
		double[][] u2 = widen(u), v2 = widen(v), w2 = widen(w);
		for (int i = 0; i < u.length; i++) u2[i][r] = u[i][0];
		for (int i = 0; i < v.length; i++) v2[i][r] = 2 * v[i][0];
		for (int i = 0; i < w.length; i++) {
			w2[i][r] = w[i][0] / 4;
			w2[i][0] = w[i][0] / 2;
		}
		return new NonCubicBilinearAlgorithm(2, 2, 2, u2, v2, w2);
	}

	@Test
	public void recorded_steps_replay_to_the_compressed_scheme_and_reject_tampering() {
		NonCubicBilinearAlgorithm split = splitNaive();
		SharedFactorMerge.Result res = SharedFactorMerge.compressWithStats(split);
		assertThat(res.steps()).hasSize(1);
		SharedFactorMerge.Step st = res.steps().get(0);
		assertThat(st.saved()).isEqualTo(1);
		assertThat(st.groups()).hasSize(1);
		assertThat(st.groups().get(0).products()).containsExactly(0, 1, 8);
		NonCubicBilinearAlgorithm replayed = SharedFactorMerge.apply(split, st);
		assertThat(SchemeIO.contentHash(replayed)).isEqualTo(SchemeIO.contentHash(res.alg()));
		// a wrong scalar breaks the shared-direction check: replay refuses, it never re-derives
		SharedFactorMerge.Group g = st.groups().get(0);
		SharedFactorMerge.Group bad = new SharedFactorMerge.Group(g.axis(), g.products(),
				new eu.solven.matmul.Rational[] { eu.solven.matmul.Rational.ONE, eu.solven.matmul.Rational.of(3) },
				g.basisX(), g.basisY(), g.coefX(), g.coefY());
		org.assertj.core.api.Assertions
				.assertThatThrownBy(() -> SharedFactorMerge.apply(split, new SharedFactorMerge.Step(new int[0], List.of(bad))))
				.isInstanceOf(IllegalStateException.class);
	}

	@Test
	public void lineage_json_round_trips_mergeShared_with_its_decisions() throws Exception {
		NonCubicBilinearAlgorithm split = splitNaive();
		SharedFactorMerge.Result res = SharedFactorMerge.compressWithStats(split);
		Lineage.Node root = Lineage.mergeShared(new Lineage.Atom("2x2x2@abcdef0"), res.steps());
		String json = "{\"lineage\":" + Lineage.toJson(root) + "}";
		assertThat(json).contains("\"groups\"").contains("\"axis\":\"U\"").contains("\"products\":[0,1,8]");
		Optional<Lineage.Node> back = SchemeIO.readLineage(JsonMapper.builder().build().readTree(json));
		assertThat(back).isPresent();
		assertThat(back.get()).isInstanceOf(Lineage.MergeShared.class);
		assertThat(Lineage.toJson(back.get())).isEqualTo(Lineage.toJson(root));
		assertThat(Lineage.mergeSharedSavings(back.get())).isEqualTo(1);
		SharedFactorMerge.Step parsed = ((Lineage.MergeShared) back.get()).step();
		assertThat(SchemeIO.contentHash(SharedFactorMerge.apply(split, parsed)))
				.isEqualTo(SchemeIO.contentHash(res.alg()));
	}

	/**
	 * Strassen with its product {@code (A00+A11)(B00+B11)} split as {@code u⊗v⊗(w+e) + u'⊗v⊗e}, {@code u'} being
	 * {@code u} with one sign flipped: {@code u' ≡ u} mod 2, so the sum is {@code u⊗v⊗w} over GF(2) only (over ℚ
	 * it leaves {@code (u+u')⊗v⊗e}). An F₂-only rank-8 scheme, the shape of the 1,984 F₂-only stubs the rational
	 * planner could not touch.
	 */
	private static NonCubicBilinearAlgorithm f2OnlySplitStrassen() throws Exception {
		NonCubicBilinearAlgorithm s = strassen();
		double[][] u = s.denseU(), v = s.denseV(), w = s.denseW();
		int r = s.r, k = -1;
		for (int c = 0; c < r && k < 0; c++) {
			int nu = 0, nv = 0;
			boolean pos = true;
			for (int i = 0; i < 4; i++) {
				if (u[i][c] != 0) nu++;
				if (v[i][c] != 0) nv++;
				pos &= u[i][c] >= 0 && v[i][c] >= 0;
			}
			if (nu == 2 && nv == 2 && pos) k = c;
		}
		assertThat(k).as("Strassen's (A00+A11)(B00+B11)").isNotNegative();
		double[][] u2 = widen(u), v2 = widen(v), w2 = widen(w);
		int e = -1;
		for (int i = 0; i < 4 && e < 0; i++) if (w[i][k] == 0) e = i;
		boolean flipped = false;
		for (int i = 0; i < 4; i++) {
			u2[i][r] = u[i][k];
			if (!flipped && u[i][k] != 0) {
				u2[i][r] = -u[i][k];
				flipped = true;
			}
			v2[i][r] = v[i][k];
			w2[i][r] = i == e ? 1 : 0;
		}
		w2[e][k] += 1;
		return new NonCubicBilinearAlgorithm(2, 2, 2, u2, v2, w2);
	}

	/**
	 * Characteristic 2 ({@code compressWithStats(a, 2)}): products whose factors coincide only mod 2 merge, the
	 * layer records {@code "mod":2}, round-trips through the lineage JSON and replays. The rational pass sees
	 * nothing to merge, and must not be what an F₂-only scheme is compressed with (its identity holds mod 2 only).
	 */
	@Test
	public void an_f2_only_scheme_merges_in_characteristic_2() throws Exception {
		NonCubicBilinearAlgorithm split = f2OnlySplitStrassen();
		assertThat(split.r).isEqualTo(8);
		assertThat(Verifier.passesRandomMatmulSpotCheckFp(split, 2)).as("valid over F2").isTrue();
		assertThat(Verifier.passesRandomMatmulSpotCheck(split)).as("not valid over Q").isFalse();
		assertThat(SharedFactorMerge.compressWithStats(split).alg().r).as("the rational pass").isEqualTo(8);

		SharedFactorMerge.Result res = SharedFactorMerge.compressWithStats(split, 2);
		assertThat(res.alg().r).isEqualTo(7);
		assertThat(res.steps()).allSatisfy(st -> assertThat(st.mod()).isEqualTo(2));
		assertThat(Verifier.passesRandomMatmulSpotCheckFp(res.alg(), 2)).isTrue();

		Lineage.Node root = Lineage.mergeShared(new Lineage.Atom("2x2x2@abcdef0"), res.steps());
		String json = "{\"lineage\":" + Lineage.toJson(root) + "}";
		assertThat(json).contains("\"mod\":2");
		Lineage.Node back = SchemeIO.readLineage(JsonMapper.builder().build().readTree(json)).orElseThrow();
		assertThat(Lineage.toJson(back)).isEqualTo(Lineage.toJson(root));
		NonCubicBilinearAlgorithm replayed = split;
		java.util.List<Lineage.MergeShared> layers = new java.util.ArrayList<>();
		for (Lineage.Node n = back; n instanceof Lineage.MergeShared ms; n = ms.child()) layers.add(0, ms);
		for (Lineage.MergeShared ms : layers) replayed = SharedFactorMerge.apply(replayed, ms.step());
		assertThat(SchemeIO.contentHash(replayed)).isEqualTo(SchemeIO.contentHash(res.alg()));
	}

	/** A coefficient with an even denominator has no value in GF(2): the pass refuses, it does not guess. */
	@Test
	public void characteristic_2_refuses_a_denominator_of_2() {
		NonCubicBilinearAlgorithm split = splitNaive(); // carries w/2 and w/4
		org.assertj.core.api.Assertions.assertThatThrownBy(() -> SharedFactorMerge.compressWithStats(split, 2))
				.isInstanceOf(ArithmeticException.class);
		// …while GF(3) inverts 2 and 4 and still finds the shared pair
		assertThat(SharedFactorMerge.compressWithStats(split, 3).alg().r).isEqualTo(8);
	}

	private static double[][] widen(double[][] m) {
		double[][] out = new double[m.length][m[0].length + 1];
		for (int i = 0; i < m.length; i++) System.arraycopy(m[i], 0, out[i], 0, m[i].length);
		return out;
	}
}
