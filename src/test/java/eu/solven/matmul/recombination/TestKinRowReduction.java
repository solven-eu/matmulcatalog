package eu.solven.matmul.recombination;

import static org.assertj.core.api.Assertions.assertThat;

import java.util.ArrayList;
import java.util.List;

import eu.solven.matmul.Rational;
import org.junit.jupiter.api.Test;

/**
 * The exact pieces of {@link KinRowReduction}: the constraint space (column and dual constraints solved
 * by an invertible matrix, contradictions refused) and the rank-one factor split.
 */
public class TestKinRowReduction {

	private static Rational[] vec(long... xs) {
		Rational[] r = new Rational[xs.length];
		for (int i = 0; i < xs.length; i++) r[i] = Rational.of(xs[i]);
		return r;
	}

	@Test
	public void space_meets_column_and_dual_constraints() {
		KinRowReduction.Space s = new KinRowReduction.Space(3);
		assertThat(s.addCol(0, vec(1, 1, 0))).isTrue();
		assertThat(s.addDual(2, vec(1, -1, 1))).isTrue();
		Rational[][] X = s.solve();
		assertThat(X).isNotNull();
		// column 0 ∝ (1,1,0); the dual g is orthogonal to columns 0 and 1, not to column 2
		assertThat(KinRowReduction.parallel(X[0], vec(1, 1, 0))).isTrue();
		Rational[] g = vec(1, -1, 1);
		assertThat(KinRowReduction.dot(X[0], g).isZero()).isTrue();
		assertThat(KinRowReduction.dot(X[1], g).isZero()).isTrue();
		assertThat(KinRowReduction.dot(X[2], g).isZero()).isFalse();
		KinRowReduction.Echelon e = new KinRowReduction.Echelon(3);
		for (Rational[] c : X) assertThat(e.add(c)).isTrue();
	}

	@Test
	public void space_refuses_a_contradiction() {
		KinRowReduction.Space s = new KinRowReduction.Space(2);
		s.addCol(0, vec(1, 0));
		s.addDual(1, vec(1, 0)); // g must be orthogonal to column 0 = e0: impossible
		assertThat(s.solve()).isNull();
		KinRowReduction.Space t = new KinRowReduction.Space(2);
		t.addCol(0, vec(1, 0));
		assertThat(t.addCol(0, vec(0, 1))).isFalse();
	}

	@Test
	public void rank_one_split_is_exact_and_refuses_rank_two() {
		// 2×3 factor [[2,4,0],[1,2,0]] = (2,1)ᵀ ⊗ (1,2,0)
		SharedFactorMerge.Vec x = new SharedFactorMerge.Vec(new int[] { 0, 1, 3, 4 }, vec(2, 4, 1, 2));
		KinRowReduction.Outer o = KinRowReduction.rankOne(x, 2, 3);
		assertThat(o).isNotNull();
		List<Rational> prod = new ArrayList<>();
		for (int i = 0; i < 2; i++) for (int j = 0; j < 3; j++) prod.add(o.left()[i].multiply(o.right()[j]));
		assertThat(prod).containsExactly(vec(2, 4, 0, 1, 2, 0));
		SharedFactorMerge.Vec y = new SharedFactorMerge.Vec(new int[] { 0, 4 }, vec(1, 1));
		assertThat(KinRowReduction.rankOne(y, 2, 3)).isNull();
	}
}
