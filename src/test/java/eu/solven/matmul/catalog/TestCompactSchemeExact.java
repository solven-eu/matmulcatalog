package eu.solven.matmul.catalog;

import static org.assertj.core.api.Assertions.assertThat;

import java.math.BigInteger;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.Rational;
import eu.solven.matmul.verifiers.Verifier;

/**
 * The parse cache ({@link CompactScheme}) must hand back exactly what it was given. It packed every
 * integer scheme as doubles, so an integer above 2^53 came back rounded: Aviv Orly's Z pins hold
 * 90-digit integers, and the closure of 2027-01-02 (schemes#50) stamped 4 concat stubs built on a
 * cached pin with the hash of rounded, no longer valid matrices (e.g. 2x18x27-r700: stamped 2e42277,
 * exact replay fe6333d). Silent: same rank, a valid-looking hash.
 */
public class TestCompactSchemeExact {

	/**
	 * The naive ⟨2,2,2⟩ plus three products that cancel exactly: {@code (c+1)·a⊗b⊗c₀ − c·a⊗b⊗c₀ − a⊗b⊗c₀} with
	 * {@code c = 10^30}. In doubles c and c+1 round to the same value, the three no longer cancel, and the
	 * scheme is wrong by one term: a cache that rounds is caught by the validity check, not only the hash.
	 */
	private static NonCubicBilinearAlgorithm withHugeIntegers() {
		NonCubicBilinearAlgorithm s = NonCubicBilinearAlgorithm.naive(2, 2, 2);
		Rational c = new Rational(BigInteger.TEN.pow(30), BigInteger.ONE);
		Rational[][] u = grid(s.u()), v = grid(s.v()), w = grid(s.w());
		u = extend(u, 0, c.add(Rational.ONE));
		v = extend(v, 0, Rational.ONE);
		w = extend(w, 0, Rational.ONE);
		u = extend(u, 0, c);
		v = extend(v, 0, Rational.ONE.negate());
		w = extend(w, 0, Rational.ONE);
		u = extend(u, 0, Rational.ONE);
		v = extend(v, 0, Rational.ONE.negate());
		w = extend(w, 0, Rational.ONE);
		return NonCubicBilinearAlgorithm.fromExactDense(2, 2, 2, u, v, w);
	}

	@Test
	void a_huge_integer_scheme_survives_the_cache() {
		NonCubicBilinearAlgorithm a = withHugeIntegers();
		assertThat(Verifier.spotCheckFailuresOverFields(a, java.util.List.of("Q"))).as("the fixture is a valid scheme").isEmpty();
		NonCubicBilinearAlgorithm back = CompactScheme.of(a).expand();
		assertThat(SchemeIO.contentHash(back)).as("the cached copy is the same scheme")
				.isEqualTo(SchemeIO.contentHash(a));
		assertThat(Verifier.spotCheckFailuresOverFields(back, java.util.List.of("Q"))).as("and still valid").isEmpty();
		assertThat(CompactScheme.notDoubleExact(a.u())).as("10^30 needs the big layout").isTrue();
	}

	@Test
	void small_integer_schemes_still_pack_as_doubles() {
		NonCubicBilinearAlgorithm s = NonCubicBilinearAlgorithm.naive(3, 3, 3);
		assertThat(CompactScheme.notDoubleExact(s.u())).isFalse();
		assertThat(SchemeIO.contentHash(CompactScheme.of(s).expand())).isEqualTo(SchemeIO.contentHash(s));
	}

	private static Rational[][] grid(eu.solven.matmul.FactorMatrix f) {
		Rational[][] g = new Rational[f.rows()][f.cols()];
		for (int i = 0; i < f.rows(); i++) for (int k = 0; k < f.cols(); k++) g[i][k] = Rational.of(Math.round(f.get(i, k)));
		return g;
	}

	/** {@code g} with one more column: a copy of column {@code k} times {@code c}. */
	private static Rational[][] extend(Rational[][] g, int k, Rational c) {
		Rational[][] out = new Rational[g.length][g[0].length + 1];
		for (int i = 0; i < g.length; i++) {
			System.arraycopy(g[i], 0, out[i], 0, g[i].length);
			out[i][g[i].length] = g[i][k].multiply(c);
		}
		return out;
	}
}
