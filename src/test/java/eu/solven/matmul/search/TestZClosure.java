package eu.solven.matmul.search;

import static org.assertj.core.api.Assertions.assertThat;

import java.nio.file.Path;
import java.util.Comparator;
import java.util.List;
import java.util.Optional;
import java.util.Set;

import org.junit.jupiter.api.BeforeAll;
import org.junit.jupiter.api.Test;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.FieldRefutation;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.recombination.BlockSplitSearch;
import eu.solven.matmul.recombination.Recombination;
import eu.solven.matmul.verifiers.Verifier;

/**
 * Two silent losses of the Z concat/Kron closure (2026-12-31), both "WIN" or "no materialisable strategy"
 * lines with nothing written:
 * <ul>
 * <li>a Z stub may carry Z from its integer coefficients while a leaf is rational (⟨15,20,20⟩:3471 stands on
 * AlphaEvolve's ⟨2,4,5⟩:32, whose halves cancel). Over Z that leaf dangled, the stub "did not replay" and
 * every Z concat through it was skipped (⟨17,20,20⟩, ⟨19,20,20⟩, ⟨14,16,25⟩, ⟨14,16,27⟩). Fix: a Z lookup
 * replays a char-0 stub over Q, as F2 / F3 lookups already did ({@code FieldAwareLookup.replayFieldFor});</li>
 * <li>for cubes above the materialise cap the materialiser offers the DIS09 / LITA formula cubes, which are
 * rational (fields_not Z) but pass the real-valued spot-check: a Z sweep "won" ⟨18,18,18⟩ … ⟨31,31,31⟩ with
 * them, found the file already on disk, wrote nothing, and Z stayed naive at nine cubes. Fix: over Z,
 * {@code verifies()} also requires integer coefficients.</li>
 * </ul>
 * Bounds are upper bounds (≤).
 */
public class TestZClosure {
	private static FieldAwareLookup z;

	@BeforeAll
	static void setUp() {
		z = new FieldAwareLookup("Z");
	}

	private static RecursiveMaterialiser concatKron() {
		Recombination.SotaResolver diskSota = (a, b, c) -> {
			if (a == 0 || b == 0 || c == 0) return 0;
			if (a == 1) return b * c;
			if (b == 1) return a * c;
			if (c == 1) return a * b;
			return z.findRank(a, b, c);
		};
		List<BlockSplitSearch.NamedBase> pool = BlockSplitSearch.rootPool().stream()
				.filter(nb -> nb.base().n == 2 && nb.base().m == 2 && nb.base().p == 2).toList();
		RecursiveMaterialiser m = new RecursiveMaterialiser(z, pool, diskSota, null, false, false, true, true);
		m.setStrategies(Set.of(RecursiveMaterialiser.STRAT_CONCAT, RecursiveMaterialiser.STRAT_KRONECKER));
		return m;
	}

	@Test
	public void a_z_stub_over_a_rational_leaf_replays_under_the_z_lookup() throws Exception {
		Path best = z.findFiles(15, 20, 20).stream()
				.min(Comparator.comparingInt(p -> {
					try {
						return SchemeIO.parseJson(p.toFile()).path("m").asInt(Integer.MAX_VALUE);
					} catch (Exception e) {
						return Integer.MAX_VALUE;
					}
				}))
				.orElseThrow();
		int recorded = SchemeIO.parseJson(best.toFile()).get("m").asInt();
		assertThat(recorded).as("Z⟨15,20,20⟩").isLessThanOrEqualTo(3471);

		NonCubicBilinearAlgorithm rep = LineageReplayer.withDefaultPool(z).replayFromFile(best.toFile());

		assertThat(rep.r).isEqualTo(recorded);
		assertThat(FieldRefutation.denominators(rep).nonInteger()).as("integer coefficients").isFalse();
	}

	@Test
	public void z_concat_goes_through_a_stub_whose_z_comes_from_its_coefficients() {
		Optional<RecursiveMaterialiser.Result> r = concatKron().materialise(17, 20, 20);
		assertThat(r).isPresent();
		assertThat(r.get().alg().r).as("Z⟨17,20,20⟩ = ⟨2,20,20⟩ + ⟨15,20,20⟩").isLessThanOrEqualTo(4056);
		assertThat(FieldRefutation.denominators(r.get().alg()).nonInteger()).isFalse();
		assertThat(Verifier.passesRandomMatmulSpotCheck(r.get().alg())).isTrue();
	}

	@Test
	public void a_z_sweep_never_takes_a_rational_formula_cube() {
		Optional<RecursiveMaterialiser.Result> r = concatKron().materialise(18, 18, 18);
		assertThat(r).isPresent();
		assertThat(FieldRefutation.denominators(r.get().alg()).nonInteger())
				.as("Z⟨18,18,18⟩ must not be the rational DIS09Lemma4 cube (r=3306, fields_not Z)").isFalse();
		assertThat(r.get().alg().r).as("Z⟨18,18,18⟩ = ⟨2,3,3⟩:15 ⊗ ⟨6,6,9⟩:225").isLessThanOrEqualTo(3375);
	}
}
