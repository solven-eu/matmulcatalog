package eu.solven.matmul.search;

import static org.assertj.core.api.Assertions.assertThat;

import java.util.List;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.algebra.Field;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.ProjectionSearch;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.verifiers.Verifier;

/**
 * The closure prices a projection after its free merges ({@link ProjectionMerge}, wired into
 * {@code RecursiveMaterialiser.tryProjection / projectEdge / projectScatter} and
 * {@code MaterialiseSubstitutionProjections}).
 *
 * <p>Silent gap it guards (2026-12-31): the kin-row full pass saved 26,262 products, most of them by merging
 * products of projection stubs the closure itself had written. Restricting a parent zeroes rows, two products that
 * differed only there then share a factor, and nothing in the engine merged them, so every projected rank the
 * closure recorded was up to ~200 products above what the same lineage reaches. Case: Q⟨8,8,19⟩, projected from
 * ⟨8,8,20⟩ = Strassen ⊗ ⟨4,4,10⟩:115 (r805); the plain projection prices 797, the kin-row pass recorded 786 as
 * {@code MergeShared(Project(8x8x20))}. ≤, never =.</p>
 */
public class TestProjectionMerge {

	@Test
	public void projection_of_8x8x20_is_priced_after_its_merges() {
		FieldAwareLookup lookup = new FieldAwareLookup("Q");
		LineageReplayer replayer = LineageReplayer.withDefaultPool(lookup);
		Lineage.Node parentNode = new Lineage.Atom("8x8x20@f3a59d7");
		NonCubicBilinearAlgorithm parent = replayer.replay(parentNode);
		assertThat(parent.r).isEqualTo(805);

		var hit = ProjectionSearch.bestFor(8, 8, 19, List.of(parent), Long.MAX_VALUE, 1).orElseThrow();
		int plain = hit.scheme().r;
		ProjectionMerge.Merged mg = ProjectionMerge.after(hit.scheme(),
				new Lineage.Project(parentNode, hit.keepN(), hit.keepM(), hit.keepP()), Field.Q);

		assertThat(mg.saved()).as("free merges after projecting (plain %s)", plain).isPositive();
		assertThat(mg.alg().r).as("Q⟨8,8,19⟩ priced by the engine").isLessThanOrEqualTo(786);
		assertThat(mg.tree()).isInstanceOf(Lineage.MergeShared.class);
		assertThat(Lineage.mergeSharedSavings(mg.tree())).isEqualTo(mg.saved());

		NonCubicBilinearAlgorithm back = replayer.replay(mg.tree());
		assertThat(SchemeIO.contentHash(back)).isEqualTo(SchemeIO.contentHash(mg.alg()));
		assertThat(Verifier.passesRandomMatmulSpotCheck(back)).isTrue();
		// the parent is integral and the merges keep it so: the same pass serves a Z sweep
		assertThat(ProjectionMerge.after(hit.scheme(), new Lineage.Project(parentNode, hit.keepN(), hit.keepM(),
				hit.keepP()), Field.Z).alg().r).isEqualTo(mg.alg().r);
	}

	@Test
	public void the_switch_restores_the_old_pricing() {
		NonCubicBilinearAlgorithm naive = NonCubicBilinearAlgorithm.naive(2, 2, 2);
		String old = System.getProperty("matmul.projection.merge");
		System.setProperty("matmul.projection.merge", "false");
		try {
			assertThat(ProjectionMerge.after(naive, new Lineage.Atom("2x2x2"), Field.Q).saved()).isZero();
			assertThat(ProjectionMerge.slack(1000)).isZero();
		} finally {
			if (old == null) System.clearProperty("matmul.projection.merge");
			else System.setProperty("matmul.projection.merge", old);
		}
		assertThat(ProjectionMerge.slack(1000)).isEqualTo(20);
		assertThat(ProjectionMerge.slack(Long.MAX_VALUE)).isZero();
		assertThat(ProjectionMerge.modFor(Field.F2)).isEqualTo(2);
		assertThat(ProjectionMerge.modFor(Field.F3)).isEqualTo(3);
		assertThat(ProjectionMerge.modFor(Field.Q)).isZero();
	}
}
