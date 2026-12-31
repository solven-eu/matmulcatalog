package eu.solven.matmul.docs.migrate;

import static org.assertj.core.api.Assertions.assertThat;

import java.nio.file.Path;
import java.util.Map;

import org.junit.jupiter.api.AfterAll;
import org.junit.jupiter.api.BeforeAll;
import org.junit.jupiter.api.Test;

import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.search.LineageReplayer;

/**
 * Guards of the stub post-pass ({@link ApplyMergePlanToStubs}) found on the full dims 17–32 run (2026-12-31).
 * <ul>
 * <li>An F₂-only stub stands on F₂ pins ({@code alphatensor_F2} ⟨2,2,2⟩ / ⟨4,4,4⟩) that the ℚ lookup refuses to
 * resolve: the pass reported 423 of them as <em>errors</em> (a pinned ref that "no longer resolves"), which
 * hides a real error among them. They are out of the rational planner's scope: {@code skip-field}.</li>
 * <li>A recombination stub with recorded leaves goes through the planner ({@code plan}), never the free-merge
 * fallback.</li>
 * </ul>
 */
public class TestApplyMergePlanToStubs {
	static ApplyMergePlanToStubs.Ctx ctx;

	@BeforeAll
	static void setUp() {
		MaterialiseDceRecombinations.useField("Q");
		FieldAwareLookup lookup = MaterialiseDceRecombinations.CAT.resolver();
		ctx = new ApplyMergePlanToStubs.Ctx(lookup, LineageReplayer.withDefaultPool(lookup),
				Map.of("Q", MaterialiseDceRecombinations.CAT), 2, true, false);
	}

	@AfterAll
	static void tearDown() {
		MaterialiseDceRecombinations.useField("Q");
	}

	@Test
	public void f2_only_stub_is_skipped_by_field_not_reported_as_an_error() {
		Path f = MaterialiseDceRecombinations.ROOT.resolve("derived/section9/8x8x9-r381-derived-581eba6.json");
		ApplyMergePlanToStubs.Row row = ApplyMergePlanToStubs.process(ctx, f, new int[] { 8, 8, 9 });
		assertThat(row.mode()).isEqualTo("skip-field");
		assertThat(row.note()).contains("F2");
	}

	@Test
	public void recombination_stub_goes_through_the_planner() {
		Path f = MaterialiseDceRecombinations.ROOT.resolve("derived/section6/3x6x5-r68-derived-3ed65e2.json");
		ApplyMergePlanToStubs.Row row = ApplyMergePlanToStubs.process(ctx, f, new int[] { 3, 6, 5 });
		assertThat(row.mode()).isEqualTo("plan");
		assertThat(row.recorded()).isEqualTo(68);
		assertThat(row.rank()).isPositive();
		assertThat(row.beat()).as("dry-run context, no catalog beaten at ⟨3,6,5⟩").isEmpty();
	}
}
