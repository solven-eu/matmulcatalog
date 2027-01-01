package eu.solven.matmul.docs.migrate;

import static org.assertj.core.api.Assertions.assertThat;

import java.io.File;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import java.util.stream.Stream;

import org.junit.jupiter.api.AfterAll;
import org.junit.jupiter.api.BeforeAll;
import org.junit.jupiter.api.Test;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.search.LineageReplayer;

/**
 * Guards of the stub post-pass ({@link ApplyMergePlanToStubs}) found on the full dims 17–32 run (2026-12-31).
 * <ul>
 * <li>An F₂-only stub stands on F₂ pins ({@code alphatensor_F2} ⟨2,2,2⟩ / ⟨4,4,4⟩) that the ℚ lookup refuses to
 * resolve: the pass reported 423 of them as <em>errors</em> (a pinned ref that "no longer resolves"), which
 * hides a real error among them. They are out of the rational planner's scope: {@code skip-field}.</li>
 * <li>A recombination stub with recorded leaves goes through the planner ({@code plan}), never the free-merge
 * fallback.</li>
 * <li>A free merge (the child's own lineage under a {@code MergeShared} layer) skips the full modular check; it
 * must still pass the GF(q) spot-checks in every field it would be stamped with, so a wrong coefficient is never
 * written (2027-01-01, follow-up on #137).</li>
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

	/**
	 * …and a run over F₂ takes them: the stub replays under the F₂ lookup and merges in characteristic 2 (products
	 * whose factors coincide only mod 2). F₂⟨7,8,15⟩ 568 → 567 (2026-12-31: 2,074 F₂-only stubs the rational
	 * planner skipped). ≤, never =.
	 */
	@Test
	public void f2_run_merges_an_f2_only_stub_in_characteristic_2() {
		MaterialiseDceRecombinations.useField("F2");
		try {
			FieldAwareLookup q = MaterialiseDceRecombinations.CAT.resolver();
			ApplyMergePlanToStubs.Ctx f2 = new ApplyMergePlanToStubs.Ctx(q, LineageReplayer.withDefaultPool(q),
					Map.of("F2", MaterialiseDceRecombinations.CAT), 2, true, false);
			Path f = MaterialiseDceRecombinations.ROOT.resolve("derived/section15/7x8x15-r568-derived-ff56889.json");
			ApplyMergePlanToStubs.Row row = ApplyMergePlanToStubs.process(f2, f, new int[] { 7, 8, 15 });
			assertThat(row.mode()).isEqualTo("free-F2");
			assertThat(row.recorded()).isEqualTo(568);
			assertThat(row.rank()).as("F2⟨7,8,15⟩ after merges mod 2").isLessThanOrEqualTo(567);
			assertThat(row.merges()).isPositive();
		} finally {
			MaterialiseDceRecombinations.useField("Q");
		}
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

	@SuppressWarnings("deprecation")
	@Test
	public void corrupted_free_merge_is_refused_before_the_write() throws Exception {
		File f;
		try (Stream<Path> s = Files.walk(MaterialiseDceRecombinations.ROOT.resolve("derived"))) {
			f = s.filter(x -> x.getFileName().toString().startsWith("5x7x11-r276-")).findFirst().orElseThrow().toFile();
		}
		Lineage.Node lin = SchemeIO.readLineage(f).orElseThrow();
		NonCubicBilinearAlgorithm a = ctx.replayer().replay(lin);
		List<String> claim = ctx.lookup().fieldNamesFromLineage(lin);
		int[] d = { 5, 7, 11 };

		double[][] w = a.denseW();
		w[0][0] += 1; // a wrong coefficient in a merged W column
		NonCubicBilinearAlgorithm broken = new NonCubicBilinearAlgorithm(a.n, a.m, a.p, a.denseU(), a.denseV(), w);
		ApplyMergePlanToStubs.Row refused = ApplyMergePlanToStubs.verifyAndWrite(ctx,
				new ApplyMergePlanToStubs.Row("corrupted", d, "free", 277, a.r, 1, 0, 277, "", ""), lin, broken, claim,
				List.of("Q"), true);
		assertThat(refused.beat()).isEmpty();
		assertThat(refused.note()).startsWith("spot check failed").contains("spot mod 1000003");

		// the same merge, uncorrupted, passes the gate (dry run: nothing is written)
		ApplyMergePlanToStubs.Row kept = ApplyMergePlanToStubs.verifyAndWrite(ctx,
				new ApplyMergePlanToStubs.Row("intact", d, "free", 277, a.r, 1, 0, 277, "", ""), lin, a, claim,
				List.of("Q"), true);
		assertThat(kept.beat()).isEqualTo("Q");
		assertThat(kept.note()).contains("GF(q) spot-checks");
	}
}
