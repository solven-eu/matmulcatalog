package eu.solven.matmul.docs.verify;

import static org.assertj.core.api.Assertions.assertThat;

import java.nio.file.Path;
import java.util.HashMap;
import java.util.Map;

import org.junit.jupiter.api.BeforeAll;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.search.LineageReplayer;

/**
 * {@link ReplayExplicitLineages} tells, for an explicit file, whether its lineage still replays to its
 * matrices, and flags a lineage that now builds a LOWER rank (a better scheme the catalog may not hold).
 * The silent state it surfaces: 251 explicit files whose lineage no longer described their matrices
 * (2026-12-25), one of them a new F₃⟨13,13,16⟩ record that nothing reported.
 */
public class TestReplayExplicitLineages {
	private static FieldAwareLookup lookup;
	private static LineageReplayer replayer;

	@BeforeAll
	static void setup() {
		lookup = new FieldAwareLookup("Q");
		replayer = LineageReplayer.withDefaultPool(lookup);
	}

	@Test
	public void a_file_whose_lineage_replays_to_its_matrices_is_SAME(@TempDir Path dir) throws Exception {
		Lineage.Node lineage = new Lineage.KronProduct(new Lineage.Atom("naive-2x2x2"), new Lineage.Atom("naive-1x1x2"));
		NonCubicBilinearAlgorithm alg = replayer.replay(lineage);
		Path f = dir.resolve(SchemeIO.canonicalName(alg, "derived"));
		SchemeIO.write(alg, f.toFile(), lineage);

		ReplayExplicitLineages.Row row = ReplayExplicitLineages.classify(f, dir, lookup, replayer, new HashMap<>());
		assertThat(row.cls()).isEqualTo("SAME");
	}

	/** Naive ⟨2,2,2⟩ matrices under a lineage whose bare leaf now resolves to Strassen: 8 → 7. */
	@Test
	public void a_lineage_that_now_builds_a_lower_rank_is_BETTER_and_a_record_only_below_the_field_best(
			@TempDir Path dir) throws Exception {
		NonCubicBilinearAlgorithm naive = NonCubicBilinearAlgorithm.naive(2, 2, 2);
		Path f = dir.resolve(SchemeIO.canonicalName(naive, "derived"));
		SchemeIO.write(naive, f.toFile(), new Lineage.Atom("2x2x2"));

		Map<String, Integer> best = new HashMap<>();
		for (String fl : ReplayExplicitLineages.FIELDS) best.put("2x2x2|" + fl, 7);
		ReplayExplicitLineages.Row row = ReplayExplicitLineages.classify(f, dir, lookup, replayer, best);
		assertThat(row.cls()).isEqualTo("BETTER");
		assertThat(row.tsv().split("\t")[3]).isEqualTo("8");
		assertThat(row.tsv().split("\t")[4]).isEqualTo("7");

		// The same replay against a catalog whose F₂ best were still 8: an F₂ record candidate.
		best.put("2x2x2|F2", 8);
		assertThat(ReplayExplicitLineages.classify(f, dir, lookup, replayer, best).cls())
				.isEqualTo("BETTER_RECORD_CANDIDATE");
	}
}
