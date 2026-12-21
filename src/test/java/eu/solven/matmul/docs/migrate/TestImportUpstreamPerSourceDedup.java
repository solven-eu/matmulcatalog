package eu.solven.matmul.docs.migrate;

import static org.assertj.core.api.Assertions.assertThat;

import java.io.File;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Optional;
import java.util.regex.Pattern;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.docs.migrate.ImportUpstreamSchemeRepos.Candidate;
import eu.solven.matmul.docs.migrate.UpstreamSchemeRepos.UpstreamSchemeRepo;

/**
 * The per-source duplicate rule (2026-12-21). Until then the importer skipped an upstream file
 * whenever ANY source held its {@code (shape, rank, class)}: a distinct scheme by another author at
 * the same key (Quantavane's {@code 9x10x11_640_second}) was never read, and a second author's copy
 * of a scheme we held was silently credited to the first. Now: skip only what the same source
 * holds; a file at a key another source holds is read and compared by content hash.
 */
public class TestImportUpstreamPerSourceDedup {
	private static final List<String> ALL = List.of("F2", "F3", "Z", "Q", "R", "C");
	private static final UpstreamSchemeRepo REPO = new UpstreamSchemeRepo("bob", "bob/fmm", "main",
			Pattern.compile("^(\\d+)x(\\d+)x(\\d+)_m(\\d+)_(ZT|Z|Q)\\.json$"), "bob_2026", "Bob 2026", 2026, "Bob");
	private static final String PATH = "3x1x2_m6_ZT.json";

	/** Another valid-looking scheme at the same key: the naive one with one product's signs flipped. */
	private static NonCubicBilinearAlgorithm variant() {
		NonCubicBilinearAlgorithm a = NonCubicBilinearAlgorithm.naive(3, 1, 2);
		double[][] u = a.denseU();
		double[][] w = a.denseW();
		for (double[] row : u) row[0] = -row[0];
		for (double[] row : w) row[0] = -row[0];
		return new NonCubicBilinearAlgorithm(3, 1, 2, u, a.denseV(), w);
	}

	private static KnownSchemeKeys.Held held(Path known, String source) throws Exception {
		File f = known.resolve("section3").resolve("3x1x2-r6-alice-0000000.json").toFile();
		Files.createDirectories(f.getParentFile().toPath());
		SchemeIO.write(NonCubicBilinearAlgorithm.naive(3, 1, 2), f);
		SchemeIO.addFields(f, Map.of("fields", ALL, "source", source), true);
		return KnownSchemeKeys.scanHeld(known);
	}

	private static Candidate candidate() {
		return REPO.parse(PATH).orElseThrow();
	}

	@Test
	public void same_key_from_another_source_with_different_content_is_imported(@TempDir Path known)
			throws Exception {
		KnownSchemeKeys.Held held = held(known, "Alice 2026");
		assertThat(ImportUpstreamSchemeRepos.plan(REPO, List.of(PATH), held.keys(), 2, 32))
				.as("another source's scheme at the key no longer hides the file").extracting(Candidate::path)
				.containsExactly(PATH);
		assertThat(ImportUpstreamSchemeRepos.heldByOtherSource(held.keys(), candidate())).isTrue();
		assertThat(ImportUpstreamSchemeRepos.sameContentAsAnotherSource(REPO, candidate(), variant(), held,
				new HashMap<>())).as("different matrices: a new scheme, written next to Alice's").isNull();
	}

	@Test
	public void same_content_already_held_is_not_duplicated(@TempDir Path known) throws Exception {
		KnownSchemeKeys.Held held = held(known, "Alice 2026");
		Path twin = ImportUpstreamSchemeRepos.sameContentAsAnotherSource(REPO, candidate(),
				NonCubicBilinearAlgorithm.naive(3, 1, 2), held, new HashMap<>());
		assertThat(twin).as("identical matrices are found at their key").isNotNull();
		assertThat(twin.getFileName().toString()).isEqualTo("3x1x2-r6-alice-0000000.json");
		assertThat(ImportUpstreamSchemeRepos.sameContentReason(twin)).contains("not duplicated");
	}

	@Test
	public void same_key_from_the_same_source_is_skipped_without_download(@TempDir Path known) throws Exception {
		KnownSchemeKeys.Held held = held(known, REPO.source());
		assertThat(ImportUpstreamSchemeRepos.plan(REPO, List.of(PATH), held.keys(), 2, 32)).isEmpty();
		// the class ladder holds per source: a held ZT covers this source's Z and Q files too
		assertThat(ImportUpstreamSchemeRepos.plan(REPO, List.of("1x2x3_m6_Q.json", "2x3x1_m6_Z.json"), held.keys(), 2,
				32)).isEmpty();
		// and a scheme imported earlier in the same run counts as held from then on
		KnownSchemeKeys.Held run = KnownSchemeKeys.Held.empty();
		run.add(null, 3, 1, 2, 6, KnownSchemeKeys.ZT, REPO.source());
		assertThat(KnownSchemeKeys.coversFrom(run.keys(), 2, 1, 3, 6, KnownSchemeKeys.ZT, REPO.source())).isTrue();
		assertThat(KnownSchemeKeys.coversFrom(run.keys(), 2, 1, 3, 6, KnownSchemeKeys.ZT, "Alice 2026")).isFalse();
	}

	@Test
	public void higher_rank_schemes_stay_importable(@TempDir Path known) throws Exception {
		KnownSchemeKeys.Held held = held(known, REPO.source());
		assertThat(ImportUpstreamSchemeRepos.plan(REPO, List.of("3x1x2_m7_ZT.json"), held.keys(), 2, 32))
				.extracting(Candidate::rank).containsExactly(7);
		assertThat(Optional.of(REPO.source())).contains("Bob 2026");
	}
}
