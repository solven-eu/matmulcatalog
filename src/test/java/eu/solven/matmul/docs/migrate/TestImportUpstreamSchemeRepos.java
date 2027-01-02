package eu.solven.matmul.docs.migrate;

import static org.assertj.core.api.Assertions.assertThat;

import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.docs.migrate.ImportUpstreamSchemeRepos.Candidate;

/**
 * The mizopl / we*star channel (issue #20): two directories, two layouts, one pattern.
 * The addition-reduced files must be planned even when their (shape, rank, class) is
 * held — what they carry is the program — and must stop being planned once that
 * program (by source) is attached.
 */
public class TestImportUpstreamSchemeRepos {
	private static final String DIR = "solutions/fast-matrix-multiplication/";
	private static final List<String> MIZOPL_LISTING = List.of(
			DIR + "README.md",
			DIR + "status.json",
			DIR + "zt_rank_schemes/CERTIFICATE.json",
			DIR + "zt_rank_schemes/9x12x14_m954_ZT.json",
			DIR + "zt_rank_schemes/12x13x16_m1541_Z.json",
			DIR + "slp_addition_reduced/clss_cl1_tellegen_reducer.cpp",
			DIR + "slp_addition_reduced/3x3x7_m49_cr167_cn404_ZT_reduced.json",
			DIR + "slp_addition_reduced/3x5x6_m68_cr245_cn494_ZT_reduced.json");

	@Test
	public void mizopl_pattern_reads_both_directories_and_flags_the_programs() {
		Candidate rank = UpstreamSchemeRepos.MIZOPL.parse(DIR + "zt_rank_schemes/9x12x14_m954_ZT.json").orElseThrow();
		assertThat(rank.n()).isEqualTo(9);
		assertThat(rank.m()).isEqualTo(12);
		assertThat(rank.p()).isEqualTo(14);
		assertThat(rank.rank()).isEqualTo(954);
		assertThat(rank.cls()).isEqualTo(KnownSchemeKeys.ZT);
		assertThat(rank.reduced()).isFalse();

		Candidate z = UpstreamSchemeRepos.MIZOPL.parse(DIR + "zt_rank_schemes/12x13x16_m1541_Z.json").orElseThrow();
		assertThat(z.cls()).isEqualTo(KnownSchemeKeys.Z);
		assertThat(z.reduced()).isFalse();

		Candidate slp = UpstreamSchemeRepos.MIZOPL
				.parse(DIR + "slp_addition_reduced/3x3x7_m49_cr167_cn404_ZT_reduced.json").orElseThrow();
		assertThat(slp.rank()).isEqualTo(49);
		assertThat(slp.cls()).isEqualTo(KnownSchemeKeys.ZT);
		assertThat(slp.reduced()).as("the _reduced suffix marks an addition-reduced program").isTrue();

		assertThat(UpstreamSchemeRepos.MIZOPL.parse(DIR + "zt_rank_schemes/CERTIFICATE.json")).isEmpty();
		assertThat(UpstreamSchemeRepos.MIZOPL.parse(DIR + "slp_addition_reduced/clss_cl1_tellegen_reducer.cpp")).isEmpty();
		assertThat(UpstreamSchemeRepos.MIZOPL.parse(DIR + "status.json")).isEmpty();
	}

	@Test
	public void programs_are_planned_over_held_matrices_until_their_source_is_attached() {
		Set<String> have = new HashSet<>();
		// We hold ⟨3,3,7⟩=49 ternary (Perminov) and ⟨9,12,14⟩=954 ternary (say, via the mirror).
		KnownSchemeKeys.add(have, 3, 3, 7, 49, KnownSchemeKeys.ZT, UpstreamSchemeRepos.MIZOPL.source());
		KnownSchemeKeys.add(have, 9, 12, 14, 954, KnownSchemeKeys.ZT, UpstreamSchemeRepos.MIZOPL.source());

		// The planner's cap logic, at the uncapped explicit import mizopl had until 2026-12-22 (the
		// registry is pin-only since: explicitMaxDim 0 everywhere).
		UpstreamSchemeRepos.UpstreamSchemeRepo mizopl = UpstreamSchemeRepos.MIZOPL.withExplicitMaxDim(Integer.MAX_VALUE);
		List<Candidate> todo = ImportUpstreamSchemeRepos.plan(mizopl, MIZOPL_LISTING, have, Map.of(),
				2, 32);
		assertThat(todo).extracting(Candidate::path).containsExactlyInAnyOrder(
				DIR + "zt_rank_schemes/12x13x16_m1541_Z.json", // rank scheme not held
				DIR + "slp_addition_reduced/3x3x7_m49_cr167_cn404_ZT_reduced.json", // held matrices, new program
				DIR + "slp_addition_reduced/3x5x6_m68_cr245_cn494_ZT_reduced.json"); // not held at all

		// Once the ⟨3,3,7⟩ program from this source is attached, it is no longer planned;
		// a program from ANOTHER source at the same key does not count.
		Map<String, Set<String>> slpHave = Map.of(
				KnownSchemeKeys.key(3, 3, 7, 49, KnownSchemeKeys.ZT), Set.of(UpstreamSchemeRepos.MIZOPL.source()),
				KnownSchemeKeys.key(3, 5, 6, 68, KnownSchemeKeys.ZT), Set.of("Perminov 2023"));
		todo = ImportUpstreamSchemeRepos.plan(mizopl, MIZOPL_LISTING, have, slpHave, 2, 32);
		assertThat(todo).extracting(Candidate::path).containsExactlyInAnyOrder(
				DIR + "zt_rank_schemes/12x13x16_m1541_Z.json",
				DIR + "slp_addition_reduced/3x5x6_m68_cr245_cn494_ZT_reduced.json");

		// The rank-only overload (the two older repositories) never plans a program by mistake:
		// the Witteveen / Cloudroom patterns have no SLP group.
		assertThat(UpstreamSchemeRepos.WITTEVEEN.slpGroup()).isZero();
		assertThat(UpstreamSchemeRepos.CLOUDROOM.slpGroup()).isZero();
	}

	@Test
	public void registry_lists_mizopl_with_its_attribution_key() {
		assertThat(UpstreamSchemeRepos.ALL).extracting(UpstreamSchemeRepos.UpstreamSchemeRepo::key)
				.contains("mizopl").doesNotHaveDuplicates();
		assertThat(UpstreamSchemeRepos.byKey("mizopl").source()).isEqualTo("mizopl 2026");
		assertThat(UpstreamSchemeRepos.byKey("mizopl").citation()).contains("MIT");
		// The same key PerminovKnownAttribution answers for the mirror, so the two never diverge.
		assertThat(eu.solven.matmul.catalog.PerminovKnownAttribution.forPath("schemes/known/mizopl/x.json")
				.orElseThrow().source()).isEqualTo(UpstreamSchemeRepos.MIZOPL.source());
	}

	/**
	 * The four sources of 2026-11 (Perminov's issue #18 and his three unmapped mirrors). Two
	 * publish gzipped rank-row JSON and far more schemes above dimension 16 than the catalog
	 * can hold as explicit files, so they carry an explicit-import cap: above it a scheme is
	 * listed in the rank digest, never planned — and the digest keeps the lowest rank per
	 * sorted shape so the scan still sees it.
	 */
	@Test
	public void sidebottom_and_he_are_capped_at_16_and_listed_above() {
		List<String> sidebottom = List.of("README.md", "schemes/9x11x11_705_dyadic/9x11x11_m705_Q.json.gz",
				"schemes/9x11x11_705_dyadic/9x11x11_705_dyadic_L.slp",
				"schemes/13x14x16_1805_ternary/13x14x16_m1805_ZT.json.gz",
				"large/15x16x16_2193_rational/15x16x16_m2193_Q.json.gz",
				"large/14x16x17_2278_rational/14x16x17_m2278_Q.json.gz",
				"large/14x16x17_2278_rational/path_1.json",
				"products/10x10x21_1299_integer/10x10x21_m1299.json.gz");
		// The planner's cap logic at a cap of 16 (Sidebottom's and He's until 2026-12-22; the registry is
		// pin-only since). With the registry's cap of 0, nothing is planned for explicit import.
		assertThat(ImportUpstreamSchemeRepos.plan(UpstreamSchemeRepos.SIDEBOTTOM, sidebottom, new HashSet<>(), Map.of(), 2, 32))
				.as("never copy: the registry's cap 0 plans no explicit import").isEmpty();
		UpstreamSchemeRepos.UpstreamSchemeRepo repo = UpstreamSchemeRepos.SIDEBOTTOM.withExplicitMaxDim(16);
		assertThat(repo.rankRows()).isTrue();
		assertThat(repo.parse("schemes/13x14x16_1805_ternary/13x14x16_m1805_ZT.json.gz").orElseThrow().cls())
				.isEqualTo(KnownSchemeKeys.ZT);
		assertThat(repo.parse("products/10x10x21_1299_integer/10x10x21_m1299.json.gz").orElseThrow().cls())
				.as("no tag: the coarsest class is assumed").isEqualTo(KnownSchemeKeys.Q);
		assertThat(repo.parse("large/14x16x17_2278_rational/path_1.json")).isEmpty();

		List<Candidate> todo = ImportUpstreamSchemeRepos.plan(repo, sidebottom, new HashSet<>(), Map.of(), 2, 32);
		assertThat(todo).extracting(Candidate::path).containsExactlyInAnyOrder(
				"schemes/9x11x11_705_dyadic/9x11x11_m705_Q.json.gz",
				"schemes/13x14x16_1805_ternary/13x14x16_m1805_ZT.json.gz",
				"large/15x16x16_2193_rational/15x16x16_m2193_Q.json.gz");

		UpstreamRepoRanks.RepoRanks digest = UpstreamRepoRanks.of(repo, sidebottom);
		assertThat(digest.ranks()).as("the capped schemes are still listed")
				.containsEntry(eu.solven.matmul.Shape.of(14, 16, 17).canonical(), 2278)
				.containsEntry(eu.solven.matmul.Shape.of(10, 10, 21).canonical(), 1299).hasSize(5);

		UpstreamSchemeRepos.UpstreamSchemeRepo he = UpstreamSchemeRepos.HE_OBLIQUE.withExplicitMaxDim(16);
		Candidate dyadic = he.parse("schemes_classic_le16/9x11x11_m702_dyadic.json.gz").orElseThrow();
		assertThat(dyadic.rank()).isEqualTo(702);
		assertThat(dyadic.cls()).as("'dyadic' names the denominators, it is not an integer class")
				.isEqualTo(KnownSchemeKeys.Q);
		assertThat(ImportUpstreamSchemeRepos.plan(he, List.of("schemes_classic_le16/9x11x11_m702_dyadic.json.gz",
				"schemes_large/20x21x22_m4897_Q.json.gz", "verify_all.py"), new HashSet<>(), Map.of(), 2, 32))
				.extracting(Candidate::path).containsExactly("schemes_classic_le16/9x11x11_m702_dyadic.json.gz");
	}

	@Test
	public void rank_digest_keeps_the_lowest_rank_per_sorted_shape_and_round_trips(
			@org.junit.jupiter.api.io.TempDir java.nio.file.Path tmp) throws Exception {
		List<String> listing = List.of("schemes/15x16x16_2200_rational/15x16x16_m2200_Q.json.gz",
				"large/15x16x16_2193_rational/15x16x16_m2193_Q.json.gz",
				"large/14x16x17_2278_rational/14x16x17_m2278_Q.json.gz");
		java.nio.file.Path file = tmp.resolve("ranks.json");
		UpstreamRepoRanks.merge(file, Map.of(UpstreamSchemeRepos.SIDEBOTTOM.withExplicitMaxDim(16), listing));
		// a later run that lists another repository only must keep this one
		UpstreamRepoRanks.merge(file, Map.of(UpstreamSchemeRepos.HE_OBLIQUE,
				List.of("schemes_classic_le16/15x16x16_m2173_Q.json.gz")));
		Map<String, UpstreamRepoRanks.RepoRanks> back = UpstreamRepoRanks.read(file);
		assertThat(back).containsOnlyKeys("sidebottom", "he-oblique");
		var s151616 = eu.solven.matmul.Shape.of(15, 16, 16).canonical();
		assertThat(back.get("sidebottom").ranks()).containsEntry(s151616, 2193).hasSize(2);
		assertThat(back.get("sidebottom").paths().get(s151616)).startsWith("large/");
		assertThat(back.get("sidebottom").explicitMaxDim()).isEqualTo(16);
		assertThat(back.get("he-oblique").ranks()).containsEntry(s151616, 2173);
		String once = java.nio.file.Files.readString(file);
		UpstreamRepoRanks.merge(file, Map.of());
		assertThat(java.nio.file.Files.readString(file)).as("an unchanged upstream rewrites the file byte for byte")
				.isEqualTo(once);
	}

	@Test
	public void perminov_mirrors_of_2026_11_are_mapped_and_pulled_by_a_registry_entry() {
		// known/stapleton has no origin: the registry reads the mirror itself. known/arhancanli's origin
		// publishes Maple tensors, which the registry now pins from the origin (2026-12) - never the mirror.
		Candidate canli = UpstreamSchemeRepos.CANLI.parse("schemes/9x10x11/9x10x11_640_tensor.mpl.bz2").orElseThrow();
		assertThat(canli.rank()).isEqualTo(640);
		assertThat(UpstreamSchemeRepos.CANLI.parse("schemes/known/arhancanli/9x10x11_m640.json")).isEmpty();
		Candidate slp = UpstreamSchemeRepos.STAPLETON
				.parse("schemes/known/stapleton/additions_reduced_ZT/2x4x10_m64_cr207_cn489_ZT_reduced.json").orElseThrow();
		assertThat(slp.reduced()).isTrue();
		assertThat(slp.cls()).isEqualTo(KnownSchemeKeys.ZT);
		assertThat(UpstreamSchemeRepos.CANLI.parse("schemes/known/gsidebottom/13x14x14_m1564_Q.json")).isEmpty();
		for (var e : Map.of("gsidebottom", UpstreamSchemeRepos.SIDEBOTTOM, "arhancanli", UpstreamSchemeRepos.CANLI,
				"stapleton", UpstreamSchemeRepos.STAPLETON).entrySet()) {
			assertThat(eu.solven.matmul.catalog.PerminovKnownAttribution.isMappedSubtree(e.getKey())).isTrue();
			assertThat(eu.solven.matmul.catalog.PerminovKnownAttribution.forPath("schemes/known/" + e.getKey() + "/x.json")
					.orElseThrow().source()).isEqualTo(e.getValue().source());
		}
		assertThat(UpstreamSchemeRepos.ALL).extracting(UpstreamSchemeRepos.UpstreamSchemeRepo::key).doesNotHaveDuplicates();
		assertThat(UpstreamSchemeRepos.ALL).extracting(UpstreamSchemeRepos.UpstreamSchemeRepo::note).doesNotHaveDuplicates();
	}

	/**
	 * The six Perminov mirrors of 2026-12-20..30 (unmapped until 2026-12-31): each subtree is pulled by a
	 * registry entry whose pattern reads the real upstream paths (listings of 2026-12-31) — origin where it
	 * holds scheme files at a SHA-1 commit (paradigma), Perminov's mirror otherwise.
	 */
	@Test
	public void perminov_mirrors_of_2026_12_are_mapped_and_pulled_by_a_registry_entry() {
		record Row(String key, String sub, String path, int n, int m, int p, int rank, String cls, boolean reduced) {}
		List<Row> rows = List.of(
				new Row("dzialoc", "DzialoC", "schemes/known/DzialoC/Z/3x15x15_m498_Z.json", 3, 15, 15, 498,
						KnownSchemeKeys.Z, false),
				new Row("dzialoc", "DzialoC", "schemes/known/DzialoC/ZT/13x16x16_m2000_ZT.json", 13, 16, 16, 2000,
						KnownSchemeKeys.ZT, false),
				new Row("ganador1", "ganador1", "schemes/known/ganador1/9x11x12_m756_ZT.json", 9, 11, 12, 756,
						KnownSchemeKeys.ZT, false),
				new Row("hawktalktech", "hawktalktech", "schemes/known/hawktalktech/12x13x15_m1450_ZT.json", 12, 13,
						15, 1450, KnownSchemeKeys.ZT, false),
				new Row("paradigma", "paradigma", "7x7x9_m313_Q.json", 7, 7, 9, 313, KnownSchemeKeys.Q, false),
				new Row("paradigma", "paradigma", "7x7x9_m313_Z2.json", 7, 7, 9, 313, KnownSchemeKeys.F2, false),
				new Row("smrt", "smrt-fmm-schemes", "schemes/1.4/16x16x16_m2352_cr10072_cn126948_ZT_reduced.json",
						16, 16, 16, 2352, KnownSchemeKeys.ZT, true),
				new Row("smrt", "smrt-fmm-schemes", "schemes/2x4x10_m64_cr201_cn525_ZT_reduced.json",
						2, 4, 10, 64, KnownSchemeKeys.ZT, true),
				new Row("smrt", "smrt-fmm-schemes", "schemes/supplement/3x3x14_m98_cr280_cn632_ZT_reduced.json",
						3, 3, 14, 98, KnownSchemeKeys.ZT, true),
				new Row("taiwancapex", "taiwancapex", "schemes/known/taiwancapex/2x8x8_m97_ZT.json", 2, 8, 8, 97,
						KnownSchemeKeys.ZT, false));
		for (Row r : rows) {
			UpstreamSchemeRepos.UpstreamSchemeRepo repo = UpstreamSchemeRepos.byKey(r.key());
			Candidate c = repo.parse(r.path()).orElseThrow(() -> new AssertionError(r.key() + " " + r.path()));
			assertThat(new int[] { c.n(), c.m(), c.p(), c.rank() }).as(r.path()).containsExactly(r.n(), r.m(), r.p(),
					r.rank());
			assertThat(c.cls()).as(r.path()).isEqualTo(r.cls());
			assertThat(c.reduced()).as(r.path()).isEqualTo(r.reduced());
			assertThat(repo.explicitMaxDim()).as(r.key()).isZero();
			assertThat(eu.solven.matmul.catalog.PerminovKnownAttribution
					.forPath("schemes/known/" + r.sub() + "/x.json").orElseThrow().source()).isEqualTo(repo.source());
		}
		// paradigma and smrt are pulled from their origins, never Perminov's copy. smrt's origin is a SHA-256
		// git repository (64-hex commits), which Upstream pins name since 2027-01; its paths/ are flip-graph
		// move sequences, not schemes.
		assertThat(UpstreamSchemeRepos.byKey("paradigma").parse("schemes/known/paradigma/7x7x9_m313_Q.json")).isEmpty();
		assertThat(UpstreamSchemeRepos.byKey("smrt")
				.parse("schemes/known/smrt-fmm-schemes/2x3x10_m50_cr118_cn246_ZT_reduced.json")).isEmpty();
		assertThat(UpstreamSchemeRepos.byKey("smrt").parse("paths/improvements/2x4x4/2x4x4_m26_ZT_nearest.json")).isEmpty();
		assertThat(UpstreamSchemeRepos.byKey("dzialoc").parse("README.md")).isEmpty();
	}

	@Test
	public void canli_is_pinned_from_the_origin_maple_tensors() {
		// The origin's layout (listing of 2026-11-21): seven Maple tensors, two at rank 640.
		List<String> tree = List.of("README.md", "records.json", "schemes/9x10x11/9x10x11_640_second_tensor.mpl.bz2",
				"schemes/9x10x11/9x10x11_640_tensor.mpl.bz2", "schemes/9x10x11/9x10x11_641_tensor.mpl.bz2",
				"schemes/9x10x11/9x10x11_642_tensor.mpl.bz2", "schemes/9x10x11/9x10x11_643_tensor.mpl.bz2",
				"schemes/9x11x11/9x11x11_708_tensor.mpl.bz2", "schemes/9x11x11/9x11x11_709_tensor.mpl.bz2",
				"walks/9x10x11/9x10x11_r640_s300004_mod3.walk.txt.bz2");
		UpstreamSchemeRepos.UpstreamSchemeRepo canli = UpstreamSchemeRepos.CANLI;
		assertThat(canli.repo()).isEqualTo("arhancanli/quantavane-fmm-records");
		assertThat(canli.source()).isEqualTo("Canli 2026");
		// Pin only: no licence we read as covering the coefficients, so nothing is imported explicitly.
		assertThat(canli.explicitMaxDim()).isZero();
		assertThat(ImportUpstreamSchemeRepos.plan(canli, tree, new java.util.HashSet<>(), 2, 32)).isEmpty();
		Candidate second = canli.parse("schemes/9x10x11/9x10x11_640_second_tensor.mpl.bz2").orElseThrow();
		assertThat(new int[] { second.n(), second.m(), second.p(), second.rank() }).containsExactly(9, 10, 11, 640);
		assertThat(second.cls()).isEqualTo(KnownSchemeKeys.Q);
		assertThat(ImportUpstreamSchemeRepos.planLarge(canli, tree, new java.util.HashSet<>(), 32))
				.extracting(Candidate::rank).containsExactlyInAnyOrder(640, 640, 641, 642, 643, 708, 709);
	}

	/**
	 * {@code --pin-large --min-dim=N} used to ignore {@code --min-dim}: only {@link ImportUpstreamSchemeRepos#plan}
	 * honoured it, so a band run ({@code --min-dim=33 --max-dim=64}, coverage to 64) pinned every smaller shape
	 * too (2027-01-01).
	 */
	@Test
	public void pin_large_honours_the_min_dim_band() {
		List<String> tree = List.of("schemes/9x10x11/9x10x11_640_tensor.mpl.bz2",
				"schemes/9x10x11/9x10x11_641_tensor.mpl.bz2", "schemes/9x11x12/9x11x12_750_tensor.mpl.bz2");
		UpstreamSchemeRepos.UpstreamSchemeRepo canli = UpstreamSchemeRepos.CANLI;
		// Largest dimensions 11, 11 and 12: the band [12, 64] keeps only the last one.
		assertThat(ImportUpstreamSchemeRepos.planLarge(canli::parse, canli.explicitMaxDim(), canli.source(), tree,
				new java.util.HashSet<>(), 12, 64)).extracting(Candidate::rank).containsExactly(750);
		assertThat(ImportUpstreamSchemeRepos.planLarge(canli::parse, canli.explicitMaxDim(), canli.source(), tree,
				new java.util.HashSet<>(), 13, 64)).isEmpty();
		assertThat(ImportUpstreamSchemeRepos.planLarge(canli::parse, canli.explicitMaxDim(), canli.source(), tree,
				new java.util.HashSet<>(), 32)).hasSize(3);
	}

	/**
	 * Sidebottom's {@code oblique/} (2026-11-29, ⟨13,14,15⟩:1643 among 168 stored records) was outside
	 * the registry pattern for a month, unseen and unannounced. The registry now lists it, and a file
	 * named like a scheme in a directory the pattern does not list is reported.
	 */
	@Test
	public void sidebottom_oblique_records_are_read_and_unlisted_directories_are_reported() {
		UpstreamSchemeRepos.UpstreamSchemeRepo sb = UpstreamSchemeRepos.SIDEBOTTOM;
		String oblique = "oblique/13x14x15_1643_rational/13x14x15_m1643_Q.json.gz";
		List<String> listing = List.of(oblique, "schemes/13x14x15_1645_rational/13x14x15_m1645_Q.json.gz",
				"checks/discovery/13x14x15_m1645_Q.path.json", "oblique/13x14x15_1643_rational/path_1.json",
				"newdir/9x9x9_498_rational/9x9x9_m498_Q.json.gz");
		assertThat(sb.parse(oblique, null)).hasValueSatisfying(c -> {
			assertThat(List.of(c.n(), c.m(), c.p(), c.rank())).containsExactly(13, 14, 15, 1643);
		});
		assertThat(ImportUpstreamSchemeRepos.unlistedSchemeFiles(sb, p -> sb.parse(p, null), listing))
				.containsExactly("newdir/9x9x9_498_rational/9x9x9_m498_Q.json.gz");
	}

	/**
	 * Every per-release index of an index-read repository is read, wherever a new release puts it, with
	 * no registry change; the root index itself and {@code archive/} are not.
	 */
	@Test
	public void nested_indexes_are_discovered_in_the_tree() {
		List<String> tree = List.of("matmulcatalog-index.json", "construction/frames/matmulcatalog-index.json",
				"construction/balanced/matmulcatalog-index.json", "archive/v1/matmulcatalog-index.json",
				"schemes/4x4x4_m48_Q.json.gz", "construction/frames/notes-matmulcatalog-index.json");
		assertThat(ImportUpstreamSchemeRepos.nestedIndexPaths("matmulcatalog-index.json", tree)).containsExactly(
				"construction/balanced/matmulcatalog-index.json", "construction/frames/matmulcatalog-index.json");
	}

	/**
	 * Paprzycki's tree holds scheme files that no index lists (integer alternatives, construction
	 * inputs): 99 of them were below our catalog on 2027-01-01. Its registry pattern reads them, and
	 * still skips {@code archive/} and non-scheme files.
	 */
	@Test
	public void paprzycki_files_outside_every_index_are_read() {
		UpstreamSchemeRepos.UpstreamSchemeRepo cx = UpstreamSchemeRepos.ALL.stream()
				.filter(r -> r.key().equals("compxed")).findFirst().orElseThrow();
		assertThat(cx.parse("schemes/16x18x20_m3294_Q.json", null)).hasValueSatisfying(
				c -> assertThat(List.of(c.n(), c.m(), c.p(), c.rank())).containsExactly(16, 18, 20, 3294));
		assertThat(cx.parse("construction/cyclic_families/blocks/4x6x25_m433_ZT.json.gz", null)).isPresent();
		assertThat(cx.parse("archive/2026-12/schemes/4x4x4_m48_Q.json.gz", null)).isEmpty();
		assertThat(cx.parse("catalogue/maple/10x10x20_rank1220_tensor.mpl", null)).isEmpty();
		assertThat(cx.parse("construction/seeds/16x16x17_2385.txt", null)).isEmpty();
	}

	/** Cloudroom's {@code schemes/ties/} (same-rank alternatives) is read like {@code schemes/}. */
	@Test
	public void cloudroom_ties_are_read() {
		UpstreamSchemeRepos.UpstreamSchemeRepo cr = UpstreamSchemeRepos.ALL.stream()
				.filter(r -> r.key().equals("cloudroom")).findFirst().orElseThrow();
		assertThat(cr.parse("schemes/ties/5x5x5_rank93.json", null)).isPresent();
		assertThat(cr.parse("third_party/perminov/2x3x15_m75_85d2_ZT.json", null)).isEmpty();
	}

	/** The sync's default band follows the coverage cap: at 32 it skipped 213 published shapes above 32. */
	@Test
	public void default_max_dim_is_the_catalog_coverage_cap() {
		assertThat(ImportUpstreamSchemeRepos.DEFAULT_MAX_DIM)
				.isEqualTo(eu.solven.matmul.catalog.CatalogLimits.CATALOG_MAX_DIM).isEqualTo(64);
	}
}
