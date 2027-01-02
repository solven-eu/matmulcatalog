package eu.solven.matmul.docs.migrate;

import static org.assertj.core.api.Assertions.assertThat;

import java.util.List;
import java.util.Map;
import java.util.regex.Pattern;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.docs.migrate.UpstreamSchemeRepos.UpstreamSchemeRepo;
import eu.solven.matmul.io.UpstreamPin;

/**
 * The registry moved from Java constants to {@code references/catalogs/upstream-repositories.json}
 * (2026-12-21). {@link #LEGACY} is the Java registry as it stood just before, verbatim: the
 * JSON-loaded {@link UpstreamSchemeRepos#ALL} must reproduce it field for field, so the move changed
 * nothing the importer reads. A deliberate change to an entry's importer fields (pattern, cap, layout,
 * source label …) updates its row here in the same commit — the diff then shows it was meant.
 */
public class TestUpstreamSchemeReposMatchesLegacy {

	static final List<UpstreamSchemeRepo> LEGACY = List.of(
			// WITTEVEEN
			new UpstreamSchemeRepo("witteveen", "MerlijnW70/fmm-schemes",
					"main", Pattern.compile("^schemes/(\\d+)x(\\d+)x(\\d+)_m(\\d+)_([A-Za-z0-9]+)\\.json$"), "witteveen_2026",
					"Witteveen 2026", 2026,
					"Merlijn S. Witteveen, New fast matrix multiplication schemes, doi:10.5281/zenodo.22943995, "
						+ "github.com/MerlijnW70/fmm-schemes — licensed CC BY 4.0"),
			// CLOUDROOM
			new UpstreamSchemeRepo("cloudroom", "matyasstoch/cloudroom-math",
					"main", Pattern.compile("^schemes/(?:ties/)?(\\d+)x(\\d+)x(\\d+)_rank(\\d+)\\.json$"), "cloudroom_2026",
					"Cloudroom Math 2026", 2026,
					"Cloudroom Math Campaign, Cloudroom Math: new matrix multiplication algorithms found by AI agents, "
						+ "github.com/matyasstoch/cloudroom-math — licensed Apache-2.0"),
			// MIZOPL
			new UpstreamSchemeRepo("mizopl", "mizopl/we-star", "main",
					Pattern.compile("^solutions/fast-matrix-multiplication/(?:zt_rank_schemes|slp_addition_reduced)/"
						+ "(\\d+)x(\\d+)x(\\d+)_m(\\d+)(?:_cr\\d+_cn\\d+)?_([A-Za-z0-9]+?)(_reduced)?\\.json$"),
					"mizopl_2026", "mizopl 2026", 2026,
					"mizopl (we*star), Fast matrix multiplication: ZT/Z rank schemes and addition-reduced SLPs, "
						+ "github.com/mizopl/we-star (solutions/fast-matrix-multiplication) — licensed MIT", 6),
			// SIDEBOTTOM
			new UpstreamSchemeRepo("sidebottom", "gsidebottom/mat_mul",
					"main",
					Pattern.compile("^(?:schemes|large|products|oblique)/[^/]+/(\\d+)x(\\d+)x(\\d+)_m(\\d+)(?:_(ZT|Z|Q))?\\.json\\.gz$"),
					"sidebottom_2026", "Sidebottom 2026", 2026,
					"Greg Sidebottom, mat_mul: matrix multiplication schemes — rank and operation-count records, in PLinOpt "
						+ "format, with Lean 4 proofs, github.com/gsidebottom/mat_mul — licensed Apache-2.0",
					0, true, 16),
			// HE_OBLIQUE
			new UpstreamSchemeRepo("he-oblique",
					"heht24-cyber/fmm-oblique-records", "main",
					Pattern.compile("^schemes_(?:classic_le16|large)/(\\d+)x(\\d+)x(\\d+)_m(\\d+)_[A-Za-z0-9]+\\.json\\.gz$"),
					"he_2026", "He 2026", 2026,
					"Haotian He, Oblique hyperplane projection deletion for fast matrix multiplication, "
						+ "github.com/heht24-cyber/fmm-oblique-records (release v1.0) — licensed MIT",
					0, true, 16),
			// CANLI — as PR #77 (2026-12) re-pointed it at the origin's Maple tensors (pinned).
			new UpstreamSchemeRepo("canli",
					"arhancanli/quantavane-fmm-records", "main",
					Pattern.compile("^schemes/[^/]+/(\\d+)x(\\d+)x(\\d+)_(\\d+)(?:_[A-Za-z0-9]+)?_tensor\\.mpl\\.bz2$"),
					"canli_2026", "Canli 2026", 2026,
					"Arhan Canli, Quantavane FMM records, github.com/arhancanli/quantavane-fmm-records — Maple tensors, "
							+ "pinned (README: CC BY 4.0 for the schemes; LICENSE file: CC BY 4.0 for graphs/, records.json "
							+ "and README only)",
					0, false, 0),
			// STAPLETON
			new UpstreamSchemeRepo("stapleton",
					"dronperminov/FastMatrixMultiplication", "master",
					Pattern.compile("^schemes/known/stapleton/additions_reduced_ZT/"
						+ "(\\d+)x(\\d+)x(\\d+)_m(\\d+)(?:_cr\\d+_cn\\d+)?_([A-Za-z0-9]+?)(_reduced)?\\.json$"),
					"stapleton_2026", "Stapleton 2026", 2026,
					"Joshua Stapleton, addition-reduced ternary schemes, read from Andrew Perminov's "
						+ "FastMatrixMultiplication (schemes/known/stapleton/additions_reduced_ZT)", 6),
			// SHUKLA
			new UpstreamSchemeRepo("shukla",
					"chandanshukla1989/fmm_decompositions", "main",
					Pattern.compile("^tensorDecomposition/(\\d+)x(\\d+)x(\\d+)_rank(\\d+)\\.json$"), "shukla_2026",
					"Shukla 2026", 2026,
					"Chandan Shukla, Verified bilinear decompositions for three small matrix formats, "
						+ "github.com/chandanshukla1989/fmm_decompositions — coefficient data offered for free reuse with "
						+ "attribution (README)",
					0, true, Integer.MAX_VALUE),
			// ZORTEX
			new UpstreamSchemeRepo("zortex",
					"ZortexHQ/fast-matrix-multiplication-certificates", "main",
					Pattern.compile("^schemes_all_438/RECORD_(\\d+)x(\\d+)x(\\d+)_m(\\d+)_(ZT|Z|Q)\\.json\\.gz$"), "zortex_2026",
					"Zortex 2026", 2026,
					"ZortexHQ (KwunHei Tsang), Matrix multiplication with certificates, "
						+ "github.com/ZortexHQ/fast-matrix-multiplication-certificates — no licence file; referenced by "
						+ "pinned commit, not redistributed",
					0, true, 0),
			// AVIV
			new UpstreamSchemeRepo("aviv", "avivorly/matmul-explicit-schemes",
					"main", Pattern.compile("(?!)"), "orly_2026", "Orly 2026", 2026,
					"Aviv Orly, matmul-explicit-schemes: explicit bilinear matrix multiplication schemes, "
						+ "github.com/avivorly/matmul-explicit-schemes — licensed CC BY 4.0",
					0, false, 16).withIndex("matmulcatalog-index.json"),
			// KJHQ
			new UpstreamSchemeRepo("kjhq", "kjhq/fmm-flip-records", "main",
					Pattern.compile("^schemes/(\\d+)x(\\d+)x(\\d+)_m(\\d+)_(ZT|Z|Q)\\.json\\.gz$"), "kjhq_2026",
					"kjhq 2026", 2026,
					"kjhq, fmm-flip-records: flip graph walks on Sidebottom's schemes, github.com/kjhq/fmm-flip-records — "
						+ "licensed Apache-2.0",
					0, true, 16),
			// AVIV_STACK
			new UpstreamSchemeRepo("aviv-stack",
					"aviv-stack/matmul-explicit-schemes", "main",
					Pattern.compile("^r\\d+/orly_2026-(\\d+)x(\\d+)x(\\d+)_m(\\d+)\\.json$"), "orly_2026_r01_r10", "Orly 2026", 2026,
					"Aviv Orly, matmul-explicit-schemes (releases r01-r10), github.com/aviv-stack/matmul-explicit-schemes — "
						+ "licensed CC BY 4.0",
					0, false, 16),
			// AVECVU
			new UpstreamSchemeRepo("avecvu", "avecvu/matmul-integer-schemes",
					"main", Pattern.compile("^(\\d+)x(\\d+)x(\\d+)_m(\\d+)_(ZT|Z|Q)\\.json$"), "avecvu_2026", "avecvu 2026",
					2026, "vu-h-le (avecvu), matmul-integer-schemes, github.com/avecvu/matmul-integer-schemes — licensed MIT"),
			// MINIMUMNZ
			new UpstreamSchemeRepo("minimumnz",
					"dronperminov/FastMatrixMultiplication", "master",
					Pattern.compile("^schemes/known/minimumnz/"
						+ "(\\d+)x(\\d+)x(\\d+)_m(\\d+)(?:_cr\\d+_cn\\d+)?_([A-Za-z0-9]+?)(_reduced)?\\.json$"),
					"minimumnz_2026", "minimumnz 2026", 2026,
					"minimumnz, addition-reduced ternary schemes (Perminov's PR #21), read from Andrew Perminov's FastMatrixMultiplication (schemes/known/minimumnz)", 6),
			// MIZAR107
			new UpstreamSchemeRepo("mizar107",
					"dronperminov/FastMatrixMultiplication", "master",
					Pattern.compile("^schemes/known/mizar-107/"
						+ "(\\d+)x(\\d+)x(\\d+)_m(\\d+)(?:_cr\\d+_cn\\d+)?_([A-Za-z0-9]+?)(_reduced)?\\.json$"),
					"mizar107_2026", "Mizar-107 2026", 2026,
					"Mizar-107, addition-reduced ternary schemes (Perminov's PR #22), read from Andrew Perminov's FastMatrixMultiplication (schemes/known/mizar-107)", 6),
			// VIFTODE4
			new UpstreamSchemeRepo("viftode4",
					"dronperminov/FastMatrixMultiplication", "master",
					Pattern.compile("^schemes/known/viftode4/"
						+ "(\\d+)x(\\d+)x(\\d+)_m(\\d+)(?:_cr\\d+_cn\\d+)?_([A-Za-z0-9]+?)(_reduced)?\\.json$"),
					"viftode4_2026", "viftode4 2026", 2026,
					"viftode4, addition-reduced ternary schedules (Perminov's issues #25-#27, PRs #24, #28), read from Andrew Perminov's FastMatrixMultiplication (schemes/known/viftode4)", 6),
			// WEIHAOYANG
			new UpstreamSchemeRepo("weihaoyang",
					"weihaoyang/FastMatrixMultiplication", "codex-additions-2510-3310",
					Pattern.compile("^schemes/known/weihaoyang/"
						+ "(\\d+)x(\\d+)x(\\d+)_m(\\d+)(?:_cr\\d+)?(?:_fv\\d+)?(?:_cn\\d+)?_([A-Za-z0-9]+?)(_reduced)?\\.json$"),
					"weihaoyang_2026", "weihaoyang 2026", 2026,
					"Wei-Hao Yang (weihaoyang), addition-reduced ternary schedules (Perminov's issue #23), "
						+ "github.com/weihaoyang/FastMatrixMultiplication — licensed MIT",
					6),
			// YBKIM
			new UpstreamSchemeRepo("ybkim",
					"ybkim95/world1-math-records-2026", "main", Pattern.compile("(?!)"), "kim_2026", "Kim 2026", 2026,
					"Yubin Kim (MIT), World #1 Mathematical Records (December 2026): fast matrix multiplication schemes "
						+ "cut from Khoruzhii's LITA8 cubes, github.com/ybkim95/world1-math-records-2026 — licensed MIT",
					0, true, 16).withIndex("matmulcatalog-index.json"));

	/** The mirror forks the Java registry resolved to ({@code UpstreamPin.MIRROR_OVERRIDES} + the default). */
	static final Map<String, String> LEGACY_MIRRORS = Map.ofEntries(
			Map.entry("MerlijnW70/fmm-schemes", "solven-eu/fmm-schemes"),
			Map.entry("matyasstoch/cloudroom-math", "solven-eu/cloudroom-math"),
			Map.entry("mizopl/we-star", "solven-eu/we-star"),
			Map.entry("gsidebottom/mat_mul", "solven-eu/mat_mul"),
			Map.entry("heht24-cyber/fmm-oblique-records", "solven-eu/fmm-oblique-records"),
			Map.entry("dronperminov/FastMatrixMultiplication", "solven-eu/FastMatrixMultiplication"),
			Map.entry("chandanshukla1989/fmm_decompositions", "solven-eu/fmm_decompositions"),
			Map.entry("ZortexHQ/fast-matrix-multiplication-certificates",
					"solven-eu/fast-matrix-multiplication-certificates"),
			Map.entry("avivorly/matmul-explicit-schemes", "solven-eu/matmul-explicit-schemes"),
			Map.entry("kjhq/fmm-flip-records", "solven-eu/fmm-flip-records"),
			Map.entry("aviv-stack/matmul-explicit-schemes", "solven-eu/aviv-stack-matmul-explicit-schemes"),
			Map.entry("avecvu/matmul-integer-schemes", "solven-eu/matmul-integer-schemes"),
			Map.entry("weihaoyang/FastMatrixMultiplication", "solven-eu/FastMatrixMultiplication"),
			Map.entry("ybkim95/world1-math-records-2026", "solven-eu/world1-math-records-2026"));

	@Test
	public void json_registry_reproduces_the_java_registry_field_by_field() {
		// startsWith, not containsExactly: the legacy entries must be reproduced, and a repository
		// wired since the move to JSON (riorio3, #78) is one more entry, not a broken migration.
		assertThat(UpstreamSchemeRepos.ALL).extracting(UpstreamSchemeRepo::key)
				.startsWith(LEGACY.stream().map(UpstreamSchemeRepo::key).toArray(String[]::new));
		for (int i = 0; i < LEGACY.size(); i++) {
			UpstreamSchemeRepo want = LEGACY.get(i);
			UpstreamSchemeRepo got = UpstreamSchemeRepos.ALL.get(i);
			String k = want.key();
			assertThat(got.repo()).as(k + ".repo").isEqualTo(want.repo());
			assertThat(got.branch()).as(k + ".branch").isEqualTo(want.branch());
			assertThat(got.name().pattern()).as(k + ".pattern").isEqualTo(want.name().pattern());
			assertThat(got.note()).as(k + ".note").isEqualTo(want.note());
			assertThat(got.source()).as(k + ".source").isEqualTo(want.source());
			assertThat(got.year()).as(k + ".year").isEqualTo(want.year());
			assertThat(got.citation()).as(k + ".citation").isEqualTo(want.citation());
			assertThat(got.slpGroup()).as(k + ".slpGroup").isEqualTo(want.slpGroup());
			assertThat(got.rankRows()).as(k + ".rankRows").isEqualTo(want.rankRows());
			// explicitMaxDim deliberately changed: 0 everywhere since 2026-12-22 (never copy), guarded by
			// TestUpstreamRepositoryRegistry. Every other field must match the Java registry it replaced.
			assertThat(got.explicitMaxDim()).as(k + ".explicitMaxDim").isZero();
			assertThat(got.index()).as(k + ".index").isEqualTo(want.index());
		}
	}

	@Test
	public void mirrors_are_unchanged() {
		LEGACY_MIRRORS.forEach((origin, mirror) -> assertThat(UpstreamPin.mirrorOf(origin)).as(origin).isEqualTo(mirror));
		// an origin the registry does not know keeps the default name
		assertThat(UpstreamPin.mirrorOf("someone/some-repo")).isEqualTo("solven-eu/some-repo");
	}

	@Test
	public void the_java_handles_are_the_json_entries() {
		assertThat(UpstreamSchemeRepos.WITTEVEEN).isSameAs(UpstreamSchemeRepos.byKey("witteveen"));
		assertThat(UpstreamSchemeRepos.YBKIM.key()).isEqualTo("ybkim");
		assertThat(UpstreamSchemeRepos.AVIV_STACK.key()).isEqualTo("aviv-stack");
		assertThat(UpstreamSchemeRepos.HE_OBLIQUE.key()).isEqualTo("he-oblique");
	}
}
