package eu.solven.matmul.docs.migrate;

import java.util.List;
import java.util.Optional;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

/**
 * The registry of third-party GitHub repositories that publish explicit schemes as
 * Perminov-style JSON ({@code n}, {@code m}, {@code u}, {@code v}, {@code w}) and that
 * the sync job pulls on a schedule ({@link ImportUpstreamSchemeRepos}). FMM-Lille and
 * Perminov have their own channels ({@code SyncReferenceCatalogs},
 * {@code ImportPerminovSchemes}, {@code ImportFmmTensorArtifacts}); the KGP LITA
 * archives have {@code ImportKhoruzhiiLita --download}.
 *
 * <p>Adding a source = one entry here (plus a REFERENCES.md entry, a
 * {@code docs/catalog.js} source → reference mapping, and — if Perminov mirrors it —
 * a {@code PerminovKnownAttribution} case). The sync job then imports every
 * {@code (shape, rank, class)} the catalog lacks, through the contributed-scheme gate,
 * stamped {@code discovery: "TBD"} for the audit ({@code RestampContributedProvenance}).</p>
 *
 * <p>A repository may also publish <em>addition-reduced</em> programs (Perminov's
 * {@code _reduced} layout: {@code u_fresh}/{@code v_fresh}/{@code w_fresh}). Those are
 * keyed by the pattern group {@link UpstreamSchemeRepo#slpGroup}: a file where that
 * group matches is pulled even when its {@code (shape, rank, class)} is already held,
 * because what it carries is the <em>program</em> — attached to the scheme we hold
 * when the matrices are identical, written as a new scheme otherwise.</p>
 */
public final class UpstreamSchemeRepos {
	private UpstreamSchemeRepos() {}

	/**
	 * One upstream repository.
	 *
	 * @param key      short handle ({@code --repo=key})
	 * @param repo     {@code owner/name}
	 * @param branch   branch to list
	 * @param name     pattern over the repo-relative path: groups 1–3 the shape, 4 the rank,
	 *                 optional group 5 a coefficient-class tag ({@code ZT}/{@code Z}/{@code Q});
	 *                 without a tag the class is unknown and the coarsest ({@code Q}) is
	 *                 assumed for the "already held" test
	 * @param note     filename label of the imported files
	 * @param source   {@code source} stamped on the imported files (the catalog's attribution key)
	 * @param year     {@code year} stamped
	 * @param citation how to credit the dataset (licence included) — goes into {@code discovery_note}
	 * @param slpGroup the pattern group that matches only on an addition-reduced (SLP) file,
	 *                 or 0 when the repository publishes none
	 * @param rankRows the files are in the rank-row sparse layout ({@code io.RankRowSchemeJson}:
	 *                 {@code w} has one row per product), not Perminov's
	 * @param explicitMaxDim largest dimension imported as an explicit catalog file. Above it a
	 *                 scheme is only <em>listed</em> (the rank digest
	 *                 {@code references/catalogs/upstream-repo-ranks.json}, read by the upstream
	 *                 scan): the repositories that set it publish hundreds of rational schemes of
	 *                 rank 2000–12000 whose canonical JSON runs to tens of MB each
	 * @param index    repo-relative path of the repository's {@code matmulcatalog-index/1} file
	 *                 ({@link eu.solven.matmul.io.SchemeRepositoryIndex}, PUBLISHING_SCHEMES.md), or null when
	 *                 it publishes none. When set, the index adds the files it lists to what
	 *                 {@code name} matches, its published hashes are checked, its licence decides
	 *                 copy-vs-pin, and its provenance is stamped per scheme
	 */
	public record UpstreamSchemeRepo(String key, String repo, String branch, Pattern name, String note, String source,
			int year, String citation, int slpGroup, boolean rankRows, int explicitMaxDim, String index) {

		/** A repository without an index file. */
		public UpstreamSchemeRepo(String key, String repo, String branch, Pattern name, String note, String source,
				int year, String citation, int slpGroup, boolean rankRows, int explicitMaxDim) {
			this(key, repo, branch, name, note, source, year, citation, slpGroup, rankRows, explicitMaxDim, null);
		}

		/** The same repository, reading its index file at {@code path}. */
		public UpstreamSchemeRepo withIndex(String path) {
			return new UpstreamSchemeRepo(key, repo, branch, name, note, source, year, citation, slpGroup, rankRows,
					explicitMaxDim, path);
		}

		/** A Perminov-layout repository, imported explicitly at every dimension. */
		public UpstreamSchemeRepo(String key, String repo, String branch, Pattern name, String note, String source,
				int year, String citation, int slpGroup) {
			this(key, repo, branch, name, note, source, year, citation, slpGroup, false, Integer.MAX_VALUE);
		}

		/** A repository without addition-reduced programs. */
		public UpstreamSchemeRepo(String key, String repo, String branch, Pattern name, String note, String source,
				int year, String citation) {
			this(key, repo, branch, name, note, source, year, citation, 0);
		}

		public String treeUrl() {
			return "https://api.github.com/repos/" + repo + "/git/trees/" + branch + "?recursive=1";
		}

		public String rawBase() {
			return "https://raw.githubusercontent.com/" + repo + "/" + branch + "/";
		}

		/** The scheme candidate a path stands for: the index entry when the index lists it, else the pattern. */
		public Optional<ImportUpstreamSchemeRepos.Candidate> parse(String path,
				eu.solven.matmul.io.SchemeRepositoryIndex idx) {
			if (idx != null) {
				var e = idx.entry(path);
				if (e.isPresent()) {
					var x = e.get();
					boolean reduced = parse(path).map(ImportUpstreamSchemeRepos.Candidate::reduced).orElse(false);
					return Optional.of(new ImportUpstreamSchemeRepos.Candidate(path, x.n(), x.m(), x.p(), x.rank(),
							KnownSchemeKeys.classOfTag(x.cls()), reduced));
				}
			}
			return parse(path);
		}

		/**
		 * The explicit-import cap in force: the registry's, except that an index declaring no
		 * licence forces pin-only (0) - we never copy the coefficients of an unlicensed repository.
		 */
		public int explicitMaxDim(eu.solven.matmul.io.SchemeRepositoryIndex idx) {
			return idx != null && !idx.licensed() ? 0 : explicitMaxDim;
		}

		public String blobBase() {
			return "https://github.com/" + repo + "/blob/" + branch + "/";
		}

		/** Shape / rank / class (and whether it is an SLP file) of an upstream path, or empty when it is not a scheme file. */
		public Optional<ImportUpstreamSchemeRepos.Candidate> parse(String path) {
			Matcher m = name.matcher(path);
			if (!m.matches()) return Optional.empty();
			String cls = m.groupCount() >= 5 && m.group(5) != null ? KnownSchemeKeys.classOfTag(m.group(5))
					: KnownSchemeKeys.Q;
			boolean reduced = slpGroup > 0 && m.groupCount() >= slpGroup && m.group(slpGroup) != null;
			return Optional.of(new ImportUpstreamSchemeRepos.Candidate(path, Integer.parseInt(m.group(1)),
					Integer.parseInt(m.group(2)), Integer.parseInt(m.group(3)), Integer.parseInt(m.group(4)), cls,
					reduced));
		}
	}

	/** Merlijn S. Witteveen's dataset — REFERENCES [90]. */
	public static final UpstreamSchemeRepo WITTEVEEN = new UpstreamSchemeRepo("witteveen", "MerlijnW70/fmm-schemes",
			"main", Pattern.compile("^schemes/(\\d+)x(\\d+)x(\\d+)_m(\\d+)_([A-Za-z0-9]+)\\.json$"), "witteveen_2026",
			"Witteveen 2026", 2026,
			"Merlijn S. Witteveen, New fast matrix multiplication schemes, doi:10.5281/zenodo.22943995, "
					+ "github.com/MerlijnW70/fmm-schemes — licensed CC BY 4.0");

	/** The Cloudroom Math Campaign's dataset — REFERENCES [91], issue #12. */
	public static final UpstreamSchemeRepo CLOUDROOM = new UpstreamSchemeRepo("cloudroom", "matyasstoch/cloudroom-math",
			"main", Pattern.compile("^schemes/(\\d+)x(\\d+)x(\\d+)_rank(\\d+)\\.json$"), "cloudroom_2026",
			"Cloudroom Math 2026", 2026,
			"Cloudroom Math Campaign, Cloudroom Math: new matrix multiplication algorithms found by AI agents, "
					+ "github.com/matyasstoch/cloudroom-math — licensed Apache-2.0");

	/**
	 * mizopl / we*star — REFERENCES [92], issue #20. Two directories under
	 * {@code solutions/fast-matrix-multiplication/}: {@code zt_rank_schemes/} (ternary / integer
	 * rank schemes, Perminov sparse layout, {@code {shape}_m{rank}_{ZT|Z}.json}) and
	 * {@code slp_addition_reduced/} (addition-reduced programs, Perminov {@code _reduced}
	 * layout, {@code {shape}_m{rank}_cr{reduced}_cn{naive}_ZT_reduced.json} — group 6).
	 * Perminov mirrors the rank schemes under {@code known/mizopl/} (not the programs);
	 * we pull from the origin.
	 */
	public static final UpstreamSchemeRepo MIZOPL = new UpstreamSchemeRepo("mizopl", "mizopl/we-star", "main",
			Pattern.compile("^solutions/fast-matrix-multiplication/(?:zt_rank_schemes|slp_addition_reduced)/"
					+ "(\\d+)x(\\d+)x(\\d+)_m(\\d+)(?:_cr\\d+_cn\\d+)?_([A-Za-z0-9]+?)(_reduced)?\\.json$"),
			"mizopl_2026", "mizopl 2026", 2026,
			"mizopl (we*star), Fast matrix multiplication: ZT/Z rank schemes and addition-reduced SLPs, "
					+ "github.com/mizopl/we-star (solutions/fast-matrix-multiplication) — licensed MIT", 6);

	/**
	 * Greg Sidebottom's {@code mat_mul} — REFERENCES [93]. One folder per scheme under
	 * {@code schemes/} (records up to 16, with PLinOpt programs beside the JSON), {@code large/}
	 * (deletions from the LITA squares 17³–32³, each followed by LITA's 2-reduction) and
	 * {@code products/} (shared-factor products and deletions from them); the scheme itself is
	 * {@code {shape}_m{rank}[_{ZT|Z|Q}].json.gz} - Perminov dense layout under {@code schemes/}, rank rows under the two others. Perminov mirrors four
	 * under {@code known/gsidebottom/}; we pull from the origin.
	 */
	public static final UpstreamSchemeRepo SIDEBOTTOM = new UpstreamSchemeRepo("sidebottom", "gsidebottom/mat_mul",
			"main",
			Pattern.compile("^(?:schemes|large|products)/[^/]+/(\\d+)x(\\d+)x(\\d+)_m(\\d+)(?:_(ZT|Z|Q))?\\.json\\.gz$"),
			"sidebottom_2026", "Sidebottom 2026", 2026,
			"Greg Sidebottom, mat_mul: matrix multiplication schemes — rank and operation-count records, in PLinOpt "
					+ "format, with Lean 4 proofs, github.com/gsidebottom/mat_mul — licensed Apache-2.0",
			0, true, 16);

	/**
	 * Haotian He's oblique-projection records — REFERENCES [94], announced as Perminov's
	 * issue #18 (2026-11-24). {@code schemes_classic_le16/} (10 schemes) and
	 * {@code schemes_large/} (48, up to 30), {@code {shape}_m{rank}_{dyadic|Q}.json.gz} in the
	 * rank-row layout. The filename tag names the denominators (dyadic = ℤ[1/2]), not one of
	 * our coefficient classes — every file is a Q scheme — so it is not captured.
	 */
	public static final UpstreamSchemeRepo HE_OBLIQUE = new UpstreamSchemeRepo("he-oblique",
			"heht24-cyber/fmm-oblique-records", "main",
			Pattern.compile("^schemes_(?:classic_le16|large)/(\\d+)x(\\d+)x(\\d+)_m(\\d+)_[A-Za-z0-9]+\\.json\\.gz$"),
			"he_2026", "He 2026", 2026,
			"Haotian He, Oblique hyperplane projection deletion for fast matrix multiplication, "
					+ "github.com/heht24-cyber/fmm-oblique-records (release v1.0) — licensed MIT",
			0, true, 16);

	/**
	 * Arhan Canli's Quantavane records ⟨9,10,11⟩=640 and ⟨9,11,11⟩=708 — REFERENCES [95]. The
	 * origin ({@code arhancanli/quantavane-fmm-records}) publishes Maple tensors
	 * ({@code .mpl.bz2}); Perminov's mirror {@code known/arhancanli/} holds the two records as
	 * JSON, which is what this entry pulls. The origin's intermediate schemes (641, 642, 643,
	 * 709) are not mirrored and not imported.
	 */
	public static final UpstreamSchemeRepo CANLI = new UpstreamSchemeRepo("canli",
			"dronperminov/FastMatrixMultiplication", "master",
			Pattern.compile("^schemes/known/arhancanli/(\\d+)x(\\d+)x(\\d+)_m(\\d+)\\.json$"), "canli_2026",
			"Canli 2026", 2026,
			"Arhan Canli, Quantavane FMM records, github.com/arhancanli/quantavane-fmm-records — read from Andrew "
					+ "Perminov's mirror (FastMatrixMultiplication schemes/known/arhancanli)");

	/**
	 * Joshua Stapleton's 81 addition-reduced ternary programs — REFERENCES [96]. Published in
	 * Perminov's repository only ({@code known/stapleton/additions_reduced_ZT/}, his commit of
	 * 2026-11-12), in his {@code _reduced} layout — group 6 marks the program.
	 */
	public static final UpstreamSchemeRepo STAPLETON = new UpstreamSchemeRepo("stapleton",
			"dronperminov/FastMatrixMultiplication", "master",
			Pattern.compile("^schemes/known/stapleton/additions_reduced_ZT/"
					+ "(\\d+)x(\\d+)x(\\d+)_m(\\d+)(?:_cr\\d+_cn\\d+)?_([A-Za-z0-9]+?)(_reduced)?\\.json$"),
			"stapleton_2026", "Stapleton 2026", 2026,
			"Joshua Stapleton, addition-reduced ternary schemes, read from Andrew Perminov's "
					+ "FastMatrixMultiplication (schemes/known/stapleton/additions_reduced_ZT)", 6);

	/**
	 * Chandan Shukla's three integer decompositions — REFERENCES [97], the "Shukla 2026" FMM-Lille
	 * cites for ⟨10,19,24⟩=2723 and ⟨14,18,19⟩=2829 (the third, ⟨10,13,36⟩=2786, is past the
	 * importer's default {@code --max-dim=32}). {@code tensorDecomposition/{shape}_rank{r}.json},
	 * rank rows of {@code [index, value]} under {@code dimensions} / {@code rank}; the
	 * {@code 14x19x18} file is the same scheme in another orientation and reads as already held.
	 * No licence file; the README offers the coefficient data "for free reuse … with attribution".
	 */
	public static final UpstreamSchemeRepo SHUKLA = new UpstreamSchemeRepo("shukla",
			"chandanshukla1989/fmm_decompositions", "main",
			Pattern.compile("^tensorDecomposition/(\\d+)x(\\d+)x(\\d+)_rank(\\d+)\\.json$"), "shukla_2026",
			"Shukla 2026", 2026,
			"Chandan Shukla, Verified bilinear decompositions for three small matrix formats, "
					+ "github.com/chandanshukla1989/fmm_decompositions — coefficient data offered for free reuse with "
					+ "attribution (README)",
			0, true, Integer.MAX_VALUE);

	/**
	 * ZortexHQ's certificates — REFERENCES [98], issue #31 (KwunHei Tsang). 499 files
	 * {@code schemes_all_438/RECORD_{shape}_m{rank}_{ZT|Z|Q}.json.gz} (438 primary records + 61
	 * ternary variants), dense rank rows with {@code w} column-major. Built by uneven block
	 * substitution of known schemes (e.g. a ⟨3,4,6⟩:54 outer scheme), without a published
	 * replayable history. The repository carries <b>no licence file</b>, so nothing is copied:
	 * {@code explicitMaxDim = 0} makes every file a pinned stub ({@code --pin-large}), the bytes
	 * staying upstream and on the solven-eu fork.
	 */
	public static final UpstreamSchemeRepo ZORTEX = new UpstreamSchemeRepo("zortex",
			"ZortexHQ/fast-matrix-multiplication-certificates", "main",
			Pattern.compile("^schemes_all_438/RECORD_(\\d+)x(\\d+)x(\\d+)_m(\\d+)_(ZT|Z|Q)\\.json\\.gz$"), "zortex_2026",
			"Zortex 2026", 2026,
			"ZortexHQ (KwunHei Tsang), Matrix multiplication with certificates, "
					+ "github.com/ZortexHQ/fast-matrix-multiplication-certificates — no licence file; referenced by "
					+ "pinned commit, not redistributed",
			0, true, 0);

	/**
	 * Aviv Orly's explicit schemes — REFERENCES [99], issue #65 (wiring) after the release
	 * issues #48–#58 and #64. Read through its {@code matmulcatalog-index/1} file only: the
	 * index lists every scheme (2 826 files at its announcement in #65, 3 536 on 2026-12-15) with format, rank, class (Z/Q)
	 * and sha256, in this catalog's own sparse layout. The pattern matches nothing on purpose:
	 * a file the index does not list is not his claim (earlier releases withdrew rows), so it
	 * is never read. Licensed CC BY 4.0, so files up to the same explicit cap as Sidebottom's
	 * (16) are copied; larger ones (most of them) are pinned stubs, drained by the budgeted,
	 * records-first sync. Construction: uneven block recombination over outer bases our pool
	 * lacked (⟨3,4,6⟩:54, ⟨2,5,6⟩:47, ⟨4,4,10⟩:115), plus post-assembly saving steps; see the
	 * 2026-12-11 entry of research/DISCOVERIES_PENDING_ANALYSIS.md.
	 */
	public static final UpstreamSchemeRepo AVIV = new UpstreamSchemeRepo("aviv", "avivorly/matmul-explicit-schemes",
			"main", Pattern.compile("(?!)"), "orly_2026", "Orly 2026", 2026,
			"Aviv Orly, matmul-explicit-schemes: explicit bilinear matrix multiplication schemes, "
					+ "github.com/avivorly/matmul-explicit-schemes — licensed CC BY 4.0",
			0, false, 16).withIndex("matmulcatalog-index.json");

	/**
	 * kjhq's flip-walk records — REFERENCES [100], issue #57. 25 schemes over Q
	 * {@code schemes/{shape}_m{rank}_Q.json.gz}, rank rows in He's {@code u_sparse} layout
	 * ({@code w} transposed as in Perminov's files), each 1 to 10 products below its format's best:
	 * a flip graph walk in exact rational arithmetic, started from a Sidebottom file
	 * ({@code gsidebottom/mat_mul} at {@code a39a5b6}). Every format is above 16, so every file is a
	 * pinned stub. Licensed Apache-2.0.
	 */
	public static final UpstreamSchemeRepo KJHQ = new UpstreamSchemeRepo("kjhq", "kjhq/fmm-flip-records", "main",
			Pattern.compile("^schemes/(\\d+)x(\\d+)x(\\d+)_m(\\d+)_(ZT|Z|Q)\\.json\\.gz$"), "kjhq_2026",
			"kjhq 2026", 2026,
			"kjhq, fmm-flip-records: flip graph walks on Sidebottom's schemes, github.com/kjhq/fmm-flip-records — "
					+ "licensed Apache-2.0",
			0, true, 16);

	/**
	 * Aviv Orly's earlier releases r01..r10 — REFERENCES [99], issues #32–#56. Same author and licence
	 * (CC BY 4.0) as {@link #AVIV}, in the {@code aviv-stack} organisation, without a JSON index (a
	 * per-release {@code INDEX.tsv}); files {@code r<NN>/orly_2026-<shape>_m<rank>.json} in this catalog's own
	 * sparse layout. Found 2026-12-16 through Perminov's {@code schemes/known/aviv-stack} mirror (75 files),
	 * which showed that the {@code avivorly} index (r12 onwards) covers only half of Aviv's work. Same cap
	 * as {@link #AVIV}: copied up to 16, pinned above.
	 */
	public static final UpstreamSchemeRepo AVIV_STACK = new UpstreamSchemeRepo("aviv-stack",
			"aviv-stack/matmul-explicit-schemes", "main",
			Pattern.compile("^r\\d+/orly_2026-(\\d+)x(\\d+)x(\\d+)_m(\\d+)\\.json$"), "orly_2026_r01_r10", "Orly 2026", 2026,
			"Aviv Orly, matmul-explicit-schemes (releases r01-r10), github.com/aviv-stack/matmul-explicit-schemes — "
					+ "licensed CC BY 4.0",
			0, false, 16);

	/**
	 * avecvu (vu-h-le)'s integer schemes — REFERENCES [101], announced in Perminov's issue #29
	 * (2026-12-09): ℤ⟨4,11,16⟩=477, against 480 for Z and ZT in Perminov's table. Perminov layout, MIT.
	 * Not a record here (Aviv Orly's integer ⟨4,11,16⟩=474), registered for coverage.
	 */
	public static final UpstreamSchemeRepo AVECVU = new UpstreamSchemeRepo("avecvu", "avecvu/matmul-integer-schemes",
			"main", Pattern.compile("^(\\d+)x(\\d+)x(\\d+)_m(\\d+)_(ZT|Z|Q)\\.json$"), "avecvu_2026", "avecvu 2026",
			2026, "vu-h-le (avecvu), matmul-integer-schemes, github.com/avecvu/matmul-integer-schemes — licensed MIT");

	/**
	 * Addition-reduced ternary programs at known ranks that Perminov took from pull requests and gists
	 * (his {@code schemes/known/<login>}); no origin repository carries them, so they are read from his
	 * mirror like {@link #STAPLETON}. REFERENCES [102]–[104].
	 */
	public static final UpstreamSchemeRepo MINIMUMNZ = new UpstreamSchemeRepo("minimumnz",
			"dronperminov/FastMatrixMultiplication", "master",
			Pattern.compile("^schemes/known/minimumnz/"
					+ "(\\d+)x(\\d+)x(\\d+)_m(\\d+)(?:_cr\\d+_cn\\d+)?_([A-Za-z0-9]+?)(_reduced)?\\.json$"),
			"minimumnz_2026", "minimumnz 2026", 2026,
			"minimumnz, addition-reduced ternary schemes (Perminov's PR #21), read from Andrew Perminov's FastMatrixMultiplication (schemes/known/minimumnz)", 6);
	public static final UpstreamSchemeRepo MIZAR107 = new UpstreamSchemeRepo("mizar107",
			"dronperminov/FastMatrixMultiplication", "master",
			Pattern.compile("^schemes/known/mizar-107/"
					+ "(\\d+)x(\\d+)x(\\d+)_m(\\d+)(?:_cr\\d+_cn\\d+)?_([A-Za-z0-9]+?)(_reduced)?\\.json$"),
			"mizar107_2026", "Mizar-107 2026", 2026,
			"Mizar-107, addition-reduced ternary schemes (Perminov's PR #22), read from Andrew Perminov's FastMatrixMultiplication (schemes/known/mizar-107)", 6);
	public static final UpstreamSchemeRepo VIFTODE4 = new UpstreamSchemeRepo("viftode4",
			"dronperminov/FastMatrixMultiplication", "master",
			Pattern.compile("^schemes/known/viftode4/"
					+ "(\\d+)x(\\d+)x(\\d+)_m(\\d+)(?:_cr\\d+_cn\\d+)?_([A-Za-z0-9]+?)(_reduced)?\\.json$"),
			"viftode4_2026", "viftode4 2026", 2026,
			"viftode4, addition-reduced ternary schedules (Perminov's issues #25-#27, PRs #24, #28), read from Andrew Perminov's FastMatrixMultiplication (schemes/known/viftode4)", 6);

	/**
	 * Wei-Hao Yang's two addition-reduced ternary schedules (ZT⟨2,5,10⟩:79, ZT⟨3,3,10⟩:69), Perminov's
	 * issue #23, on branch {@code codex-additions-2510-3310} of his MIT fork; not merged upstream when
	 * registered (2026-12-16). REFERENCES [105]. When Perminov mirrors them under
	 * {@code schemes/known/weihaoyang}, read them from there like {@link #STAPLETON}.
	 */
	public static final UpstreamSchemeRepo WEIHAOYANG = new UpstreamSchemeRepo("weihaoyang",
			"weihaoyang/FastMatrixMultiplication", "codex-additions-2510-3310",
			Pattern.compile("^schemes/known/weihaoyang/"
					+ "(\\d+)x(\\d+)x(\\d+)_m(\\d+)(?:_cr\\d+)?(?:_fv\\d+)?(?:_cn\\d+)?_([A-Za-z0-9]+?)(_reduced)?\\.json$"),
			"weihaoyang_2026", "weihaoyang 2026", 2026,
			"Wei-Hao Yang (weihaoyang), addition-reduced ternary schedules (Perminov's issue #23), "
					+ "github.com/weihaoyang/FastMatrixMultiplication — licensed MIT",
			6);

	/**
	 * Yubin Kim's records — REFERENCES [106], issue #74. 16 schemes over Q (⟨13,14,14⟩:1537 to
	 * ⟨25,26,26⟩:7947, rank rows in He's {@code u_sparse} layout, {@code .json.gz}), read through its
	 * {@code matmulcatalog-index/1} file only: the index lists every scheme with format, rank, class and
	 * both sha256, so the pattern matches nothing on purpose. Each is cut from a cube of Khoruzhii's
	 * LITA8 archive ([82]) one size up (oblique hyperplane projection deletion as He [94], then Khatri-Rao
	 * left-nullspace elimination and pivot exchange). Licensed MIT; same cap as {@link #KJHQ} (16), so
	 * the two formats within it (⟨13,14,14⟩, ⟨15,16,16⟩) are copied and the 14 others are pinned stubs.
	 */
	public static final UpstreamSchemeRepo YBKIM = new UpstreamSchemeRepo("ybkim",
			"ybkim95/world1-math-records-2026", "main", Pattern.compile("(?!)"), "kim_2026", "Kim 2026", 2026,
			"Yubin Kim (MIT), World #1 Mathematical Records (December 2026): fast matrix multiplication schemes "
					+ "cut from Khoruzhii's LITA8 cubes, github.com/ybkim95/world1-math-records-2026 — licensed MIT",
			0, true, 16).withIndex("matmulcatalog-index.json");

	public static final List<UpstreamSchemeRepo> ALL = List.of(WITTEVEEN, CLOUDROOM, MIZOPL, SIDEBOTTOM, HE_OBLIQUE,
			CANLI, STAPLETON, SHUKLA, ZORTEX, AVIV, KJHQ, AVIV_STACK, AVECVU, MINIMUMNZ, MIZAR107, VIFTODE4,
			WEIHAOYANG, YBKIM);

	public static UpstreamSchemeRepo byKey(String key) {
		return ALL.stream().filter(r -> r.key().equals(key)).findFirst()
				.orElseThrow(() -> new IllegalArgumentException("unknown upstream repo '" + key + "'; known: "
						+ ALL.stream().map(UpstreamSchemeRepo::key).toList()));
	}
}
