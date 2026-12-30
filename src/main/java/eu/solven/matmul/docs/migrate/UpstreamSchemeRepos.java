package eu.solven.matmul.docs.migrate;

import java.util.List;
import java.util.Optional;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

import eu.solven.matmul.io.UpstreamRepositoryRegistry;

/**
 * The registry of third-party GitHub repositories that publish explicit schemes as
 * Perminov-style JSON ({@code n}, {@code m}, {@code u}, {@code v}, {@code w}), rank-row JSON or
 * FMM-Lille Maple tensors ({@code *_tensor.mpl.bz2}, read from the bytes by
 * {@link eu.solven.matmul.io.UpstreamPin#decode}) and that
 * the sync job pulls on a schedule ({@link ImportUpstreamSchemeRepos}). FMM-Lille and
 * Perminov have their own channels ({@code SyncReferenceCatalogs},
 * {@code ImportPerminovSchemes}, {@code ImportFmmTensorArtifacts}); the KGP LITA
 * archives have {@code ImportKhoruzhiiLita --download}.
 *
 * <p>Adding a source = one object in {@code references/catalogs/upstream-repositories.json}
 * (the single source of truth, {@link UpstreamRepositoryRegistry}; add a handle below only if Java
 * code names it), plus a REFERENCES.md entry, a {@code docs/catalog.js} source → reference mapping,
 * a {@code solven-eu} mirror fork when the entry may pin, and — if Perminov mirrors it — a
 * {@code PerminovKnownAttribution} case; then regenerate {@code references/WIRED_REPOSITORIES.md}
 * ({@code GenerateWiredRepositories}). {@code TestUpstreamRepositoryRegistry} checks the cross-links.
 * The sync job then imports what the catalog lacks through the contributed-scheme gate, stamped
 * {@code discovery: "TBD"} for the audit ({@code RestampContributedProvenance}).</p>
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

		/** This entry with another explicit-import cap (tests of the planner's cap logic; the registry is 0). */
		public UpstreamSchemeRepo withExplicitMaxDim(int cap) {
			return new UpstreamSchemeRepo(key, repo, branch, name, note, source, year, citation, slpGroup, rankRows,
					cap, index);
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

	/**
	 * Every entry of {@code references/catalogs/upstream-repositories.json}
	 * ({@link UpstreamRepositoryRegistry}), in file order. The JSON is the single source: provenance,
	 * licence, authors, mirror and REFERENCES number live there, next to what the importer reads here.
	 */
	public static final List<UpstreamSchemeRepo> ALL = UpstreamRepositoryRegistry.get().repositories().stream()
			.map(UpstreamSchemeRepos::of).toList();

	/** The importer's view of one registry entry. */
	public static UpstreamSchemeRepo of(UpstreamRepositoryRegistry.Entry e) {
		return new UpstreamSchemeRepo(e.key(), e.repo(), e.branch(), Pattern.compile(e.pathPattern()), e.note(),
				e.source(), e.year(), e.citation(), e.slpGroup(), e.rankRows(), e.explicitMaxDimOrMax(), e.index());
	}

	// Handles kept for the callers of the Java registry (tests, ImportWitteveenSchemes): each is the
	// JSON entry of that key, so a missing key fails at class initialisation, never silently.
	/** Merlijn S. Witteveen's dataset — REFERENCES [90]. */
	public static final UpstreamSchemeRepo WITTEVEEN = byKey("witteveen");
	/** The Cloudroom Math Campaign's dataset — REFERENCES [91]. */
	public static final UpstreamSchemeRepo CLOUDROOM = byKey("cloudroom");
	/** mizopl / we*star: rank schemes and addition-reduced programs (slpGroup 6) — REFERENCES [92]. */
	public static final UpstreamSchemeRepo MIZOPL = byKey("mizopl");
	/** Greg Sidebottom's {@code mat_mul}, rank rows, capped at 16 — REFERENCES [93]. */
	public static final UpstreamSchemeRepo SIDEBOTTOM = byKey("sidebottom");
	/** Haotian He's oblique-projection records, rank rows, capped at 16 — REFERENCES [94]. */
	public static final UpstreamSchemeRepo HE_OBLIQUE = byKey("he-oblique");
	/** Arhan Canli's Quantavane records: FMM-Lille Maple tensors read from the origin, pinned — REFERENCES [95]. */
	public static final UpstreamSchemeRepo CANLI = byKey("canli");
	/** Joshua Stapleton's addition-reduced programs, read from Perminov's mirror — REFERENCES [96]. */
	public static final UpstreamSchemeRepo STAPLETON = byKey("stapleton");
	/** Chandan Shukla's three integer decompositions — REFERENCES [97]. */
	public static final UpstreamSchemeRepo SHUKLA = byKey("shukla");
	/** ZortexHQ's certificates, pinned only ({@code explicitMaxDim = 0}) — REFERENCES [98]. */
	public static final UpstreamSchemeRepo ZORTEX = byKey("zortex");
	/** Aviv Orly's explicit schemes, read through their index — REFERENCES [99]. */
	public static final UpstreamSchemeRepo AVIV = byKey("aviv");
	/** kjhq's flip-walk records — REFERENCES [100]. */
	public static final UpstreamSchemeRepo KJHQ = byKey("kjhq");
	/** Aviv Orly's earlier releases r01..r10 — REFERENCES [99]. */
	public static final UpstreamSchemeRepo AVIV_STACK = byKey("aviv-stack");
	/** avecvu (vu-h-le)'s integer schemes — REFERENCES [101]. */
	public static final UpstreamSchemeRepo AVECVU = byKey("avecvu");
	/** Addition-reduced programs read from Perminov's mirror — REFERENCES [102]–[104]. */
	public static final UpstreamSchemeRepo MINIMUMNZ = byKey("minimumnz");
	public static final UpstreamSchemeRepo MIZAR107 = byKey("mizar107");
	public static final UpstreamSchemeRepo VIFTODE4 = byKey("viftode4");
	/** Wei-Hao Yang's addition-reduced schedules, on a branch of his Perminov fork — REFERENCES [105]. */
	public static final UpstreamSchemeRepo WEIHAOYANG = byKey("weihaoyang");
	/** Yubin Kim's records, read through their index — REFERENCES [106]. */
	public static final UpstreamSchemeRepo YBKIM = byKey("ybkim");
	/** Rio Zelaya's records, read through their index (all pinned: every side is 18 to 32) — REFERENCES [107], #78. */
	public static final UpstreamSchemeRepo RIORIO3 = byKey("riorio3");
	/** MetaFlip's exact schemes over Q, read through their index; no licence, so pinned only — REFERENCES [108], #71. */
	public static final UpstreamSchemeRepo METAFLIP = byKey("metaflip");
	/** Bartosz Paprzycki's Q⟨4,4,6⟩=72 and two concatenations, read through the index; no licence, so pinned only — REFERENCES [109], #120. */
	public static final UpstreamSchemeRepo COMPXED = byKey("compxed");
	/** Wayde Lyle's 51 certificates (dense rows, trace or direct convention), pinned — REFERENCES [110]. */
	public static final UpstreamSchemeRepo LYLE_RECORDS = byKey("lyle-records");
	/** Wayde Lyle's four ternary witnesses (dense rows, trace convention), pinned — REFERENCES [110]. */
	public static final UpstreamSchemeRepo LYLE_TERNARY = byKey("lyle-ternary");

	public static UpstreamSchemeRepo byKey(String key) {
		return ALL.stream().filter(r -> r.key().equals(key)).findFirst()
				.orElseThrow(() -> new IllegalArgumentException("unknown upstream repo '" + key + "'; known: "
						+ ALL.stream().map(UpstreamSchemeRepo::key).toList()));
	}
}
