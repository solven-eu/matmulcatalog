package eu.solven.matmul.catalog;

import java.util.Map;
import java.util.Optional;
import java.util.Set;

/**
 * Re-attribution of schemes that live under Perminov's
 * <a href="https://github.com/dronperminov/FastMatrixMultiplication">FastMatrixMultiplication</a>
 * {@code schemes/known/<sub-source>/} subtree.
 *
 * <p>Perminov files a scheme under {@code known/<sub>} precisely because it
 * <b>originates elsewhere</b> — he merely re-encodes / mirrors it (his README
 * "Analyzed Schemes &amp; Data Sources" names the upstream for each sub-folder).
 * Crediting {@code "Perminov 2023"} for those misattributes the historical
 * record: e.g. {@code ⟨2,7,7⟩=76} sits under {@code known/meta_flip_graph/} and is
 * <b>Kauers &amp; Wood 2025</b>'s meta-flip-graph result (arXiv:2510.19787), NOT
 * Perminov's. Only {@code schemes/results/*} is Perminov's own work.</p>
 *
 * <p>This is the Perminov analogue of the FMM-Lille aggregator exception in
 * {@code GenerateCatalogManifest}: an aggregator's republication is attributed to
 * the true originator, not to the aggregator. The link back to Perminov's file is
 * preserved separately in {@code source_scheme_url} / {@code original_source_path}
 * (and {@code imported_via}), so provenance is not lost — only the {@code source}
 * (= discoverer) is corrected.</p>
 *
 * <p>The mapping is keyed off the {@code original_source_path} (Perminov's own
 * directory layout), NOT the local filename — content/provenance drives metadata
 * (the repo's "read from CONTENT, never the filename" rule).</p>
 */
public final class PerminovKnownAttribution {
	private PerminovKnownAttribution() {}

	/**
	 * The {@code source} of a scheme taken from Perminov's {@code schemes/known/tensor/} (his FMM-Lille
	 * mirror): the publisher we pin. The same label as his own results, which the manifest's
	 * {@code normalizeSource} renders as such.
	 */
	public static final String TENSOR_PUBLISHER = "Perminov 2023";

	/** What to do with a scheme found at a given Perminov path. */
	public enum Disposition {
		/** Originates with an external author — {@code source} becomes that author. */
		EXTERNAL,
		/** Perminov's own discovery ({@code schemes/results/*}) — keep "Perminov 2023". */
		PERMINOV_OWN,
		/**
		 * A redundant mirror we already obtain by other means — {@code tensor}
		 * (FMM, pulled via our own FMM channel) and {@code matmulcatalog} (this
		 * very repo). Importers must NOT freshly pull these; existing on-disk
		 * copies are re-attributed (to their true origin), never silently deleted
		 * — they may be load-bearing recombination bases for derived schemes.
		 */
		SKIP_FRESH_IMPORT
	}

	/** Corrected attribution for a Perminov-repo path. */
	public record Attribution(String source, Disposition disposition) {
		public boolean isPerminovOwn() {
			return disposition == Disposition.PERMINOV_OWN;
		}
	}

	/**
	 * Map a Perminov-repo-relative path to its corrected attribution.
	 *
	 * @param originalSourcePath e.g. {@code "schemes/known/meta_flip_graph/277/k….m"}
	 *        or {@code "schemes/results/Z/2x7x7_m76_….json"}. {@code null}/blank →
	 *        empty (caller keeps the existing source).
	 * @return the corrected attribution, or empty when the path carries no signal.
	 */
	public static Optional<Attribution> forPath(String originalSourcePath) {
		if (originalSourcePath == null || originalSourcePath.isBlank()) {
			return Optional.empty();
		}
		String p = originalSourcePath.replace('\\', '/');
		int k = p.indexOf("known/");
		if (k < 0) {
			int s = p.indexOf("schemes/");
			String thirdParty = THIRD_PARTY_IN_RESULTS.get(s < 0 ? p : p.substring(s));
			if (thirdParty != null) {
				return external(thirdParty);
			}
			// Anything else NOT under known/ (notably schemes/results/*) is Perminov's own.
			return Optional.of(new Attribution("Perminov 2023", Disposition.PERMINOV_OWN));
		}
		String rest = p.substring(k + "known/".length());
		int slash = rest.indexOf('/');
		String sub = slash < 0 ? rest : rest.substring(0, slash);
		String file = rest.substring(rest.lastIndexOf('/') + 1);
		switch (sub) {
		case "meta_flip_graph":
			// arXiv:2510.19787 "Exploring the Meta Flip Graph for Matrix Multiplication"
			// (Oct 2025). NOTE: the *meta* flip graph is 2025; the *original* flip graph
			// is Kauers-Moosbauer 2022/2023 (the jakobmoosbauer_flips folder below).
			return external("Kauers & Wood 2025");
		case "alpha_tensor":
			return external("AlphaTensor 2022");
		case "alpha_evolve":
			return external("AlphaEvolve 2025");
		case "a_60_addition":
			return external("Stapleton 2025 (a=60)");
		case "jakobmoosbauer_flips":
			return external("Kauers-Moosbauer 2023");
		case "jakobmoosbauer_symmetric_flips":
			return external("Moosbauer-Poole 2025");
		case "fmm_add_reduction":
			return external("FMM add-reduction (werekorren)");
		case "classic":
			// classic/<Author>-<dims>-<rank>…  — the filename names the literature author.
			return external(classicAuthor(file));
		case "tensor":
			// Perminov's mirror of FMM-Lille's Maple tensor dumps. The file we hold is what
			// PERMINOV publishes (we pin his repository), so `source` names him, the publisher
			// (user 2026-12-25: ⟨10,10,10⟩=651 "should be imported from Perminov, not FMM").
			// FMM-Lille is the ORIGIN of the bytes and, for most of these formats, the rank is a
			// construction FMM states (Kronecker / decomposition / serendipitous product): that
			// goes to attribution_for_rank + rank_construction (docs.migrate.StampImportRankAttribution),
			// never to `source`. Not his discovery either, hence not PERMINOV_OWN.
			return Optional.of(new Attribution(TENSOR_PUBLISHER, Disposition.SKIP_FRESH_IMPORT));
		case "matmulcatalog":
			// Our OWN catalog, re-hosted by Perminov — circular; never re-import.
			return Optional.of(new Attribution("MatMulCatalog (this repo)", Disposition.SKIP_FRESH_IMPORT));
		case "MerlijnW70_fmm_schemes":
			// M. S. Witteveen's dataset (doi:10.5281/zenodo.22943995, CC BY 4.0), mirrored by
			// Perminov since 2026-09-29. We pull it from the ORIGIN repo
			// (docs.migrate.ImportWitteveenSchemes, sync-reference-catalogs.yml) — the
			// mirror lags a release behind.
			return Optional.of(new Attribution("Witteveen 2026", Disposition.SKIP_FRESH_IMPORT));
		case "lita":
			// Khoruzhii–Serafin–Gelß–Pokutta LITA cubes (github.com/khoruzhii/lita), 13³–16³
			// re-encoded by Perminov. Ours come from the origin archives
			// (docs.migrate.ImportKhoruzhiiLita, TA_lita_npz stubs).
			return Optional.of(new Attribution("Khoruzhii 2026", Disposition.SKIP_FRESH_IMPORT));
		case "cloudroom-math":
			// Cloudroom Math Campaign (github.com/matyasstoch/cloudroom-math, Apache-2.0,
			// release 2026-10-08), mirrored by Perminov since 2026-10-09. Pulled from the
			// origin repo (ImportContributedSchemes --meta=references/contributions/
			// cloudroom-math-2026.meta.json); a scheduled pull is a follow-up.
			return Optional.of(new Attribution("Cloudroom Math 2026", Disposition.SKIP_FRESH_IMPORT));
		case "mizopl":
			// mizopl / we*star (github.com/mizopl/we-star, MIT), mirrored by Perminov since
			// 2026-10-19 (commit b4f756b: the four ZT records he merged). Pulled from the
			// origin repo (UpstreamSchemeRepos.MIZOPL - rank schemes AND the addition-reduced
			// SLPs, which the mirror does not carry); issue #20, REFERENCES [92].
			return Optional.of(new Attribution("mizopl 2026", Disposition.SKIP_FRESH_IMPORT));
		case "gsidebottom":
			// Greg Sidebottom's mat_mul (github.com/gsidebottom/mat_mul, Apache-2.0), four schemes
			// mirrored by Perminov since 2026-11. Pulled from the origin (UpstreamSchemeRepos.SIDEBOTTOM),
			// which holds a thousand more; REFERENCES [93].
			return Optional.of(new Attribution("Sidebottom 2026", Disposition.SKIP_FRESH_IMPORT));
		case "arhancanli":
			// Arhan Canli's Quantavane records (github.com/arhancanli/quantavane-fmm-records). Pinned
			// from the origin's Maple tensors (UpstreamSchemeRepos.CANLI, pin-only since 2026-12: all
			// seven schemes, this mirror carries only the two records as JSON); REFERENCES [95].
			return Optional.of(new Attribution("Canli 2026", Disposition.SKIP_FRESH_IMPORT));
		case "stapleton":
			// Joshua Stapleton's 81 addition-reduced ternary programs (Perminov's commit of
			// 2026-11-12; no origin repository carries them). Pulled from this mirror by
			// UpstreamSchemeRepos.STAPLETON; REFERENCES [96].
			return Optional.of(new Attribution("Stapleton 2026", Disposition.SKIP_FRESH_IMPORT));
		case "avivorly", "aviv-stack":
			// Aviv Orly (CC BY 4.0), mirrored by Perminov in 2026-12. Pulled from the origins:
			// UpstreamSchemeRepos.AVIV (avivorly, index) and AVIV_STACK (aviv-stack); REFERENCES [99].
			return Optional.of(new Attribution("Orly 2026", Disposition.SKIP_FRESH_IMPORT));
		case "fmm-oblique-records":
			// Haotian He's oblique-projection records (his issue #18). Pulled from the origin by
			// UpstreamSchemeRepos.HE_OBLIQUE; REFERENCES [94].
			return Optional.of(new Attribution("He 2026", Disposition.SKIP_FRESH_IMPORT));
		case "minimumnz":
			// Addition-reduced programs from PR #21; pulled from this mirror by UpstreamSchemeRepos.MINIMUMNZ.
			return Optional.of(new Attribution("minimumnz 2026", Disposition.SKIP_FRESH_IMPORT));
		case "mizar-107":
			// Addition-reduced programs from PR #22; pulled from this mirror by UpstreamSchemeRepos.MIZAR107.
			return Optional.of(new Attribution("Mizar-107 2026", Disposition.SKIP_FRESH_IMPORT));
		case "viftode4":
			// Addition-reduced schedules from issues #25-#27 / PRs #24, #28; UpstreamSchemeRepos.VIFTODE4.
			return Optional.of(new Attribution("viftode4 2026", Disposition.SKIP_FRESH_IMPORT));
		case "weihaoyang":
			// Wei-Hao Yang's schedules (issue #23); UpstreamSchemeRepos.WEIHAOYANG, REFERENCES [105].
			return Optional.of(new Attribution("weihaoyang 2026", Disposition.SKIP_FRESH_IMPORT));
		case "compxed":
			// Bartosz Paprzycki (no licence), mirrored by Perminov from 2026-12-29 (dcb01b29). Pulled
			// from the origin, pinned only: UpstreamSchemeRepos.COMPXED (index); REFERENCES [109], #120.
			return Optional.of(new Attribution("Paprzycki 2026", Disposition.SKIP_FRESH_IMPORT));
		case "waydelyle":
			// Wayde Lyle's two repositories (MIT), mirrored by Perminov from 2026-12-29 (9ba3be61, the four
			// ternary witnesses; b7f1a231, eleven of the 51 certificates). Pulled from the origins, pinned:
			// UpstreamSchemeRepos.LYLE_RECORDS / LYLE_TERNARY; REFERENCES [110].
			return Optional.of(new Attribution("Lyle 2026", Disposition.SKIP_FRESH_IMPORT));
		// Six mirrors of 2026-12-20..30, warned about by the importer until mapped (2026-12-31). Each is
		// pulled by its own registry entry (pinned only); none is Perminov's work.
		case "DzialoC":
			// DzialoC's 108 schemes (issues #38, #39; origin DzialoC/fmm-schemes, no licence, release zip
			// only), mirrored 2026-12-26 (09d2a1a2, afe84023). UpstreamSchemeRepos "dzialoc"; REFERENCES [111].
			return Optional.of(new Attribution("DzialoC 2026", Disposition.SKIP_FRESH_IMPORT));
		case "ganador1":
			// Giovanni Arangio's nine ZT schemes (PR #35 / issue #36), mirrored 2026-12-23 (441aea55).
			// UpstreamSchemeRepos "ganador1"; REFERENCES [112].
			return Optional.of(new Attribution("Arangio 2026", Disposition.SKIP_FRESH_IMPORT));
		case "hawktalktech":
			// hawktalktech's eight Z-to-ZT decompositions (PR #32), mirrored 2026-12-20 (14c4ca62).
			// UpstreamSchemeRepos "hawktalktech"; REFERENCES [113].
			return Optional.of(new Attribution("hawktalktech 2026", Disposition.SKIP_FRESH_IMPORT));
		case "paradigma":
			// Paradigma's Q<7,7,9>=313 (issue #30; origin paradigma-inc/matmul, Apache-2.0), mirrored
			// 2026-12-20 (f60da43d). Pulled from the origin: UpstreamSchemeRepos "paradigma"; REFERENCES [114].
			return Optional.of(new Attribution("Paradigma 2026", Disposition.SKIP_FRESH_IMPORT));
		case "smrt-fmm-schemes":
			// Lane Clark's SMRT addition-reduced programs (issues #33, #34, #50; origin
			// lclarko/smrt-fmm-schemes, MIT), mirrored 2026-12-20..30. Pulled from the origin:
			// UpstreamSchemeRepos "smrt"; REFERENCES [115].
			return Optional.of(new Attribution("Clark 2026", Disposition.SKIP_FRESH_IMPORT));
		case "taiwancapex":
			// TaiwanCapex's two ZT schemes (issues #41, #44/#45; the Nullcline project serves them from an
			// API, no repository holds them), mirrored 2026-12-26/28. UpstreamSchemeRepos "taiwancapex";
			// REFERENCES [116].
			return Optional.of(new Attribution("TaiwanCapex 2026", Disposition.SKIP_FRESH_IMPORT));
		default:
			// An unseen known/<sub>: still NOT Perminov's. Fall back to the aggregator
			// label so it is at least not miscredited to Perminov.
			return Optional.of(new Attribution("FMM-Lille", Disposition.EXTERNAL));
		}
	}

	/**
	 * Every {@code schemes/known/<sub>} the switch in {@link #forPath} maps explicitly.
	 * A sub-folder outside this set is a NEW third-party source Perminov started
	 * mirroring: {@code forPath} still answers (aggregator fallback, never "Perminov"),
	 * but nobody imports it — {@code ImportPerminovSchemes} only lists
	 * {@code schemes/results/*}. That is how {@code MerlijnW70_fmm_schemes}
	 * (⟨11,13,15⟩=1364, a new best over every ring) and {@code lita} sat upstream
	 * un-imported behind a green sync job (2026-09-29/30). The importer therefore
	 * WARNS on every sub-folder {@link #isMappedSubtree} does not know.
	 */
	public static final Set<String> MAPPED_SUBTREES = Set.of("meta_flip_graph", "alpha_tensor", "alpha_evolve",
			"a_60_addition", "jakobmoosbauer_flips", "jakobmoosbauer_symmetric_flips", "fmm_add_reduction",
			"classic", "tensor", "matmulcatalog", "MerlijnW70_fmm_schemes", "lita", "cloudroom-math", "mizopl",
			"gsidebottom", "arhancanli", "stapleton", "avivorly", "aviv-stack", "fmm-oblique-records", "minimumnz",
			"mizar-107", "viftode4", "weihaoyang", "compxed", "waydelyle", "DzialoC", "ganador1", "hawktalktech",
			"paradigma", "smrt-fmm-schemes", "taiwancapex");

	public static boolean isMappedSubtree(String sub) {
		return MAPPED_SUBTREES.contains(sub);
	}

	/**
	 * Third-party schemes Perminov filed under his OWN {@code schemes/results/} tree, so
	 * the directory rule would credit them to him. Keyed by repo-relative path.
	 *
	 * <p>Witteveen's five ⟨2,p,n⟩ ternary schemes: published in
	 * {@code MerlijnW70/fmm-schemes} release 1.0 (2026-09-24); Perminov's commit
	 * {@code f9f91b21} "add new schemes from @MerlijnW70" (2026-09-29) put twenty of that
	 * dataset under {@code known/MerlijnW70_fmm_schemes/} and these five under
	 * {@code results/ZT/}. Content hashes match the origin files for m280 / m304 / m324 /
	 * m348 (checked 2026-09-30; the origin's m374 was replaced in release 1.2). Our sync
	 * imported m280 and m348 as "Perminov 2023" within the half-hour — the
	 * misattribution this table repairs (via {@code AttributePerminovKnown}) and prevents.</p>
	 */
	private static final Map<String, String> THIRD_PARTY_IN_RESULTS = Map.of(
			"schemes/results/ZT/2x12x15_m280_ZT.json", "Witteveen 2026",
			"schemes/results/ZT/2x13x15_m304_ZT.json", "Witteveen 2026",
			"schemes/results/ZT/2x13x16_m324_ZT.json", "Witteveen 2026",
			"schemes/results/ZT/2x14x16_m348_ZT.json", "Witteveen 2026",
			"schemes/results/ZT/2x15x16_m374_ZT.json", "Witteveen 2026");

	private static Optional<Attribution> external(String source) {
		return Optional.of(new Attribution(source, Disposition.EXTERNAL));
	}

	/** Resolve {@code classic/<Author>-…} to the literature source (year embedded so
	 *  {@code yearOfSource} can derive the chronology). Unknown author → FMM-Lille,
	 *  which the manifest then resolves per-format. */
	static String classicAuthor(String file) {
		String f = file.toLowerCase();
		if (f.startsWith("strassen")) return "Strassen 1969";
		if (f.startsWith("winograd")) return "Winograd 1971";
		if (f.startsWith("hopcroft")) return "Hopcroft-Kerr 1971";
		if (f.startsWith("laderman")) return "Laderman 1976";
		if (f.startsWith("makarov")) return "Makarov 1986";
		if (f.startsWith("schonhage") || f.startsWith("schönhage")) return "Schönhage 1981";
		if (f.startsWith("smirnov")) return "Smirnov 2013";
		if (f.startsWith("pan")) return "Pan 1978";
		return "FMM-Lille";
	}
}
