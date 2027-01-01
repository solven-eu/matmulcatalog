# References

Central bibliography for the matmul-rank work in this repo.

**Entries are numbered `[1]..[N]` chronologically by publication year**, so
they can be cited compactly from other docs:

- Link the number: `[\[8\]](REFERENCES.md#8-cw90)` (e.g. for ω timelines).
- Link the key: `[strassen69](REFERENCES.md#1-strassen69)` (preferred in
  prose where the name carries meaning).

Each entry has:
1. A **BibTeX block** (paste-ready for LaTeX).
2. A short annotation about why it matters here.
3. A **Cited in** line listing the MD files that use the entry.

> **Confidence on BibTeX detail**: entries with DOIs / arXiv IDs are
> verified against the canonical source. Entries marked `[?]` need
> volume/page cross-check — pull requests welcome.

## Scheme provenance — sources we pull from

This catalog ingests schemes from a small number of upstream sources.
Each scheme file is named with its source prefix
(`alphatensor-*`, `perminov-*`, `fmm-lille_*`, `solven-strassen-*`,
`smirnov-*`, etc.) so the lineage is grep-able.

| Source | What it provides | Notes |
| --- | --- | --- |
| **Perminov** ([github.com/dronperminov/FastMatrixMultiplication](https://github.com/dronperminov/FastMatrixMultiplication)) | Per-field rank summaries via `schemes/status.json`; ZT-arithmetic scheme JSONs; mirrors of FMM Maple files | Authoritative for field classification (Z / Q / ZT). His own `schemes/results/ZT/` is the largest single contributor to our catalog. |
| **FMM (Université de Lille)** ([fmm.univ-lille.fr](https://fmm.univ-lille.fr/)) | Maple tensor files for Q-arithmetic schemes from various papers (Smirnov, Pan, Sedoglavic, …) | Perminov references these as upstream for Q-rank rows; we fetch via Perminov's plain-text mirror by default, fall back to FMM bz2. See `tools/import_fmm_maple.py:FORCE_FMM_UPSTREAM` for shapes where Perminov's mirror is known stale. |
| **AlphaTensor (DeepMind)** ([github.com/google-deepmind/alphatensor](https://github.com/google-deepmind/alphatensor)) | F₂ and R `factorizations_{f2,r}.npz` | Imported via `tools/import_alphatensor_*.py`. |
| **AlphaEvolve 2025** ([arXiv:2506.13131](https://arxiv.org/abs/2506.13131); [HTML](https://arxiv.org/html/2506.13131)) | ⟨4,4,4⟩=48 over C (and a handful of others) | Imported via `tools/import_alphaevolve.py`. |
| **Sedoglavic FMM digest** ([github.com/sedoglavic/fmm_digest](https://github.com/sedoglavic/fmm_digest)) | A manually-curated `fmm_sota.json` covering 5,456 shapes with rank + tensor-exponent. Complements FMM Université de Lille — includes shapes neither Perminov nor FMM tabulates (e.g. cubic ⟨18,18,18⟩=3200). | Cached at `references/sedoglavic-fmm-sota.json`. Periodic refresh via `eu.solven.matmul.docs.explore.ScanUpstreamSources` (`mvn exec:java`) + GitHub Action `.github/workflows/scan-upstream-sources.yml`. |
| **arbenson/fast-matmul** ([github.com/arbenson/fast-matmul](https://github.com/arbenson/fast-matmul)) | Reference implementations (Python + C++) of fast-matmul algorithms with explicit `U/V/W` factor matrices: Makarov, Hopcroft-Kerr, Pan TA, Strassen-Winograd variants. Especially valuable for *cross-validation* of reconstructions where we struggled to nail down formula details (e.g. HK page-10 same-method, Pan TA constructive recipe). | Not yet automated; consult per shape via the repo's `algorithms/` directory. Use as ground-truth when our derivations disagree with sympy. |
| **mkauers/matrix-multiplication** ([github.com/mkauers/matrix-multiplication](https://github.com/mkauers/matrix-multiplication)) | Manuel Kauers' (JKU Linz) GitHub data repo of explicit fast-matmul **schemes** — the machine-readable backing for the group's SAT-search [[84]](#84-heule-kauers-seidl-2019), flip-graph / meta-flip-graph, and structure-exploiting [[83]](#83-kauers-2026-structure) work (Kauers–Moosbauer–Wood). Many `⟨n,m,p⟩` decompositions across fields, including the bud-rich / structured ones our serendipitous engine (`#159`) feeds on. Partly already in our catalog as `kauers_2026-*`. | **Not yet systematically imported** — register as a primary source to mine for bud-rich bases and orbit diversity; the concrete data location for the JKU page [[85]](#85-linz-mm-catalog). Cross-check against Perminov/FMM before importing (dedup by content hash). |
| **DPS 2025** ([arXiv:2506.13242](https://arxiv.org/abs/2506.13242); [HTML](https://arxiv.org/html/2506.13242)) | Non-complex ⟨4,4,4⟩=48 (improves AlphaEvolve to R-arithmetic) | Pulled via FMM Maple. |
| **`solven-strassen-2026`** | Our own materialisations via `Recombination` over imported leaves | Tagged with year-and-author for repo attribution. |
| **plinopt — Dumas/Pernet/Sedoglavic** ([github.com/jgdumas/plinopt](https://github.com/jgdumas/plinopt)) | C++ toolkit for *addition-count optimization* of bilinear algorithms: given U/V/W factor matrices, searches for an equivalent factorization with fewer additions (independent of rank, which is fixed). References Dumas–Pernet–Sedoglavic papers on common-subexpression elimination + Kaporin-style optimizations. Read as: "we have R(⟨3,3,3⟩)=23, but what's the smallest `a` such that 23 mults + `a` additions suffice?" Adjacent in concept to the recent `_a59` / `_a58` / `_a60` ⟨3,3,3⟩ entries in our catalog. | Not integrated into our pipeline (additions-only optimization, no rank improvement). Worth running on our `solven-strassen-2026_*` recombination outputs to tighten their addition counts. |
| **GroupNames — Tim Dokchitser** ([people.maths.bris.ac.uk/~matyd/GroupNames/](https://people.maths.bris.ac.uk/~matyd/GroupNames/)) | A catalog of small finite groups (orders 1–500) with structure / character / subgroup tables. Tangentially relevant: some fast-matmul schemes are obtained by exploiting the group structure of the symmetry orbit on the matmul tensor (Strassen's invariance group, AlphaEvolve's continuous symmetries, etc.) — GroupNames is a quick reference for identifying which abstract group is acting. | Not currently linked to any catalog scheme metadata. Useful when classifying a newly-found scheme's symmetry group (e.g. "is this Strassen orbit S₃ × S₃ × S₃?"). |
| **Community contributions (GitHub issues)** ([issues](https://github.com/solven-eu/matmulcatalog/issues)) | Explicit factor matrices handed to us by third parties — first: [issue #7](https://github.com/solven-eu/matmulcatalog/issues/7), Marcos Adriano's six ℤ⟨2,p,n⟩ schemes at the exact Hopcroft–Kerr formula ([\[88\]](#88-adriano-2026-hk-task9)). | Imported ONLY through `ImportContributedSchemes` (exact symbolic proof + spot-check + coefficient-driven fields + disk round-trip; all-or-nothing). Provenance stamped from a UTF-8 `--meta` file kept under `references/contributions/`, with a per-contribution verification record (`*.md`) next to it. `source` = "{Author} {year}", `note` token `{author}_{year}`. |

### Hopcroft-Kerr family `⟨a,2,c⟩=(3ac+max(a,c))/2`: caveat

Hopcroft-Kerr 1971 (ref [2] below) introduces a **meta-algorithm**,
not a fixed scheme. The paper proves that `⌈(3pn+max(p,n))/2⌉`
multiplications *suffice* for `⟨p,2,n⟩` matmul without commutativity,
but the construction is parameterised by:

1. **Linear functionals** (paper Lemma 1) — multiple valid choices,
   none canonical.
2. **Method sequence** for diagonal elements (paper Lemma 3) — picks
   one of three Strassen-style decompositions per row, subject to a
   colouring constraint on consecutive rows.

As a consequence, **no upstream — neither Perminov nor FMM — publishes
a Hopcroft-Kerr scheme as explicit factor matrices**. For shapes like
`⟨2,10,15⟩=233`, FMM lists the *rank claim* (matching the HK formula
bound), but its Maple file contains a different (sub-optimal)
algorithm; Perminov tabulates the bound in `status.json` but his
`schemes.Q[]` array is empty for those entries. The Maple files he
*does* host for `⟨2,k,k⟩` shapes contain HK-equivalent schemes (we
imported them as `fmm-lille_2x*_r*` files).

For the genuinely-missing HK schemes, we have:

- A **closed-form rank bound** registered as a family entry in
  `docs/cited-bounds.json` via `GenerateCitedBounds.familyJson(…)`
  and rendered in the SPA via `expandFamilyEntry(c)` — so the catalog
  *table* shows the bound for any `⟨2,b,c⟩` up to `MAX_DIM=32`.
- **The constructor itself — DONE (2026-06-11/12, tasks #7/#10/#11)**:
  `GenerateHk2npConstructed` emits the full family as explicit integer
  factor matrices — 465 schemes (`3 ≤ p ≤ 32, p ≤ n ≤ 32`), 459 at the
  exact formula, registered under `schemes/constructed/` with
  `hk71`-tagged filenames and dual-certified. We are, to our knowledge,
  the first to publish HK-attaining explicit factor matrices for the
  shapes above (e.g. `⟨2,10,15⟩=233/ℤ`). Recipe + the one residue
  (six `g ≥ 6` shapes at +1..+3, task #9):
  `research/hopcroft-kerr-2np/CONSTRUCTIVE_METHOD.md`.
- **The six `g ≥ 6` shapes — CLOSED by a community contribution
  (2026-09-30, [\[88\]](#88-adriano-2026-hk-task9))**: Marcos Adriano's
  explicit ℤ schemes at the exact formula (`⟨2,12,18⟩=333` …
  `⟨2,24,30⟩=1095`), exact-verified and imported under
  `schemes/known/*-adriano_2026-*` — the first explicit witnesses of the
  formula at those shapes (FMM-Lille lists the rank index-only). The
  catalog now holds the HK formula at every `3 ≤ p ≤ n ≤ 32`.

The PDF is archived at
[`references/papers/hopcroft_kerr_1971_2bc_2n2.pdf`](references/papers/hopcroft_kerr_1971_2bc_2n2.pdf).

**Independent confirmation of the formula**: Hopcroft & Musinski 1973
([\[81\]](#81-hopcroft-musinski-1973), draft p. 76) restate the HK bound
`⌈(3pn+max(n,p))/2⌉` for `p×2 by 2×n` (citing HK as their ref [3]) and prove the
**S₃-duality** (Thm 6 / Cor 7) that carries it to all dual formats — the
cleanest secondary source. For small cases, Alekseev & Smirnov 2013
([\[80\]](#80-alekseev-smirnov-2013), in Russian) compute the exact and border
ranks of `⟨4,2,2⟩` and `⟨2,2,2⟩`.

> ⚠️ **Not BCS97.** Contrary to an earlier note here, Bürgisser–Clausen–Shokrollahi
> 1997 ([\[65\]](#65-bcs97)) does **not** reproduce the HK `⟨a,2,c⟩` *bilinear*
> formula. Its 2×n material (Ex. 14.20, Notes §14.9) is the **commutative**
> Waksman/Winograd bound `L(⟨e,2,e⟩) ≤ e²+2e−1` plus Feig's `L(⟨n,2,2⟩) ≤ 3n+1`;
> it attributes the duality to Hopcroft–*Musinski* and cites Hopcroft–*Kerr*
> [252] only for the **substitution method** (lower bounds). Use [81]/[80], not
> [65], when sourcing the HK rank formula.

---

## Local PDF archive

Open-access PDFs of foundational and recently-cited papers are saved
under [`references/papers/`](references/papers/) so this repo remains
self-contained for offline / archival use. Each entry below that has a
local file is marked with a **Local PDF** line giving the relative
path.

Currently archived:
- `winograd_1971_2x2x2_lb7.pdf` ([3]) — proves `R(⟨2,2,2⟩) ≥ 7` (and `R_c ≥ 7` too).
- `laderman_1976_3x3x3_r23.pdf` ([4])
- `sedoglavic_2017_5x5x5_r99_hal01562131.pdf` (Sedoglavic 2017, `⟨5,5,5⟩=99` — NC, follows the same structured-padding recipe as his `⟨7,7,7⟩=250` paper)
- `drevet_islam_schost_2009_DrIsSc09.pdf` ([10])
- `drevet_schost_2010_MITACS_poster.pdf` ([20])
- `sedoglavic_2017_7x7x7_r250.pdf` ([21])
- `alphaevolve_2025_novikov_arxiv2506.13131.pdf` ([14])
- `wang_2026_F2_3x3x3_lb20_arxiv2603.07280.pdf` ([15])
- `stapleton_2025_3x3x3_r23_a60_arxiv2508.03857.pdf` (=[add60])
- `martensson_stankovski_stapleton_2025_3x3x3_r23_a59_arxiv2601.05272.pdf` ([27])
- `perminov_2025_3x3x3_r23_a58_arxiv2512.21980.pdf` ([79] / `[add58]`, by Andrew I. Perminov — the **same** researcher who maintains the [18] `FastMatrixMultiplication` repo; "Andrey" = transliteration of "Andrew")
- `rosowski_2019_commutative_matmul_arxiv1904.07683.pdf` ([28], commutative `R_c(⟨3,3,3⟩) ≤ 21` + generic formula for `⟨l,n,m⟩`)
- `alekseev_smirnov_2013_RU_4x2_2x2_bilinear_complexity_spm47.pdf` ([80], 🇷🇺 **in Russian** — exact + border bilinear ranks of ⟨4,2,2⟩ and ⟨2,2,2⟩; independent confirmation of the Hopcroft-Kerr `⟨a,2,c⟩` family. Math-Net.Ru, freely distributed)
- `schwartz_zwecher_2025_feasible_matmul_arxiv2508.01748.pdf` ([19], feasible ω ≤ 2.773203 via trilinear aggregation + de Groote)
- `alphatensor_2022_fawzi_nature.pdf` ([12], full Nature paper with Extended Data Table 1 used for AT provenance audit)
- `mezzarobba_2007_mthesis_dfinite.pdf` ([26], MPRI master's thesis — appendix tabulates commutative small-matmul ranks up to ⟨28,28,28⟩, the table DIS09 Table 4 cites as its commutative baseline; Fig. 3 gives the explicit Waksman ⟨3,3,3⟩=23 formula)
- `islam_2009_msc_optim_matmul.pdf` ([68], 96-page MSc thesis (Schost supervised) — Ch 6 generalizes Waksman to non-square ⟨m,n,p⟩; Chs 4-5 contain the addition-aware decomposition material that became DIS09 §3)
- `pan_2014_trilinear_apa_arxiv1412.1145.pdf` ([66], Pan's survey of trilinear decompositions + APA + summation; explicit TA recipes for small disjoint MM)
- `pan_2014b_history_arxiv1411.1972.pdf` ([67], "Better Late Than Never" — 6-page historical narrative + concrete disjoint-MM recipes)
- `dumas_pernet_sedoglavic_2025_4x4x4_r48_arxiv2506.13242.pdf` (Dumas-Pernet-Sedoglavic 2025, non-complex `R(⟨4,4,4⟩) ≤ 48` — improves AlphaEvolve 2025 by removing the complex-coefficient requirement)
- Dumas–Pernet–Sedoglavic 2025 (HAL [hal-05121550](https://hal.science/hal-05121550), June 2025) — "A non-commutative algorithm for multiplying a 3×4 matrix by a 4×7 matrix using 63 non-complex multiplications." Q/R/Z counterpart to AlphaEvolve's `⟨3,4,7⟩=63` over C. **Not yet imported** (see task #81). The catalog currently elects `perminov-ZT_3x4x7_r64_a454.json` (64) for Q targets and falls back to that for our search prediction — once the DPS scheme is imported, the last non-cubic FMM-Lille gap closes.

**TODO** (need manual download — paywalled or anti-bot protected):
- `strassen69` (Numerische Mathematik vol 13, Springer): no known open
  PDF — paywalled. The ALGORITHM ITSELF is reproduced in countless
  open sources (CLRS, Wikipedia, classroom notes), and we have it
  hardcoded in [`Strassen7.java`](src/main/java/io/cormoran/strassen/v3/Strassen7.java)
  + as scheme file `strassen_2x2x2_r7_a18.json`. The 1969 PDF would
  add provenance/history value only — the math is fully captured.
  Save to `references/papers/strassen_1969_gaussian_elimination_not_optimal.pdf`
  if accessible.
- `hk71` (Hopcroft-Kerr 1971): no known open PDF. SIAM J. Applied Math
  vol 20 — same era as Winograd 1971, gives independent LB proof.
- `makarov87` ([23], Makarov 1987, `USSR Comput. Math. Math. Phys.` vol 27;
  Russian original `Zh. Vychisl. Mat. i Mat. Fiz.` 27): try [mathnet.ru](https://www.mathnet.ru/eng/zvmmf)
  (manual browse — automated search blocked by JS) or
  ScienceDirect's translated edition
  ([USSR Comp. Math. Math. Phys. vol 10/5](https://www.sciencedirect.com/journal/ussr-computational-mathematics-and-mathematical-physics/vol/10/issue/5)).
- `makarov86` ([29], same journal, vol 26 no 2 pp 293-294, 1986): try
  [mathnet.ru](https://www.mathnet.ru/eng/zvmmf) or
  [USSR Comp. Math. Math. Phys. vol 26/2](https://www.sciencedirect.com/journal/ussr-computational-mathematics-and-mathematical-physics/vol/26/issue/2).
  Likely paperid in the 4000-range based on era. Russian-original 2-page
  algorithm announcement.
- `smirnov2017` ([70], "Several Bilinear Algorithms for Matrix
  Multiplication Problems ⟨3, P, Q⟩"): hosted on ResearchGate
  ([publication 313064941](https://www.researchgate.net/publication/313064941_Several_bilinear_algorithms_for_matrix_multiplication))
  and Academia.edu ([36266758](https://www.academia.edu/36266758/Several_Bilinear_Algorithms_for_Matrix_Multiplication));
  both return 403 to curl/WebFetch. Save to
  `references/papers/smirnov_2017_3pq_several_bilinear.pdf` after a
  manual browser download. Contains explicit factor matrices for
  ⟨3,4,6⟩=56, ⟨3,5,5⟩=58, ⟨3,4,7⟩=66, ⟨3,4,8⟩=75, ⟨3,5,7⟩=82.

When adding a new reference, save a copy locally if open-access and
add the **Local PDF** line linking the file path.

---

## Index

| # | key | year | type | topic |
|---|---|---|---|---|
| [1](#1-strassen69) | strassen69 | 1969 | algorithm | `⟨2,2,2⟩ = 7`; field-agnostic recursion |
| [2](#2-hk71) | hk71 | 1971 | LB + algorithm | `R(⟨2,2,2⟩) = 7` tight; `R(⟨2,2,3⟩) ≥ 11`, `R(⟨2,3,3⟩) ≥ 15` |
| [3](#3-winograd71) | winograd71 | 1971 | LB proof | `R(⟨2,2,2⟩) ≥ 7` (matches Strassen UB; also `R_c ≥ 7` — no commutative advantage at size 2); complex mult in 3 |
| [4](#4-lad76) | lad76 | 1976 | algorithm | `R(⟨3,3,3⟩) ≤ 23` — still best |
| [5](#5-pan78) | pan78 | 1978 | algorithm + ω | Trilinear aggregation, ω ≤ 2.78 |
| [6](#6-bini79) | bini79 | 1979 | border rank | `R̃(⟨2,2,2⟩) ≤ 5`; ω ≤ 2.7799 |
| [7](#7-sch81) | sch81 | 1981 | ω | τ-theorem; ω ≤ 2.522 |
| [8](#8-cw90) | cw90 | 1990 | ω | Coppersmith–Winograd framework; ω ≤ 2.376 |
| [9](#9-blaser03) | blaser03 | 2003 | LB | `R(⟨3,3,3⟩) ≥ 19` (substitution method) |
| [10](#10-drisc09) | drisc09 | 2009/2011 | survey | Cat up to ⟨30,30,30⟩; commutative vs non-commutative |
| [11](#11-smirnov) | smirnov | 2013 | catalog | Small-format `{-1,0,+1}` algorithms |
| [12](#12-alphatensor) | alphatensor | 2022 | algorithm (RL) | `R_{F₂}(⟨4,4,4⟩) ≤ 47`; many F₂ improvements |
| [13](#13-williams2024) | williams2024 | 2024 | ω | ω ≤ 2.371552 (current best) |
| [14](#14-alphaevolve) | alphaevolve | 2025 | algorithm (LLM-search) | `R_C(⟨4,4,4⟩) ≤ 48`; complex-specific |
| [15](#15-wang26) | wang26 | 2026 | LB | `R_{F₂}(⟨3,3,3⟩) ≥ 20` |
| [16](#16-phialsbasement) | phialsbasement | 2025 | verification | AlphaEvolve `⟨4,4,4⟩=48` factor matrices |
| [17](#17-fmm-lille) | fmm-lille | (active) | catalog | Université de Lille hosted catalog, 5,426 entries, includes 2025 AlphaEvolve/Kauers–Wood/Perminov |
| [18](#18-perminov) | perminov | (active) | catalog | Community fast-matmul scheme database |
| [19](#19-schwartz-zwecher25) | schwartz-zwecher25 | 2025 | ω (feasible) | `O(n^{2.773203})` — improves Pan 1982 for practical base cases ≥ 28 |
| [20](#20-drevet-schost-poster) | drevet-schost-poster | 2010 | survey / poster | MITACS poster — early presentation of the work that became Drevet–Islam–Schost 2011 |
| [22](#22-waksman70) | waksman70 | 1970 | algorithm (commutative) | Commutative matmul family used in DIS09 Table 4 |
| [23](#23-makarov87) | makarov87 | 1987 [?] | algorithm | NC `⟨5,5,5⟩=100` |
| [29](#29-makarov86) | makarov86 | 1986 | algorithm (commutative) | Cmt `⟨3,3,3⟩=22` (different paper from [23]; both by O. M. Makarov) |
| [24](#24-probert-fischer-80) | probert-fischer-80 | 1980 | survey | Computer-aided baseline cited in DIS09 Table 3 |
| [25](#25-smith-2002) | smith-2002 | 2002 | survey | Computer-aided NC baseline cited in DIS09 Table 3 |
| [26](#26-mezzarobba-2007) | mezzarobba-2007 | 2007 | survey | Commutative baseline cited in DIS09 Table 4 |
| [27](#27-mss25) | mss25 | 2025 | algorithm (additions) | `⟨3,3,3⟩ r=23` with **59 additions** (no basis change) — current best |
| [28](#28-rosowski19) | rosowski19 | 2019/2020 | algorithm (commutative) | **`R_c(⟨3,3,3⟩) ≤ 21`** beats Makarov's 22; general formula for `⟨l,n,m⟩` |
| [21](#21-sedoglavic17) | sedoglavic17 | 2017 | algorithm + methodology | `R(⟨7,7,7⟩) ≤ 250` via padded Kronecker; foundation of the fmm-lille catalog |
| [30](#30-solven-strassen) | solven-strassen | 2026 (WIP) | catalog + reproduction | This repo: DIS09 reproduction with modern catalog; multi-base + S₃ symmetry; improves 12 of 27 DIS09 ⟨n,n,n⟩ NC bounds for n=4..30 |
| [31](#31-schachtel78) | schachtel78 | 1978 | algorithm | NC `⟨5,5,5⟩=103`; predates Smirnov / DIS09 by decades |
| [65](#65-bcs97) | bcs97 | 1997 | textbook | Comprehensive treatment of algebraic-complexity theory; §14–16 cover bilinear-form complexity, fast matmul, trilinear aggregation, partial matrix mult |
| [66](#66-pan2014) | pan2014 | 2014 | survey | Pan's own survey of trilinear decompositions, APA algorithms, and summation tricks — explicit construction patterns for TA used by DIS09 |
| [67](#67-pan2014b) | pan2014b | 2014 | history | "Better Late Than Never" — Pan's 6-page narrative of the void he's filling, with concrete TA recipes for small disjoint MM cases |
| [68](#68-islam2009) | islam2009 | 2009 | thesis | MSc thesis: generalizes Waksman's commutative algorithm to non-square ⟨m,n,p⟩; superseded for ⟨n,3,3⟩ by Rosowski 2019 but historically the first non-square commutative bound. Also chapter-summarises DIS09's pre-publication material |
| [69](#69-dumas-pernet-sedoglavic-2025) | dumas-pernet-sedoglavic-2025 | 2025 | algorithm | `Q⟨3,4,7⟩:m=63` — non-complex rational realisation of AlphaEvolve's complex `⟨3,4,7⟩=63` via a Klein-four isotropy. Closes the last non-cubic FMM-Lille gap. |
| [70](#70-smirnov2017) | smirnov2017 | 2017 | catalog (NC, ⟨3,P,Q⟩) | Follow-up to [11] Smirnov 2013 — explicit factor matrices for ⟨3,4,6⟩=56, ⟨3,5,5⟩=58, ⟨3,4,7⟩=66, ⟨3,4,8⟩=75, ⟨3,5,7⟩=82 over ℤ |
| [71](#71-sedoglavic-smirnov-2021) | sedoglavic-smirnov-2021 | 2021 | border-rank | A. Sedoglavic & Alexey Vladimirovich Smirnov, "The tensor rank of 5x5 matrices multiplication is bounded by 98 and its border rank by 89" — tightens ⟨5,5,5⟩ border-rank UB to 89 (still SOTA); exact-rank 98 now dominated by AlphaEvolve 93 |
| [72](#72-sedoglavic-2017-fmm-methodology) | sedoglavic-2017-fmm-methodology | 2017 | **METHODOLOGY** | A. Sedoglavic, "A non-commutative algorithm for multiplying (7×7) matrices using 250 multiplications" (hal-01572046v2). **The article behind the FMM-Lille catalog for cubic decompositions** — Sedoglavic Prop 1: `⟨u+v,u+v,u+v⟩ ≤ ⟨u,u,u⟩ + 3⟨u,u,v⟩ + 3⟨v,v,u⟩` for u>v. Yields ⟨7⟩³=250, ⟨11⟩³=873, ⟨19⟩³=4044 and more via single closed form. |
| [73](#73-burichenko-2014) | burichenko-2014 | 2014 | symmetry | V. P. Burichenko, "On symmetries of the Strassen algorithm" (arXiv:1408.6273). Computes the discrete stabilizer of Strassen's ⟨2,2,2⟩=7 (order 36 = S₃ × Z₂³). Cited by our rank-7 ⟨2,2,2⟩ orbit enumeration. |
| [74](#74-landsberg-2008) | landsberg-2008 | 2008 | LB survey | J. M. Landsberg, "Geometry and the complexity of matrix multiplication" (Bull. AMS 45(2): 247–284). Geometric survey of matmul complexity; Theorem 3.8.4 cites **Bläser's LB R(⟨m,m,m⟩) ≥ (5/2)m² − 3m** plus the sharper R(⟨3,3,3⟩) ≥ 19. |
| [75](#75-perminov-2026-arxiv) | perminov-2026-arxiv | 2026 | catalog | A. I. Perminov, *Fast Matrix Multiplication in Small Formats: Discovering New Schemes with an Open-Source Flip Graph Framework*, arXiv:2603.02398 (2026). The umbrella paper behind the `FastMatrixMultiplication` repo — describes the open-source flip-graph framework that produced most `perminov-*` schemes we import. Cite this when our catalog imports a `perminov-*` scheme.  [Abs](https://arxiv.org/abs/2603.02398) |
| [76](#76-smirnov-2022) | smirnov-2022 | 2022 | algorithm | Alexey Vladimirovich Smirnov, "Bilinear algorithm for matrix multiplication ⟨4,4,9⟩=104. An irreducibly irrational solution of the Brent system?" (Oct 2022). Source for ⟨4,4,9⟩=104 imported via FMM-Lille Maple mirror — re-attributed from fmm-lille → Smirnov 2022 per 2026-06-03 audit. |
| [77](#77-perminov-2025-metaflip) | perminov-2025-metaflip | 2025 | method | A. I. Perminov, *Fast Matrix Multiplication via Ternary Meta Flip Graphs*, arXiv:2511.20317 (2025). The ternary meta-flip-graph search method underlying many `perminov-*` rank results. [Abs](https://arxiv.org/abs/2511.20317) |
| [78](#78-perminov-2025-additive) | perminov-2025-additive | 2025 | method | A. I. Perminov, *Parallel Heuristic Exploration for Additive Complexity Reduction in Fast Matrix Multiplication*, arXiv:2512.13365 (2025). Addition-count (`_a…`) reduction heuristic — source of the low-addition variants of `perminov-*` schemes. [Abs](https://arxiv.org/abs/2512.13365) |
| [79](#79-perminov-2025-3x3-a58) | perminov-2025-3x3-a58 | 2025 | algorithm | A. I. Perminov, *A 58-Addition, Rank-23 Scheme for General 3×3 Matrix Multiplication*, arXiv:2512.21980 (Dec 2025). The `R(⟨3,3,3⟩)=23` scheme with only 58 additions and no basis change (also cited as `[add58]` in [RANK_KNOWLEDGE.md](paper/theory/RANK_KNOWLEDGE.md)). [Abs](https://arxiv.org/abs/2512.21980) |
| [80](#80-alekseev-smirnov-2013) | alekseev-smirnov-2013 | 2013 | algorithm (🇷🇺 Russian) | V. B. Alekseev & Alexey Vladimirovich Smirnov, "On the exact and approximate bilinear complexities of multiplication of 4×2 and 2×2 matrices" (**in Russian**), *Sovr. Probl. Mat.* 17:135–152. Independent confirmation of the exact + border ranks for the inner-dimension-2 Hopcroft-Kerr family (`⟨4,2,2⟩`, `⟨2,2,2⟩`). DOI [10.4213/spm47](https://doi.org/10.4213/spm47); [ResearchGate (RU)](https://www.researchgate.net/publication/284529885_On_the_exact_and_approximate_bilinear_complexities_of_multiplication_of_42_and_22_matrices). |
| [81](#81-hopcroft-musinski-1973) | hopcroft-musinski-1973 | 1973 | duality / algorithm | J. E. Hopcroft & J. Musinski, "Duality applied to the complexity of matrix multiplication and other bilinear forms," *SIAM J. Comput.* 2(3):159–173. S₃-invariance of matmul rank (Thm 6 / Cor 7); states the Hopcroft-Kerr `⌈(3pn+max(n,p))/2⌉` bound for `p×2 by 2×n` (draft p. 76) and propagates it by duality. Local draft PDF + [cr.yp.to mirror](https://cr.yp.to/bib/1973/hopcroft-duality-draft.pdf). |
| [82](#82-khoruzhii-2026-lita) | khoruzhii2026lita | 2026 | algorithm (formula + explicit ⟨N³⟩, 13≤N≤32) | Kirill Khoruzhii, Luzian Serafin, Patrick Gelß & Sebastian Pokutta, *Local Improvements to Trilinear Aggregation* (LITA; repo updated Aug–Sep 2026 — LITA3…LITA7, explicit `.npz` schemes 13³=1379 … 32³=14197, ω≈2.7587, imported 2026-09-30 as `khoruzhii_2026`). Field-independent closed-form NC cubic rank: even `Rₑ(N)=N³/3+15N²/4+29N/3+7`, odd `Rₒ(N)=(4N³+57N²+14N−15)/12−⌊3(N−1)/8⌋`. Reproduces FMM's large-cubic index values (`R⟨21³⟩=5198`, `R⟨23³⟩=6586`, `R⟨25³⟩=8196`, …). Wired in `LitaTrilinearAggregation`. [GitHub](https://github.com/khoruzhii/lita) |
| [82](#82-deza-2023-cp) | deza-2023-cp | 2023 | method (exact / infeasibility) | A. Deza, C. Liu, P. Vaezipoor & E. B. Khalil, *Fast Matrix Multiplication Without Tears: A Constraint Programming Approach*, CP 2023 (LIPIcs vol. 280, art. 26), arXiv:2306.01097. CSP/CP formulation of the Brent equations over `{−1,0,1}` with **symmetry-breaking constraints + valid inequalities** enabling *exact* search and **infeasibility proofs** up to ⟨3,3,3⟩=23 — the complement to our heuristic upper-bound construction. Directly comparable to our axis-flip / allocation canonicalisation. Code: [khalil-research/Matrix-Mult-CP](https://github.com/khalil-research/Matrix-Mult-CP). [Abs](https://arxiv.org/abs/2306.01097) |
| [83](#83-kauers-2026-structure) | kauers-2026-structure | 2026 | method (**serendipitous / buds**) | M. Kauers, J. Moosbauer & I. Wood, *Exploiting the Structure in Tensor Decompositions for Matrix Multiplication*, arXiv:2602.11041 (May 2026; submitted to Elsevier). **The published formalisation of exactly our bud / serendipitous-product idea**: recursive calls that *share an output* (or whose output feeds multiple positions) are merged into a *single larger* matrix multiplication, giving an effective exponent **lower than the tensor rank suggests** — improving 6×6 from ω 2.8075→**2.8019**. Direct prior/concurrent art for our `#159` serendipitous engine, `SerendipitousBudProduct`, and `BudBaseFactory`; cite in the paper. [Abs](https://arxiv.org/abs/2602.11041) |
| [84](#84-heule-kauers-seidl-2019) | heule-kauers-seidl-2019 | 2019 | method (SAT search) / algorithm | M. J. H. Heule, M. Kauers & M. Seidl, *New Ways to Multiply 3×3-Matrices*, arXiv:1905.10192 (2019); J. Symbolic Computation **104** (2021) 899–916. SAT/heuristic search that produced **many distinct rank-23 ⟨3,3,3⟩ schemes** over ℤ and small fields, mapping out the solution variety (not a rank improvement — ⟨3,3,3⟩=23 is Laderman 1976 — but a *diversity* result, directly relevant to our orbit/uniqueness work and to bud-rich base selection). PDF: [cs.cmu.edu/~mheule/publications/CCA19.pdf](https://www.cs.cmu.edu/~mheule/publications/CCA19.pdf); [arXiv](https://arxiv.org/abs/1905.10192). |
| [85](#85-linz-mm-catalog) | linz-mm-catalog | (active) | catalog (⟨3,3,3⟩, value TBD) | Kauers group (JKU Linz), *Matrix Multiplication* research data page — online catalog of ⟨3,3,3⟩=23 schemes from the SAT search [[84]](#84-heule-kauers-seidl-2019) and later flip-graph work. **Not yet imported / evaluated** — register as a source to mine for bud-rich ⟨3,3,3⟩ bases and orbit diversity; its incremental value over our existing ⟨3,3,3⟩ entries is **undetermined** (see ROADMAP). Web page: [algebra.uni-linz.ac.at/research/matrix-multiplication](http://www.algebra.uni-linz.ac.at/research/matrix-multiplication/index.html); machine-readable schemes: [github.com/mkauers/matrix-multiplication](https://github.com/mkauers/matrix-multiplication) (see the provenance table at the top). |
| [86](#86-perminov-2026-serendipitous) | perminov-2026-serendipitous | 2026 | method (**serendipitous / buds**) | A. I. Perminov, *Meta Flip Graph meets Serendipitous Product: new Fast Matrix Multiplication results*, arXiv:2606.02480 (June 2026). Combines the meta-flip-graph search [[77]](#77-perminov-2025-metaflip) with the **serendipitous product** (bud fusion; cf. Smith 2002 eq. (69) and Kauers–Moosbauer–Wood [[83]](#83-kauers-2026-structure)) — improving **207 rectangular formats** (≤16×16×16) and the **17–32 band** our catalog cites. **The source for the `Perminov 2026 (serendipitous)` rank claims** in `docs/cited-bounds.json` and `references/catalogs/perminov-serendipitous-catalog.json`. A distinct paper from the umbrella framework [[75]](#75-perminov-2026-arxiv) (arXiv:2603.02398). [Abs](https://arxiv.org/abs/2606.02480) |
| [87](#87-kaporin-2024-brent) | kaporin-2024-brent | 2024 | algorithm (**C⟨4,4,4⟩=48**) | I. E. Kaporin, *Semi-analytical solution of Brent equations*, Doklady Mathematics **518**(1):29–34 (2024), DOI [10.31857/S2686954324040056](https://doi.org/10.31857/S2686954324040056). A parametrisation of the Brent equations (cyclic symmetry, several-fold fewer unknowns) solved numerically; yields explicit **complex** designs **(4,4,4;48)** and **(2,4,5;32)**. The (4,4,4;48) scheme — verified to floating-point tolerance in the author's companion `test444r48.for` — is an **independent C-coefficient 48** that **predates AlphaEvolve 2025** [[14]](#14-alphaevolve) (existence of `r<49` over C was conjectured by Li–Zhang–Ke 2023). Loaded as `4x4x4-r48-kaporin_2024-*.json`. [Article](https://journals.rcsi.science/2686-9543/article/view/269374) |
| [88](#88-adriano-2026-hk-task9) | adriano-2026-hk-task9 | 2026 | algorithm (**ℤ⟨2,p,n⟩ at the HK formula, g ≥ 6**) | Marcos Adriano, *Task #9: the six g ≥ 6 ⟨2,p,n⟩ shapes at the exact Hopcroft-Kerr formula, with integer coefficients*, GitHub issue [solven-eu/matmulcatalog#7](https://github.com/solven-eu/matmulcatalog/issues/7) (2026-09-24), attachment `hk-task9-schemes.zip`. Explicit **integer** schemes `⟨2,12,18⟩=333`, `⟨2,14,21⟩=452`, `⟨2,16,24⟩=588`, `⟨2,18,27⟩=743`, `⟨2,20,30⟩=915`, `⟨2,24,30⟩=1095` — the shapes our own HK emitter provably cannot reach in-framework (+1..+3) and FMM-Lille lists index-only. Route: HK methods as tori (eigenline pairs), tripartite method graph with integer Lemma-2 edges, non-cyclic unimodular Lemma-1 windows, and for ⟨2,24,30⟩ a `(3,3)` bridge through a virtual row over the **12-product** reusable set. Exact-verified here and loaded as `2x{p}x{n}-r{formula}-adriano_2026-*.json` (`source: "Adriano 2026"`, `discovery: false` — rank attributed to HK71, first explicit scheme credited to the contributor). Record: `references/contributions/issue7-adriano-2026-hk-task9.md`. |
| [89](#89-adriano-2026-lille-recipes) | adriano-2026-lille-recipes | 2026 | algorithm (**22 FMM-Lille recipe ranks, explicit**) | Marcos Adriano, *22 explicit schemes at FMM-Lille table ranks (the table's own recipes, executed)*, GitHub issue [solven-eu/matmulcatalog#8](https://github.com/solven-eu/matmulcatalog/issues/8) (2026-09-24), attachment `lille-recipes-22-schemes.zip`. Explicit witnesses (9 ℤ, 13 with ±1/2 or ±1/3) for 22 table ranks FMM lists without a public scheme — recombinations over unequal blocks with an outer ⟨2,4,4⟩:26 HK (14 shapes) or Strassen (8). All 22 verified exactly here; **not loaded** (dim > 16 compositions of pieces we hold — 321 MB): instead RE-DERIVED as lineage stubs, 13 of them strictly below the recipe (⟨10,19,31⟩ 3492 vs 3532 …) once ⟨2,4,4⟩=26's Perminov-ZT / AlphaTensor-Z reps were registered as `rootPool()` bases. Record: `references/contributions/issue8-adriano-2026-lille-recipes.md`. |
| [90](#90-witteveen-2026) | witteveen-2026 | 2026 | algorithm (**26 ZT schemes, 3 any-ring records**) | Merlijn S. Witteveen, *New fast matrix multiplication schemes* (dataset v1.2, 2026-09-30), DOI [10.5281/zenodo.22943995](https://doi.org/10.5281/zenodo.22943995), [github.com/MerlijnW70/fmm-schemes](https://github.com/MerlijnW70/fmm-schemes) — **CC BY 4.0**. 26 ternary-integer schemes (≤ 16): new best in any ring for `⟨7,11,15⟩=772`, `⟨11,13,15⟩=1364`, `⟨11,14,14⟩=1373`; first ZT scheme at the best rank for `⟨7,7,9⟩=315`; 22 further ZT records. All loaded (exact-verified, re-encoded canonically) as `*-witteveen_2026-*.json`. Cited by FMM-Lille for ⟨11,13,15⟩ / ⟨11,14,14⟩. |
| [91](#91-cloudroom-math-2026) | cloudroom-math-2026 | 2026 | algorithm (**27 new upper bounds, AI-agent campaign**) | Cloudroom Math Campaign, *Cloudroom Math: new matrix multiplication algorithms found by AI agents* (release 2026-10-08), [github.com/matyasstoch/cloudroom-math](https://github.com/matyasstoch/cloudroom-math) — **Apache-2.0**. Contributed as GitHub issue [#12](https://github.com/solven-eu/matmulcatalog/issues/12). Explicit schemes found by Claude Opus 5.5 agents: `⟨4,6,15⟩=261` ("hidden grids" in serendipitous products), `⟨9,11,11⟩=710` (mod-3 flip-graph walk + core-restricted Hensel lift), 25 composition-type improvements in the 17–32 band. All verified exactly and loaded as `*-cloudroom_2026-*.json`. Cites this catalog ("Lacelle") as a previous-best source. |
| [92](#92-mizopl-we-star-2026) | mizopl-we-star-2026 | 2026 | algorithm (**10 ternary-integer (ZT) records ≤ 16, 48 addition-reduced SLPs**) | mizopl (we*star), *Fast matrix multiplication: ZT/Z rank schemes and addition-reduced straight-line programs*, [github.com/mizopl/we-star](https://github.com/mizopl/we-star/tree/main/solutions/fast-matrix-multiplication) — **MIT**. Contributed as GitHub issue [#20](https://github.com/solven-eu/matmulcatalog/issues/20); four of the rank schemes are mirrored by Perminov (`schemes/known/mizopl/`, 2026-10-19). ZT lifts by sub-block seam conjugation + unimodular GL_g(ℤ) basis reduction over serendipitous products; the SLPs by a primal–dual Tellegen (Wᵀ) + CL1 signed-cancellation reducer. Pulled by `UpstreamSchemeRepos.MIZOPL`; every program is replayed against the matrices on import (`SlpJson`). |
| [93](#93-sidebottom-2026-mat-mul) | sidebottom-2026-mat-mul | 2026 | algorithm (**17 rank records ≤ 16; 1007 schemes for 17–32 listed, not held**) | Greg Sidebottom, *mat_mul: matrix multiplication schemes — rank and operation-count records, in PLinOpt format, with Lean 4 proofs*, [github.com/gsidebottom/mat_mul](https://github.com/gsidebottom/mat_mul) — **Apache-2.0**. ℚ (some ℤ, ℤ[1/2]) non-commutative schemes; deletions from the LITA squares + 2-reduction, shared-factor products. Pulled by `UpstreamSchemeRepos.SIDEBOTTOM`, explicit import capped at max dimension 16. |
| [94](#94-he-2026-oblique-projection) | he-2026-oblique-projection | 2026 | algorithm (**10 rank records ≤ 16; 48 schemes for 17–30 listed, not held**) | Haotian He, *Oblique hyperplane projection deletion for fast matrix multiplication*, [github.com/heht24-cyber/fmm-oblique-records](https://github.com/heht24-cyber/fmm-oblique-records) — **MIT**; announced as Perminov's issue #18 (2026-11-24). ℚ non-commutative schemes, e.g. ⟨14,14,15⟩=1709, ⟨15,15,16⟩=2105, ⟨15,16,16⟩=2173. Pulled by `UpstreamSchemeRepos.HE_OBLIQUE`, same cap. |
| [95](#95-canli-2026-quantavane) | canli-2026-quantavane | 2026 | algorithm (ℚ⟨9,10,11⟩=640, ℚ⟨9,11,11⟩=708) | Arhan Canli, *Quantavane FMM records*, [github.com/arhancanli/quantavane-fmm-records](https://github.com/arhancanli/quantavane-fmm-records). Maple tensors pinned from the origin (licence unclear for the schemes: pin only) by `UpstreamSchemeRepos.CANLI`. |
| [96](#96-stapleton-2026-addition-reduced) | stapleton-2026-addition-reduced | 2026 | algorithm (**80 addition-reduced ternary programs** — addition counts, upper bounds) | Joshua Stapleton, addition-reduced ZT schemes published in Perminov's repository (`schemes/known/stapleton/additions_reduced_ZT/`, 2026-11-12). Pulled by `UpstreamSchemeRepos.STAPLETON`; every program replayed on import. |
| [97](#97-shukla-2026-fmm-decompositions) | shukla-2026-fmm-decompositions | 2026 | algorithm (ℤ⟨14,18,19⟩=2829, ℤ⟨10,19,24⟩=2723, ℤ⟨10,13,36⟩=2786) | Chandan Shukla, *Verified bilinear decompositions for three small matrix formats*, [github.com/chandanshukla1989/fmm_decompositions](https://github.com/chandanshukla1989/fmm_decompositions) — no licence file, data offered for reuse with attribution. Integer schemes built from Perminov components taken from this catalog; FMM-Lille's `Shukla:2026aa`. Pulled by `UpstreamSchemeRepos.SHUKLA`. |
| [98](#98-zortex-2026-certificates) | zortex-2026-certificates | 2026 | algorithm (499 explicit schemes, 438 formats ≤32, e.g. ℤ⟨16,18,19⟩=3144 ternary) | ZortexHQ (KwunHei Tsang), *Matrix multiplication with certificates*, [github.com/ZortexHQ/fast-matrix-multiplication-certificates](https://github.com/ZortexHQ/fast-matrix-multiplication-certificates) — no licence file, so held as pinned stubs only (issue #31). Uneven block substitution of known schemes. Pulled by `UpstreamSchemeRepos.ZORTEX`. |
| [99](#99-orly-2026-explicit-schemes) | orly-2026-explicit-schemes | 2026 | algorithm (**3 536 explicit schemes** on 2026-12-15, formats up to 32, classes Z and Q) | Aviv Orly ([Google Scholar](https://scholar.google.com/citations?user=yOUFwGAAAAAJ)), *matmul-explicit-schemes: explicit bilinear matrix multiplication schemes*, [github.com/avivorly/matmul-explicit-schemes](https://github.com/avivorly/matmul-explicit-schemes) (CC BY 4.0) |
| [100](#100-kjhq-2026-flip-records) | kjhq-2026-flip-records | 2026 | algorithm (**25 Q schemes below the best ranks**, e.g. ℚ⟨22,24,24⟩=6294) | kjhq, *fmm-flip-records*, [github.com/kjhq/fmm-flip-records](https://github.com/kjhq/fmm-flip-records) (Apache-2.0) |
| [101](#101-avecvu-2026-integer) | avecvu-2026-integer | 2026 | algorithm (ℤ⟨4,11,16⟩=477) | vu-h-le (avecvu), *matmul-integer-schemes*, [github.com/avecvu/matmul-integer-schemes](https://github.com/avecvu/matmul-integer-schemes) (MIT) |
| [102](#102-minimumnz-2026) | minimumnz-2026 | 2026 | additions (3 ternary programs at known ranks) | minimumnz, addition-reduced ternary schemes, Perminov's PR #21, mirrored in `schemes/known/minimumnz` |
| [103](#103-mizar107-2026) | mizar107-2026 | 2026 | additions (5 ternary programs at known ranks) | Mizar-107, addition-reduced ternary schemes, Perminov's PR #22, mirrored in `schemes/known/mizar-107` |
| [104](#104-viftode4-2026) | viftode4-2026 | 2026 | additions (24 ternary schedules at known ranks) | viftode4, addition-reduced ternary schedules, Perminov's issues #25–#27 and PRs #24, #28, mirrored in `schemes/known/viftode4` |
| [105](#105-weihaoyang-2026) | weihaoyang-2026 | 2026 | additions (ZT⟨2,5,10⟩:79, ZT⟨3,3,10⟩:69) | Wei-Hao Yang, addition-reduced ternary schedules, Perminov's issue #23, [github.com/weihaoyang/FastMatrixMultiplication](https://github.com/weihaoyang/FastMatrixMultiplication/tree/codex-additions-2510-3310/schemes/known/weihaoyang) (MIT) |
| [106](#106-kim-2026-world1-records) | kim-2026-world1-records | 2026 | algorithm (**16 Q schemes**, ℚ⟨13,14,14⟩=1537 … ℚ⟨25,26,26⟩=7947) | Yubin Kim, *World #1 Mathematical Records (December 2026)*, [github.com/ybkim95/world1-math-records-2026](https://github.com/ybkim95/world1-math-records-2026) (MIT) |
| [107](#107-zelaya-2026-fmm-records) | zelaya-2026-fmm-records | 2026 | algorithm (**38 schemes**, 20 Z + 18 Q, ⟨4,12,28⟩=890 … ⟨8,14,32⟩=2175) | Rio Zelaya, *Explicit Fast Matrix Multiplication Rank Records (2026)*, [github.com/riorio3/fmm-records-2026](https://github.com/riorio3/fmm-records-2026) (CC-BY-4.0) |
| [108](#108-metaflip-2026) | metaflip-2026 | 2026 | algorithm (**13 exact schemes** over ℚ: 2 ZT, 3 Z, 8 Q, ℤT⟨5,7,23⟩=568 … ℚ⟨11,28,29⟩=5160; **38 GF(2) certificates**, F₂⟨5,7,23⟩=568 … F₂⟨23,31,32⟩=11988; all pinned) | MetaFlip, *Matrix multiplication certificates over GF(2) and the rationals*, [github.com/tungsten-lang/metaflip-gf2](https://github.com/tungsten-lang/metaflip-gf2) (no licence file: pinned only) |
| [109](#109-paprzycki-2026) | paprzycki-2026 | 2026 | algorithm (**ℚ⟨4,4,6⟩=72**, exact over ℤ[1/2]; ℚ⟨4,4,16⟩=187, ℚ⟨4,4,26⟩=302 by concatenation; all pinned) | Bartosz Paprzycki, *A 72-product algorithm for 4 × 4 by 4 × 6 matrix multiplication*, [github.com/compxed/fmm-4x4x6](https://github.com/compxed/fmm-4x4x6) (no licence: pinned only) |
| [110](#110-lyle-2026) | lyle-2026 | 2026 | algorithm (51 + 4 records, e.g. **ℤ⟨14,28,32⟩=6896**, **ℤT⟨5,7,14⟩=346**, **ℤT⟨7,7,14⟩=462**, ℚ⟨9,13,13⟩=972 over ℤ[1/2]; all pinned) | Wayde Lyle, *Forty-Nine Exact Matrix Multiplication Tensor World Records, Two Pure-Ternary Records, and Cyclic Trace-Invariant and Mod-4 Obstruction Theorems*, v1.0.1, [doi:10.5281/zenodo.25771784](https://doi.org/10.5281/zenodo.25771784), [github.com/waydelyle/fmm-49-tensor-records-and-obstructions](https://github.com/waydelyle/fmm-49-tensor-records-and-obstructions); *Exact Ternary Fast Matrix Multiplication World Records*, [github.com/waydelyle/fmm-ternary-records](https://github.com/waydelyle/fmm-ternary-records) (both MIT) |

---

## [1] strassen69

```bibtex
@article{strassen69,
  author  = {Strassen, Volker},
  title   = {Gaussian elimination is not optimal},
  journal = {Numerische Mathematik},
  volume  = {13},
  number  = {4},
  pages   = {354--356},
  year    = {1969},
  doi     = {10.1007/BF02165411}
}
```

The original `⟨2,2,2⟩` rank-7 algorithm. Field-agnostic (`±1` coefficients);
recurses to matrix entries. Implies ω ≤ log₂7 ≈ 2.807.
Cited in: [RANK_KNOWLEDGE.md](paper/theory/RANK_KNOWLEDGE.md) §1,
[SMALL_MATMUL_CATALOG.md](paper/theory/SMALL_MATMUL_CATALOG.md) §4.1,
[OMEGA_HISTORY.md](paper/theory/OMEGA_HISTORY.md).

## [2] hk71

The published SIAM 1971 paper was preceded by Cornell Tech Report
69-44 (September 1969) — same month as Strassen's announcement of
⟨2,2,2⟩=7. HK targeted Strassen's algorithm specifically, which is
why their lower bound `R(⟨2,2,2⟩) ≥ 7` so cleanly closes Strassen's
upper bound. The 1969 tech report is the version archived locally
(34 pages; the SIAM article condenses to 7 pages).

```bibtex
@article{hk71,
  author  = {Hopcroft, John E. and Kerr, Leslie R.},
  title   = {On minimizing the number of multiplications necessary for matrix multiplication},
  journal = {SIAM Journal on Applied Mathematics},
  volume  = {20},
  number  = {1},
  pages   = {30--36},
  year    = {1971},
  doi     = {10.1137/0120004}
}

@techreport{hk1969-cornell-tr69-44,
  author      = {Hopcroft, John E. and Kerr, Leslie R.},
  title       = {On minimizing the number of multiplications necessary for matrix multiplication},
  institution = {Cornell University, Department of Computer Science},
  number      = {TR 69-44},
  month       = sep,
  year        = {1969}
}
```

Proves `R(⟨2,2,2⟩) = 7` (tight, char-0 fields) and `R(⟨2,2,3⟩) ≥ 11`,
`R(⟨2,3,3⟩) ≥ 15`. Cited in:
[RANK_KNOWLEDGE.md](paper/theory/RANK_KNOWLEDGE.md) §1, §5,
[SMALL_MATMUL_CATALOG.md](paper/theory/SMALL_MATMUL_CATALOG.md) §4–§5.

## [3] winograd71

```bibtex
@article{winograd71,
  author  = {Winograd, Shmuel},
  title   = {On multiplication of $2 \times 2$ matrices},
  journal = {Linear Algebra and its Applications},
  volume  = {4},
  number  = {4},
  pages   = {381--388},
  year    = {1971},
  doi     = {10.1016/0024-3795(71)90009-7}
}
```

Proves (i) **`R(⟨2,2,2⟩) ≥ 7`** — the lower bound matching Strassen 1969's
upper bound, establishing `R(⟨2,2,2⟩) = 7` exactly. Critically, Winograd's
proof goes through **even when commutativity is assumed**, so
`R_c(⟨2,2,2⟩) ≥ 7` too — commutativity gives no advantage at size 2.
Also proves (ii) `R_C(⟨1,2,2⟩) = 3` (complex multiplication via 3 real
multiplications), the classic `(a+bi)(c+di)` algorithm. Together with
Hopcroft-Kerr 1971 ([2]), the foundational tight LB for matmul.
Together with Strassen 1969 ([1]), establishes the historical baseline
`R(⟨2,2,2⟩) = R_c(⟨2,2,2⟩) = 7` that every subsequent matmul-rank result
builds on. **Local PDF**: [`references/papers/winograd_1971_2x2x2_lb7.pdf`](references/papers/winograd_1971_2x2x2_lb7.pdf).
Cited in: [RANK_KNOWLEDGE.md](paper/theory/RANK_KNOWLEDGE.md) §0, §1.2,
[SMALL_MATMUL_CATALOG.md](paper/theory/SMALL_MATMUL_CATALOG.md) §4.1.

## [4] lad76

```bibtex
@article{lad76,
  author  = {Laderman, Julian D.},
  title   = {A noncommutative algorithm for multiplying $(3 \times 3)$ matrices using 23 multiplications},
  journal = {Bulletin of the American Mathematical Society},
  volume  = {82},
  number  = {1},
  pages   = {126--128},
  year    = {1976},
  doi     = {10.1090/S0002-9904-1976-13988-2}
}
```

`R(⟨3,3,3⟩) ≤ 23` — still the best known after 49 years. Coefficients
`±1`, valid over any field.
**Local PDF**: [`references/papers/laderman_1976_3x3x3_r23.pdf`](references/papers/laderman_1976_3x3x3_r23.pdf)
(via AMS mirror — Project Euclid blocks curl with Incapsula, but
[ams.org direct PDF](https://www.ams.org/journals/bull/1976-82-01/S0002-9904-1976-13988-2/S0002-9904-1976-13988-2.pdf)
serves cleanly). Cited in:
[RANK_KNOWLEDGE.md](paper/theory/RANK_KNOWLEDGE.md) §1,
[SMALL_MATMUL_CATALOG.md](paper/theory/SMALL_MATMUL_CATALOG.md) §4.2.

## [5] pan78

```bibtex
@inproceedings{pan78,
  author    = {Pan, Victor Ya.},
  title     = {Strassen's algorithm is not optimal: Trilinear technique of aggregating, uniting and canceling for constructing fast algorithms for matrix operations},
  booktitle = {19th Annual Symposium on Foundations of Computer Science (FOCS 1978)},
  pages     = {166--176},
  year      = {1978},
  doi       = {10.1109/SFCS.1978.34}
}
```

Trilinear-aggregation framework underpinning sub-`7^k` asymptotic
matmul (ω ≤ 2.78). Cited in: [RANK_KNOWLEDGE.md](paper/theory/RANK_KNOWLEDGE.md) §1,
[SMALL_MATMUL_CATALOG.md](paper/theory/SMALL_MATMUL_CATALOG.md) §4–§5,
[OMEGA_HISTORY.md](paper/theory/OMEGA_HISTORY.md).

## [6] bini79

```bibtex
@article{bini79,
  author  = {Bini, Dario and Capovani, Milvio and Romani, Francesco and Lotti, Grazia},
  title   = {$O(n^{2.7799})$ complexity for $n \times n$ approximate matrix multiplication},
  journal = {Information Processing Letters},
  volume  = {8},
  number  = {5},
  pages   = {234--235},
  year    = {1979},
  doi     = {10.1016/0020-0190(79)90113-3}
}
```

First result that **border rank** can beat exact rank for matmul:
`R̃(⟨2,2,2⟩) ≤ 5`, giving ω ≤ 2.7799 via approximation.
Cited in: [RANK_KNOWLEDGE.md](paper/theory/RANK_KNOWLEDGE.md) §1, §5,
[OMEGA_HISTORY.md](paper/theory/OMEGA_HISTORY.md).

## [7] sch81

```bibtex
@article{sch81,
  author  = {Sch\"{o}nhage, Arnold},
  title   = {Partial and total matrix multiplication},
  journal = {SIAM Journal on Computing},
  volume  = {10},
  number  = {3},
  pages   = {434--455},
  year    = {1981},
  doi     = {10.1137/0210032}
}
```

τ-theorem / asymptotic-sum machinery; ω ≤ 2.522.
Cited in: [RANK_KNOWLEDGE.md](paper/theory/RANK_KNOWLEDGE.md) §1, §4,
[OMEGA_HISTORY.md](paper/theory/OMEGA_HISTORY.md).

## [8] cw90

```bibtex
@article{cw90,
  author  = {Coppersmith, Don and Winograd, Shmuel},
  title   = {Matrix multiplication via arithmetic progressions},
  journal = {Journal of Symbolic Computation},
  volume  = {9},
  number  = {3},
  pages   = {251--280},
  year    = {1990},
  doi     = {10.1016/S0747-7171(08)80013-2}
}
```

The Coppersmith–Winograd framework that underpinned all ω improvements
from 1987 to ~2010. ω ≤ 2.376.
Cited in: [RANK_KNOWLEDGE.md](paper/theory/RANK_KNOWLEDGE.md) §4,
[OMEGA_HISTORY.md](paper/theory/OMEGA_HISTORY.md).

## [9] blaser03

```bibtex
@article{blaser03,
  author  = {Bl\"{a}ser, Markus},
  title   = {On the complexity of the multiplication of matrices of small formats},
  journal = {Journal of Complexity},
  volume  = {19},
  number  = {1},
  pages   = {43--60},
  year    = {2003},
  doi     = {10.1016/S0885-064X(02)00007-9}
}
```

`R(⟨3,3,3⟩) ≥ 19` via the substitution method; standing LB over
arbitrary fields until 2026. Cited in:
[RANK_KNOWLEDGE.md](paper/theory/RANK_KNOWLEDGE.md) §1, §5,
[SMALL_MATMUL_CATALOG.md](paper/theory/SMALL_MATMUL_CATALOG.md) §4.2.

## [10] drisc09

**Technique class**: *sparseness-aware recursive padding* — pad the target to a
multiple of the base pattern, then prune the recursive sub-products that
acquire zero rows/columns or feed only a few needed outputs, computing each at
its *effective* smaller size (§2; the ⟨3,3,3⟩→pad-⟨4,4,4⟩ worked example drops
49→25 mults). This is NOT the Schönhage "serendipitous / partial-product"
construction (that is borrow-and-correct; see `KnownTauIdentities.BorrowAndCorrect`
and [65] BCS97 §14–16). Our `Recombination` peel/padding (#87) + output-side
zero masks (#86, "Islam Ch. 4 γ5 reduction") already implement this technique.

*Local PDF + extracted tables.*

**Local PDF**: [`references/papers/drevet_islam_schost_2009_DrIsSc09.pdf`](references/papers/drevet_islam_schost_2009_DrIsSc09.pdf)
(full paper, 32 pages).
**Extracted tables**: [`references/dis09-cubic-tables.json`](references/dis09-cubic-tables.json)
(Tables 3 & 4: per-cubic-format ranks for n ∈ [2, 30] in both
non-commutative and commutative cases, with provenance vs
Probert-Fischer 1980 / Smith 2002 / Mezzarobba 2007 baselines).


```bibtex
@article{drisc09,
  author  = {Drevet, Charles-{\'E}ric and Islam, Md. Nazrul and Schost, {\'E}ric},
  title   = {Optimization techniques for small matrix multiplication},
  journal = {Theoretical Computer Science},
  volume  = {412},
  number  = {22},
  pages   = {2219--2236},
  year    = {2011},
  doi     = {10.1016/j.tcs.2010.10.012},
  note    = {Preprint dated 2009; published 2011.}
}
```

Historical synthesis going up to `⟨30,30,30⟩`, with separate tables for
commutative vs non-commutative ranks. Pre-dates AlphaTensor and
AlphaEvolve. Direct PDF:
[cs.uwaterloo.ca/~eschost/publications/DrIsSc09.pdf](https://cs.uwaterloo.ca/~eschost/publications/DrIsSc09.pdf).

**⚠ Errata**: Appendix A.1 Lemma 4 (the explicit `t(Ã, B̃, C̃)` formula
that encodes the trilinear-aggregation construction) has a
copy-paste typo in the 7th `u`-correction term — slot 3 reads
`−C̃^{1,2}` where it should be `−C̃^{2,1}` per Islam's 2009 MSc thesis
page 50 (same lemma). See [`references/typos.md`](references/typos.md#drevet-islam-schost-2009--lemma-4-7th-u-correction).
Islam's Magma validation code, originally hosted at
`http://www.csd.uwo.ca/~mislam63/`, is no longer reachable but is
recovered via the Wayback Machine
([snapshot](https://web.archive.org/web/20120223044300/http://www.csd.uwo.ca:80/~mislam63/TA.mgm))
and archived locally at
[`references/islam2009/magma/TA.mgm`](references/islam2009/magma/TA.mgm).
The Magma source backs the thesis version of the formula.
Cited in: [RANK_KNOWLEDGE.md](paper/theory/RANK_KNOWLEDGE.md) §1.2,
[SMALL_MATMUL_CATALOG.md](paper/theory/SMALL_MATMUL_CATALOG.md) §2.

## [11] smirnov

```bibtex
@article{smirnov,
  author  = {Smirnov, Alexey Vladimirovich},
  title   = {Bilinear complexity and practical algorithms for matrix multiplication},
  journal = {Computational Mathematics and Mathematical Physics},
  volume  = {53},
  number  = {12},
  pages   = {1781--1795},
  year    = {2013},
  doi     = {10.1134/S0965542513120129}
}
```

Comprehensive catalog of integer / `{-1, 0, +1}` algorithms for many
small formats. Pre-dates AlphaTensor 2022, so its Z/2 entries are
superseded for some formats. **Attribution-relevant small-shape
results** that Sedoglavic 2017 (`⟨7,7,7⟩=250`) credits to Smirnov:

| shape | rank | additions in Smirnov 2013 |
| --- | --: | --: |
| `⟨3,3,4⟩` | 29 | 36 |
| `⟨3,3,5⟩` | 36 | 45 |
| `⟨3,3,6⟩` | 40 | 54 |
| `⟨3,4,4⟩` | 38 | 48 |
| `⟨3,4,5⟩` | 48 | 60 |

When these shapes appear as leaves of a composed scheme, the
attribution chain should resolve down to Smirnov 2013 (not to a later
re-importer like Perminov or AlphaTensor that merely re-encoded them).

**Access**:
- English translation **paywalled** at Springer:
  <https://link.springer.com/article/10.1134/S0965542513120129>
- Russian original (free, archived locally):
  [`references/papers/smirnov_2013_RU_zvmmf9955.pdf`](references/papers/smirnov_2013_RU_zvmmf9955.pdf)
  — the explicit factor matrices in the Russian PDF are language-
  neutral and usable for cross-checking imported schemes.

Cited in: [RANK_KNOWLEDGE.md](paper/theory/RANK_KNOWLEDGE.md) §1,
[SMALL_MATMUL_CATALOG.md](paper/theory/SMALL_MATMUL_CATALOG.md) §2, §4.4.

## [12] alphatensor

```bibtex
@article{alphatensor,
  author  = {Fawzi, Alhussein and Balog, Matej and Huang, Aja and Hubert, Thomas and Romera-Paredes, Bernardino and Barekatain, Mohammadamin and Novikov, Alexander and Ruiz, Francisco J. R. and Schrittwieser, Julian and Swirszcz, Grzegorz and Silver, David and Hassabis, Demis and Kohli, Pushmeet},
  title   = {Discovering faster matrix multiplication algorithms with reinforcement learning},
  journal = {Nature},
  volume  = {610},
  number  = {7930},
  pages   = {47--53},
  year    = {2022},
  doi     = {10.1038/s41586-022-05172-4}
}
```

Headline result: `R_{F₂}(⟨4,4,4⟩) ≤ 47` (improves Strassen²=49 over
GF(2)), plus `~50` non-cubic improvements (e.g. `R_{F₂}(⟨4,5,5⟩) ≤ 76`).
**`F₂`-specific** — does *not* lift to `R` (still 49 there). Open-access
PDF (free): [Nature open](https://www.nature.com/articles/s41586-022-05172-4.pdf).
**Local PDF**: [`references/papers/alphatensor_2022_fawzi_nature.pdf`](references/papers/alphatensor_2022_fawzi_nature.pdf)
(Nature open-access; includes Extended Data Table 1 used for AT
provenance audit — see CLAUDE.md "Distinguish discoveries from
re-discoveries").
Source code + data: [github.com/deepmind/alphatensor](https://github.com/deepmind/alphatensor).
Cited in: [RANK_KNOWLEDGE.md](paper/theory/RANK_KNOWLEDGE.md) §1, §3, §4,
[SMALL_MATMUL_CATALOG.md](paper/theory/SMALL_MATMUL_CATALOG.md) §4.3, §4.4, §4.5, §5,
[OMEGA_HISTORY.md](paper/theory/OMEGA_HISTORY.md).

## [13] williams2024

```bibtex
@inproceedings{williams2024,
  author    = {Williams, Virginia Vassilevska and Xu, Yinzhan and Xu, Zixuan and Zhou, Renfei},
  title     = {New Bounds for Matrix Multiplication: from Alpha to Omega},
  booktitle = {Proceedings of the 2024 ACM-SIAM Symposium on Discrete Algorithms (SODA)},
  pages     = {3792--3835},
  year      = {2024},
  doi       = {10.1137/1.9781611977912.134}
}
```

Current best `ω ≤ 2.371552`. Cited in:
[RANK_KNOWLEDGE.md](paper/theory/RANK_KNOWLEDGE.md) §4,
[OMEGA_HISTORY.md](paper/theory/OMEGA_HISTORY.md).

## [14] alphaevolve

```bibtex
@article{alphaevolve,
  title   = {Alpha{E}volve: A coding agent for scientific and algorithmic discovery},
  author  = {Novikov, Alexander and V\~{u}, Ng\^{a}n and Eisenberger, Marvin and Dupont, Emilien and Huang, Po-Sen and Wagner, Adam Zsolt and Shirobokov, Sergey and Kozlovskii, Borislav and Ruiz, Francisco J. R. and Mehrabian, Abbas and Kumar, M. Pawan and See, Abigail and Chaudhuri, Swarat and Holland, George and Davies, Alex and Nowozin, Sebastian and Kohli, Pushmeet and Balog, Matej},
  year    = {2025},
  journal = {arXiv preprint arXiv:2506.13131}
}
```

`R_C(⟨4,4,4⟩) ≤ 48` over complex matrices — *"first improvement, after
56 years, over Strassen's algorithm in this setting"*. **`C`-specific**:
does NOT improve `R(⟨4,4,4⟩)` over `R` (still 49).
**Local PDF**: [`references/papers/alphaevolve_2025_novikov_arxiv2506.13131.pdf`](references/papers/alphaevolve_2025_novikov_arxiv2506.13131.pdf).
Direct PDF (online):
[arxiv.org/pdf/2506.13131](https://arxiv.org/pdf/2506.13131) · [HTML](https://arxiv.org/html/2506.13131). Companion data:
[alphaevolve_results/mathematical_results.ipynb](https://github.com/google-deepmind/alphaevolve_results/blob/main/mathematical_results.ipynb)
(imported by `tools/import_alphaevolve.py`). Cited in:
[RANK_KNOWLEDGE.md](paper/theory/RANK_KNOWLEDGE.md) §1,
[SMALL_MATMUL_CATALOG.md](paper/theory/SMALL_MATMUL_CATALOG.md) §4.3, §4.5,
[OMEGA_HISTORY.md](paper/theory/OMEGA_HISTORY.md).

## [15] wang26

```bibtex
@article{wang26,
  author  = {Wang, Chengu},
  title   = {Automated Lower Bounds for Small Matrix Multiplication Complexity over Finite Fields},
  journal = {arXiv preprint arXiv:2603.07280},
  year    = {2026}
}
```

`R_{F₂}(⟨3,3,3⟩) ≥ 20` — tightens [9] over GF(2). Uses orbit
classification + dynamic programming + verifiable proof certificates;
**Local PDF**: [`references/papers/wang_2026_F2_3x3x3_lb20_arxiv2603.07280.pdf`](references/papers/wang_2026_F2_3x3x3_lb20_arxiv2603.07280.pdf).

methodology directly aligns with this codebase's SAT pipeline. Direct
PDF: [arxiv.org/pdf/2603.07280](https://arxiv.org/pdf/2603.07280) · [HTML](https://arxiv.org/html/2603.07280).
Cited in: [RANK_KNOWLEDGE.md](paper/theory/RANK_KNOWLEDGE.md) §1, §1.2bis, §5,
[SMALL_MATMUL_CATALOG.md](paper/theory/SMALL_MATMUL_CATALOG.md) §4.2, §7.1.

## [16] phialsbasement

```bibtex
@misc{phialsbasement,
  author       = {{PhialsBasement}},
  title        = {{AlphaEvolve-MatrixMul-Verification}},
  howpublished = {\url{https://github.com/PhialsBasement/AlphaEvolve-MatrixMul-Verification}},
  year         = {2025},
  note         = {Accessed: 2026-05-26}
}
```

Independent verification of [14]'s `⟨4,4,4⟩=48` over `C`. README has
the factor matrices in a near-Perminov format — useful as a
cross-check source. Cited in:
[SMALL_MATMUL_CATALOG.md](paper/theory/SMALL_MATMUL_CATALOG.md).

## [21] sedoglavic17

```bibtex
@techreport{sedoglavic17,
  author       = {Sedoglavic, Alexandre},
  title        = {A non-commutative algorithm for multiplying $(7 \times 7)$ matrices using 250 multiplications},
  number       = {hal-01572046},
  institution  = {HAL},
  year         = {2017},
  month        = aug,
  url          = {https://hal.science/hal-01572046v2}
}
```

`R(⟨7,7,7⟩) ≤ 250` via **padded Kronecker** (= trilinear aggregation):
embed `⟨7,7,7⟩` into `⟨8,8,8⟩` Strassen³ and drop multiplications whose
input factors are entirely zero-padded. The construction technique is
the foundation of the entire [\[17\]](REFERENCES.md#17-fmm-lille)
fmm-lille catalog. Direct PDF (HAL):
[hal.science/hal-01572046v2](https://hal.science/hal-01572046v2/file/RFC1708.pdf).
**Local copy**: [`references/papers/sedoglavic_2017_7x7x7_r250.pdf`](references/papers/sedoglavic_2017_7x7x7_r250.pdf).
Cited in: [TRILINEAR_AGGREGATION.md](paper/theory/TRILINEAR_AGGREGATION.md),
[REFERENCES.md](REFERENCES.md) §17.

## [17] fmm-lille

```bibtex
@misc{fmm-lille,
  title        = {Collection of fast matrix multiplication algorithms},
  howpublished = {\url{https://fmm.univ-lille.fr/}},
  organization = {Universit\'e de Lille},
  note         = {Accessed: 2026-05-27}
}
```

Active web-hosted catalog (5,426 entries) of fast matmul algorithms from
`⟨2,2,2⟩` up to `⟨32,32,32⟩` — substantially broader than Perminov's
GitHub catalog. Includes recent 2025 results: AlphaEvolve, Kauers & Wood,
Perminov. No structured download (browse HTML); catalog construction
methodology in Sedoglavic (2017, hal-01572046). Cited in:
[RANK_KNOWLEDGE.md](paper/theory/RANK_KNOWLEDGE.md),
[SMALL_MATMUL_CATALOG.md](paper/theory/SMALL_MATMUL_CATALOG.md) §2.

> **Artifacts (2026-09-30).** Each format also has a tensor artifact,
> `{n}x{m}x{p}_tensor.mpl.bz2` (Maple Triad listing; third matrix `p×n`), which is
> what backs — or does not back — the index rank: see
> [`references/fmm-artifact-audit.md`](references/fmm-artifact-audit.md). It can
> be a real scheme, a recipe-only placeholder, a parametric family (`7x7x17` has
> a free symbol `l`), or a scheme of rank *above* the index. `io.MapleTensorParser`
> reads it and `docs.migrate.ImportFmmTensorArtifacts` loads it through the
> contributed-scheme gate when it beats the catalog. Loaded so far, as
> `known/…-fmm_lille-*.json` (`source: "FMM-Lille"`, `discovery: "TBD"`):
> `Q⟨7,11,30⟩=1493`, `Q⟨13,19,29⟩=4248`. The ⟨8,27,30⟩ artifact (3736 triads, index
> 3744) does not compute matmul and was not loaded (audit class `artifact_invalid`).

## [19] schwartz-zwecher25

```bibtex
@article{schwartz-zwecher25,
  author  = {Schwartz, Oded and Zwecher, Eyal},
  title   = {Towards Faster Feasible Matrix Multiplication by Trilinear Aggregation},
  journal = {arXiv preprint arXiv:2508.01748},
  year    = {2025}
}
```

`O(n^{2.773203})` for **practically feasible** matrix multiplication
(small base cases), improving Pan 1982's `O(n^{2.773372})`. Claims
"the fastest matrix multiplication algorithm with base case smaller
than 1000"; best asymptotic complexity for many small base cases
starting at `n_0 = 28`. Technique: trilinear aggregation + de Groote
equivalence + sparse decomposition. Direct PDF:
[arxiv.org/pdf/2508.01748](https://arxiv.org/pdf/2508.01748) · [HTML](https://arxiv.org/html/2508.01748).
**Local PDF**: [`references/papers/schwartz_zwecher_2025_feasible_matmul_arxiv2508.01748.pdf`](references/papers/schwartz_zwecher_2025_feasible_matmul_arxiv2508.01748.pdf).
**Note**:
this is the *feasible* ω line (small-n algorithms that actually run),
distinct from the asymptotic ω race ([\[13\]](REFERENCES.md#13-williams2024))
which requires astronomically large `n`. Cited in:
[RANK_KNOWLEDGE.md](paper/theory/RANK_KNOWLEDGE.md) §4,
[OMEGA_HISTORY.md](paper/theory/OMEGA_HISTORY.md).

## [20] drevet-schost-poster

*Local PDF.*

**Local file:** [`references/papers/drevet_schost_2010_MITACS_poster.pdf`](references/papers/drevet_schost_2010_MITACS_poster.pdf)


```bibtex
@misc{drevet-schost-poster,
  author       = {Drevet, Charles-{\'E}ric and Schost, {\'E}ric},
  title        = {Optimization techniques for small matrix multiplication},
  howpublished = {\url{https://www.cecm.sfu.ca/~pborwein/MITACS/posters/EricEric10.pdf}},
  year         = {2010},
  note         = {MITACS poster; precursor to the journal version published as Drevet--Islam--Schost 2011 ([10]).}
}
```

MITACS poster — the early-stage presentation of the work that became the
[\[10\]](REFERENCES.md#10-drisc09) paper (Drevet–Islam–Schost 2011, journal
version). Useful as a graphical at-a-glance summary of the same per-format
upper-bound table. Cited in:
[SMALL_MATMUL_CATALOG.md](paper/theory/SMALL_MATMUL_CATALOG.md) §2,
[REFERENCES.md](REFERENCES.md) (cross-link with [10]).

## [18] perminov

*Andrew I. Perminov's `FastMatrixMultiplication` community catalog (the
software artefact). The methods and results are written up in the
companion papers [\[75\]](#75-perminov-2026-arxiv),
[\[77\]](#77-perminov-2025-metaflip), [\[78\]](#78-perminov-2025-additive),
[\[79\]](#79-perminov-2025-3x3-a58),
[\[86\]](#86-perminov-2026-serendipitous) — cite the relevant paper, not just the
repo, when a `perminov-*` scheme's rank or addition-count is attributable
to a specific method.*

```bibtex
@misc{perminov,
  author       = {Perminov, Andrew I.},
  title        = {{FastMatrixMultiplication}: A catalog of fast matrix multiplication algorithms},
  howpublished = {\url{https://github.com/dronperminov/FastMatrixMultiplication}},
  note         = {Accessed: 2026-05-26}
}
```

Cite the artefact as **Perminov, Andrew I.** — `dronperminov` is the
GitHub username hosting the work, not a separate author. (Earlier notes
in this repo treated "Andrew I. Perminov" and "Andrey Perminov" as
different people; they are the **same** researcher — "Andrey" is just the
transliteration of the given name.)

Active community catalog of fast matmul schemes up to `⟨16,16,16⟩`,
structured as per-algorithm JSON files. **This is the format `SchemeIO`
reads and writes** — spec at the
[example section](https://github.com/dronperminov/FastMatrixMultiplication#example).
Internal file-name prefixes (e.g. `dronperminov-cr60_…`) and source
labels in `catalog.json` retain the `dronperminov` token to preserve
the provenance trail back to the GitHub artefact; human-facing
references should always say "Perminov".

Cited in: [RANK_KNOWLEDGE.md](paper/theory/RANK_KNOWLEDGE.md),
[SMALL_MATMUL_CATALOG.md](paper/theory/SMALL_MATMUL_CATALOG.md) §2, §4–§5.

---

## [75] <a name="75-perminov-2026-arxiv"></a>perminov-2026-arxiv

```bibtex
@article{perminov2026fast,
  title  = {Fast Matrix Multiplication in Small Formats: Discovering New Schemes with an Open-Source Flip Graph Framework},
  author = {Perminov, Andrew I.},
  journal = {arXiv preprint arXiv:2603.02398},
  url    = {https://arxiv.org/abs/2603.02398},
  year   = {2026}
}
```

The umbrella write-up of the `FastMatrixMultiplication` repo [18]: the
open-source flip-graph framework and the schemes it discovered across
small formats. **This is the paper to cite when our catalog imports a
generic `perminov-*` scheme** whose discovery isn't attributable to one
of the more specific method papers below.

> ⚠️ Earlier revisions of this repo cited `arXiv:2606.02480` for **this**
> umbrella work — that was wrong: the umbrella *Small Formats* paper is
> **arXiv:2603.02398**. `arXiv:2606.02480` is a *separate*, real paper —
> Perminov's June-2026 serendipitous-product work, catalogued as
> [[86]](#86-perminov-2026-serendipitous). Don't conflate the two.

Cited in: [docs/index.html](docs/index.html) (ω &lt; Strassen filter
tooltip), [docs/catalog.js](docs/catalog.js).

---

## [77] <a name="77-perminov-2025-metaflip"></a>perminov-2025-metaflip

```bibtex
@article{perminov2025fast,
  title  = {Fast Matrix Multiplication via Ternary Meta Flip Graphs},
  author = {Perminov, Andrew I.},
  journal = {arXiv preprint arXiv:2511.20317},
  url    = {https://arxiv.org/abs/2511.20317},
  year   = {2025}
}
```

The **ternary meta flip-graph** search method behind many of the rank
results in the catalog. Cite this for `perminov-*` schemes whose *rank*
came from the meta-flip-graph search (as opposed to a low-addition
re-optimisation, which is [78]).

---

## [78] <a name="78-perminov-2025-additive"></a>perminov-2025-additive

```bibtex
@article{perminov2025parallel,
  title  = {Parallel Heuristic Exploration for Additive Complexity Reduction in Fast Matrix Multiplication},
  author = {Perminov, Andrew I.},
  journal = {arXiv preprint arXiv:2512.13365},
  url    = {https://arxiv.org/abs/2512.13365},
  year   = {2025}
}
```

The **additive-complexity reduction** heuristic — the source of the
low-addition (`…_a{N}`) variants of `perminov-*` schemes in our catalog.
Cite this when a `perminov-*` scheme is elected for its *addition count*
rather than (or in addition to) its rank.

---

## [79] <a name="79-perminov-2025-3x3-a58"></a>perminov-2025-3x3-a58

```bibtex
@article{perminov202558,
  title  = {A 58-Addition, Rank-23 Scheme for General 3x3 Matrix Multiplication},
  author = {Perminov, Andrew I.},
  journal = {arXiv preprint arXiv:2512.21980},
  url    = {https://arxiv.org/abs/2512.21980},
  year   = {2025}
}
```

The concrete `R(⟨3,3,3⟩)=23` scheme with only **58 additions** and **no
basis change** — the current addition-count record for general 3×3 over
a commutative ring, beating Stapleton 2025 (60) and
Mårtensson–Stankovski–Stapleton 2025 (59). Also referenced as `[add58]`
in [RANK_KNOWLEDGE.md](paper/theory/RANK_KNOWLEDGE.md). Local PDF:
[`references/papers/perminov_2025_3x3x3_r23_a58_arxiv2512.21980.pdf`](references/papers/perminov_2025_3x3x3_r23_a58_arxiv2512.21980.pdf).

---

## [82] <a name="82-deza-2023-cp"></a>deza-2023-cp

```bibtex
@inproceedings{deza2023fmmcp,
  title     = {Fast Matrix Multiplication Without Tears: A Constraint Programming Approach},
  author    = {Deza, Arnaud and Liu, Chang and Vaezipoor, Pashootan and Khalil, Elias B.},
  booktitle = {29th International Conference on Principles and Practice of Constraint Programming (CP 2023)},
  series    = {LIPIcs},
  volume    = {280},
  pages     = {26:1--26:15},
  year      = {2023},
  doi       = {10.4230/LIPIcs.CP.2023.26},
  url       = {https://arxiv.org/abs/2306.01097}
}
```

A **Constraint Programming** formulation of fast matrix multiplication: the
Brent equations are posed as a CSP over `U,V,W ∈ {−1,0,1}` and solved with CP
Optimizer. Two contributions are directly relevant to this repo:

- **Symmetry-breaking constraints + valid inequalities** — they break the same
  symmetry group we exploit (sign/permutation/orbit equivalence of low-rank
  decompositions, after Strassen's uniqueness [de Groote]). Useful cross-reference
  for our axis-flip / allocation-canonicalisation work and the content-hash
  dedup (`SchemeIO.contentHash`).
- **Infeasibility proofs** — CP can *prove* no rank-R scheme exists for a shape,
  the complement to our heuristic **upper-bound** construction. They reach exact
  results up to ⟨3,3,3⟩=23 and frame the open `19 ≤ R(⟨3,3,3⟩) ≤ 22` question
  (they cite a known `R ≥ 19` lower bound). This is the methodology to cite when
  we discuss *proven-optimal* vs *bound* (optimality discipline).

Field: `{−1,0,1}` (ternary), non-commutative. No new record scheme (3×3 R=23 is
known) — a methods/tooling paper, not a scheme to import. Code:
[khalil-research/Matrix-Mult-CP](https://github.com/khalil-research/Matrix-Mult-CP).
Local PDF:
[`references/papers/deza_2023_matmul_constraint_programming_arxiv2306.01097.pdf`](references/papers/deza_2023_matmul_constraint_programming_arxiv2306.01097.pdf).

**Cited in**: `REFERENCES.md` (this entry). Candidate cross-refs:
`SOLVING_STRATEGIES.md` (CP/SAT exact-search route), the symmetry/orbit notes.

---

## [83] <a name="83-kauers-2026-structure"></a>kauers-2026-structure

```bibtex
@article{kauers2026structure,
  title   = {Exploiting the Structure in Tensor Decompositions for Matrix Multiplication},
  author  = {Kauers, Manuel and Moosbauer, Jakob and Wood, Isaac},
  journal = {arXiv preprint arXiv:2602.11041},
  note    = {Submitted to Elsevier},
  url     = {https://arxiv.org/abs/2602.11041},
  year    = {2026}
}
```

**The published formalisation of the technique we independently built as
"buds" + the "serendipitous product".** A tensor decomposition whose recursive
calls have *special structure* — some recursive calls **share an output**, or an
output is **used in multiple positions** — lets those calls be treated as a
**single matrix multiplication of larger size**. Applied repeatedly, this lowers
the *effective* exponent **below what the tensor rank alone would suggest**,
without reducing the number of multiplications in the base case. Concretely they
improve 6×6 from the Moosbauer–Poole exponent ω 2.8075 to **2.8019** (vs
Strassen's 2.8073), with a reasonable leading coefficient. They connect it to
Schönhage's 1981 ASI special-property, Romani's ASI generalisation, and
Schwartz–Zwecher 2025.

Relationship to this repo (load-bearing — this is direct prior/concurrent art):
- "Recursive calls sharing an output / output in multiple positions → merge into
  a larger MM" **is** our **bud-fusion**: rank-one terms sharing a `u`/`v`/`w`
  vector fuse the inner block into `⟨n, m, k·p⟩` (U-bud), etc. — see
  `SerendipitousBudProduct`, `LineageBudInference`, `BudBaseFactory`, and the
  `#159` serendipitous engine. We also cite Smith 2002 eq. (69) and Perminov's
  draft for the same identity; this Kauers–Moosbauer–Wood paper is the rigorous,
  exponent-level treatment and **must be cited in `paper/` (`#129`)** as the
  state of the art our serendipitous work relates to.
- Their "effective exponent < rank suggests" is exactly our "(rank, buds) Pareto"
  intuition that a bud-richer higher-rank scheme can be the better building block.

Field: general (non-commutative). Methods/exponent paper — not a single scheme to
import, though their improved 6×6 construction is a candidate to replicate. Local
PDF:
[`references/papers/kauers_moosbauer_wood_2026_tensor_structure_arxiv2602.11041.pdf`](references/papers/kauers_moosbauer_wood_2026_tensor_structure_arxiv2602.11041.pdf).

**Cited in**: `REFERENCES.md` (this entry). Candidate cross-refs: the
serendipitous/bud notes, `paper/` related-work, `ROADMAP.md` (serendipitous).

---

## [86] <a name="86-perminov-2026-serendipitous"></a>perminov-2026-serendipitous

```bibtex
@article{perminov2026serendipitous,
  title   = {Meta Flip Graph meets Serendipitous Product: new Fast Matrix Multiplication results},
  author  = {Perminov, Andrew I.},
  journal = {arXiv preprint arXiv:2606.02480},
  url     = {https://arxiv.org/abs/2606.02480},
  year    = {2026}
}
```

Perminov's **June-2026** paper combining the ternary meta-flip-graph search
[[77]](#77-perminov-2025-metaflip) with the **serendipitous product** — the same
bud-fusion identity we build in `SerendipitousBudProduct` / the `#159` engine
(cf. Smith 2002 eq. (69) and the exponent-level Kauers–Moosbauer–Wood treatment
[[83]](#83-kauers-2026-structure)). Reports rank improvements over **207
rectangular formats** up to 16×16×16, 84 newly-ternary formats, and 23 new
schemes with ω &lt; log₂7. **This is the source for the serendipitous 17–32
band** our catalog cites — every `"source": "Perminov 2026 (serendipitous)"`
row in [`docs/cited-bounds.json`](docs/cited-bounds.json) and
[`references/catalogs/perminov-serendipitous-catalog.json`](references/catalogs/perminov-serendipitous-catalog.json)
attributes here (with a `source_scheme_url` pointing at the base scheme's file in
the [`FastMatrixMultiplication`](https://github.com/dronperminov/FastMatrixMultiplication)
repo [18]). The paper is also cited in `paper/` (serendipitous section, after Smith
2002 — `paper/sections/strategies.tex`, key `perminov2026serendipitous`).

> ⚠️ **Not** the same as [[75]](#75-perminov-2026-arxiv) (arXiv:2603.02398, the
> umbrella *Small Formats* framework paper). Earlier repo revisions wrongly
> treated `arXiv:2606.02480` as a mistaken ID for 2603.02398; it is in fact this
> distinct serendipitous-product paper. The two are different works — cite [75]
> for generic `perminov-*` imports, [86] for the serendipitous 17–32 bounds.

**Cited in**: `REFERENCES.md` (this entry, index row [86]), `docs/cited-bounds.json`,
`references/catalogs/perminov-serendipitous-catalog.json`, `paper/refs.bib`
(`perminov2026serendipitous`), `paper/sections/strategies.tex`.

---

## [87] <a name="87-kaporin-2024-brent"></a>kaporin-2024-brent

```bibtex
@article{kaporin2024brent,
  title   = {Semi-analytical solution of Brent equations},
  author  = {Kaporin, I. E.},
  journal = {Doklady Mathematics},
  volume  = {518},
  number  = {1},
  pages   = {29--34},
  year    = {2024},
  doi     = {10.31857/S2686954324040056}
}
```

Kaporin parametrises the Brent equations so that the cyclic (A→B→C) symmetry of
the matmul tensor collapses the unknowns several-fold, then solves the reduced
trilinear/cubic systems numerically. Among the resulting fast-matmul designs are
explicit **complex** schemes **(4,4,4;48)** and **(2,4,5;32)** — "many known
values of rank are reproduced and even improved".

Relevance to this repo:
- **C⟨4,4,4⟩=48** — an explicit, **independently-constructed** complex 48, **a year
  before AlphaEvolve 2025** [[14]](#14-alphaevolve). (Existence of `(4,4,4;r<49)`
  over C was conjectured by Li–Zhang–Ke 2023, arXiv:2310.11686.) This sharpens
  the catalog's canonical field-discipline example: 48/C is **not** original to
  AlphaEvolve. The scheme is **loaded** as
  `src/main/resources/catalog/schemes/known/section4/4x4x4-r48-kaporin_2024-8a17320.json`
  (`source: "Kaporin 2024"`, `fields: ["C"]`, `complex: true`), extracted from the
  author's companion verification program and re-verified exactly
  (`Verifier.isExactComplex`, residual ~4.7e-15). It is a **numerical** scheme
  (complex floats, not exact rationals) and **differs from AlphaEvolve's C=48
  original**. Whether it rationalises (à la Dumas–Pernet–Sedoglavic 2025) is open.
- **C⟨2,4,5⟩=32** — a below-Hopcroft–Kerr rank (cf. [[project_below_hk_uses_half_symmetrization]]);
  not yet loaded.

Local copies (downloaded with the user's authorisation):
[`references/papers/kaporin_2024_brent_equations_doklady518.pdf`](references/papers/kaporin_2024_brent_equations_doklady518.pdf)
(Russian full text) and the scheme source
[`references/papers/kaporin_2024_test444r48.for`](references/papers/kaporin_2024_test444r48.for)
(the author's `(4,4,4;48)` verification program, from the paper's ref [8]:
`https://cloud.mail.ru/public/Yfij/ErDxopqBh`). Note: `fmm-lille-biblio.json` also
lists a *different* Kaporin 2024 paper (*Finding complex-valued solutions of Brent
equations using nonlinear least squares*, Comp. Math. & Math. Phys. **64**(9)) —
do not conflate the two.

**Cited in**: `REFERENCES.md` (this entry, index row [87]), the loaded scheme
JSON, `paper/refs.bib` (`kaporin2024brent`), `paper/sections/intro.tex`.

---

## [88] <a name="88-adriano-2026-hk-task9"></a>adriano-2026-hk-task9

```bibtex
@misc{adriano2026hk,
  author       = {Adriano, Marcos},
  title        = {Task \#9: the six $g \ge 6$ $\langle 2,p,n\rangle$ shapes at the exact Hopcroft--Kerr formula, with integer coefficients},
  howpublished = {GitHub issue solven-eu/matmulcatalog\#7, \url{https://github.com/solven-eu/matmulcatalog/issues/7}},
  month        = sep,
  year         = {2026},
  note         = {Six explicit integer schemes (attachment \texttt{hk-task9-schemes.zip}); work done with the help of AI tools (author's statement)}
}
```

A **community contribution** (GitHub issue, 2026-09-24) — not a paper. Six
explicit **integer** schemes at the exact Hopcroft–Kerr bound
`⌈(3pn+max(p,n))/2⌉` for the `g = gcd(n, p/2) ≥ 6` shapes
`⟨2,12,18⟩=333`, `⟨2,14,21⟩=452`, `⟨2,16,24⟩=588`, `⟨2,18,27⟩=743`,
`⟨2,20,30⟩=915`, `⟨2,24,30⟩=1095`: exactly the residue (task #9) our own
constructive HK program ([\[2\]](#2-hk71) family; `research/hopcroft-kerr-2np/`)
provably could not reach *within its framework* (+1..+3), and where FMM-Lille
lists the formula rank without any artifact.

Relevance to this repo:
- **All six loaded** as `schemes/known/section{n}/2x{p}x{n}-r{formula}-adriano_2026-*.json`
  after the full `ImportContributedSchemes` gate (exact BigInteger symbolic
  proof, random spot-check, coefficient-driven fields `[F2,F3,Z,Q,R,C]`,
  canonical-disk round-trip). `discovery: false` with `attribution_for_rank`
  naming Hopcroft & Kerr 1971 for the *rank value* and the contributor for the
  *first explicit scheme* — under our reading (`LOGIC_AND_LIMITS.md`, Layer 3)
  the 1971 proof has a gap at exactly these shapes, so these witnesses are what
  certify the bound there. Not ternary (max |c| up to 63).
- **Answers our open frontier**: a 3-product `(3,3,bridge)` completion exists
  over the **12-product** reusable set (virtual row `ā_i+ā_b`), consistent
  with — and outside the scope of — our 9-product impossibility theorem. The
  contributor further reports a rational pencil-of-tori construction reaching
  the formula for every `2 ≤ p ≤ n ≤ 32` (unverified here).
- Verification record + the construction as described:
  [`references/contributions/issue7-adriano-2026-hk-task9.md`](references/contributions/issue7-adriano-2026-hk-task9.md);
  provenance file `references/contributions/issue7-adriano-2026.meta.json`.

**Cited in**: `REFERENCES.md` (this entry, index row [88], provenance table),
the six loaded scheme JSONs, `research/hopcroft-kerr-2np/{OVERVIEW,CONSTRUCTIVE_METHOD,LOGIC_AND_LIMITS}.md`,
`ROADMAP.md`, `paper/refs.bib` (`adriano2026hk`), `paper/sections/hk71.tex`.

---

## [89] <a name="89-adriano-2026-lille-recipes"></a>adriano-2026-lille-recipes

```bibtex
@misc{adriano2026lille,
  author       = {Adriano, Marcos},
  title        = {22 explicit schemes at {FMM-Lille} table ranks (the table's own recipes, executed)},
  howpublished = {GitHub issue solven-eu/matmulcatalog\#8, \url{https://github.com/solven-eu/matmulcatalog/issues/8}},
  month        = sep,
  year         = {2026},
  note         = {Attachment \texttt{lille-recipes-22-schemes.zip}; work done with the help of AI tools (author's statement)}
}
```

Second community contribution by the author of [\[88\]](#88-adriano-2026-hk-task9)
(GitHub issue, 2026-09-24). For 22 shapes where FMM-Lille's table lists a rank
but no public explicit scheme reaches it, the table's own `construction`
recipe — a recombination over unequal blocks, outer ⟨2,4,4⟩:26 Hopcroft–Kerr
(14 shapes: ⟨6,14,25⟩ and the ⟨10,·,·⟩ family) or Strassen ⟨2,2,2⟩:7 (8 shapes:
⟨13,·,·⟩, ⟨15,31,32⟩), every product at the smallest size its two sides need —
executed as explicit factor matrices (9 ℤ, 13 with ±1/2 or ±1/3). Not new
ranks; explicit witnesses where none was public. 170 multiplications below our
catalog at the time.

Relevance to this repo:
- **All 22 files verified exactly here** (`ImportContributedSchemes` gate,
  dry-run) but **not loaded**: they are dim-16+ compositions of pieces the
  catalog already holds, and the catalog stores such schemes as lineage stubs
  (321 MB of matrices would duplicate what the stubs replay exactly).
- **Re-derived instead, and beaten on 13 of the 14 ⟨2,4,4⟩-outer shapes**
  (e.g. ⟨10,19,31⟩ 3492 vs the recipe's 3532, ⟨10,27,27⟩ 4276 vs 4322; ties on
  the rest) — the decisive input was registering two content-distinct
  ⟨2,4,4⟩=26 representatives (Perminov-ZT, AlphaTensor-Z) as `rootPool()`
  bases: their product supports tile the ⟨10,·,·⟩ blocks better than the HK
  file's. The 8 Strassen-outer shapes only needed Perminov's ⟨7,12,16⟩=876 /
  ⟨7,15,16⟩=1081 pieces (synced 2026-09) and a re-materialisation. 552
  multiplications below the previous catalog in total; tier: bound (B&B
  node-capped).
- Record with the full table, verification tiers (16 exact-symbolic, 6
  spot-check) and repro commands:
  [`references/contributions/issue8-adriano-2026-lille-recipes.md`](references/contributions/issue8-adriano-2026-lille-recipes.md);
  probe `docs.explore.ProbeIssue8Recipes`.

**Cited in**: `REFERENCES.md` (this entry, index row [89]),
`docs/STRATEGIES.md` (root-pool list), `research/DISCOVERIES_PENDING_ANALYSIS.md`
(2026-09-30 entry), the `TestSweepSpotsSota` / `TestRootPoolContents` guards.

---

## [90] <a name="90-witteveen-2026"></a>witteveen-2026

```bibtex
@misc{witteveen2026fmmschemes,
  author       = {Witteveen, Merlijn S.},
  title        = {New fast matrix multiplication schemes},
  howpublished = {Dataset, \url{https://github.com/MerlijnW70/fmm-schemes}},
  year         = {2026},
  doi          = {10.5281/zenodo.22943995},
  note         = {Releases 1.0 (2026-09-24), 1.1 (2026-09-27), 1.2 and 1.3 (2026-09-30). Licence: CC BY 4.0}
}
```

A dataset of explicit **ternary-integer (ZT)** schemes — every coefficient in
`{−1,0,1}`, hence valid over every ring — for formats with all dimensions ≤ 16,
in Perminov's JSON layout (`n`, `m`, `u`, `v`, `w`). Release 1.2 holds 26 schemes;
release 1.3 (same day, 13:41Z) replaces ten of them with lower ranks — see the
update block below. Per release 1.2's table (previous values = min of Perminov's
and FMM-Lille's tables at the release date):

| Claim | Shapes |
| --- | --- |
| **new best over every ring** | `⟨7,11,15⟩=772` (was 777, 1.2), `⟨11,13,15⟩=1364` (was 1371, 1.0), `⟨11,14,14⟩=1373` (was 1376, 1.0) |
| first ZT scheme at the best known rank | `⟨7,7,9⟩=315` |
| new ZT record, rank still above the best over ℚ | the other 22 — e.g. `⟨6,11,11⟩=492` (ℚ: 490), `⟨9,15,15⟩=1269` (ℚ: 1236), `⟨2,13,15⟩=304` |

Relevance to this repo:
- **All 26 loaded** (2026-09-30) as `schemes/known/section{maxDim}/…-witteveen_2026-*.json`
  through the contributed-scheme gate (`ImportContributedSchemes`: exact BigInteger
  proof, spot-check, mod-2 / mod-3 reductions, disk round-trip), re-encoded in the
  canonical format with the CC BY 4.0 credit in `discovery_note` / `notes`.
  `discovery: true` — for the 22 "ZT record" shapes that is a statement about the
  **ZT class only**: on 17 of them it is also the lowest ℤ rank we hold, on
  `⟨2,12,15⟩`, `⟨2,13,15⟩`, `⟨2,13,16⟩`, `⟨2,15,16⟩` (Hopcroft–Kerr formula schemes,
  [\[2\]](#2-hk71): 278 / 300 / 320 / 368 — our constructive HK71 program plus the
  FMM-Lille / Perminov files, all on disk since June 2026, i.e. not
  [\[88\]](#88-adriano-2026-hk-task9), which covers only the six g ≥ 6 shapes; PR #11
  thread, 2026-10-05 / 10-18) and `⟨11,15,16⟩` (Perminov, 1629; since 2026-11-02 the
  ternary 1629 of [\[92\]](#92-mizopl-we-star-2026)) a non-ternary integer scheme of
  lower rank exists.
- **Scheduled pull**: `docs.migrate.ImportWitteveenSchemes` lists the origin repo
  and imports any `(shape, rank, class)` the catalog lacks; it runs in
  `sync-reference-catalogs.yml` every 3 h. Automated imports are stamped
  `discovery: "TBD"` (the importer can see "beats this catalog", not "is a record").
- **Chronology of the mirrors** — why a dedicated channel exists. Release 1.0
  already carried the ⟨11,13,15⟩ / ⟨11,14,14⟩ records on 2026-09-24. FMM-Lille
  cites the dataset for those two formats; Perminov mirrored release 1.1 on
  2026-09-29 (20 files under `schemes/known/MerlijnW70_fmm_schemes/`, the five
  ⟨2,p,n⟩ ones under his own `schemes/results/ZT/`). Our sync job imported two of
  the latter — `⟨2,12,15⟩=280`, `⟨2,14,16⟩=348` — as "Perminov 2023" and nothing
  else: see `research/CI_SYNC_GAP_ANALYSIS_2026-09-30.md`. Both are re-attributed
  (`PerminovKnownAttribution.THIRD_PARTY_IN_RESULTS`).
- **Superseded release ranks** (not loaded; the dataset itself replaced them):
  1.0 — `⟨8,11,16⟩=909`, `⟨9,14,16⟩=1269`, `⟨11,15,16⟩=1647`, `⟨13,14,16⟩=1811`;
  1.1 — `⟨7,9,14⟩=599`, `⟨13,14,16⟩=1806`. `⟨2,14,16⟩=348` (1.0–1.1, withdrawn in
  1.2; Hopcroft–Kerr gives 344) is held because the Perminov mirror brought it in.

> **Update 2026-10-11 — release 1.3 (2026-09-30 13:41Z).** Ten formats dropped
> further, all now the best known over every ring: `⟨7,7,9⟩=314` (was 315 — the
> first improvement of that format), `⟨6,11,13⟩=572` (574), `⟨8,10,13⟩=684` (686),
> `⟨8,10,14⟩=724` (726), `⟨7,11,15⟩=769` (777), `⟨9,11,13⟩=833` (835),
> `⟨10,13,14⟩=1150` (1152), `⟨11,13,15⟩=1362` (1371), `⟨11,14,14⟩=1367` (1376),
> `⟨13,13,15⟩=1591` (1605). Pulled by the scheduled `ImportWitteveenSchemes`
> (exact gate, `discovery: "TBD"` as for every automated import — the dataset's
> own "previous best" column supports `true` for all ten; stamped at the next
> audit). The release-1.2 files stay as the previous ranks.

**Cited in**: `REFERENCES.md` (this entry, index row [90]),
`references/contributions/witteveen-2026.meta.json`, `ImportWitteveenSchemes`,
`PerminovKnownAttribution`, `docs/catalog.js` (source → [90]), the
`TestSweepSpotsSota.retains_witteveen_2026_records` guard.

---

## [91] <a name="91-cloudroom-math-2026"></a>cloudroom-math-2026

```bibtex
@misc{cloudroom2026,
  author       = {{Cloudroom Math Campaign}},
  title        = {Cloudroom Math: new matrix multiplication algorithms found by {AI} agents},
  howpublished = {\url{https://github.com/matyasstoch/cloudroom-math}; GitHub issue solven-eu/matmulcatalog\#12},
  year         = {2026},
  note         = {Release 2026-10-08. Licence: Apache-2.0. Explicit schemes found by an autonomous multi-agent campaign of Claude Opus 5.5 agents orchestrated in Cloudroom}
}
```

A dataset of explicit schemes (Perminov JSON layout) with per-result manuscripts
and an exact verifier; the "previous best" it cites for each format is the
minimum of FMM-Lille, Perminov and this catalog ("Lacelle"). Three result
families matter here:

- **`⟨4,6,15⟩=261`** (was 263) — *hidden grids* in serendipitous products: inside a
  bud class the two free factors are re-based exactly over ℚ, and when the spans
  of two classes intersect in dimension ≥ 2 the re-basing exposes a
  two-dimensional grid. Perminov's `⟨2,3,15⟩:75` has two hidden 2×3 grids; its
  product with `⟨2,2,1⟩` needs 261. This is the combined bud of
  `SerendipitousBudProduct.GridBud` taken one step further (ours requires the
  grid to be visible in the given basis — a follow-up).
- **`⟨9,11,11⟩=710`** (was 711) — a mod-3 flip-graph walk on Perminov's rational
  711 (denominators 4 and 8 reduce mod 3) and a core-restricted Hensel lift of
  the 48 changed terms.
- **25 upper bounds in the 17–32 band** (gains 1–12, 111 in total) from a sweep
  of every known base against every second factor with the best block ranks
  over ℚ and hidden grids — e.g. `⟨6,10,24⟩=900`, `⟨4,9,22⟩=548`, `⟨6,9,22⟩=737`,
  `⟨4,12,30⟩=954`. Four of them (`⟨6,14,20⟩=1073`, `⟨6,14,24⟩=1232`,
  `⟨8,13,28⟩=1796`, `⟨6,10,32⟩=1231`) were reached independently here on
  2026-10-01/02 by the combined-bud pass (PR #11).

Relevance to this repo: **all 27 loaded** (2026-10-11) as
`schemes/known/section{maxDim}/…-cloudroom_2026-*.json` through the
contributed-scheme gate (`ImportContributedSchemes --meta=references/contributions/cloudroom-math-2026.meta.json`);
**`discovery: true`** for all 27 after the audit of 2026-10-12 — each rank was
below every published rank at the release date (the issue's table and the
dataset's `verification/baselines.md`), 20 of them reached independently here
by the combined-bud passes of 2026-10-01/02 (PR #11, then unmerged). Record
with the full table, field verdicts and repro commands:
[`references/contributions/issue12-cloudroom-math-2026.md`](references/contributions/issue12-cloudroom-math-2026.md)
(GitHub issue [#12](https://github.com/solven-eu/matmulcatalog/issues/12),
opened 2026-10-09 by the dataset's author).
Perminov mirrors two of them (`schemes/known/cloudroom-math/`, mapped in
`PerminovKnownAttribution`). A scheduled pull from the origin repo, like
`ImportWitteveenSchemes`, is a follow-up; so is the hidden-grid re-basing in
the serendipitous engine.

**Cited in**: `REFERENCES.md` (this entry, index row [91]),
`references/contributions/cloudroom-math-2026.meta.json`,
`references/contributions/issue12-cloudroom-math-2026.md`,
`PerminovKnownAttribution`, `docs/catalog.js` (source → [91]), the
`TestSweepSpotsSota.retains_issue12_cloudroom_records` guard.

---

## [92] <a name="92-mizopl-we-star-2026"></a>mizopl-we-star-2026

```bibtex
@misc{mizopl2026,
  author       = {mizopl},
  title        = {we*star: fast matrix multiplication --- ternary-integer rank schemes and addition-reduced straight-line programs},
  howpublished = {Rl{https://github.com/mizopl/we-star/tree/main/solutions/fast-matrix-multiplication}; GitHub issue solven-eu/matmulcatalog#20},
  year         = {2026},
  note         = {Licence: MIT. Machine-verified by the author's agentic pipeline (Gemini-CLSS / PROOFER); status.json in Perminov's layout}
}
```

Two datasets under `solutions/fast-matrix-multiplication/`, both in Perminov's JSON
layouts and indexed by a Perminov-format `status.json`:

- **`zt_rank_schemes/`** — eleven explicit schemes: ten ternary-integer (`ZT`, every
  coefficient in {−1,0,1}) ranks below the best ternary scheme the catalog held for their
  shape (five of them tying the best integer rank) — ⟨3,5,6⟩=68, ⟨6,12,14⟩=654,
  ⟨9,10,13⟩=763, ⟨9,10,16⟩=920, ⟨9,12,14⟩=954, ⟨10,15,15⟩=1389, ⟨10,15,16⟩=1484,
  ⟨11,15,16⟩=1629, ⟨12,15,15⟩=1640, ⟨14,15,15⟩=1894 — plus a ⟨12,13,16⟩ pair (ZT 1546,
  Z 1541 with coefficients in {−2,…,2}) that Perminov's own ZT 1518 (`results/ZT`,
  2026-10-28) already surpasses. Obtained by higher-order sub-block seam conjugation and
  unimodular GL_g(ℤ) basis reduction over serendipitous tensor products. Perminov merged
  four of them (⟨9,12,14⟩, ⟨10,15,15⟩, ⟨12,15,15⟩, ⟨14,15,15⟩) under
  `schemes/known/mizopl/` on 2026-10-19 (commit b4f756b); his `status.json` credits nine.
- **`slp_addition_reduced/`** — 48 addition-reduced straight-line programs over ternary
  schemes (`{shape}_m{rank}_cr{reduced}_cn{naive}_ZT_reduced.json`, Perminov's `_reduced`
  layout: `u_fresh`/`v_fresh`/`w_fresh`), produced by a C++17 primal–dual Tellegen (Wᵀ) +
  CL1 signed-cancellation reducer (`clss_cl1_tellegen_reducer.cpp`). E.g. ⟨3,3,7⟩=49:
  404 flat → 167 scheduled; ⟨5,7,7⟩=176: 2535 → 680. The ⟨3,5,6⟩=68 scheme exists only
  in this directory (absent from the `status.json`).

Channel: `UpstreamSchemeRepos.MIZOPL` → `ImportUpstreamSchemeRepos` (3-hourly sync).
Rank schemes go through the contributed-scheme gate; a program is read with
`SlpJson.fromFreshVars`, replayed against the gated matrices (refused if it does not
reconstruct them), and attached to the scheme we hold with identical matrices — or to the
newly written file — as `min_additions` + `slp` (tier `bound`, `slp.source` =
"mizopl 2026"). The Z / ZT axes of the weekly upstream scan (`ScanUpstreamSources`) read
the repository's `status.json` directly. Attribution key: `mizopl 2026`;
`PerminovKnownAttribution` maps the mirror to it (`SKIP_FRESH_IMPORT`).

## [93] <a name="93-sidebottom-2026-mat-mul"></a>sidebottom-2026-mat-mul

```bibtex
@misc{sidebottom2026matmul,
  author       = {Sidebottom, Greg},
  title        = {mat\_mul: matrix multiplication schemes --- rank and operation-count records and near records, in {PLinOpt} format, with {Lean} 4 proofs},
  howpublished = {\url{https://github.com/gsidebottom/mat_mul}},
  year         = {2026},
  note         = {Licence: Apache-2.0. Repository state read 2026-11-24 (last push 2026-11-22)}
}
```

Explicit non-commutative schemes over ℚ (some over ℤ, some over ℤ[1/2]), each checked
exactly by the author's `kronexact` (every Brent equation in exact integer arithmetic).
Three groups, 1030 scheme files on 2026-11-24:

- **`schemes/`** — 22 schemes with every dimension ≤ 16, each with PLinOpt straight-line
  programs for its three linear maps; three have Lean 4 proofs. Rank records of
  2026-11-10/20 for ⟨4,11,13⟩, ⟨4,11,14⟩ (integer coefficients), ⟨4,11,16⟩, ⟨4,13,14⟩,
  ⟨8,11,13⟩, ⟨9,11,11⟩, ⟨9,11,15⟩, ⟨9,11,16⟩, ⟨11,13,16⟩, ⟨13,13,14⟩, ⟨13,13,15⟩,
  ⟨13,14,14⟩, ⟨13,14,15⟩, ⟨13,15,15⟩, ⟨14,14,15⟩, ⟨14,15,15⟩, ⟨15,16,16⟩ — FMM-Lille and
  Perminov took up ⟨13,14,14⟩, ⟨13,15,15⟩, ⟨14,14,15⟩, ⟨14,15,15⟩ and ⟨15,16,16⟩ on
  2026-11-15/16. Also operation-count records at a fixed rank (⟨3,3,3⟩:23 with 55
  additions; ⟨4,4,4⟩:48 with 201 operations where 2 is invertible; ⟨4,4,4⟩:47 over F₂
  with 166 XORs) — **the PLinOpt programs are not imported** (no PLinOpt reader here yet).
- **`large/`** — 98 files: deletions of rows / columns / inner indices from the KGP LITA
  squares 17³–32³ [82], each deletion followed by LITA's 2-reduction (the squares and the
  reduction are theirs; the choice of deletions is Sidebottom's). Includes ⟨15,16,16⟩=2193.
- **`products/`** — 910 files: shared-factor products and deletions from them.

Channel: `UpstreamSchemeRepos.SIDEBOTTOM` → `ImportUpstreamSchemeRepos` (3-hourly sync),
gzipped; `schemes/` is in Perminov's dense layout, `large/` and `products/` in a
rank-row sparse layout (`w` has one row per product — not Perminov's `_reduced`
layout) read by `io.RankRowSchemeJson`; the importer dispatches on the file's structure. **Explicit import is capped at max dimension 16** (the 22 we did not already hold were
gated exactly on import); the 1007 larger ones are rational schemes of rank 2000–12000
(390 MB gzipped) and are *listed* in `references/catalogs/upstream-repo-ranks.json`,
which the upstream scan reads as a source — a rank named by a filename, not verified
here. Attribution key: `Sidebottom 2026`; Perminov mirrors four schemes under
`schemes/known/gsidebottom/` (`PerminovKnownAttribution` → `SKIP_FRESH_IMPORT`).

## [94] <a name="94-he-2026-oblique-projection"></a>he-2026-oblique-projection

```bibtex
@misc{he2026oblique,
  author       = {He, Haotian},
  title        = {Oblique hyperplane projection deletion for fast matrix multiplication},
  howpublished = {\url{https://github.com/heht24-cyber/fmm-oblique-records} (release v1.0); announced as issue 18 of dronperminov/FastMatrixMultiplication, 2026-11-24},
  year         = {2026},
  note         = {Licence: MIT. Developed with AI assistance (author's statement); every scheme certified exactly over Q by the repository's CRT verifier}
}
```

58 explicit non-commutative schemes over ℚ (14 of them over ℤ[1/2]): 10 with every
dimension ≤ 16 (`schemes_classic_le16/`) and 48 with max dimension 17–30
(`schemes_large/`). **Method** — a generalisation of coordinate deletion: for an exact
scheme and vectors α, β with αᵀβ ≠ 0, replacing one index space by the hyperplane
α^⊥ along β gives an exact scheme of the format with that dimension reduced by one,
and kills every product whose transformed factor falls in span(α) or span(β); followed
by a pivot-exchange 2-reduction. Parents are the KGP LITA squares [82] and schemes of
Perminov and Sidebottom [93]. (Our `SubstitutionProjection` — FMM's `ProjOfAlongMode` —
is the coordinate case α = β = e_k.)

The ten ≤ 16 ranks, all below FMM-Lille / Perminov / Sidebottom on 2026-11-24 by the
author's table: ⟨9,11,11⟩=702, ⟨9,11,15⟩=949, ⟨11,11,16⟩=1224 (ℤ[1/2]); ⟨12,13,13⟩=1270,
⟨13,14,15⟩=1644, ⟨14,14,15⟩=1709, ⟨14,15,15⟩=1836, ⟨14,16,16⟩=2110, ⟨15,15,16⟩=2105,
⟨15,16,16⟩=2173.

Channel: `UpstreamSchemeRepos.HE_OBLIQUE` → `ImportUpstreamSchemeRepos`, same reader
and the same cap as [93]: the ten ≤ 16 schemes are imported (gated exactly), the 48
larger ones are listed in `references/catalogs/upstream-repo-ranks.json`. Attribution
key: `He 2026`.

## [95] <a name="95-canli-2026-quantavane"></a>canli-2026-quantavane

```bibtex
@misc{canli2026quantavane,
  author       = {Canli, Arhan},
  title        = {Quantavane {FMM} records: matrix multiplication schemes of rank 640 for 9x10x11 and 708 for 9x11x11 over the rationals},
  howpublished = {\url{https://github.com/arhancanli/quantavane-fmm-records}},
  year         = {2026},
  note         = {Licence unclear for the schemes: the README says CC BY 4.0 for "the schemes, the walk results and the text" and CITATION.cff says CC-BY-4.0, but the LICENSE file names only graphs/, records.json and README.md (CC BY 4.0) and code/, checkers/ (MIT, LICENSE-CODE); GitHub reports NOASSERTION. Schemes as Maple tensors (.mpl.bz2), with search code and exact checkers}
}
```

ℚ⟨9,10,11⟩=640 and ℚ⟨9,11,11⟩=708 (flip-graph walks mod 3 lifted to ℚ, per the
repository's walk files), with the
intermediate schemes of the walks (641, 642, 643; 709). FMM-Lille lists both
(708 since 2026-11-15); ⟨9,11,11⟩ has since gone to 705 [93] and 702 [94].

Channel (since 2026-12): `UpstreamSchemeRepos.CANLI` reads the origin's Maple tensors
(`schemes/<shape>/<shape>_<rank>[_second]_tensor.mpl.bz2`, FMM-Lille's layout, bunzip2 +
`MapleTensorParser`) and **pins** them (`explicitMaxDim` 0, `ImportUpstreamSchemeRepos
--pin-large`): because the LICENSE file does not name the schemes, no coefficient is copied;
each scheme is a stub on an `Upstream(repo=arhancanli/quantavane-fmm-records,…)` atom,
mirrored by `solven-eu/quantavane-fmm-records`. All seven files are exact (verified
2026-12-20), among them a second, distinct ⟨9,10,11⟩=640. Before, the entry read Perminov's
JSON mirror `schemes/known/arhancanli/` (the two records only; same content as the origin's
record files). Attribution key: `Canli 2026`.

## [96] <a name="96-stapleton-2026-addition-reduced"></a>stapleton-2026-addition-reduced

```bibtex
@misc{stapleton2026additions,
  author       = {Stapleton, Joshua},
  title        = {Addition-reduced ternary matrix multiplication schemes},
  howpublished = {Published in dronperminov/FastMatrixMultiplication, schemes/known/stapleton/additions\_reduced\_ZT (commit of 2026-11-12)},
  year         = {2026},
  note         = {No origin repository carries these files [?]; the author's related work is github.com/Joshua-Stapleton/fmm-helper-exchange}
}
```

80 ternary-integer (`ZT`) schemes for small rectangular formats (⟨2,4,7⟩ … ⟨8,8,8⟩),
each with an addition-reduced straight-line program in Perminov's `_reduced` layout
(`{shape}_m{rank}_cr{reduced}_cn{naive}_ZT_reduced.json`). The contribution is the
**addition count** (an upper bound, tier `bound`), not the rank: the ranks tie or sit
above the catalog's.

Channel: `UpstreamSchemeRepos.STAPLETON` (the SLP channel of [92]): each program is
replayed against its matrices on import and stored as `min_additions` + `slp`.
Attribution key: `Stapleton 2026` (distinct from `Stapleton 2025 (a=60)`, the
⟨3,3,3⟩ 60-addition scheme).

## [97] <a name="97-shukla-2026-fmm-decompositions"></a>shukla-2026-fmm-decompositions

```bibtex
@misc{shukla2026decompositions,
  author       = {Shukla, Chandan},
  title        = {Verified bilinear decompositions for three small matrix formats},
  howpublished = {\url{https://github.com/chandanshukla1989/fmm_decompositions}},
  year         = {2026},
  note         = {No licence file; the README offers the coefficient data for free reuse with attribution. Cited by FMM-Lille as Shukla:2026aa}
}
```

Three explicit **integer** non-commutative schemes (coefficients bounded by 2, so valid
over every ring): ℤ⟨14,18,19⟩=2829, ℤ⟨10,19,24⟩=2723 and ℤ⟨10,13,36⟩=2786, each
verified by the author on the full tensor identity. Upper bounds, by the author's own
statement — products in which the outer terms sharing a common `w`-vector are merged
into one larger inner product (the serendipitous mechanism): 2829 = 123 + 11·150 + 4·264
over ⟨4,6,7⟩, ⟨5,6,7⟩, ⟨6,7,9⟩; 2723 = 63 + 144 + 10·170 + 4·204 over ⟨2,5,8⟩,
⟨5,5,8⟩, ⟨5,6,8⟩, ⟨5,7,8⟩. **The component schemes of the first two are Perminov's,
taken from this catalog** (pinned commit [`71920f6b`](https://github.com/solven-eu/matmulcatalog-archive/commit/71920f6b), resolvable in the archive since the 2026-12-12 history rewrite), as the README records. FMM-Lille
lists 2829 and 2723 (61 and 31 below its previous entries).

Channel: `UpstreamSchemeRepos.SHUKLA` → `ImportUpstreamSchemeRepos`
(`io.RankRowSchemeJson`, keys `dimensions` / `rank`). ⟨10,13,36⟩ is past the importer's
default `--max-dim=32`; the `14x19x18` file is the ⟨14,18,19⟩ scheme in another
orientation and is not imported twice. Attribution key: `Shukla 2026`.

## Historical contributors cited in DIS09 (no separate dedicated entry yet)

The entries below are referenced by [10] (DIS09) and surface as
attribution in `docs/cited-bounds.json` rows. They aren't yet
expanded into full numbered entries above — pull requests welcome to
add them as canonical `[N]` entries with full BibTeX.

### [22] waksman70

```bibtex
@article{waksman70,
  author  = {Waksman, A.},
  title   = {On Winograd's Algorithm for Inner Products},
  journal = {IEEE Transactions on Computers},
  volume  = {C-19},
  pages   = {360--361},
  year    = {1970},
  doi     = {10.1109/T-C.1970.222926}
}
```

**Commutative** algorithm family for matmul: rank
`(b · (ac + a + c − 1)) / 2` for `⟨a, b, c⟩` (per DIS09 Table 2). Used
in DIS09's Table 4 commutative-case rankings for `⟨n,n,n⟩`,
`n ∈ {4..10}`. Not useful for recursive matmul (commutative-only),
but a baseline for scalar-only matmul. No factor matrices imported.

### [23] makarov87

*Makarov 1987 — non-commutative `⟨5,5,5⟩=100`.*

```bibtex
@article{makarov87,
  author  = {Makarov, O. M.},
  title   = {A non-commutative algorithm for multiplying ($5\times5$) matrices using one hundred multiplications},
  journal = {USSR Computational Mathematics and Mathematical Physics},
  volume  = {27},
  year    = {1987},
  note    = {Russian original: Zh. Vychisl. Mat. i Mat. Fiz. 27 (1987). Volume/issue/pages [?] — needs cross-check against mathnet.ru.}
}
```

Source for the **non-commutative `⟨5,5,5⟩ = 100`** algorithm cited in
DIS09 Table 3 (labelled "Makarov"). No factor matrices imported.

> **Correction (2026-06)**: earlier revisions of this entry dated the
> scheme `Makarov 1970` with a linear-equations title — that was wrong.
> The non-commutative `⟨5,5,5⟩=100` result is Makarov's **1987** paper;
> there is no relevant 1970 Makarov matmul article. (The entry keeps the
> number [23] for link stability even though it is now out of strict
> chronological order.)
>
> **Disambiguation**: Two distinct Makarov papers appear in this
> bibliography:
> - **Makarov 1987** ([this entry], ⟨5,5,5⟩=100 non-commutative)
> - **Makarov 1986** ([\[29\]](#29-makarov86), ⟨3,3,3⟩=22 commutative)
>
> Both are by O. M. Makarov but address different formats and modes.
> DIS09's labels `Makarov` and `Makarov333` refer to these two papers
> respectively.

### [29] makarov86

*Makarov 1986 — `⟨3,3,3⟩=22`, commutative.*

```bibtex
@article{makarov86,
  author  = {Makarov, O. M.},
  title   = {An algorithm for multiplication of $3 \times 3$ matrices},
  journal = {Zh. Vychisl. Mat. i Mat. Fiz.},
  volume  = {26},
  number  = {2},
  pages   = {293--294, 320},
  year    = {1986}
}
```

Source for the **commutative `⟨3,3,3⟩ = 22`** algorithm cited in DIS09
Table 4 (labelled "Makarov333"). This was the best published
commutative rank for ⟨3,3,3⟩ until [Rosowski 2019/2020](#28-rosowski19)
improved it to 21. The 22-mult result is notable as the first published
rank STRICTLY BELOW Laderman's non-commutative 23 — but only valid for
scalar matmul, not recursive.

🔒 **External PayWall (English translation):** [sciencedirect.com/science/article/abs/pii/004155538690203X](https://www.sciencedirect.com/science/article/abs/pii/004155538690203X)
(USSR Computational Mathematics and Mathematical Physics, 26(2):293–294, 1986).
DOI: [10.1016/0041-5553(86)90203-X](https://doi.org/10.1016/0041-5553(86)90203-X).
🔗 **External Portal (Russian, mathnet.ru):** [mathnet.ru/php/archive.phtml?wshow=paper&jrnid=zvmmf&paperid=4056&option_lang=eng](https://www.mathnet.ru/php/archive.phtml?wshow=paper&jrnid=zvmmf&paperid=4056&option_lang=eng)
(English-language portal entry for the Russian paper, with bibliographic
metadata + access links).
🔗 **External PDF (Russian original):** [mathnet.ru/links/00395e3617837f6ba51655ed9fbc8f2f/zvmmf4056.pdf](https://www.mathnet.ru/links/00395e3617837f6ba51655ed9fbc8f2f/zvmmf4056.pdf)
(*Zh. Vychisl. Mat. i Mat. Fiz.* 26(2):293–294 + 320).
📄 **Local PDF:** [`references/papers/makarov_1986_RU_zvmmf4056.pdf`](references/papers/makarov_1986_RU_zvmmf4056.pdf).
**Factor matrices materialised:**
[`section3/makarov-1986_3x3x3_r22_a105_commutative.json`](src/main/resources/catalog/schemes/section3/makarov-1986_3x3x3_r22_a105_commutative.json)
(rank 22, 105 additions). Constructor:
`eu.solven.matmul.papers.makarov1986.Makarov22` /
`eu.solven.matmul.research.MaterializeMakarov1986`.

**Errata in secondary transcriptions:** Islam 2009 MSc thesis §3.3.1
transcribes Makarov's algorithm with a **single-index typo in γ_18**:
the second factor reads `b_{3,2}` where the Russian original (M₁₈ in
the image of `zvmmf4056`) gives `k_6 = b_{2,3}`. This typo causes 4
of 9 output combinations to fail by residual ≈ 4.9 if blindly
transcribed. Cross-checking against the Russian original (linked
above) was required to locate the error. The fix is documented in
`Makarov22.java`'s comment for γ_18.

### [24] probert-fischer-80

```bibtex
@techreport{probert-fischer-80,
  author      = {Probert, R. L. and Fischer, P. C.},
  title       = {Some uses of computers in the development of efficient algorithms for matrix multiplication},
  institution = {University of Waterloo (CS-80-43)},
  year        = {1980}
}
```

Computer-aided synthesis of best-known matmul algorithms for square
sizes up to `⟨40,40,40⟩`. DIS09 Table 3 uses Probert-Fischer 1980 as
its non-commutative baseline. Many of their bounds were beaten by
DIS09 and subsequently by AlphaTensor / AlphaEvolve.
**Local PDF**: [`references/papers/probert_fischer_1980_cs8043.pdf`](references/papers/probert_fischer_1980_cs8043.pdf)
— 43-page scanned tech report from UWaterloo (no OCR; viewable but
text not searchable).

### [25] smith-2002

Computer-aided exploration of small matmul algorithms (cubic and
non-cubic, up to `⟨28,28,28⟩`). DIS09 Table 3 cites Smith 2002 as a
second non-commutative baseline. Title: *"Fast matrix multiplication
formulae — report of the prospectors"*, Warren D. Smith, 2002 (tech
report). **PDF held by the user, NOT committed (copyright).**

**§9 = our composition operators.** Smith §9.1 "How to combine
constructions" enumerates exactly the operators this repo implements:
*hexality* `Rk⟨a,b,c⟩=Rk⟨b,c,a⟩` (our S₃ symmetry / shape
canonicalisation), *additive combination*
`Rk⟨a,b,c+k⟩ ≤ Rk⟨a,b,c⟩+Rk⟨a,b,k⟩` (axis concatenation), *zero padding*
`Rk⟨a,b,c⟩ ≤ Rk⟨a,b,c+1⟩` (peeling), and *multiplicative/recursive*
`Rk⟨aA,bB,cC⟩ ≤ Rk⟨a,b,c⟩·Rk⟨A,B,C⟩` (Kronecker). §9.3 adds
*"serendipitous equalities"* — eq. (69)
`Rk⟨3a,3b,3c⟩ ≤ 19·Rk⟨a,b,c⟩ + 2·Rk⟨2a,b,c⟩` from the
Johnson–McLoughlin `⟨3,3,3⟩=23` scheme (→ `⟨9,9,9⟩≤527`) — our **buds**
(`SerendipitousBudProduct`, Perminov Def 2.12 generalises it).

### [28] rosowski19

*Rosowski 2019/2020 — commutative bounds.*

```bibtex
@misc{rosowski19,
  author       = {Rosowski, Andreas},
  title        = {Fast Commutative Matrix Algorithm},
  howpublished = {arXiv:1904.07683 (v2: 2020)},
  year         = {2020}
}
```

**Commutative** `R_c(⟨3,3,3⟩) ≤ 21` — strictly improves Makarov's 22
and beats every other commutative cubic result published before. Also
gives closed-form generic formulas for `⟨l, n, m⟩` over a commutative
ring:

- **n odd, m odd**: `R_c(⟨l,n,m⟩) ≤ n(lm + l + m − 1) / 2`
- **n odd, m even**: `R_c(⟨l,n,m⟩) ≤ (n(lm + l + m − 1) + l − 1) / 2`
- For even n: Rosowski gives a divisions-free variant.

These formulas reduce Waksman/Islam (used in DIS09 Table 4) by `lm` in
both odd and even cases — material savings for `n ≥ 3`. The paper also
introduces "approximate non-bilinear algorithms" — non-bilinear
recursive schemes that beat bilinear for small `n < 20`. Notable
example: `⟨5,5,5⟩` approximate non-bilinear with **89 multiplications**.

These results are **commutative-only** (don't lift to recursive matmul
over non-commutative entries). They're reflected in
`docs/cited-bounds.json` and surfaced in Pages with the `cmt` tag.

**Local PDF**: [`references/papers/rosowski_2019_commutative_matmul_arxiv1904.07683.pdf`](references/papers/rosowski_2019_commutative_matmul_arxiv1904.07683.pdf).
**Algorithms extracted** to
[`references/rosowski-algorithms.md`](references/rosowski-algorithms.md):
Algorithm 1 (⟨n,3,3⟩ in 6n+3) and Corollary 1 (⟨3,3,3⟩ in 21
multiplications), with full product list. These are NON-BILINEAR
(products mix A and B entries in both factors) and so don't round-trip
through standard `SchemeIO` — see the markdown for why and what a
future non-bilinear scheme format would look like.
Cited in: [RANK_KNOWLEDGE.md](paper/theory/RANK_KNOWLEDGE.md) §1.2.

### [27] mss25

*Mårtensson–Stankovski Wagner–Stapleton 2025.*

```bibtex
@misc{mss25,
  author       = {M{\aa}rtensson, Erik and {Stankovski Wagner}, Paul and Stapleton, Joshua},
  title        = {A Rank 23 Algorithm for Multiplying 3 × 3 Matrices with an Arithmetic Complexity of 59},
  howpublished = {arXiv preprint arXiv:2601.05272},
  year         = {2025},
  note         = {Submitted Dec 18, 2025; technical companion to be published.}
}
```

`⟨3,3,3⟩` with **rank 23 + 59 additions**, **without basis change** —
current best addition-count for rank-23 `⟨3,3,3⟩` algorithms in the
no-basis-change setting. Combines methods of Mårtensson-Stankovski
Wagner (62 adds) and Stapleton (60 adds). Note that Karstadt-Schwartz
achieve 61 adds with basis change, and earlier Schwart et al. went
lower with basis change too — the no-basis-change line is the practical
constraint here. Joins the lineage of recent addition-count records
([add58], [add60]) tracked in
[RANK_KNOWLEDGE.md](paper/theory/RANK_KNOWLEDGE.md) §6.
**Local PDF**: [`references/papers/martensson_stankovski_stapleton_2025_3x3x3_r23_a59_arxiv2601.05272.pdf`](references/papers/martensson_stankovski_stapleton_2025_3x3x3_r23_a59_arxiv2601.05272.pdf).
Cited in: [RANK_KNOWLEDGE.md](paper/theory/RANK_KNOWLEDGE.md) §6.

### [26] mezzarobba-2007

```bibtex
@mastersthesis{mezzarobba07,
  author = {Mezzarobba, Marc},
  title  = {G\'en\'eration automatique de proc\'edures num\'eriques
            pour les fonctions D-finies},
  school = {Master parisien de recherche en informatique (MPRI)},
  year   = {2007},
  note   = {Available at \url{https://marc.mezzarobba.net/m2/Mezzarobba_MScThesisMPRI2007-1.2.pdf}}
}
```

MPRI master's thesis. Although the topic is automatic generation
of numerical procedures for D-finite (holonomic) functions, an
appendix tabulates **commutative** small-matmul ranks for square
sizes up to `⟨28,28,28⟩`, which is the table DIS09 §4 (Table 4)
cites as its commutative baseline.
**Fig. 3** (Waksman ⟨3,3,3⟩) gives the explicit `r=23`
commutative formula via the `(a+b)(c+d) - (a-b)(c-d) = 2(ac+bd)`
identity (requires `1/2 ∈ K`, so the field must be of
characteristic ≠ 2).
**Caveat**: the 2007 table apparently did NOT include Makarov
1986's commutative `⟨3,3,3⟩=22` (it lists 23 instead), so DIS09
Table 4 marks the `22` cell as "new" — but the actual discovery
is Makarov 1986, not DIS09. (See attribution logic in
`GenerateCitedBounds.attributionLabel`.)
**Local PDF**: [`references/papers/mezzarobba_2007_mthesis_dfinite.pdf`](references/papers/mezzarobba_2007_mthesis_dfinite.pdf).
Cited in: `docs/cited-bounds.json` (Waksman ⟨3,3,3⟩=23 cmt),
[SMALL_MATMUL_CATALOG.md](paper/theory/SMALL_MATMUL_CATALOG.md).

---


## [98] <a name="98-zortex-2026-certificates"></a>zortex-2026-certificates

```bibtex
@misc{zortex2026certificates,
  author       = {{ZortexHQ} and Tsang, KwunHei},
  title        = {Matrix multiplication with certificates},
  howpublished = {\url{https://github.com/ZortexHQ/fast-matrix-multiplication-certificates}},
  year         = {2026},
  note         = {No licence file. Submitted to this catalog as issue \#31}
}
```

499 explicit non-commutative schemes (438 primary records, 61 ternary variants) for
formats up to 32, in classes ZT (209 files), Z (232) and Q (58), each published with its
decompressed SHA-256 and an exact-residual checker. **Construction**: uneven block
substitution of known schemes into an outer scheme, e.g. ℤ⟨16,18,19⟩=3144 over a
⟨4,3,6⟩:54 outer scheme with axis partitions (4,4,4,4)×(6,6,6)×(4,3,3,3,3,3) — the uneven
block recombination this catalog's engine implements, over outer bases its default pool
does not offer. The full composition history is not published. `discovery: "TBD"`.

Channel: `UpstreamSchemeRepos.ZORTEX` → `ImportUpstreamSchemeRepos --pin-large`. Because
the repository has no licence, `explicitMaxDim = 0`: no file is copied here, each one is a
stub on a pinned `Upstream(...)` atom, mirrored by a `pin-*` tag on `solven-eu`'s fork.


## [99] <a name="99-orly-2026-explicit-schemes"></a>orly-2026-explicit-schemes

```bibtex
@misc{orly2026explicit,
  author       = {Orly, Aviv},
  title        = {matmul-explicit-schemes: explicit bilinear matrix multiplication schemes},
  howpublished = {\url{https://github.com/avivorly/matmul-explicit-schemes}},
  year         = {2026},
  note         = {CC BY 4.0. Announced to this catalog as issues \#48--\#58, \#64 and \#65}
}
```

**Author**: Aviv Orly, [Google Scholar](https://scholar.google.com/citations?user=yOUFwGAAAAAJ)
(link provided by the author).

Explicit non-commutative schemes in this catalog's own sparse JSON layout, published release
by release (r02 onwards) and indexed for wiring with a `matmulcatalog-index/1` file: 2 826 files (Z 183, Q 2 643) when
announced in #65, 3 536 on 2026-12-15, formats up to 32. Each release folder
carries a README (scope, fields, construction), an `INDEX.tsv` (fields per scheme) and a
`NOTICE` (sources of its parts). **Construction**: uneven block recombination, as this
catalog's engine does, over outer bases its default pool lacked (⟨3,4,6⟩:54 in 147 rows,
⟨2,5,6⟩:47, ⟨4,4,10⟩:115), followed by saving steps our engine does not run (products that
are structurally zero after a basis change, merging products that share a factor, products
vanishing on restriction) and Hopcroft–Kerr pair packing for ⟨2,m,n⟩. Analysis:
`research/DISCOVERIES_PENDING_ANALYSIS.md`, entry 2026-12-11. Being composed, these schemes carry no
first-discoverer claim (README, "Attribution of composed schemes").

Channel: `UpstreamSchemeRepos.AVIV` (index only) → `ImportUpstreamSchemeRepos`; files up to
dimension 16 are imported explicitly, larger ones are pinned (`--pin-large`). Releases r01–r10 live in a second repository,
[github.com/aviv-stack/matmul-explicit-schemes](https://github.com/aviv-stack/matmul-explicit-schemes)
(same licence, no JSON index): `UpstreamSchemeRepos.AVIV_STACK`, found through Perminov's
`schemes/known/aviv-stack` mirror.


## [100] <a name="100-kjhq-2026-flip-records"></a>kjhq-2026-flip-records

```bibtex
@misc{kjhq2026flip,
  author       = {kjhq},
  title        = {fmm-flip-records},
  howpublished = {\url{https://github.com/kjhq/fmm-flip-records}},
  year         = {2026},
  note         = {Apache-2.0. Submitted to this catalog as issue \#57}
}
```

25 explicit non-commutative schemes over Q, formats from ⟨9,9,19⟩ to ⟨26,28,28⟩, each 1 to 10
products below the best rank its author found (this catalog, its cited bounds, Sidebottom,
Perminov, He, Zortex, Aviv Orly and others, as of issue #57). **Construction**: each starts
from a Sidebottom scheme ([93], `gsidebottom/mat_mul` at `a39a5b6`), and a flip graph walk in
exact rational arithmetic removed a few products. So the rank is new, the construction is a
local improvement of Sidebottom's. Two formats have a side of 32 (⟨10,19,32⟩, ⟨13,14,32⟩),
outside the catalog's main range; they are kept. `discovery: "TBD"`: the walks are a search, so
these explicit schemes follow the usual discovery rule.

Channel: `UpstreamSchemeRepos.KJHQ` → `ImportUpstreamSchemeRepos --pin-large`. Every format is
above 16, so every file is a pinned stub, mirrored on `solven-eu`'s fork.


## [101] <a name="101-avecvu-2026-integer"></a>avecvu-2026-integer

```bibtex
@misc{avecvu2026integer,
  author       = {{vu-h-le}},
  title        = {matmul-integer-schemes},
  howpublished = {\url{https://github.com/avecvu/matmul-integer-schemes}},
  year         = {2026},
  note         = {MIT. Announced in Perminov's FastMatrixMultiplication issue \#29}
}
```

An integer (ℤ) scheme for ⟨4,11,16⟩ with 477 products, against 480 for Z and ZT in Perminov's table
when announced (2026-12-09), with a lifting script and a checker. Not a record in this catalog:
Aviv Orly's integer ⟨4,11,16⟩=474 [99] is lower. Registered for coverage. `discovery: "TBD"`.
Channel: `UpstreamSchemeRepos.AVECVU`.

## [102] <a name="102-minimumnz-2026"></a>minimumnz-2026

```bibtex
@misc{minimumnz2026,
  author       = {{minimumnz}},
  title        = {Addition-reduced ternary schemes},
  howpublished = {\url{https://github.com/dronperminov/FastMatrixMultiplication/tree/master/schemes/known/minimumnz}},
  year         = {2026},
  note         = {Contributed to Perminov's FastMatrixMultiplication (PR \#21); read from his mirror}
}
```

3 ternary programs at known ranks with fewer additions (an upper bound on the additive cost, not a
minimum). Contributed to Perminov's repository through pull requests or gists, with no origin repository;
read from his `schemes/known/minimumnz` mirror like Stapleton's [96]. Channel: `UpstreamSchemeRepos.MINIMUMNZ`.

## [103] <a name="103-mizar107-2026"></a>mizar107-2026

```bibtex
@misc{mizar1072026,
  author       = {{Mizar-107}},
  title        = {Addition-reduced ternary schemes},
  howpublished = {\url{https://github.com/dronperminov/FastMatrixMultiplication/tree/master/schemes/known/mizar-107}},
  year         = {2026},
  note         = {Contributed to Perminov's FastMatrixMultiplication (PR \#22); read from his mirror}
}
```

5 ternary programs at known ranks with fewer additions (an upper bound on the additive cost, not a
minimum). Contributed to Perminov's repository through pull requests or gists, with no origin repository;
read from his `schemes/known/mizar-107` mirror like Stapleton's [96]. Channel: `UpstreamSchemeRepos.MIZAR107`.

## [104] <a name="104-viftode4-2026"></a>viftode4-2026

```bibtex
@misc{viftode42026,
  author       = {{viftode4}},
  title        = {Addition-reduced ternary schemes},
  howpublished = {\url{https://github.com/dronperminov/FastMatrixMultiplication/tree/master/schemes/known/viftode4}},
  year         = {2026},
  note         = {Contributed to Perminov's FastMatrixMultiplication (issues \#25--\#27, PRs \#24 and \#28); read from his mirror}
}
```

24 ternary programs at known ranks with fewer additions (an upper bound on the additive cost, not a
minimum). Contributed to Perminov's repository through pull requests or gists, with no origin repository;
read from his `schemes/known/viftode4` mirror like Stapleton's [96]. Channel: `UpstreamSchemeRepos.VIFTODE4`.

## [105] <a name="105-weihaoyang-2026"></a>weihaoyang-2026

```bibtex
@misc{weihaoyang2026,
  author       = {{weihaoyang}},
  title        = {Addition-reduced ternary schedules},
  howpublished = {\url{https://github.com/weihaoyang/FastMatrixMultiplication/tree/codex-additions-2510-3310/schemes/known/weihaoyang}},
  year         = {2026},
  note         = {MIT. Announced in Perminov's FastMatrixMultiplication issue \#23}
}
```

Two ternary programs at Perminov's ranks with fewer additions: ZT⟨2,5,10⟩:79 and ZT⟨3,3,10⟩:69
(upper bounds on the additive cost, not minima). Read from a side branch of the author's fork, not
merged upstream when registered. Channel: `UpstreamSchemeRepos.WEIHAOYANG`.

## [106] <a name="106-kim-2026-world1-records"></a>kim-2026-world1-records

```bibtex
@misc{kim2026world1,
  author       = {Kim, Yubin},
  title        = {World \#1 Mathematical Records (December 2026)},
  howpublished = {\url{https://github.com/ybkim95/world1-math-records-2026}},
  year         = {2026},
  note         = {MIT. Submitted to this catalog as issue \#74, index at commit 334e256}
}
```

16 explicit non-commutative schemes over Q (exact rationals, denominators 20 and 100 appear), formats
⟨13,14,14⟩ to ⟨25,26,26⟩, each a LITA cube with one to three sides cut by one or two. **Construction**:
each starts from a cube of Khoruzhii's LITA8 archive [82] (the index's `parent_scheme`, e.g.
`14x14x14_r1586.npz` for ⟨13,14,14⟩), then oblique hyperplane projection deletion (the method of
He [94]), elimination over the full Khatri-Rao left nullspace and pivot exchange remove products;
coefficients are lifted from four primes by CRT and checked against the Brent equations in exact
arithmetic by the author. So the ranks are claimed new (`claim: "new"` in the index), the construction
is a deletion-and-reduction of LITA's. `discovery: "TBD"`: these are search results, so they follow
the usual discovery rule.

Channel: `UpstreamSchemeRepos.YBKIM` → `ImportUpstreamSchemeRepos --pin-large`, read through the
repository's `matmulcatalog-index/1` file only. ⟨13,14,14⟩ and ⟨15,16,16⟩ are within the explicit cap
(16) and copied; the 14 others are pinned stubs, mirrored on `solven-eu`'s fork.
All 16 pass the exact gate (BigInteger symbolic identity + spot-check) on import (2026-12-20);
the stubs pin commit `0f48453` (the index's bytes are the same as at `334e256`, the commit named in
issue #74). Against this catalog over Q at import time, 14 are below the catalog-best: ⟨13,14,14⟩ −1,
⟨15,16,16⟩ −1, ⟨17,17,18⟩ −7, ⟨17,18,18⟩ −4, ⟨19,19,20⟩ −8, ⟨19,20,20⟩ −4, ⟨21,21,22⟩ −12,
⟨21,22,22⟩ −6, ⟨22,23,24⟩ −167, ⟨23,23,24⟩ −128, ⟨23,24,24⟩ −71, ⟨24,25,26⟩ −195, ⟨25,25,26⟩ −138,
⟨25,26,26⟩ −77. The large margins on the ⟨22..26⟩ formats are mostly against Sidebottom files that
are listed but not yet pinned here ([93]: e.g. ⟨22,23,24⟩=6321); against those the gains are the
author's (−92 for ⟨22,23,24⟩). Two are not records: ℚ⟨22,24,24⟩=6309 and ℚ⟨24,26,26⟩=7869 are above
kjhq's 6294 and 7844 [100].

## [107] <a name="107-zelaya-2026-fmm-records"></a>zelaya-2026-fmm-records

```bibtex
@misc{zelaya2026fmmrecords,
  author       = {Zelaya, Rio},
  title        = {Explicit Fast Matrix Multiplication Rank Records (2026)},
  howpublished = {\url{https://github.com/riorio3/fmm-records-2026}},
  year         = {2026},
  note         = {CC-BY-4.0. Submitted to this catalog as issue \#78, index at commit 798933e}
}
```

38 explicit non-commutative schemes, 20 over Z (integer coefficients) and 18 over Q (exact rationals),
rectangular formats with one side of 18 to 32 and a small side of 3 to 10 (ℤ⟨4,12,28⟩=890 …
ℤ⟨8,14,32⟩=2175). **Construction**: each is a multi-bud serendipitous product (the operator of the
Perminov serendipitous family, [18]) of a small base of Perminov's `schemes/results/` with buds removed
and a second factor, computed in exact rational arithmetic by the author; the index's `built_from` pins
the base files at a Perminov commit, and its `note` gives the recipe (e.g. ⟨7,14,32⟩ = ⟨2,4,7⟩:46 with
23 buds ⊗_S ⟨7,8,1⟩:56). The index marks every rank `claim: "new"` against the author's six-registry
closure; `discovery: "TBD"` here: these are search results, so they follow the usual discovery rule.

Channel: `UpstreamSchemeRepos.RIORIO3` → `ImportUpstreamSchemeRepos --pin-large`, read through the
repository's `matmulcatalog-index/1` file only (sparse rank rows, column-major C, `.json.gz`). Every
format has a side above the explicit cap (16), so all 38 are pinned stubs; mirrored on `solven-eu`'s
fork `solven-eu/fmm-records-2026`.
All 38 pass the exact gate (exact symbolic identity + spot-check) on import (2026-12-21) and all 38 are
below the catalog-best over Q at that date, by 1 (⟨4,14,27⟩, ⟨4,20,21⟩, ⟨10,13,27⟩) to 53 (⟨7,14,32⟩).
The index's `built_from` is not always complete: ⟨4,12,28⟩ omits its ⟨2,3,4⟩:20 base, and ⟨3,18,28⟩
lists none (its `note` names ⟨3,3,4⟩:31).

## [108] <a name="108-metaflip-2026"></a>metaflip-2026

```bibtex
@misc{metaflip2026,
  author       = {{MetaFlip}},
  title        = {Matrix multiplication certificates over GF(2) and the rationals},
  howpublished = {\url{https://github.com/tungsten-lang/metaflip-gf2}},
  year         = {2026},
  note         = {No licence file. Submitted to this catalog as issues \#70 and \#71, indexes at commit 4c7404c}
}
```

13 explicit non-commutative schemes over ℚ, listed by the repository's `matmulcatalog-index/1` file:
2 ternary integer (ℤT⟨5,7,23⟩=568, ℤT⟨5,7,24⟩=582), 3 integer (ℤ⟨3,19,24⟩=991, ℤ⟨4,11,29⟩=866,
ℤ⟨5,7,25⟩=617) and 8 rational (ℚ⟨2,22,29⟩=899, ℚ⟨3,19,27⟩=1120, ℚ⟨3,19,29⟩=1204, ℚ⟨3,19,30⟩=1245,
ℚ⟨3,20,23⟩=999, ℚ⟨3,21,23⟩=1049, ℚ⟨3,28,31⟩=1826, ℚ⟨11,28,29⟩=5160). The README credits modified
mathematical data from Aviv Orly's collection [99], this catalog and Perminov's repository: the schemes
improve those, and the README makes no claim of optimality or priority.

**38 GF(2) certificates** (issue #70), listed by a second index, `index.tsv` (`shape rank field file
sha256`, field `GF(2)`), one gzipped hex-mask file per format under `coefficients/` (three masks
`u v w` per product; A, B, C row-major). They were committed first (e1196aa, 2026-12-13 13:22 UTC; the
ℚ schemes followed in 4c7404c, 20:58 UTC). Read since 2026-12-25 through the registry's `extraIndexes`
(`UpstreamExtraIndexes`, decoder `io.Gf2MaskScheme`) and pinned at 4c7404c with `class=F2`: the gate is the
exact identity mod 2, nothing is claimed in characteristic 0. All 38 pass; each stub is `fields: ["F2"]`,
`fields_not: ["F3", "Z", "Q", "R", "C"]` (as written, every certificate's residual is nonzero mod 3 and
over ℤ), no `zt`. Audit over F₂ (this catalog's F₂-valid schemes incl. integer ones, FMM-Lille's live
index, Orly's index at 5409bc9, the other wired repositories, the cited ℤ bounds of Perminov 2026): 37 are
below every F₂ rank known for their format from another source, by 1 (⟨3,19,24⟩ against Orly's 992,
⟨3,20,23⟩ against Orly's 1000) to 150 (⟨11,20,32⟩ = 4010 against 4160 over ℤ), and for 17 formats no F₂
rank was known from another source at all; the same 37 are also below every characteristic-0 rank this
catalog holds from another source. Nine of them are,
term by term, the reduction mod 2 of MetaFlip's own ℤ / ℚ scheme at the same rank (⟨2,22,29⟩, ⟨3,19,24⟩,
⟨3,20,23⟩, ⟨3,21,23⟩, ⟨3,28,31⟩, ⟨4,11,29⟩, ⟨5,7,23⟩, ⟨5,7,24⟩, ⟨5,7,25⟩); the certificate is the earlier
publication, so `discovery: true` over F₂. One is not a record: F₂⟨3,21,21⟩ = 972 sits above the 969 this
catalog holds over ℤ (FMM-Lille's 6 ⟨1,7,7⟩:49 + 9 ⟨2,7,7⟩:75), `discovery: false`.

Channel: `UpstreamSchemeRepos.METAFLIP` → `ImportUpstreamSchemeRepos --pin-large`, read through the
index only (sparse rank rows, column-major C, `.json.gz`). The repository has no licence (the index says
`none`), so every scheme is a pinned stub and no coefficient is copied; mirrored on `solven-eu`'s fork
`solven-eu/metaflip-gf2`. On import (2026-12-22) 11 pass the exact gate and are pinned; each is below every
rank we know for its format (this catalog, FMM's live pages, Orly's index at 5409bc9, the other wired
repositories; Perminov lists no side above 16), by 1 (⟨3,19,24⟩, ⟨3,20,23⟩, ⟨4,11,29⟩, ⟨5,7,23⟩) to 22
(⟨3,21,23⟩), so `discovery: true`. **Two are pending**: ℚ⟨2,22,29⟩=899 (a 41-digit integer coefficient) and
ℚ⟨3,28,31⟩=1826 (fractions with 9-digit denominators and 12-digit numerators) fail our exact gate only
because `RankRowSchemeJson` reads coefficients as doubles; the refusal ledger names them "pending
exact-rationals", to be retried once the reader keeps exact rationals.

## [109] <a name="109-paprzycki-2026"></a>paprzycki-2026

```bibtex
@misc{paprzycki2026,
  author       = {Bartosz Paprzycki},
  title        = {A 72-product algorithm for 4 x 4 by 4 x 6 matrix multiplication},
  howpublished = {\url{https://github.com/compxed/fmm-4x4x6}},
  year         = {2026},
  note         = {No licence. Submitted to this catalog as issue \#120, index at commit 52c6391}
}
```

Three explicit non-commutative bilinear schemes, listed by the repository's `matmulcatalog-index/1` file
(dense rows, column-major C, rationals as strings):

- **ℚ⟨4,4,6⟩=72**, a new base construction: 48 "triangle" products read off three sign matrices
  (12×8, 8×12, 12×12) and 12 two-product correction blocks, the specialisation at t = 1 of a
  one-parameter family over ℤ[1/2, t, t⁻¹] (`CONSTRUCTION.md`; the 32 + 16 split of Dumas–Pernet–
  Sedoglavic's ⟨4,4,4⟩:48 [arXiv:2506.13242] motivated it). The repository's tangent computation (not re-run here)
  reports a one-dimensional tangent space modulo the trivial symmetries at t = 1.
- **ℚ⟨4,4,16⟩=187** and **ℚ⟨4,4,26⟩=302**: column concatenations of the 72 with one and two copies of
  Perminov's ℤT⟨4,4,10⟩=115 (MIT).

Coefficients are in ℤ[1/2] (denominators 2 and 4): valid over ℚ, ℝ, ℂ and F₃ (every odd characteristic),
not over ℤ or F₂ as written (`fields_not: ["F2", "Z"]`). No product of entries is commuted. Each is strictly
below every rank published for its format at import, in every orientation and every field (FMM-Lille's
live pages: 73 = Smirnov 2023, 188, 303; Perminov's status.json: 73 and 188 over ℚ/ℤ/ℤT; this catalog: 73,
188, 303, integer schemes valid in every characteristic), so `discovery: true` over ℚ, ℝ, ℂ and F₃, credited
to Paprzycki 2026 (first public text files in 49e53b8, 2026-12-27). The two larger records follow from the
⟨4,4,6⟩ one: this catalog's concatenation closure re-derives exactly the same matrices (same content hash)
as `4x4x16-r187-derived-d43e9cb` and `4x4x26-r302-derived-262c65e`. All three are upper bounds; the README
asserts neither optimality nor priority.

Channel: `UpstreamSchemeRepos.COMPXED` → `ImportUpstreamSchemeRepos --pin-large`, read through the index
only. The repository has no licence (the index says `none`; `SOURCES.md` says no repository-wide licence is
granted), so every scheme is a pinned stub (commit 52c6391, sha256 per file) and no coefficient is copied;
mirrored on `solven-eu`'s fork `solven-eu/fmm-4x4x6`.

**The repository grew after the issue.** By commit d543d96 (2026-12-30) its index lists 849 formats
("Exact matrix multiplication schemes for 849 formats", still licence `none`), among them ℚ⟨4,4,16⟩=182 and
ℚ⟨4,4,26⟩=297 (182 + 115), which supersede the 187 and 302 above as bounds (those stay records at their
publication date). Perminov mirrors part of it under `schemes/known/compxed/` since 2026-12-29 (dcb01b29;
`PerminovKnownAttribution` → SKIP_FRESH_IMPORT). The rest is drained by the budgeted 3-hourly sync, which
reads the index at the head commit and pins what it gates.

## [110] <a name="110-lyle-2026"></a>lyle-2026

```bibtex
@misc{lyle2026records,
  author       = {Wayde Lyle},
  title        = {Forty-Nine Exact Matrix Multiplication Tensor World Records, Two Pure-Ternary Records,
                  and Cyclic Trace-Invariant and Mod-4 Obstruction Theorems},
  version      = {v1.0.1},
  year         = {2026},
  doi          = {10.5281/zenodo.25771784},
  howpublished = {\url{https://github.com/waydelyle/fmm-49-tensor-records-and-obstructions}},
  note         = {MIT licence. Release v1.0.1 = commit 13dc82f, 2026-12-29}
}
@misc{lyle2026ternary,
  author       = {Wayde Lyle},
  title        = {Exact Ternary Fast Matrix Multiplication World Records},
  year         = {2026},
  howpublished = {\url{https://github.com/waydelyle/fmm-ternary-records}},
  note         = {MIT licence. Commit 6c40c11, 2026-12-29}
}
```

Two repositories by the same author, 55 explicit non-commutative bilinear schemes in all, every one gated here
by the exact identity on the pinned bytes and held as a pinned stub (no coefficient is copied, policy since
2026-12-22; both repositories are MIT):

- **`fmm-49-tensor-records-and-obstructions`** (commit 13dc82f, 2026-12-29 22:38 UTC = release v1.0.1, Zenodo
  doi:10.5281/zenodo.25771784): 49 "global" records under `certificates/global_49/` (9 with every side ≤ 16,
  40 with a side in 17..32) and 2 ternary ones under `certificates/ternary_2/`. Ring tags in the file names:
  `ZT` (⟨5,7,14⟩:346 and ⟨7,9,13⟩:559 among the 49, plus the two `ternary_2`), `Z` (7, integer, not all ternary),
  `Z12` (25, ℤ[1/2]: denominators powers of 2, so valid over ℚ, ℝ, ℂ and F₃, not over ℤ or F₂) and `Q` (15;
  14 of them have denominators divisible by 3 and hold over ℚ, ℝ, ℂ only; ℚ⟨5,21,24⟩=1609 has denominators
  2, 5, 8, 10, 64 and also holds over F₃). The repository also carries a mod-4 Hensel-lift obstruction
  certificate for AlphaTensor's F₂⟨4,4,4⟩=47 and a cyclic trace-invariant orbit obstruction (denominators
  that no element of the GL³ × torus orbit can clear); those are lower-bound-style statements about
  liftability, not rank floors, and are not wired into `docs/lower-bounds.json`.
- **`fmm-ternary-records`** (commit 6c40c11, 2026-12-29 15:06 UTC): four ternary witnesses found by a ternary
  meta-flip-graph walk seeded by slice projections, ℤT⟨7,7,14⟩=462, ℤT⟨7,7,13⟩=437, ℤT⟨3,7,15⟩=234 and
  ℤT⟨6,6,13⟩=319 (the README states zero overlap with the first repository).

**Layout** (`io.DenseRowSchemeJson`, wired into `UpstreamPin.decode`): one dense row per product, `format` /
`dimension` = [n, m, p], `rank`, factors `U V W` (or `u v w`), coefficients integers or `"a/b"` strings.
`U` indexes A row-major (`i·m + j`), `V` indexes B row-major (`j·p + k`). `W` depends on the declared
`convention`: **trace** (48 certificates, and the four witnesses, which declare nothing) indexes Cᵀ
(`k·n + i`, Perminov's flatten); **direct** (⟨5,7,14⟩:346, ⟨14,28,32⟩:6896, ⟨21,21,32⟩:7416) indexes C
row-major (`i·p + k`). Checked on all 55 files; a file contradicting its declared convention is refused, never
re-oriented (`TestDenseRowSchemeJson`).

**Record status** (audited 2026-12-30 per field and every orientation against FMM-Lille, Perminov's
`status.json` and 17–32 band with his `known/waydelyle` mirror excluded, every wired repository and this
catalog; dated against each repository's publication time):

- 54 of 55 are strictly below every prior published rank over at least one field they hold in, so
  `discovery: true`, credited to Lyle 2026. Over all the fields they hold in for 52 of them; ℤT⟨6,6,13⟩=319
  and ℤT⟨6,15,15⟩=867 only over ℤ and F₂ (rational schemes, ℚ⟨6,6,13⟩=315 and ℚ⟨6,15,15⟩=855/859, stay
  below over ℚ, ℝ, ℂ, F₃).
- ℤT⟨3,14,15⟩=462 ties Perminov's ℤ⟨3,14,15⟩=462 (`schemes/results/Z/`, commit 28f5876c, 2026-12-29 18:28 UTC,
  four hours before the release): `discovery: false`, `attribution_for_rank` → Perminov 2026. It is the
  first ternary scheme at 462 (ZT sub-class record; ZT is not a field).
- Two ternary records were superseded within hours: Perminov's ℤT⟨7,7,13⟩=436 and ℤ⟨3,7,15⟩=231 (same commit
  28f5876c, 18:28 UTC, three hours after `fmm-ternary-records`). The stubs stay records at their publication
  date; the 436 / 231 reach this catalog through the Perminov channel.

All are upper bounds; the READMEs assert records against a closure benchmark, not optimality.

Channel: `UpstreamSchemeRepos.LYLE_RECORDS` and `LYLE_TERNARY` → `ImportUpstreamSchemeRepos --pin-large`
(path patterns over `certificates/*/` and `witnesses/`; a `Z12` tag reads as class Q). Mirrors:
`solven-eu/fmm-49-tensor-records-and-obstructions` and `solven-eu/fmm-ternary-records` (tags `pin-13dc82f37386`,
`pin-6c40c11b583e`). Perminov mirrors 15 of the 55 under `schemes/known/waydelyle/` (9ba3be61, 2026-12-29;
b7f1a231, 2026-12-30): `PerminovKnownAttribution` → SKIP_FRESH_IMPORT. Both repositories publish a
`SHA256SUMS` (checked against the pinned bytes at import).

**Propagation** (targeted closure from the 55 pins, 2026-12-30: `SchemeSweep --mode=materialize
--strategies=concat,kron` over Q, F₃, F₂ and ℤ on the formats a concatenation or Kronecker product with a
Lyle scheme was predicted to improve): 91 derived stubs on 80 formats, each the new best of its field at
write time, every leaf pinned (`shape@hash` or the `Upstream(…)` atom). Ten of them are below every
published rank we know at this date (FMM-Lille, Perminov, every wired repository, `compxed/fmm-4x4x6` at
its head 0848a8d): ⟨3,7,21⟩=328 (F₃/ℚ), ⟨3,15,27⟩=894 (F₃/ℚ), ⟨3,15,29⟩=962 (integer: every field), ⟨5,21,26⟩=1774 (F₃/ℚ),
⟨7,7,22⟩=736 (F₃/ℚ), ⟨7,7,28⟩=924 (integer: every field), ⟨8,10,31⟩=1556 (ℚ), ⟨21,23,32⟩=8392 (ℚ, F₂), ⟨21,25,32⟩=9108 (integer: every field),
⟨21,30,32⟩=10831 (F₃/ℚ). Upper bounds, optimal only within the closure's rule set.

## [111] <a name="111-dzialoc-2026"></a>dzialoc-2026

```bibtex
@misc{dzialoc2026,
  author       = {{DzialoC}},
  title        = {Verified fast matrix multiplication schemes},
  version      = {v1.0.0},
  year         = {2026},
  howpublished = {\url{https://github.com/DzialoC/fmm-schemes/releases/tag/v1.0.0}},
  note         = {No licence file. Release asset fmm\_108\_verified\_schemes.zip (2026-12-23); Perminov's
                  FastMatrixMultiplication issues \#38 and \#39}
}
```

109 explicit integer schemes (89 ternary, 20 with coefficients up to ±2), ⟨2,7,8⟩ to ⟨16,16,16⟩. The origin
repository holds a README only: the schemes are a release asset, so they are read from Perminov's mirror
`schemes/known/DzialoC/{Z,ZT}/` (2026-12-26, commits 09d2a1a2 and afe84023) and held as pinned stubs (the
origin has no licence; nothing is copied). Audit 2026-12-31 against Perminov's `status.json` when the issues
were posted (`references/contributions/dzialoc-2026.meta.json`): 35 are below every prior ℤ rank
(`discovery: true`; 36 of 109), five of them below the prior ℚ rank too — ℤ⟨3,15,15⟩=498 (ℚ 500),
ℤ⟨4,15,15⟩=582 (583), ℤ⟨11,13,16⟩=1441 and ℤT⟨11,13,16⟩=1442 (1444), ℤT⟨13,16,16⟩=2000 (2022); ℤ⟨3,14,16⟩=498
was a ℤ record when posted, superseded by Perminov's ℤT 480 on 2026-12-29. The other 73 only lower the ternary
sub-class rank (`discovery: false`, `attribution_for_rank` the integer scheme they tie). Upper bounds. Channel: `UpstreamSchemeRepos` key `dzialoc`
(`readVia: perminov-mirror`); `PerminovKnownAttribution` → SKIP_FRESH_IMPORT.

## [112] <a name="112-arangio-2026"></a>arangio-2026

```bibtex
@misc{arangio2026,
  author       = {Giovanni Arangio},
  title        = {Nine ternary schemes closing the ZT-to-Z rank gap},
  year         = {2026},
  howpublished = {\url{https://github.com/dronperminov/FastMatrixMultiplication/issues/36}},
  note         = {GitHub user Ganador1; PR \#35 / issue \#36 of Perminov's FastMatrixMultiplication (MIT)}
}
```

Nine ternary schemes, each obtained from an integer scheme of the same rank by unimodular de Groote sandwiches
and integer flips (⟨11,14,16⟩=1540, ⟨12,12,15⟩=1320, ⟨9,11,12⟩=756, …). They lower the ternary sub-class rank,
not a field rank: `discovery: false`, `attribution_for_rank` → the integer scheme they start from (Perminov's
`results/Z`, Orly 2026 [99]). Read from Perminov's mirror `schemes/known/ganador1/` (441aea55, 2026-12-23),
pinned. Channel: `UpstreamSchemeRepos` key `ganador1`.

## [113] <a name="113-hawktalktech-2026"></a>hawktalktech-2026

```bibtex
@misc{hawktalktech2026,
  author       = {{hawktalktech}},
  title        = {Verified ternary (ZT) rank improvements},
  year         = {2026},
  howpublished = {\url{https://github.com/dronperminov/FastMatrixMultiplication/pull/32}},
  note         = {PR \#32 of Perminov's FastMatrixMultiplication (MIT)}
}
```

Eight exact ternary decompositions of the few |x| > 1 terms of existing integer schemes (ℤT⟨12,13,15⟩=1450,
ℤT⟨12,16,16⟩=1848, …); the PR's 13 direct-sum compositions were not kept by Perminov. Ternary sub-class
improvements only (`discovery: false`, attributed to the integer rank they do not beat). Read from Perminov's
mirror `schemes/known/hawktalktech/` (14c4ca62, 2026-12-20), pinned. Channel: `UpstreamSchemeRepos` key
`hawktalktech`.

## [114] <a name="114-paradigma-2026"></a>paradigma-2026

```bibtex
@misc{paradigma2026,
  author       = {Alessio Morosini and {Paradigma}},
  title        = {Matrix multiplication schemes: (7, 7, 9) with 313 multiplications over Q},
  year         = {2026},
  howpublished = {\url{https://github.com/paradigma-inc/matmul}},
  note         = {Apache-2.0. Perminov's FastMatrixMultiplication issue \#30 (2026-12-17)}
}
```

ℚ⟨7,7,9⟩=313 (denominators 1, 3, 9; valid over ℚ, ℝ, ℂ and F₂, not ℤ or F₃), obtained by a GF(2) flip-graph
search from Witteveen's ℤT⟨7,7,9⟩=314 and a 2-adic (Hensel) lift. Below every characteristic-0 rank when posted
(ℚ 314; Perminov's integer 313 followed on 2026-12-20): `discovery: true`. The GF(2) scheme it was lifted from is
pinned too (class F₂, `discovery: false`: GF(2) rank 313 was known, Perminov 30ca877f). Both pinned from the
origin at 64a3639 (mirror `solven-eu/matmul`, tag `pin-64a363965b91`); Perminov mirrors the ℚ scheme under
`known/paradigma/` (SKIP_FRESH_IMPORT). Channel: `UpstreamSchemeRepos` key `paradigma`.

## [115] <a name="115-clark-2026-smrt"></a>clark-2026-smrt

```bibtex
@misc{clark2026smrt,
  author       = {Lane Clark},
  title        = {SMRT fast matrix multiplication schemes},
  year         = {2026},
  howpublished = {\url{https://github.com/lclarko/smrt-fmm-schemes}},
  note         = {MIT. Scheme Morphology Research Toolkit; Perminov's issues \#33, \#34, \#50}
}
```

Addition-reduced ternary programs (Perminov's `_reduced` layout) at known ranks, e.g. ℤT⟨8,8,8⟩:336 in 1,462
additions (upper bounds on the additive cost, not minima). The origin is a **SHA-256 object-format** git
repository (64-hex commit ids). Until 2027-01 an `Upstream(…)` pin took 40-hex commits only and no addition-reduced
file was pinned at `explicitMaxDim = 0`, so the registry read Perminov's mirror `schemes/known/smrt-fmm-schemes/`
(161 programs, 2026-12-20..30) and attached nothing. Since 2027-01-01 the origin is read directly (releases under
`schemes/<version>/`, `schemes/supplement/`, `examples/`; fork `solven-eu/smrt-fmm-schemes`, tag `pin-<sha12>`):
110 stubs pinned at commit `7120968…` (ranks we hold, `discovery: false`; each carries the fewest additions of any
catalog file at its shape and rank), each program attached **by reference** (`slp.upstream` = the pin; the
operations are never copied). Audit: `research/discovery-audits/clark-2026-smrt-pins-2027-01-01.tsv`. Channel:
`UpstreamSchemeRepos` key `smrt`.

## [116] <a name="116-taiwancapex-2026"></a>taiwancapex-2026

```bibtex
@misc{taiwancapex2026,
  author       = {{TaiwanCapex}},
  title        = {Nullcline: open problems with exact verifiers},
  year         = {2026},
  howpublished = {\url{https://github.com/taiwancapex/nullcline}},
  note         = {MIT. Schemes served by the project's API; Perminov's issues \#41, \#44, \#45}
}
```

ℤT⟨9,11,11⟩=716 (projection of Arangio's ℤT⟨9,11,12⟩=756 [112] and a ternary flip walk; below the prior ℤ 721
and DzialoC's 717: `discovery: true`) and ℤT⟨2,8,8⟩=97 (DzialoC's integer ℤ⟨2,8,8⟩=97 [111] made ternary by
shears and flips: `discovery: false`, rank DzialoC's). No repository holds the files: read from Perminov's mirror
`schemes/known/taiwancapex/` (e44bf887, d571ff97), pinned. Channel: `UpstreamSchemeRepos` key `taiwancapex`.

## [30] solven-strassen

*This repository (WIP).*

```bibtex
@misc{solven-strassen,
  author       = {Lacelle, Benoit},
  title        = {strassen: a research-grade catalog of fast matrix multiplication algorithms},
  howpublished = {\url{https://github.com/solven-eu/matmulcatalog}},
  year         = {2026},
  note         = {Work in progress; see \url{https://www.solven.eu/matmulcatalog/} for the live catalog.}
}
```

This repository — a self-citation tracked as a numbered reference so
that derived/cited bounds produced by our own pipeline can be
attributed back without ambiguity (vs older sources like DIS09 [10] or
fmm-lille [17]).

**What's in scope** (as of 2026-05-28):
- Full catalog ingestion from [11] Smirnov, [12] AlphaTensor, [14] AlphaEvolve,
  [17] fmm-lille, [18] Perminov / FastMatrixMultiplication, with provenance
  preserved.
- DIS09 reproduction pipeline (`BlockSplitSearch.findBestMultiBaseSplit`)
  layered as:
  - **Layer 1** — multi-base recursion: Strassen, Laderman, axis-split
    bases (mul211 / mul121 / mul112).
  - **Layer 3** — S₃ symmetry transforms of each base
    (`SymmetryTransforms.s3Orbit`).
  - SOTA resolver pulls inner sub-shape ranks from the **modern catalog**
    (Sedoglavic [21], AlphaTensor, AlphaEvolve), so the reproduction is
    "DIS09 algorithm × 2026 catalog".
- Layers 4–5 from DIS09 §3 (sub-product pairing, full Pan TA
  parameterisation) are **not yet implemented** — this is why our
  reproduction loses to DIS09 for `n ≥ 18` where DIS09 attributes the
  best rank to "TA".

**Concrete results** (NC `⟨n,n,n⟩` over R/Q/Z, vs DIS09 Table 3):
- 12 strict improvements at `n ∈ {5, 7, 9, 10, 11, 12, 13, 15, 16, 17, 19, 23}`.
- 3 ties at `n ∈ {4, 6, 8}`.
- 12 losses at `n ∈ {14, 18, 20, 21, 22, 24, 25, 26, 27, 28, 29, 30}` —
  all but `n = 14` and `n = 21` correspond to rows where DIS09 used Pan
  TA (Layers 4–5).

See `src/test/java/io/cormoran/strassen/v3/catalog/TestDIS09FullScan.java`
for the runnable comparison. **No publication yet** — entries that
strictly improve DIS09 are tagged with this `[30]` self-reference in
`docs/cited-bounds.json` so a future write-up has clean attribution.

Cited in: `docs/cited-bounds.json`, `docs/derived-bounds.json`,
[NEW_BOUNDS.md](research/NEW_BOUNDS.md),
[DIS09_REPRODUCTION_PLAN.md](research/trilinear-aggregation/DIS09_REPRODUCTION_PLAN.md).

---

## [31] schachtel78

*Schachtel 1978 — non-commutative ⟨5,5,5⟩=103.*

```bibtex
@article{schachtel78,
  author  = {Schachtel, G.},
  title   = {A non-commutative algorithm for multiplying $5 \times 5$ matrices using 103 multiplications},
  journal = {Information Processing Letters},
  volume  = {7},
  number  = {4},
  pages   = {180--182},
  year    = {1978},
  doi     = {10.1016/0020-0190(78)90069-X}
}
```

The original 1978 non-commutative {@code ⟨5,5,5⟩=103} result.
Notable as the first non-trivial improvement over the naive 125 for
5×5 matmul over a general ring, predating Smirnov 2013 (also 103) and
Makarov 1987 (100 — also NC but Russian original is hard to access).
No factor matrices imported (paywalled IPL article); registered as a
cited bound in `docs/cited-bounds.json`. Cited in:
[SMALL_MATMUL_CATALOG.md](paper/theory/SMALL_MATMUL_CATALOG.md) §5.

---

## [65] bcs97

The canonical textbook treatment of algebraic complexity, including
the most thorough exposition of fast matrix multiplication outside
the primary papers themselves.

```bibtex
@book{bcs97,
  author    = {B{\"u}rgisser, Peter and Clausen, Michael and Shokrollahi, Mohammad Amin},
  title     = {Algebraic Complexity Theory},
  series    = {Grundlehren der mathematischen Wissenschaften},
  volume    = {315},
  publisher = {Springer},
  year      = {1997},
  doi       = {10.1007/978-3-662-03338-8}
}
```

Relevant for this catalog: §14–16 reproduce Strassen, Pan
trilinear-aggregation, and partial-matrix-multiplication (Schönhage)
constructions with explicit factor decompositions — often the
clearest source when the original papers are paywalled or terse.

> **Correction (2026-06)**: an earlier version of this note also claimed BCS97
> "reproduces Hopcroft-Kerr". It does **not** carry the HK `⟨a,2,c⟩` *bilinear*
> rank formula. Its 2×n results (Ex. 14.20, Notes §14.9, p. 372–374) are the
> **commutative** Waksman/Winograd bound `L(⟨e,2,e⟩) ≤ e²+2e−1` and Feig's
> `L(⟨n,2,2⟩) ≤ 3n+1`; it attributes matmul-rank S₃-duality to
> Hopcroft–Musinski [253], and cites Hopcroft–Kerr [252] only for the
> substitution method (lower bounds, ≈ pp. 143–160). For the HK rank formula
> itself use [\[81\]](#81-hopcroft-musinski-1973) (Hopcroft–Musinski) or
> [\[80\]](#80-alekseev-smirnov-2013) (Alekseev–Smirnov).

**Local PDF**: held privately outside this repo at
`Dropbox/Solven/JEI/Dossier R&D/Matrix Multiplication/1997 Algebraic
Complexity Theory.pdf` (Springer copyright — must NOT be added to
the repository).

Cited in: REFERENCES.md (as fallback source for HK §3 construction,
Pan TA closed forms, and Pan pair-product recipe).

---

## [66] pan2014

Victor Pan's own survey of his trilinear aggregation (TA) techniques
and APA (any-precision-approximate) algorithms — likely the clearest
free source for Pan's TA constructions used implicitly by DIS09.

```bibtex
@article{pan2014,
  author  = {Pan, Victor Y.},
  title   = {Matrix Multiplication, Trilinear Decompositions, APA Algorithms, and Summation},
  journal = {arXiv preprint},
  number  = {1412.1145},
  year    = {2014},
  eprint  = {1412.1145},
  archivePrefix = {arXiv},
  primaryClass = {cs.CC}
}
```

**Local PDF**: [`references/papers/pan_2014_trilinear_apa_arxiv1412.1145.pdf`](references/papers/pan_2014_trilinear_apa_arxiv1412.1145.pdf).

Relevance: Pan's TA cubic closed form `(n³+12n²+11n)/3` (and the
`(n³+15n²+14n−6)/3` odd-n branch) is implemented as
{@code PanTrilinearAggregation.cubicBound}, but our constructor for
the matching scheme files is still TODO (task #42 / #44). This paper
should contain the explicit recipe for both the cubic aggregation and
the pair-product trick.

---

## [67] pan2014b

Pan's companion piece to [66] — a 6-page historical narrative
explaining what he considers the "void" in the literature about
trilinear aggregation, with concrete recipes for small disjoint MM
cases (which is exactly what the pair-product technique needs).

```bibtex
@misc{pan2014b,
  author        = {Pan, Victor Y.},
  title         = {Better Late Than Never: Filling a Void in the History of Fast Matrix Multiplication and Tensor Decompositions},
  year          = {2014},
  eprint        = {1411.1972},
  archivePrefix = {arXiv},
  primaryClass  = {cs.CC}
}
```

**Local PDF**: [`references/papers/pan_2014b_history_arxiv1411.1972.pdf`](references/papers/pan_2014b_history_arxiv1411.1972.pdf).

---

## [68] islam2009

Master's thesis of Md. Nazrul Islam (Western Ontario, supervisor: Éric
Schost). Chapter 6 generalises Waksman's commutative algorithm to
arbitrary {@code ⟨m,n,p⟩}; Chapters 4–5 contain the addition-aware
peeling-vs-padding analysis and the trilinear-aggregation reformulation
that became the published DIS09 §3 material.

```bibtex
@mastersthesis{islam2009,
  author = {Islam, Md. Nazrul},
  title  = {Optimization Techniques For Matrix Multiplication},
  school = {The University of Western Ontario},
  year   = {2009},
  type   = {{Master of Science Thesis}},
  note   = {Supervisor: Éric Schost. 96 pages.}
}
```

**Local PDF**: [`references/papers/islam_2009_msc_optim_matmul.pdf`](references/papers/islam_2009_msc_optim_matmul.pdf).

**Local PDF**: see line above. Note unlike BCS 1997 [65], Islam's
thesis is openly distributable (UWO MSc theses are public via
Scholarship@Western); we archive it locally for self-contained
reproducibility.

**Proposition 3** (Chapter 6, generalized Waksman):
- ⟨m, n, p⟩ commutative, {@code n} even, {@code n' = n/2}:
  rank ≤ `mn'p + mn' + n'p − n'`
- {@code n} odd, {@code n' = (n−1)/2}:
  rank ≤ `mn'p + mn' + n'p + pm − n'`

Both match Waksman for square ⟨n,n,n⟩, but Islam's presentation extends
to arbitrary rectangular shapes. Superseded for {@code ⟨n,3,3⟩} by
Rosowski 2019 (`6n+3`), but worth registering as the historical first
non-square commutative bound.


---

## [69] dumas-pernet-sedoglavic-2025

Rational-coefficient (non-complex) algorithm for `Q⟨3,4,7⟩:m=63`.
Derived from AlphaEvolve's complex-coefficient `C⟨3,4,7⟩:m=63`
([14]) by applying an isotropy from the Klein-four stabiliser of the
original tensor decomposition; the resulting orbit point lives over Q
(coefficients in {0, ±1, ±1/2}), removing the dependency on a square
root of -1 while preserving tensor rank. Closes the last non-cubic gap
versus FMM-Lille at ⟨3,4,7⟩.

```bibtex
@unpublished{dumas-pernet-sedoglavic-2025,
  title  = {A non-commutative algorithm for multiplying a $3\times 4$ matrix by a $4\times 7$ matrix using 63 non-complex multiplications},
  author = {Dumas, Jean-Guillaume and Pernet, Cl{\'e}ment and Sedoglavic, Alexandre},
  year   = {2025},
  month  = {July},
  note   = {HAL preprint hal-05121550v2, submitted 15 Jul 2025},
  url    = {https://hal.science/hal-05121550v2}
}
```

**Local PDF**: [`references/papers/dumas_pernet_sedoglavic_2025_3x4x7_r63_hal05121550.pdf`](references/papers/dumas_pernet_sedoglavic_2025_3x4x7_r63_hal05121550.pdf).
**Scheme JSON**: [`src/main/resources/catalog/schemes/section7/dumas-pernet-sedoglavic-2025_3x4x7_r63_a588.json`](src/main/resources/catalog/schemes/section7/dumas-pernet-sedoglavic-2025_3x4x7_r63_a588.json) — 63 rank-one triads, 588 additions, field Q (1/2 required). Imported from FMM-Lille's Maple mirror at [`https://fmm.univ-lille.fr/3x4x7_tensor.mpl.bz2`](https://fmm.univ-lille.fr/3x4x7.html) via `tools/import_fmm_maple.py` + manual rename / attribution. Verified by `TestDPS2025_3x4x7`.

**Attribution**: the rank `C⟨3,4,7⟩=63` is due to AlphaEvolve
([14]); DPS-2025 contributes the Q-coefficient realisation, not a
new rank record. Catalog JSON sets `"discovery": true` for the
rational decomposition specifically, with
`"attribution_for_rank"` pointing back to AlphaEvolve.


---

## [70] <a name="70-smirnov2017"></a>smirnov2017

```bibtex
@techreport{smirnov2017,
  author      = {Smirnov, Alexey Vladimirovich},
  title       = {Several Bilinear Algorithms for Matrix Multiplication Problems $\langle 3, P, Q\rangle$},
  institution = {Self-published (ResearchGate / Academia.edu preprint)},
  year        = {2017},
  month       = jan,
  note        = {ResearchGate publication ID 313064941; also mirrored at academia.edu/36266758. Russian Federal Center of Forensic Examination (Moscow).},
  url         = {https://www.researchgate.net/publication/313064941_Several_bilinear_algorithms_for_matrix_multiplication}
}
```

Follow-up to [[11] Smirnov 2013](#11-smirnov), focused on rectangular
shapes ⟨3, P, Q⟩. Lists **explicit non-commutative bilinear algorithms
over ℤ** for the formats:

| shape | rank claimed |
| --- | --: |
| `R⟨3,4,6⟩` | 56 |
| `R⟨3,5,5⟩` | 58 |
| `R⟨3,4,7⟩` | 66 |
| `R⟨3,4,8⟩` | 75 |
| `R⟨3,5,7⟩` | 82 |

The paper applies the same computer-aided search methodology as
Smirnov 2013 (numerical optimisation followed by rational rounding into
the `{-1, 0, +1}` family). The bounds are **non-commutative** and lift
to recursive matmul over any ring.

**Attribution-relevant context**: these are the historical first
appearance of the listed ranks in print (as best the catalog can
verify). Several of them have been improved since:

| shape | Smirnov 2017 | current best NC | improver |
| --- | --: | --: | --- |
| `R⟨3,4,6⟩` | 56 | 54 (AlphaEvolve 2025); 56 also re-found by Moosbauer flip-graph | [14], jakobmoosbauer_flips |
| `R⟨3,5,5⟩` | 58 | 58 (re-proved by Sedoglavic–Smirnov 2021 + AlphaTensor 2022) | [2101.12568](https://arxiv.org/abs/2101.12568) · [HTML](https://arxiv.org/html/2101.12568), [12] |
| `R⟨3,4,7⟩` | 66 | 63 (DPS 2025 over Q; AlphaEvolve 2025 over C); 64 (meta-flip-graph / Perminov) | [69], [14] |
| `R⟨3,4,8⟩` | 75 | 73 (Kauers–Wood meta-flip-graph 2025); 74 (AlphaEvolve 2025) | [arXiv:2510.19787](https://arxiv.org/abs/2510.19787) · [HTML](https://arxiv.org/html/2510.19787), [14] |
| `R⟨3,5,7⟩` | 82 | 79 (Kauers–Wood meta-flip-graph 2025); 80 (AlphaEvolve 2025) | [arXiv:2510.19787](https://arxiv.org/abs/2510.19787) · [HTML](https://arxiv.org/html/2510.19787), [14] |

Per the project policy ("Distinguish discoveries from re-discoveries"),
on-disk schemes that hit these rank values but were imported under a
later source (AlphaTensor, Perminov, jakobmoosbauer_flips, …) should
have `attribution_for_rank` resolved down to **Smirnov 2017** for the
formats that Smirnov 2017 first reached, NOT to the importer. The
audit table is tracked in
[`references/smirnov_3pq_attribution_audit.md`](references/smirnov_3pq_attribution_audit.md).

**Access**:
- ResearchGate (free, may require login):
  <https://www.researchgate.net/publication/313064941_Several_bilinear_algorithms_for_matrix_multiplication>
- Academia.edu mirror (free, requires login):
  <https://www.academia.edu/36266758/Several_Bilinear_Algorithms_for_Matrix_Multiplication>
- Local PDF: **not archived** — both hosts return HTTP 403 to
  unauthenticated curl/WebFetch. Mark as TODO in the "Local PDF
  archive" §; manual browser download required.

Cited in: [SMALL_MATMUL_CATALOG.md](paper/theory/SMALL_MATMUL_CATALOG.md) (when the
⟨3,P,Q⟩ rows resolve attribution to this paper).


## [71] <a name="71-sedoglavic-smirnov-2021"></a>sedoglavic-smirnov-2021

```bibtex
@unpublished{sedoglavic-smirnov-2021,
  author = {Sedoglavic, Alexandre and Smirnov, Alexey Vladimirovich},
  title  = {The tensor rank of $5\times 5$ matrices multiplication is bounded by 98 and its border rank by 89},
  year   = {2021},
  note   = {Cited as [6] in Smirnov 2017 references; preprint / technical report}
}
```

Two distinct upper bounds at ⟨5,5,5⟩:

| quantity | bound | status |
| --- | --: | --- |
| `R(⟨5,5,5⟩)` (tensor rank, NC) | ≤ 98 | dominated by AlphaTensor 96 (2022) and AlphaEvolve 93 (2025) |
| `R̃(⟨5,5,5⟩)` (border rank, NC) | ≤ 89 | **still SOTA** as of 2026 |

Border rank `R̃` is the limit of rank as a parametric scheme's
auxiliary indeterminate `x → 0`; valid algorithms admit
Laurent-polynomial coefficients that cancel in the limit. Only
relates to exact rank `R` via the Schönhage τ-theorem at the
asymptotic level — so border-rank improvements are tracked but
do not directly close exact-rank catalog rows.

**Access**: pointed to by Smirnov 2017 references; haven't located a
public-host link as of 2026-06. Self-published preprint, similar
hosting profile to Smirnov 2017.

Cited in: [docs/cited-bounds.json](docs/cited-bounds.json) under the
⟨5,5,5⟩ shape; also surfaces a `kind: "border"` companion row tagged
`border_rank: 89`.


## [72] <a name="72-sedoglavic-2017-fmm-methodology"></a>sedoglavic-2017-fmm-methodology

```bibtex
@unpublished{sedoglavic-2017-fmm-methodology,
  author = {Sedoglavic, Alexandre},
  title  = {A non-commutative algorithm for multiplying $(7\times 7)$ matrices using 250 multiplications},
  year   = {2017},
  month  = dec,
  note   = {HAL preprint hal-01572046v2, last revised 2019-01-18. THE methodology paper behind the FMM-Lille catalog for cubic decompositions.},
  url    = {https://hal.science/hal-01572046v2}
}
```

**Why this entry matters**: Sedoglavic's FMM-Lille website
(<https://fmm.univ-lille.fr/>) answers "How this table was made?" with
a pointer to this paper. It is THE methodology behind the cubic-shape
decompositions in the FMM catalog.

**Proposition 1** (the entire machinery in one line):

> `⟨u+v, u+v, u+v⟩ ≤ ⟨u,u,u⟩ + 3·⟨u,u,v⟩ + 3·⟨v,v,u⟩` when `u > v`.

Plug in (u,v) and read off bounds — the closed form generates many
of FMM's cubic decompositions in one shot:

| (u, v) | target | implied rank | match? |
| --- | --- | --: | --- |
| (4, 3) | ⟨7, 7, 7⟩ | 250 with Strassen² ⟨4,4,4⟩=49 (paper title bound) | ✓ |
| (4, 3) | ⟨7, 7, 7⟩ | 249 with AlphaEvolve ⟨4,4,4⟩=48 (current Q) | ✓ |
| (5, 4) | ⟨9, 9, 9⟩ | 520 with Smirnov 2013 ⟨5,5,4⟩=70 (cited in paper) | ✓ |
| (6, 5) | ⟨11, 11, 11⟩ | **873** = ⟨6,6,6⟩=153 + 3·⟨6,6,5⟩=130 + 3·⟨5,5,6⟩=110 | ✓ FMM-Lille bound |
| (9, 8) | ⟨17, 17, 17⟩ | 2940 with current Q atoms (matches our solven-closure-2026) | ✓ |
| (10, 9) | ⟨19, 19, 19⟩ | 4044 (matches catalog) | ✓ |

**Doubling extension** (paper extends to u = v = k via Pan TA pairing):

> `⟨2k, 2k, 2k⟩ ≤ ⟨k,k,k⟩ + 3·pair_cost(k,k,k)`, where `pair_cost(k,k,k) = k³ + 3k²`.

| k | target | implied rank | match? |
| --- | --- | --: | --- |
| 7 | ⟨14,14,14⟩ | 249 + 3·490 = **1719** | ✓ matches catalog (solven-strassen-2026) |
| 11 | ⟨22,22,22⟩ | 873 + 3·1694 = 5955 | ✓ |

**Implementation status**: encoded as identities in
[`KnownTauIdentities.java`](src/main/java/eu/solven/matmul/search/KnownTauIdentities.java)
(verified against the live catalog). The generic `SedoglavicProp1`
constructive method that enumerates all (u, v) pairs at a target
shape and emits the minimum-predicted rank with explicit lineage is
queued as part of #161.

**Access**: HAL open archive, public domain CC0 — local PDF at
`references/papers/sedoglavic_2017_fmm_methodology_hal01572046.pdf`.

Cited in: [STRATEGIES.md](STRATEGIES.md), `KnownTauIdentities` Javadoc.


## [73] <a name="73-burichenko-2014"></a>burichenko-2014

```bibtex
@misc{burichenko-2014,
  author = {Burichenko, Vladimir P.},
  title  = {On symmetries of the Strassen algorithm},
  year   = {2014},
  eprint = {1408.6273},
  archivePrefix = {arXiv},
  primaryClass = {math.GR},
  url    = {https://arxiv.org/abs/1408.6273}
}
```

Computes the **discrete stabilizer** of Strassen's ⟨2,2,2⟩=7 algorithm
under the natural symmetry group on bilinear algorithms. The stabilizer
has order 36 — isomorphic to S₃ × Z₂³ (i.e. permutation of the three
axes × independent axis-flips). Useful for:

1. Characterising rank-7 ⟨2,2,2⟩ orbits: every Strassen-equivalent
   scheme decomposes into orbits of the order-36 group acting on the
   tensor. This bounds how many "distinct" rank-7 schemes can exist
   up to symmetry.
2. The complement question of whether Strassen's orbit is the ONLY
   rank-7 orbit (the "uniqueness of Strassen" question) is touched
   on but not fully resolved here — De Groote 1978a/b is the source
   for that, and Heun 1994 catalogues normal forms.

**Access**: arXiv:1408.6273 — local PDF at
`references/papers/burichenko_2014_strassen_symmetries_arxiv1408.6273.pdf`.

Cited in: [docs/notes/enumerating-rank-7-2x2x2-schemes.md](docs/notes/enumerating-rank-7-2x2x2-schemes.md),
[docs/notes/heun-1994.md](docs/notes/heun-1994.md).


## [74] <a name="74-landsberg-2008"></a>landsberg-2008

```bibtex
@article{landsberg-2008,
  author = {Landsberg, J. M.},
  title  = {Geometry and the complexity of matrix multiplication},
  journal = {Bulletin of the American Mathematical Society},
  volume = {45},
  number = {2},
  pages  = {247--284},
  year   = {2008},
  doi    = {10.1090/S0273-0979-08-01176-2},
  url    = {https://pubs.ams.org/journals/bull/2008-45-02/S0273-0979-08-01176-2/}
}
```

Survey article: geometric perspective on the complexity of matrix
multiplication. Key concrete bounds (Theorem 3.8.4, attributed to
**Markus Bläser**):

> **Bläser**: `R(M_{m,m,m}) ≥ (5/2)·m² − 3m`.
>
> A sharper result of Bläser: `R(M_{3,3,3}) ≥ 19`.

Numerical values from the generic Bläser bound:

| m | (5/2)m² − 3m | ceil | known UB | gap |
| --- | --: | --: | --: | --: |
| 2 |  4 |  4 | 7 | 3 |
| 3 | 13.5 | **14** (sharper: 19 per Bläser) | 23 (Laderman) | 4 |
| 4 | 28 | 28 | 47 (AT-F2) / 48 (AE) / 49 (Strassen²) | 19 |
| 5 | 47.5 | 48 | 93 (AE) | 45 |
| 7 | 101.5 | 102 | 249 | 147 |
| 11 | 269.5 | 270 | 873 | 603 |

The gap widens with m, reflecting the famously hard "ω lower-bound"
problem. None of these bounds is tight for m ≥ 3 — the conjectured
ω = 2 corresponds to `R(⟨m,m,m⟩) ~ m²⁺ᵒ⁽¹⁾`, but the proven lower
bounds are `Θ(m²)` with only the constant improving over decades
(Strassen's 1983 `3m² − o(m²)` → Landsberg–Michałek's `3m² − √m³`
in 2018 etc.).

**Access**: Bull. AMS, open access — local PDF at
`references/papers/landsberg_2008_geometry_complexity_matmul_bull_ams.pdf`.

Cited in: [docs/lower-bounds.json](docs/lower-bounds.json) (Bläser's
generic LB for ⟨m,m,m⟩, m = 2..32).


---

## [76] <a name="76-smirnov-2022"></a>smirnov-2022

*Alexey Vladimirovich Smirnov 2022 — non-commutative `⟨4,4,9⟩=104`.*

```bibtex
@techreport{smirnov-2022,
  author      = {Smirnov, Alexey Vladimirovich},
  title       = {Bilinear algorithm {$\langle 4,4,9\rangle = 104$} for matrix
                 multiplication: an irreducibly irrational solution of the Brent system?},
  institution = {ResearchGate (technical report)},
  month       = oct,
  year        = {2022}
}
```

Source for the catalog's `⟨4,4,9⟩ = 104` scheme, which we ingested via the
FMM-Lille Maple mirror (filename `fmm_lille-4x4x9_m104_a1425.json`). Per the
FMM-Lille per-format page <https://fmm.univ-lille.fr/4x4x9.html>, the scheme is
originally **Smirnov 2022**, not an FMM discovery — the on-disk `source` stays
`fmm-lille` (the importer) and the origin is recorded in the scheme's `notes`
(we no longer carry a separate `attribution_for_rank` field).

> **Disambiguation**: there are two distinct Smirnov Oct-2022 ResearchGate
> reports — this `⟨4,4,9⟩=104` one, and a separate `⟨4,4,6⟩=73` one
> (`Smirnov:2022aa` in `references/fmm-lille-biblio.json`). Don't conflate them.
>
> Exact ResearchGate URL/DOI [?] — to cross-check; the FMM-Lille page above is
> the verified pointer.

Cited in: the `⟨4,4,9⟩=104` scheme's `notes` (origin pointer).

---

## [80] <a name="80-alekseev-smirnov-2013"></a>alekseev-smirnov-2013

*Alekseev & Smirnov 2013 (**in Russian**) — exact and border ("approximate")
bilinear complexity of `⟨4,2,2⟩` and `⟨2,2,2⟩`.*

```bibtex
@article{alekseev-smirnov-2013,
  author   = {Alekseev, V. B. and Smirnov, Alexey Vladimirovich},
  title    = {On the exact and approximate bilinear complexities of
              multiplication of {$4\times2$} and {$2\times2$} matrices},
  journal  = {Sovremennye Problemy Matematiki (Contemporary Problems of Mathematics)},
  number   = {17},
  pages    = {135--152},
  year     = {2013},
  language = {russian},
  doi      = {10.4213/spm47},
  note     = {In Russian. Math-Net.Ru: mathnet.ru/spm47. English translation
              in Proceedings of the Steklov Institute of Mathematics
              [volume/pages [?] — verify].}
}
```

Independent confirmation of the **exact** (and the border / "approximate")
bilinear ranks for the inner-dimension-2 formats `⟨4,2,2⟩` and `⟨2,2,2⟩` —
i.e. specific small cases of the Hopcroft-Kerr `⟨a,2,c⟩` family (see the
[Hopcroft-Kerr family](#hopcroft-kerr-family-a2c3acmaxac2-caveat) caveat
above). Useful as a second source whenever we cite the HK closed-form
`⌈(3ac+max(a,c))/2⌉` for an inner-2 shape.

> 🇷🇺 **Language: the paper is in Russian.** The DOI / Math-Net / ResearchGate
> links below all point to the **Russian original**; an English translation
> appears in *Proceedings of the Steklov Institute of Mathematics*.

📄 **Local PDF (Russian)**:
[`references/papers/alekseev_smirnov_2013_RU_4x2_2x2_bilinear_complexity_spm47.pdf`](references/papers/alekseev_smirnov_2013_RU_4x2_2x2_bilinear_complexity_spm47.pdf)
— archived from Math-Net.Ru (freely distributed, like
[\[29\]](#29-makarov86) Makarov 1986).

**Access** (Russian original):
- DOI: [10.4213/spm47](https://doi.org/10.4213/spm47)
- Math-Net.Ru: <https://www.mathnet.ru/eng/spm47>
- ResearchGate (Russian): <https://www.researchgate.net/publication/284529885_On_the_exact_and_approximate_bilinear_complexities_of_multiplication_of_42_and_22_matrices>

Cited in: REFERENCES.md (Hopcroft-Kerr `⟨a,2,c⟩` family caveat).

---

## [81] <a name="81-hopcroft-musinski-1973"></a>hopcroft-musinski-1973

*Hopcroft & Musinski 1973 — S₃-duality of bilinear/matmul rank; states and
propagates the Hopcroft-Kerr `⟨p,2,n⟩` formula.*

```bibtex
@article{hopcroft-musinski-1973,
  author  = {Hopcroft, John E. and Musinski, Jean},
  title   = {Duality applied to the complexity of matrix multiplication and other bilinear forms},
  journal = {SIAM Journal on Computing},
  volume  = {2},
  number  = {3},
  pages   = {159--173},
  year    = {1973},
  doi     = {10.1137/0202013}
}
```

Establishes that the (non-commutative) bilinear rank of matrix multiplication is
**invariant under the action of S₃** on the three dimensions (Theorem 6 +
Corollary 7) — i.e. `R(⟨m,n,p⟩)` is the same for all six permutations of
`(m,n,p)`. This is the duality the catalog already leans on (e.g. the
`⟨2,3,3⟩=15` sub-products) and that BCS97 [\[65\]](#65-bcs97) attributes to
"Pan and independently Hopcroft and Musinski".

**Where the `⟨2,n,p⟩` formulas are** — **draft page 76** (physical PDF page 4 of
the local copy), in the "Matrix Multiplication" section right after Corollary 7:

> "… in [3] it is shown that `⌈(3pn + max(n,p))/2⌉` multiplications is sufficient
> for p×2 by 2×n matrix multiplication. It follows that `⌈(3pn + max(n,p))/2⌉`
> multiplications is sufficient for 2×p by p×n matrix multiplication. Since
> `⌈7n/2⌉` multiplications are necessary and sufficient for 2×2 by 2×n matrix
> multiplication [3] it follows that `⌈7n/2⌉` multiplications are necessary and
> sufficient for 2×n by n×2 matrix multiplication. Similarly since 15
> multiplications are necessary and sufficient for 3×2 by 2×3 matrix
> multiplication, 15 multiplications are necessary and sufficient for 3×3 by 3×2
> matrix multiplication."

Here HM73's reference `[3]` **is Hopcroft-Kerr 1971** (our `hk71`). So this paper
is an independent primary statement of the HK `⌈(3pn+max(n,p))/2⌉` bound, plus the
S₃-duality that carries it across all inner-dimension-2 (and dual) formats.
Explicit worked dual theorems (`2×2·2×n`, `2×n·n×2`, …) follow on draft pp. 81–82
(PDF pp. 9–10).

📄 **Local PDF (draft)**:
[`references/papers/hopcroft_musinski_1973_duality_bilinear_forms_draft.pdf`](references/papers/hopcroft_musinski_1973_duality_bilinear_forms_draft.pdf)
— the **draft** version (internal pages 73–87; the published SIAM article is
pp. 159–173, so draft p. 76 ≈ published p. 162). Source mirror:
<https://cr.yp.to/bib/1973/hopcroft-duality-draft.pdf>

Cited in: REFERENCES.md (Hopcroft-Kerr `⟨a,2,c⟩` family caveat), FUTURE_WORK.md.

---

## [82] <a name="82-khoruzhii-2026-lita"></a>khoruzhii2026lita

*Khoruzhii, Gelß & Pokutta 2026 — Local Improvements to Trilinear Aggregation
(LITA): closed-form cubic rank that tightens the Pan trilinear-aggregation
constant.*

```bibtex
@misc{khoruzhii2026lita,
  author       = {Kirill Khoruzhii and Patrick Gel{\ss} and Sebastian Pokutta},
  title        = {Local Improvements to Trilinear Aggregation},
  year         = {2026},
  url          = {https://github.com/khoruzhii/lita}
}
```

Gives a field-independent closed form for the non-commutative rank of the cubic
matmul tensor `⟨N,N,N⟩` via locally-improved trilinear aggregation:

- **N even:** `Rₑ(N) = N³/3 + 15N²/4 + 29N/3 + 7 = (4N³ + 45N² + 116N + 84)/12`
- **N odd:**  `Rₒ(N) = (4N³ + 57N² + 14N − 15)/12 − ⌊3(N−1)/8⌋`

Both branches are integer-valued and defined only for **`N > 18`** (`N ≥ 19`;
the generators reject smaller dimensions). The trilinear constant beats dense /
recursive schemes from there up — odd N already wins at `N=19`, even N around
`N≥26`. These are exactly the values FMM-Lille's *index* reports
for the large cubic formats (e.g. `R⟨21,21,21⟩ = 5198`, `R⟨23,23,23⟩ = 6586`,
`R⟨25,25,25⟩ = 8196`, `R⟨27,27,27⟩ = 10045`, …) — and the reason a whole band of
large-cubic shapes appeared "WORSE" in the FMM cross-check before this was wired
in. The construction is non-commutative, so each value is a valid `K⟨N,N,N⟩`
rank for any field `K`.

**Field**: **Q-native** (rational factor matrices with denominators divisible by
12, e.g. ±1/12 for ⟨21³⟩), hence valid over `Q ⊂ R ⊂ C` but NOT F2/F3
(`gcd(12,2)=2`, `gcd(12,3)=3`). Non-commutative. Emitted for the char-0 fields R
and C in `docs/derived-from-cited-bounds.json` (gated on beating each field's
direct catalog). Wired in `LitaTrilinearAggregation`; the companion flip-graph
repo is `github.com/khoruzhii/flip-cpd` (Khoruzhii–Gelß–Pokutta, ISSAC 2026).

Rather than importing the (large) factor matrices, a follow-up ports the Maple
generators (`scripts/KGP2026_{odd,even}.mpl`) to Java as a `TA_lita` lineage op
that materialises the explicit U/V/W on demand (for verification / bud-structure)
— a self-contained "derive, don't import" realisation.

> **Update 2026-09-30 — the repo moved well past the June generator we ported.**
> The authors (now Kirill Khoruzhii, **Luzian Serafin**, Patrick Gelß & Sebastian
> Pokutta; the README's bibtex adds Serafin) pushed "LITA3 … LITA7 odd"
> constructions through August–September 2026 (last commit 2026-09-24) and
> publish **explicit rational schemes** `schemes/{N}x{N}x{N}_r{R}.npz`
> (format `fmmp.qcsr.v1`, CSR numerators/denominators) for every
> **13 ≤ N ≤ 32**, at
> `R_even(N) = N³/3 + 3N² + 37N/6 + 5` (`scripts/lita.py`, even N ≥ 8) and
> `R_odd(N) = N³/3 + 7N²/2 + 14N/3 − 11/2` (`scripts/lita_odd.py`, odd 9 ≤ N < 32):
> 13³=1379, 14³=1594, …, 21³=**4723** (the June formula: 5198), 27³=9233,
> 31³=13433, **32³=14197 (ω ≈ 2.75866**, below Schwartz–Zwecher's N=44
> exponent 2.77320). FMM-Lille's index adopted them in 2026-09 (every cube head
> cites the repo; the non-square members inherit by `Proj`), which is what
> pushed ~530 shapes below our catalog at once. **Imported 2026-09-30** as
> `known/section{N}/{N}x{N}x{N}-r{R}-khoruzhii_2026-*.json`
> (`source: "Khoruzhii 2026"`, `discovery: true`) through `ImportKhoruzhiiLita`
> + the Python-free `io.NpzSchemeReader`. These files are **hash-stamped stubs**
> on the data-backed lineage atom `TA_lita_npz(n=N)`, not explicit matrices: the
> coefficients stay in the upstream archives, vendored unmodified under
> `src/main/resources/catalog/external/khoruzhii-lita/` (12 MB; 32³ alone is 117 MB as
> canonical JSON, above GitHub's file limit), and `LineageReplayer` rebuilds the
> scheme from them on demand. The gate is size-aware (exact
> BigInteger proof where the term count fits — 13³/15³/17³ — spot-check tier
> otherwise; the `verification` field says which). Every scheme has even
> denominators → `fields_not [F2]`; F₃ is verified exactly for 14³ and 15³
> (`fields [F3,Q,R,C]`), ruled out by a denominator divisible by 3 on most
> others, and left unclaimed where the dense mod-3 check exceeded the import
> budget (20³, 21³, 26³, 27³, 32³ — `notes` says so). Our
> `LitaTaConstruction` / `TA_lita` stubs (N ≥ 19, the June formula) are now
> superseded on every cube; porting `lita.py` / `lita_odd.py` is the
> "derive, don't import" follow-up.

Cited in: REFERENCES.md, `LitaTrilinearAggregation`, `LitaTaConstruction`,
`GenerateDerivedBounds`, `ImportKhoruzhiiLita`, `LitaNpzCubes`, the 20 stubs,
`src/main/resources/catalog/external/khoruzhii-lita/README.md` (provenance + the open
licence question), `docs/catalog.js` (source → [82]).

---

## Scheme provenance policy (composition chains)

When a scheme on disk is a simple **Kronecker product** (or other
trivial composition) of previously-known schemes, its `source` field
should resolve to the **underlying contributing papers** — the
"leaves" of the composition tree — not the composer.

When a scheme requires **non-trivial analysis** (paired sub-products,
recursive composition with addition processing, asymmetric padding),
the analyzer is also recorded.

Example: `⟨6,6,12⟩=280` is `⟨2,2,2⟩=7 (Strassen) ⊗ ⟨3,3,6⟩=40 (Smirnov)`.
Source attribution: `Strassen 1969 + Smirnov 2013` (no analyzer
attribution because the Kronecker product is trivial). Distinguish
from `⟨14,14,14⟩=1720` which requires Pan pair-product on 3 cyclic
pairs — that's `Strassen 1969 + Perminov ⟨7,7,7⟩=250 + Pan
pair-product 1978; composition by solven-strassen 2026 (Pan pair
realisation in `PanPairProduct`)`.

For complex Sedoglavic/DIS09-style multi-step compositions (e.g.
⟨18,18,18⟩=3200 reported by Sedoglavic's `fmm_digest` and reproducible
via Strassen[9,9]³ + Pan pair on cyclic ⟨9,9,9⟩ triples), the
analyzer is attributed (Sedoglavic / DIS 2009 / solven-strassen) in
addition to the leaf bases.

Concretely the catalog JSON should grow two fields:
- `leaf_sources`: list of contributing leaf-scheme attributions
- `composition_analyzer`: optional paper/tool that did the
  non-trivial assembly

(Schema migration tracked separately; see task #44 "construction
lineage" which subsumes this provenance work.)

---

## How to add a new reference

1. Append to the index table above with the **next available number**.
2. Add a `## [N] <a name="N-key"></a>key` section below in chronological
   order.
3. Paste a `bibtex` code block — required for every entry.
4. Annotate: what the work proves / contains, and **what field/setting
   it applies to** (every matmul-rank claim must name its field — see
   `memory: feedback-state-field-explicitly`).
5. Add a "Cited in" line listing the consuming MDs.

If the BibTeX detail is uncertain (you have only an arXiv ID, the
volume isn't published yet), mark the affected fields with `[?]` —
better an honest placeholder than fabricated data.
