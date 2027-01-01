# MMC — Matrix Multiplication Catalog

**📝 Paper on arXiv: <https://arxiv.org/abs/2606.13408>**

**🌐 Live catalog browser: <https://www.solven.eu/matmulcatalog/>**

**📄 Download latest paper PDF: <https://raw.githubusercontent.com/solven-eu/matmulcatalog/paper-pdf/paper.pdf>** — rebuilt on every push to `master` by the [`paper`](.github/workflows/paper.yml) workflow.

A research-grade catalog and exploration toolchain for **fast matrix
multiplication algorithms** — bilinear tensor decompositions for `⟨n,m,p⟩`
matmul. Combines a verified-on-disk algorithm corpus (~2,400 schemes spanning
Strassen 1969 → AlphaEvolve 2025), composition tools that drive `⟨32,32,32⟩`
from small base algorithms, and a SAT pipeline for over-rank certification.

## Scope: rank first, additions second

The primary objective of this work is **multiplication rank** for *small*
matrices — the number of multiplications `r` in a bilinear scheme for
`⟨n,m,p⟩`, currently `max(n,m,p) < 32`. That is the number the catalog is
organised around and the axis on which we track the state of the art.

**Additions are a secondary objective.** We do look into the additive
complexity of a scheme — and we track improvements on it (fewer
additions for the same rank is a real, citable result) — but it is not
the main axis of this catalog. Concretely:

- For schemes where we compute one, we publish a **straight-line program
  (SLP)** with a small addition count.
- These addition counts are almost always **upper bounds**, not proven
  minima: our SLP minimiser is a greedy, cancellation-free heuristic
  (see the *Optimality discipline* note in `CLAUDE.md` — `min_additions`
  is a `bound`, not an optimum). Treat a published addition count as
  "≤ this many additions", never as "the minimum".

**Tooling for evaluating / reducing an SLP.** If you want to verify or
improve the addition count of a scheme, several external projects help
(and go well beyond our greedy heuristic):

- [github.com/werekorren/fmm_add_reduction](https://github.com/werekorren/fmm_add_reduction)
  — additive-complexity reduction for known fast-matmul schemes.
- [github.com/dronperminov/ternary_addition_reducer](https://github.com/dronperminov/ternary_addition_reducer)
  — addition reduction for ternary `{-1, 0, +1}` schemes (Perminov; see
  arXiv:2512.13365 in [REFERENCES.md](REFERENCES.md) [78]).
- [github.com/jgdumas/plinopt](https://github.com/jgdumas/plinopt)
  — Dumas et al.'s linear/bilinear-program optimiser. **Not limited to
  ZT/ternary** — it handles general (e.g. rational) coefficients, so it
  is the broadest of the three.

## Real-life cases

A low-rank scheme saves **multiplications**. It pays for that with extra **additions**,
less regular data access and, in floating point, a weaker error bound. It is therefore
worth it only where one multiplication of two entries costs much more than an addition.
This is rarely the case where most matrix products are computed today.

**Numerical libraries (BLAS): the classical algorithm wins at small sizes.**
[OpenBLAS PR #6330](https://github.com/OpenMathLib/OpenBLAS/pull/6330) (merged 2026-12)
speeds up single-precision products up to 64³ on AMD Zen by 1.2×–2.8×. It was suggested
to us as a possible use of the catalog's small schemes. It is not one: the kernel
(`kernel/x86_64/sgemm_small_kernel_nn_zen.c`) performs exactly `M·N·K` multiplications.
Every fused multiply-add takes a plain `A` column and a broadcast `B` entry; no input is
ever combined before a product; its only vector additions merge the even-`k` and odd-`k`
partial sums of one dot product, a latency trick. All of the speed-up is engineering:
register tiles, unrolling, broadcasts, masked tails. (One credited
competition entry mentions a "Winograd" step at N=64; it is not in the merged code.)

Why fast schemes lose there:
- **A multiplication is not more expensive than an addition.** One fused multiply-add
  instruction does both, at the same throughput as an addition. Saving a product saves
  nothing unless it also saves the addition.
- **Small products are bound by memory and scheduling**, not arithmetic. Keeping
  operands in registers and caches matters more than the operation count.
- **Additions are not free.** At one level, a scheme of rank `r` for `⟨n,m,p⟩` replaces
  `n·m·p` multiply-adds by `r` block products plus the scheme's linear maps. For a small
  format the saving (`⟨2,2,2⟩`: 8 → 7) is smaller than the added work.
- **Floating-point error grows.** Fast schemes have a weaker (normwise rather than
  componentwise) error bound than the classical product, which numerical libraries avoid.

Where they do help in floating point is **recursively, on large matrices**: one or two
levels of a scheme above a tuned classical kernel. See the reference implementations in
[arbenson/fast-matmul](https://github.com/arbenson/fast-matmul), and AlphaTensor's
hardware-specific algorithms ([12] in [REFERENCES.md](REFERENCES.md)).

**Exact arithmetic: where entry multiplication *is* the bottleneck.** In computer algebra
(Mathematica, Maple, Magma, FLINT, LinBox / FFLAS-FFPACK…), matrix entries are often
expensive objects, and multiplying two of them costs far more than adding them:
- **polynomials** of degree `d`: an addition is `O(d)`, a product quasi-linear (FFT-based) at best and
  `O(d²)` for schoolbook sizes;
- **big integers and rationals**: same asymmetry, and it grows with the size of the
  numbers;
- **matrices over extension fields, or block matrices**: one "entry" product is itself a
  matrix product.

There, every multiplication a scheme saves is a real saving, even for small formats, and
the extra additions are cheap. Exact rings also have no rounding error to worry about.
Finite-field linear algebra libraries already apply Strassen–Winograd for this reason.
The catalog's schemes are the natural next step: a matrix of polynomials, for example, is
a small format whose entry products dominate the cost.

The catalog's own constraints for such uses:
- **Pick the scheme by field.** A rational scheme with denominator 2 does not work modulo 2
  (`fields[]` says which fields each scheme is valid over).
- **Entries that commute** (scalars, polynomials) also admit commutative schemes, such
  as Waksman's or Rosowski's (`"commutative": true`). Blocks that do not commute
  (matrices) need a non-commutative scheme.
- **Prefer few additions.** The additive cost (`additions`, `min_additions`) matters once
  the multiplications are cheap enough relative to additions.

We know of no software that uses the catalog's schemes in this way yet. Please tell us
(an issue is fine) if you do.

## Attribution of composed schemes

Most of the catalog's schemes are **composed**: built from smaller schemes by Kronecker products,
concatenation along an axis, block recombination (even or uneven), padding and projection. **We do not
attribute composed schemes to a first discoverer**, ours included. The history does not allow it:
- many compositions are common knowledge, rediscovered by anyone who applies the rules;
- Drevet, Islam and Schost computed many more than their tables list;
- FMM-Lille derives many ranks without saying which were new;
- this catalog has produced many more without checking which were already known.

So a derived scheme here says *how* it is built (its lineage), never *who* built that rank first. Authors
who know they were first for a composed rank are free to say so in their own publications.

Explicit schemes found by a search (flip graphs, SAT, reinforcement learning, numerical
optimisation…) are different: each one carries its source, and `discovery` / `attribution_for_rank`
when it merely re-found a known rank (see `CLAUDE.md`).

**People who have worked on the composition approach.** This list is in the spirit of FMM-Lille's main
page. The references are in [REFERENCES.md](REFERENCES.md); please tell us whom we missed.
- Drevet, Islam and Schost (2009–2011): systematic tables of composed schemes up to ⟨30,30,30⟩ [10].
- Alexandre Sedoglavic: padded Kronecker products (⟨7,7,7⟩=250, 2017), and the FMM-Lille catalog's
  derived entries [17, 21, 72].
- This catalog: recursive materialisation with Kronecker products, concatenation and uneven
  recombination [30].
- Marcos Adriano: explicit schemes from FMM-Lille's own recipes [89].
- ZortexHQ (KwunHei Tsang): uneven block substitution of known schemes into an outer scheme [98].
- [Aviv Orly](https://scholar.google.com/citations?user=yOUFwGAAAAAJ): uneven recombination over new outer bases, followed by product-saving steps [99].

## Lineage: how a scheme is built, and why the catalog is a DAG

Most schemes in the catalog are not stored as matrices. They are **stubs**: a JSON file
with a `lineage` (a recipe) and no `u`/`v`/`w`. `LineageReplayer` rebuilds the matrices
on demand by running the recipe. A scheme's identity is its **content hash**, the hash
of the replayed matrices, so two recipes that build the same matrices are the same scheme.

**A lineage is an expression tree.** Internal nodes are the derivation operators:
`KronProduct`, `ConcatCols` / `ConcatRows` / `SumInner` (the three block sums),
`Project` (restrict to sub-blocks and drop dead products), `Recombination` (a base
scheme whose products are replaced by sub-schemes of uneven block sizes),
`SerendipitousProduct` (bud sharing), and the orientations `OrientAs` / `Transpose` /
`AxisPermute`. Leaves are `Atom`s. A real stub, ⟨4,16,19⟩ of rank 796 (`lineage_compact`
`R[2x4x4; 2,2 | 4,4,4,4 | 5,4,5,5]`):

```json
{"op": "Recombination",
 "base":   {"op": "Atom", "ref": "2x4x4@a4ed740…"},
 "allocA": [2, 2], "allocB": [4, 4, 4, 4], "allocC": [5, 4, 5, 5],
 "leaves": [{"op": "Atom", "ref": "2x4x5@6216e15"}, {"op": "Atom", "ref": "2x4x4@8e5986a"}]}
```

**What a leaf can be** (`LineageReplayer.classifyLeaf` is the single grammar; the replay,
the audits and the cycle check all use it):

| Leaf | Example | Resolves to | Stable over time? |
| --- | --- | --- | --- |
| Pin to content | `2x4x5@6216e15` | the file whose matrices have that hash | yes |
| Pin to a stub | `2x4x4@8e5986a`, hash of a stub | that stub, **replayed in turn** | yes: it pins the stub's *lineage* |
| Upstream pin | `Upstream(repo=…,commit=<40 or 64 hex>,path=…,sha256=…)` | the author's file at that commit (local cache, then the origin, then our `solven-eu` fork), checked byte for byte | yes |
| Built in code | `naive-2x2x3`, `Strassen<2,2,2>=7`, `DIS09Lemma4(n=26)` | a constructor | yes |
| Bare shape (retired) | `4x4x4` | the catalog's best ⟨4,4,4⟩ *today* | **no**: it moves with the catalog |

Bare shapes were how stubs used to be written. They made replays drift: a stub's recorded
rank went stale when the best ⟨4,4,4⟩ changed under it. In 2026-12 `FreezeLineageLeaves`
pinned every moving leaf of every stub (5 234 stubs, 12 906 leaves) to the exact content it
replayed to that day, writing only when the replay's hash was unchanged.

**Across files, the catalog is a directed graph, and it must be acyclic.** A pin to a stub,
or a shape leaf whose best is a stub, makes a replay *descend into another file*. Those
descents are the edges of a graph over files. A cycle (A's recipe needs B, B's needs A)
means the replay never ends. Worse, the replayer's fallback for an unreplayable best stub
then quietly substitutes a worse scheme (⟨28,28,28⟩ replayed at 10 550 instead of 9 846,
2026-10-18). Cycles can hide behind orientations: ⟨26,29,28⟩ once referenced ⟨26,28,29⟩,
which the lookup maps back to the same file. That is why the graph is computed through the
lookup, never from the ref strings. The guards:

- the materialiser checks acyclicity before writing a stub;
- `LineageReplayer` throws on re-entering a file already on its replay path;
- **`TestLineageDagAcyclic`** builds the whole graph (`LineageGraph`, with the replayer's own
  edges) on every test run and fails on any cycle; `DetectCyclicStubs` (`docs.verify`)
  reports and, with `--delete`, removes the stubs on or reaching a cycle;
- the scheduled `VerifySchemes --check=rank` replays every stub and compares the result with
  the recorded rank (a stub's `m` is a snapshot of its replay; `RestampStubRanks` repairs
  drift).

Pin stubs (imported schemes kept upstream) are leaves of this graph: their recipe is the
author's own file, so they never point back into the catalog.

## Documentation map

### Survey + reference (start here)

- **[Catalog browser](https://solven-eu.github.io/matmulcatalog/)** (GitHub Pages)
  — interactive UI: filter the 2,300+ scheme catalog by field, max-dimension,
  source, shape; links straight to each scheme's JSON. Source under
  [docs/](docs/).
- **[INTRODUCTION.md](paper/theory/INTRODUCTION.md)** — gentle introduction for
  readers with no prior background. Covers what a matrix is, what
  matmul is, why anyone cares about saving multiplications, Strassen's
  1969 discovery, divide-and-conquer recursion, fields vs rings,
  commutativity, and how the two interact with recursive matmul.
- **[SMALL_MATMUL_CATALOG.md](paper/theory/SMALL_MATMUL_CATALOG.md)** — narrative
  per-format synthesis: who/when/source, recursive composition framework,
  AlphaEvolve / AlphaTensor / Perminov sources.
- **[COVERAGE.md](generated/COVERAGE.md)** — auto-generated coverage matrix
  (format × field → ✓ verified scheme / 📄 literature only / —). Sections
  organized by `max(n,m,p)`; regenerated by `CoverageMatrixGenerator`.
- **[OMEGA_HISTORY.md](paper/theory/OMEGA_HISTORY.md)** — per-field timelines of ω
  improvements and small-format rank evolution.
- **[RANK_KNOWLEDGE.md](paper/theory/RANK_KNOWLEDGE.md)** — theoretical rank/border-rank
  bounds; cross-field transfer rules (§1.2bis).
- **[REFERENCES.md](REFERENCES.md)** — central bibliography (numbered
  `[1]..[N]`, BibTeX blocks, per-entry annotations and back-links).
- **[NEW_BOUNDS.md](research/NEW_BOUNDS.md)** — strict improvements over
  DIS09 Tables 3 (NC) & 4 (commutative) that this repository establishes
  via its multi-base + Pan TA + paired-subproducts pipeline. 4 NC + 14
  commutative wins as of 2026-05-28.
- **[SEARCH_STRATEGY.md](paper/theory/SEARCH_STRATEGY.md)** — methodology for the
  multi-layer (multi-base × S₃ symmetry × Pan TA × paired sub-products
  × balanced/unbalanced enumeration) bound-search pipeline. Includes
  how to re-run, how to materialise a bound into a verified scheme,
  and the prioritised list of extensions to find more.
- **[references/fmm-lille-discrepancies.md](references/fmm-lille-discrepancies.md)**
  — comparison of our `schemes/` ranks against fmm-lille's best-rank
  table (5,426 formats): where we're sub-optimal, where we're better
  (mostly F₂-specific via AlphaTensor), where we're missing entries.
- **[references/case_studies/makarov_1986_recovery.md](references/case_studies/makarov_1986_recovery.md)**
  — concrete worked example of the *why* of this catalog: how a
  cited, useful, never-superseded-for-33-years algorithm
  (Makarov 1986 `⟨3,3,3⟩=22` commutative) became practically
  inaccessible through a chain of paywall + language + thesis
  archival + transcription-typo barriers, and what it took to put
  it back into circulation as a verifiable JSON file.

### Research methodology

- **[SOLVING_STRATEGIES.md](paper/theory/SOLVING_STRATEGIES.md)** — strategy menu for
  rank-search work: systematic (symmetry-quotiented, pruned) enumeration,
  ALS, SAT, gradient, RL. Phased plan for the SAT pipeline.
- **[TRILINEAR_AGGREGATION.md](paper/theory/TRILINEAR_AGGREGATION.md)** — how fast
  matmul algorithms for one format are derived from another: pure
  Kronecker vs naïve block split vs padded Kronecker (Sedoglavic 2017 /
  AlphaTensor); worked `⟨7,7,7⟩` example; when padding can be worse;
  the "must-have" trivial-base schemes.
- **[STRASSEN_AS_EQUATIONS.md](paper/theory/STRASSEN_AS_EQUATIONS.md)** — `⟨2,2,2⟩` as
  a system of polynomial constraints.
- **[RANK_3X3_SEARCH.md](research/small-rank-search/RANK_3X3_SEARCH.md)** — search-space mechanics
  for `⟨3,3,3⟩`.
- **[RANK_5_SEARCH.md](research/small-rank-search/RANK_5_SEARCH.md)** — `⟨5,5,5⟩` notes.
- **[SYMMETRIES.md](paper/theory/SYMMETRIES.md)** — the symmetry group of the matmul
  tensor + quotient strategies.
- **[REVIEW.md](paper/theory/REVIEW.md)** — review notes / TODOs.
- **[ROADMAP.md](ROADMAP.md)** — prioritized open work items
  (catalog expansion, stabilizer integration, fmm-lille biblio import,
  Phase 1.6/2 SAT runs, ω-history backfill).

## Two repositories: code here, schemes in `matmulcatalog_schemes`

The scheme files (1.1 GB, ~13.5k JSON) and the third-party archives live in
[solven-eu/matmulcatalog_schemes](https://github.com/solven-eu/matmulcatalog_schemes), mounted
here as a git submodule at `src/main/resources/catalog/` (`schemes/`, `external/`, `frontiers/`,
`intermediate_binaries/`). This repository holds the code, the catalog page (`docs/`), the paper
and the notes.

```bash
git clone --recurse-submodules https://github.com/solven-eu/matmulcatalog.git
# existing clone:
git submodule update --init
```

Each commit here pins one commit of the schemes, so code and catalog stay reproducible together.
The 3-hourly sync commits imported schemes to `matmulcatalog_schemes` and then advances the
pointer here; the daily regeneration also advances it, so a PR merged in the schemes repository
reaches the catalog page within a day.

### History before 2026-12-12

When the schemes moved out (2026-12-12), this repository's history was rewritten to drop them,
so every commit id from 2026-06-16 onward changed. The **original history**, with every commit id
cited elsewhere (contributors' provenance, issues, papers), is frozen in
[solven-eu/matmulcatalog-archive](https://github.com/solven-eu/matmulcatalog-archive)
(read-only; PR heads under `pr/N`). Clones made before that date must be re-cloned.

## Code layout

### `io.cormoran.strassen.v3.catalog` — algorithm catalog + tooling

- `KnownAlgorithm` / `KnownAlgorithmCatalog` — curated literature claims.
- `SchemeIO` — read/write Perminov-style (dronperminov GH repo) JSON for verified factor
  matrices. Auto-detects dense / sparse / reduced / complex formats; auto-
  selects sparse output for `max(n,m,p) ≥ 9` (~5× smaller).
- `MatrixJsonFormatter` — Jackson-3-backed JSON pretty-printer with
  matrix-friendly rules (arrays-of-primitives inline; compound vertical).
- `Compose` / `Compositions` — Kronecker composition of catalog schemes
  (`Strassen³ → ⟨8,8,8⟩=343`, `AlphaTensor² ⊗ Strassen → ⟨32,32,32⟩=15,463`, ...).
- `Recombination` — Java port of DeepMind AlphaTensor's allocation-search
  recombination, both rank-only (`recombine`) and constructive (`construct`).
- `CoverageMatrixGenerator` — auto-generates [COVERAGE.md](generated/COVERAGE.md).

### Other v3 packages

- `io.cormoran.strassen.v3` — core types (`BilinearAlgorithm`,
  `NonCubicBilinearAlgorithm`, `ComplexNonCubicBilinearAlgorithm`,
  `Verifier`) and hand-built reference algorithms (`Strassen7`,
  `Laderman23`).
- `io.cormoran.strassen.v3.sat` — SAT/SMT encoding pipeline for matmul
  rank search (`Z2CnfEncoder`, `SatMatmulPipeline`, bridges to SAT4J /
  kissat / cryptominisat / BreakID).
- `io.cormoran.strassen.v3.benchmark` — performance harness for solver
  strategies (per-run artifact directories, CSV+MD roll-ups,
  per-strategy timeouts).

### `tools/` (Python)

- `import_alphaevolve.py` — pulls `mathematical_results.ipynb` from
  google-deepmind/alphaevolve_results, verifies upstream, writes
  Perminov-style JSON.
- `import_alphatensor.py` — converts `factorizations_f2.npz` /
  `factorizations_r.npz` from google-deepmind/alphatensor.
- `ImportPerminovSchemes.java` (`docs.migrate`) — bulk-download scheme
  factor matrices from github.com/dronperminov/FastMatrixMultiplication,
  filtered by max-dim. Replaces the former `import_dronperminov.py`.
  The methods/results behind that repo are published in Perminov's
  papers — see [REFERENCES.md](REFERENCES.md) entries
  [\[75\]](REFERENCES.md#75-perminov-2026-arxiv) (arXiv:2603.02398),
  [\[77\]](REFERENCES.md#77-perminov-2025-metaflip) (arXiv:2511.20317),
  [\[78\]](REFERENCES.md#78-perminov-2025-additive) (arXiv:2512.13365),
  [\[79\]](REFERENCES.md#79-perminov-2025-3x3-a58) (arXiv:2512.21980).

### `src/main/resources/catalog/schemes/section{N}/` — verified factor matrices

~7,300 algorithm scheme files organized into `section{N}` by `max(n,m,p)`,
e.g.:
- `section2/strassen-2x2x2_m7_a18.json` — Strassen (hand-coded)
- `section3/laderman_1976-3x3x3_m23_a98.json` — Laderman
- `section4/alphatensor_F2-4x4x4_m47_a340.json` — AlphaTensor F₂
- `section4/alphaevolve-4x4x4_m48_a1264.json` — AlphaEvolve complex
- `section8/derived_recursive-8x8x8_m336.json` — derived

**Filename convention** (task #173): `{source}-{n}x{m}x{p}_m{rank}[_a{additions}].json`
— `_` separates tokens *within* the source (`fmm_lille`, `perminov_ZT`,
`rosowski_2019_thm2`), `-` separates source *from* shape; `_m{N}` is the
rank (multiplications), `_a{N}` the addition count. Field markers live in
the JSON `fields[]`, not the filename.

#### JSON scheme format

All parsing/serialisation lives in one class:
[`SchemeIO`](src/main/java/eu/solven/matmul/catalog/SchemeIO.java)
(matrix-friendly pretty-printing in
[`MatrixJsonFormatter`](src/main/java/eu/solven/matmul/catalog/MatrixJsonFormatter.java)).

Common keys:

| Key | Meaning |
| --- | --- |
| `n` | `[n, m, p]` — the shape ⟨n,m,p⟩ (A is n×m, B is m×p, C is n×p). |
| `m` | the **rank** = number of bilinear products. |
| `fields` | the fields the scheme is verified valid over, a subset of `[F2, F3, Z, Q, R, C]` in containment order (task #174/#175). Integer ±1 ⇒ all six; ½-coefficient ⇒ `[Q,R,C]`; AlphaTensor ⇒ `[F2]`. |
| `fields_not` | fields explicitly *excluded* (provenance for narrowing). |
| `commutative` | `true` for commutative-only schemes (Waksman, Rosowski Thm 2/3, Makarov) — these do **not** lift to recursive matmul over a non-commutative ring. |
| `u` / `v` / `w` | **dense** factor matrices (used for small schemes, `max(n,m,p) < 16`). Perminov/dronperminov convention: `u`,`v` are rank-major (`rank` rows × dim cols); `w` uses **column-major** C-flatten (`j·n + i`). Read by `SchemeIO.fromJson`. |
| `u_sparse` / `v_sparse` / `w_sparse` | **sparse** factor matrices (used for large schemes, `max(n,m,p) ≥ 16`, where they save real space). Row-oriented map keyed by product index: `{"0": {"i": [pos…], "c": [coef…]}, …}`. Same `m`/`n` and same col-major-W positions as the dense form; read by `SchemeIO.fromJsonSparse`. |
| `additions` | flat addition count from `(U,V,W)` (also recomputed by `Verifier.additionCount`). |
| `scheduled_additions` | the cheaper count when common sub-expressions are shared (e.g. Strassen-Winograd ⟨2,2,2⟩ = **15** scheduled vs **24** flat). The canonical schedule representation is a straight-line-program array (`schedule[]`, planned — see tasks #189/#190). |
| `multiplications` / `elements` | human-friendly Perminov-style rendering: `multiplications = ["m1 = (a11 + a22)*(b11 + b22)", …]`, `elements = ["c11 = m1 + m4 - m5 + m7", …]`. Generated by `HumanScheme` (flat / unshared form). Emitted into the manifest (`docs/catalog.json` index + `docs/catalog/dNN.json` shards) for small schemes. |
| `lineage` / `lineage_str` / `lineage_compact` | how a composed scheme is built from atoms (Kronecker `⊗`, recombination `R[…]`, concat, axis-flip, permutation). `lineage` is the replayable tree; `lineage_compact` is the one-line display. |
| `source` / `attribution_for_rank` / `discovery` / `year` | provenance: who published the scheme vs who first established the rank bound (`discovery` = N new / R rediscovery, Smith 2002 convention). |

Schemes are end-to-end Java-verified (`Verifier` residual check; small shapes
fully residual-checked, larger load-checked and sampled).

#### Schemes valid over F₂ only (GF(2) certificates)

A scheme that computes the product only mod 2 is a first-class entry: `fields: ["F2"]`,
and `fields_not` lists what its coefficients, as written, refute (typically
`["F3", "Z", "Q", "R", "C"]`: a 0/1 certificate rarely holds mod 3 or over ℤ). It is
never stamped `zt` (ZT is a sub-class of ℤ) and never counts as a ℚ rank. To contribute
such schemes from a repository:

1. Publish them in a layout we read. For 0/1 certificates the compact one is the **hex-mask
   text** (`{n}x{m}x{p}.txt[.gz]`, one product per line, masks `u v w`, A, B and C
   row-major), read by [`Gf2MaskScheme`](src/main/java/eu/solven/matmul/io/Gf2MaskScheme.java);
   [PUBLISHING_SCHEMES.md](PUBLISHING_SCHEMES.md) "Layout 4" has the bit conventions.
2. List them in an index whose rows state their field, e.g. a `shape rank field file sha256`
   TSV with `field` = `GF(2)`.
3. The registry entry (`references/catalogs/upstream-repositories.json`) declares that index
   under `extraIndexes`: `{"path": "index.tsv", "format": "shape-rank-field-tsv", "field": "F2"}`.
   Every declared index is read (`UpstreamExtraIndexes`; an unreadable one is a sync warning,
   never "nothing new"), and every row must state the declared field.
4. `ImportUpstreamSchemeRepos --pin-large` pins each file as
   `Upstream(repo=…,class=F2,commit=…,path=…,sha256=…)` after the exact identity **mod 2**
   (no ℚ gate for this class); the stub's `verification` states the mod-3 and ℤ residuals too.

An integer or rational scheme whose denominators are odd already counts over F₂ (its
`fields[]` holds `F2`); the F₂ axis of the catalog is the union of both.

## Quick-start commands

```bash
# The schemes are a submodule: fetch them first (once per clone).
git submodule update --init

# Run the full test suite (Verifier, SAT pipeline, catalog round-trips, ...).
mvn test

# Regenerate the auto-generated docs after adding/changing schemes.
mvn -q test-compile
CP=$(mvn dependency:build-classpath -q -Dmdep.outputFile=/dev/stdout 2>/dev/null)
java -cp target/classes:target/test-classes:$CP \
     io.cormoran.strassen.v3.catalog.CoverageMatrixGenerator

# Canonicalize JSON formatting after editing schemes (matrix-friendly,
# primitives inline / compound vertical).
java -cp target/classes:target/test-classes:$CP \
     io.cormoran.strassen.v3.catalog.ReformatSchemes

# Spotless for Java / Markdown hygiene.
mvn spotless:check
mvn spotless:apply

# Bulk-import scheme corpora (optional).
python3 tools/import_alphaevolve.py
python3 tools/import_alphatensor.py
mvn -q exec:java -Dexec.mainClass=eu.solven.matmul.docs.migrate.ImportPerminovSchemes -Dexec.args="--max-dim=16"
```

## Contributors

The catalog is maintained by Benoit Chatain Lacelle ([@blacelle](https://github.com/blacelle),
solven-eu). The people below contributed schemes, fixes or reports through this repository's
issues and pull requests. Every imported scheme carries its `source`, `attribution_for_rank`
and `discovery` verdict in its JSON; the per-contribution records live under
[`references/contributions/`](references/contributions/) and the citations in
[REFERENCES.md](REFERENCES.md) (entries 88–92).

| Who | Contribution | Where |
| --- | --- | --- |
| Marcos Adriano ([@marcosadriano27](https://github.com/marcosadriano27)) | Six ℤ⟨2,p,n⟩ schemes at the exact Hopcroft–Kerr formula (task #9, `g ≥ 6`); 22 explicit schemes at FMM-Lille table ranks (the table's own recipes, executed — re-derived here, 13 of them beaten, and ⟨2,4,4⟩=26 registered as a recombination base) | issues [#7](https://github.com/solven-eu/matmulcatalog/issues/7), [#8](https://github.com/solven-eu/matmulcatalog/issues/8); PRs #9, #10; REFERENCES [88], [89] |
| [@sigkillme0](https://github.com/sigkillme0) | Corrected the commutative ⟨2,2,2⟩ entry: rank 6 had been recorded citing Hopcroft–Kerr and Winograd 1971, which prove 7 minimal even with commutativity; replaced by the tight rank-7 result with a regression test — the finding behind the lower-bound cross-check (`TestBoundsVsLowerBounds`) | PR [#5](https://github.com/solven-eu/matmulcatalog/pull/5) |
| Cloudroom Math Campaign ([@matyasstoch](https://github.com/matyasstoch)) | 27 explicit schemes below the catalog's ranks (⟨4,6,15⟩:261, ⟨9,11,11⟩:710, 25 shapes in the 17–32 band); audited `discovery: true`; the Apache-2.0 repository is pulled by the 3-hourly sync | issue [#12](https://github.com/solven-eu/matmulcatalog/issues/12); PR #13; `UpstreamSchemeRepos.CLOUDROOM`; REFERENCES [91] |
| mizopl / we\*star ([@mizopl](https://github.com/mizopl)) | 11 ternary-integer (ZT) rank schemes below the catalog's ZT ranks and 48 addition-reduced straight-line programs — the contribution that made additions a first-class axis; the MIT repository is pulled by the sync | issue [#20](https://github.com/solven-eu/matmulcatalog/issues/20); PR #21; `UpstreamSchemeRepos.MIZOPL`; REFERENCES [92] |
| Merlijn S. Witteveen ([@MerlijnW70](https://github.com/MerlijnW70)) | Explicit ZT schemes ≤ 16 (26 schemes, three any-ring records incl. ⟨11,13,15⟩ and ⟨11,14,14⟩), CC BY 4.0, pulled by the sync from the origin repository | `UpstreamSchemeRepos.WITTEVEEN`; REFERENCES [90] |

Upstream catalogs the sync mirrors — Alexandre Sedoglavic's FMM-Lille index and
`fmm_digest`, Andrey Perminov's `FastMatrixMultiplication`, the KGP LITA cubes
(`khoruzhii/lita`), AlphaTensor and AlphaEvolve — are sources rather than contributors;
their attribution rules are in [CLAUDE.md](CLAUDE.md) ("Distinguish discoveries from
re-discoveries") and the full source table in
[research/RESYNC_PLAYBOOK.md](research/RESYNC_PLAYBOOK.md). The weekly upstream scan files its
own reports (issues #16, #23) under the `upstream-gap` label.

**Contributing a scheme.** Open an issue with the factor matrices (any of the formats
`io.*` reads: our JSON, Perminov's, FMM's Maple, `.npz`) and the field they are exact over.
They go through `ImportContributedSchemes --meta=references/contributions/<x>.meta.json`
(exact proof, random spot check, mod-2 / mod-3 reduction, disk round-trip) and are stamped
`discovery: "TBD"` until a human audits them against the source's own table
(`RestampContributedProvenance`).

**Publishing a repository of schemes** (rather than one issue) is the scalable route: we wire it
into the 3-hourly sync. How to do it, the file layouts and the index file: [PUBLISHING_SCHEMES.md](PUBLISHING_SCHEMES.md). What we expect from it (layout, naming, licence, append-only history)
and how we reference it (pinned commits, `solven-eu` mirror forks): [references/EXTERNAL_SCHEME_REPOSITORIES.md](references/EXTERNAL_SCHEME_REPOSITORIES.md).

## Licence

- **Code** (Java, the catalog page's JS/HTML/CSS, scripts, workflows): [MIT](LICENSE).
- **Our data and documentation** (schemes this project builds, lineage stubs, `docs/catalog.json`
  and the other generated files, the prose): [CC BY 4.0](LICENSE-DATA). Credit
  "matmulcatalog (Benoit Chatain Lacelle and contributors)" with a link to this repository, and
  cite the paper when relevant.
- **Imported schemes keep their upstream licence.** Each file names its origin (`source`,
  `source_scheme_url`), and [REFERENCES.md](REFERENCES.md) gives each source's citation and
  licence. Pinned stubs (`Upstream(...)`) contain no third-party coefficients.
- The **paper** ([arXiv:2606.13408](https://arxiv.org/abs/2606.13408), `paper/`) is CC BY-NC-SA 4.0.

The scope of each licence is in [NOTICE](NOTICE). Contributions (issues, pull requests) are
accepted under the same terms: code under MIT, schemes and data under CC BY 4.0.

## Status

- **2,353 verified scheme files** spanning sections 2 → 16.
- **78/78 unit tests** pass (verifier round-trips for real, F₂, and
  complex schemes; composition correctness; SAT pipeline; recombination).
- **`⟨32,32,32⟩` over F₂ at rank 15,463** — constructed end-to-end from
  AlphaTensor `⟨4,4,4⟩=47` + Strassen `⟨2,2,2⟩=7`, sampled-verified.

For the longer-term direction (publishable / R&D-demonstration catalog
up to `⟨32,32,32⟩`), see
[SMALL_MATMUL_CATALOG.md §7.1](paper/theory/SMALL_MATMUL_CATALOG.md) and
[OMEGA_HISTORY.md](paper/theory/OMEGA_HISTORY.md).
