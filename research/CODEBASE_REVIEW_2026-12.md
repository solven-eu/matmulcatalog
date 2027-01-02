# Codebase review — 2026-12-22

Read-only review of `origin/master` at `3773708` (merge of PR #83). Purpose: decide how to
reorganise the code now that the construction mechanisms are understood, what to delete, and
which contributor techniques to adopt. Evidence is grep- and read-based (no full build, no
catalog iteration); every count below can be re-derived with the commands quoted.

**Collision warning.** The `exact-rationals` worktree has uncommitted changes in
`NonCubicBilinearAlgorithm`, `SparseFactorMatrix`, `Compose`, `SchemeIO`,
`SerendipitousBudProduct`, `Recombination`, `SymbolicVerifier`, `Verifier`. `pin-copies` touches
`docs/VerifySchemes`, `BlockSplitSearch`; `wire-aviv` touches `FieldAwareLookup`, `SchemeIO`,
`Verifier`, `BlockSplitSearch`, `UpstreamSchemeRepos`. **No move or split of those files is
proposed before those branches land.** Every step below is ordered so that the first ones avoid
them.

---

## 0. Summary — top 10 actions

| # | Action | Effort | Why |
|---|---|---|---|
| 1 | Ship exact-rational storage (in flight, `exact-rationals`), then a **rational flip walk** and the fixes behind issue #73 / #71 | L (in flight) + M | 251 exact upstream schemes refused; kjhq-style walks impossible on Q seeds; huge integers silently rounded by `RankRowSchemeJson.coefficient` |
| 2 | **`KrReduce`** (Khatri–Rao null-space reduction) + oblique (α,β) generalisation of `SubstitutionProjection`, as lineage nodes | L | One operator behind Sidebottom, He and Kim's large-band records (e.g. ℚ⟨16,17,17⟩ 2553, ⟨20,21,22⟩ 4897 vs our 5035) |
| 3 | Admit Aviv/Zortex outer bases (⟨3,4,6⟩:54, ⟨2,5,6⟩:47, ⟨4,4,10⟩:115, ⟨3,7,5⟩:79) to the default pool, offer pins as recombination blocks, re-sweep; guard ⟨16,18,19⟩ ≤ 3144 and ⟨4,27,30⟩ ≤ 2010 | S–M | ~1 000 pinned Aviv records become derivable; ⟨16,18,19⟩ prices at 3132; 20 ⟨4,·,·⟩ shapes improve by up to −23 from his ⟨2,·,·⟩ pins (§3A) |
| 4 | **Post-assembly reducer** (`Reduce` lineage node): drop zero products after a change of basis, merge proportional-factor products + DCE, drop products vanishing on restriction | M | 529 of Aviv's 1 237 rows use one of these; also Shukla's cross-component w-sharing |
| 5 | Diagnose why `SerendipitousBudProduct` missed **all 38** Rio Zelaya records (same operator) | S | Cheap; likely a pool/bud-selection gap, potentially a whole family |
| 6 | One lineage/ref grammar: route `BaseUsageStats`, `FieldAwareLookup.classifyLeaf`, `VerifyScheme`, `CatalogKeepClosure`, `ComputeExplicitable`, `RecursiveMaterialiser.hashFromFilename` through `LineageReplayer.classifyLeaf` / `ExactLeafRef`; add a grammar-agreement test | M | CLAUDE.md's "two tools, two grammars" failure mode exists in ≥6 places today (§1.4) |
| 7 | Guard the lookup's manifest fast path against stale `docs/catalog.json` (size/hash check per entry) | S | `FieldAwareLookup.buildIndex` trusts rank/fields from a generated artifact keyed only by path (§4.1) |
| 8 | Collapse the three verify drivers into one (`VerifySchemes`), delete `VerifyScheme`/`CatalogKeepClosure` or wire them | S–M | Three classes each claim to be "the unified" verifier; the one claiming to be the successor is the dead one |
| 9 | Dead-code sweep, phase 1 (high-confidence list, ~6.5k lines: §2.1) + move 59 obsolete `docs.explore` probes and 40 test-tree drivers to an archive | S | Lower cognitive load; several dead classes read filenames, contradicting the content-driven rule |
| 10 | Rewrite README "Code layout"/"Status" (still describes `io.cormoran.strassen.v3`, a `sat` package that no longer exists, `CoverageMatrixGenerator`, "78/78 tests", "2,353 files") | S | First thing a contributor reads is wrong |

Deletion candidates: **~20 high-confidence** main classes or methods (about 3.3k lines), **~30
medium**, **59 obsolete explore probes** (archive), and about 15 of the **40 test-tree drivers**
(the rest are paper-scheme generators to re-home). See §2. The HK-2bc cluster looks dead by grep
but regenerates the committed `constructed/*-hk71-*` files, so it stays (§2.3, §3A).

**Aviv's ⟨2,m,n⟩ product sharing** is analysed in §3A. Three findings:
- the construction reduces to "search sparse U,W; solve V linearly";
- 209 of his 411 ⟨2,m,n⟩ counts are still below master's best;
- equal-block recombination over his pins already beats master on 20 ⟨4,·,·⟩ shapes, up to −23.

---

## 1. Architecture as it actually is

### 1.1 Size

| Area | Files | Lines |
|---|---:|---:|
| `src/main/java` | 306 | ~72 400 |
| `src/test/java` | 259 | ~25 500 |
| of which `docs.*` drivers | 158 (5 top, 12 generate, 22 verify, 57 migrate, 62 explore) | — |
| test-tree `main()` drivers (no `@Test`) | 40 | 3 785 |

### 1.2 Pipelines and where they live

| Pipeline | Entry points (CI / scripts) | Core classes | Package(s) |
|---|---|---|---|
| **Import / sync** (3-hourly `sync-reference-catalogs.yml`) | `docs.verify.SyncReferenceCatalogs`, `docs.migrate.ImportPerminovSchemes`, `ImportUpstreamSchemeRepos`, `ImportKhoruzhiiLita`, `docs.explore.ProjectFmmGaps --pin-neighbours`, `scripts/sync-upstream-mirrors.sh` | `io.UpstreamPin`, `UpstreamPinStubs`, `UpstreamRepositoryRegistry` (JSON registry, good), `PinNeighbours`, `RankRowSchemeJson`, `NpzSchemeReader`, `Maple*Parser`, `catalog.PerminovKnownAttribution`, `docs.migrate.UpstreamSchemeRepos`, `UpstreamRefusals`, `UpstreamRepoRanks` | `io`, `docs.migrate`, `docs.verify`, `docs.explore`, `catalog` |
| **Lookup** | — | `catalog.FieldAwareLookup` (1 369), `SchemeResolver` (static per-field singletons), `LeafReadCache`, `search.CitedBound`, `RecursiveClosureSota` | `catalog`, `search` |
| **Closure / materialise** | `docs.SchemeSweep` (1 624), `SerendipitousSweep`, `FlipGraphSweep`, weekly `scan-upstream-sources.yml` | `search.RecursiveMaterialiser` (2 456: orchestration + Kron/concat/recombination/projection/serendipitous/TA/LITA builders + persistence + corruption DFS), `recombination.BlockSplitSearch` (1 998: **the strategy DP** `findBestStrategy`, pool building, catalog-rank loading, a `main`), `Recombination`, `RecombinationWithPair`, `AllocationOptimizer`, `search.AssignmentOptimizer` (off by default: `USE_ASSIGNMENT_OPTIMIZER=false`), `KroneckerSplitSearch`, `ConcatSplitSearch`, `RecombinationPoolConfig`, `ProvenOuterBases`, `catalog.SerendipitousBudProduct`/`SerendipitousSearch`, `ProjectionSearch`, `SubstitutionProjection`, `VectorProjection`, `Compose`, `search.MethodCatalog` + `ConstructiveMethod` (TA/LITA/HK formula methods) | `search`, `recombination`, `catalog`, `papers.*` |
| **Lineage** | — | `catalog.Lineage` (1 117; 20-node sealed tree, parse/print/compact), `search.LineageReplayer` (863), `ExactLeafRef`, `catalog.LineageBudInference`, `BaseUsageStats`, `verifiers.LineageVerifier`, `FieldAwareLookup.inferFieldFromLineage` | `catalog`, `search`, `verifiers` |
| **Verification** (daily `verify-catalog.yml`, PR gate) | `docs.VerifySchemes` (`--check=lineage,coefficients,full,rank`) **and** `docs.verify.VerifyAllSchemes` | `verifiers.Verifier` (1 470), `SymbolicVerifier`, `LineageVerifier`; dead successor `docs.verify.VerifyScheme` | `verifiers`, `docs`, `docs.verify` |
| **Docs generation** (daily `regenerate-catalog.yml`) | `GenerateCatalogManifest` (1 421), `GenerateCitedBounds`, `GenerateDerivedBounds`, `GenerateFmmGapReport`, `CompareReferenceCatalogs`, `FmmCrossCheck` | `catalog.KnownAlgorithmCatalog`, `LowerBoundRegistry`, `commutative.CommutativeBounds`, `papers.*Bound` | `docs.generate`, `docs.verify` |
| **SPA** | static | `docs/index.html` (461), `docs/catalog.js` (2 788), `docs/catalog.json` (~7 MB) | `docs/` |
| **Additions** | `MaterialiseAdditionsSlp`, `MaterialiseFreshVarSlps` | `additions.*` (Slp, SlpJson, LinearCircuitMinimizer, SchemeAdditiveComplexity) | `additions` — clean |
| **Flip graph** | `docs.FlipGraphSweep` (unreferenced) | `search.flip.*` (integer-only `FlipScheme`) | `search.flip` |

### 1.3 Placement problems (against CLAUDE.md's own layout rule)

| Problem | Evidence |
|---|---|
| `docs.explore` classes run in production CI | `ProjectFmmGaps` (3-hourly sync **and** weekly scan), `ScanUpstreamSources` (weekly). They are not throwaway. → `docs.sync` or `docs.verify`. |
| "migrate" means two things | 8 `docs.migrate` drivers are live sync/CI steps (`ImportUpstreamSchemeRepos`, `ImportPerminovSchemes`, `ImportKhoruzhiiLita`, `MaterialiseSubstitutionProjections`, `RestampStubRanks`, `ReformatSchemes`, `MaterialiseZT`, `MaterialiseAdditionsSlp`) beside ~36 one-shots. `UpstreamSchemeRepos` / `UpstreamRefusals` / `UpstreamRepoRanks` are library code (registry views), not drivers. `SyncReferenceCatalogs` mutates the catalog but sits in `docs.verify`. |
| `docs.VerifySchemes` at the top of `docs` | CLAUDE.md reserves the top level for engines; it is a verifier. |
| Drivers outside `docs` | `io.ImportFmmLille17`, `io.ImportFmmLille17LRP`, `papers.perminov2025.ImportPerminov58`, `papers.kauers2026.ImportKauers2026Structured`, `papers.waksman1970.VerifyWaksman1970`, `papers.hopcroftkerr1971.GenerateHk2npConstructed`, `search.MaterialiseGaps`, `search.FrontierClosure`, the whole `research` package (`BudBaseFactory`, `BudConstructionDebug`, `MaterialiseBudWins`). |
| Construction operators in `catalog` | `catalog` (30 classes) mixes the data model (`Lineage`, `SchemeIO`, `MatrixJsonFormatter`, `CompactScheme`), lookup (`FieldAwareLookup`, `SchemeResolver`), provenance (`PerminovKnownAttribution`, `KnownAlgorithmCatalog`, `LowerBoundRegistry`) **and** search operators (`SerendipitousBudProduct`, `SerendipitousSearch`, `SerendipityCeiling`, `ProjectionSearch`, `SubstitutionProjection`, `VectorProjection`, `Compose`, `TaFusionExplainer`, `StabilizerDetector`). |
| Strategy brain in the wrong class | `recombination.BlockSplitSearch.findBestStrategy` is the DP over all rules (Kron, concat, recombination, pair-fused, τ, method predictions), plus `defaultPool/extendedPool/rootPool` and `loadCatalogBestRanks*`. 5 `public static volatile` tuning knobs live there (`ALLOC_MAX_NODES`, `USE_ASSIGNMENT_OPTIMIZER`, …) besides `SearchHeuristics`, which was meant to be their single home. |
| 40 `main()` drivers in `src/test/java` | `research/Materialize*` (Waksman, Rosowski, Makarov, SolvenStrassen…), `catalog/MigrateSchemes`, `MigrateToStubs`, `RenameSchemesAddAdds`, `docs/Audit*`, `CoverageMatrixGenerator`, and a **second `ReformatSchemes`** (`src/test/java/eu/solven/matmul/catalog/ReformatSchemes.java`) — which is the one `scripts/mmc.sh format` runs (lines 73/77), not the canonical `docs.migrate.ReformatSchemes` CI uses. |

### 1.4 Duplicated responsibilities (the "two tools, two grammars" risk)

| Question | Implementations | Risk |
|---|---|---|
| "What does this lineage leaf ref resolve to?" | `LineageReplayer.classifyLeaf` (canonical; `AuditLineageRefs`, `ProvenOuterBases`, `FreezeLineageLeaves` delegate) · `FieldAwareLookup.classifyLeaf` (private, field inference) · `BaseUsageStats.HASH_REF` regex `(\d+x\d+x\d+)[@-].*?([0-9a-f]{7})` · `VerifyScheme` / `CatalogKeepClosure` / `ComputeExplicitable` filename regex `^(shape)-r(\d+)-.+-([0-9a-f]{4,})$` · `RepinDanglingLineageRefs` (`@[0-9a-f]{6,}`) · `AugmentOrientAsAxisMaps` (`@[0-9a-f]{4,}`) | Hash length accepted varies 4/6/7; `BaseUsageStats` (feeds the manifest's base-usage stats) and `ProvenOuterBases` (feeds the pool) can disagree on which base a lineage used. This is exactly the `AuditLineageRefs` 17 859-false-positive pattern. |
| "What shape/rank is this file?" | Content (`FieldAwareLookup.buildIndex`, manifest) vs **filename** in `VerifyScheme` (shape + rank), `CatalogKeepClosure`, `ComputeExplicitable` (used by `GenerateCatalogManifest`), `VerifyAllSchemes.weightOf` (old `_r/_m` convention → never matches, ETA weighting silently always 1), `RecursiveMaterialiser.hashFromFilename` (pins a leaf with the filename hash when the body has no `hash`) | Contradicts "filenames are pure labels"; a rename could change a pinned ref written by the materialiser. |
| "Is the catalog valid?" | `docs.VerifySchemes` (CI), `docs.verify.VerifyAllSchemes` (CI, and `VerifySchemes --check=full` says it "subsumes" it), `docs.verify.VerifyScheme` (javadoc: "unified successor to VerifyAllSchemes + CatalogKeepClosure + ComputeExplicitable + rank audit"; **no caller, no workflow**) | Three answers, the newest design unused. |
| "Which bases does the catalog use?" | `ProvenOuterBases` (pool admission) vs `BaseUsageStats` (manifest stats) | Different grammars (above). |
| "Best rank per shape" | `FieldAwareLookup.findRank`, `BlockSplitSearch.loadCatalogBestRanks[ForField]` (deprecated `"R"` overload still used by `GenerateDerivedBounds` ×3, `MaterialiseGaps`), `CitedBound`, `RecursiveClosureSota` | `"R"` default contradicts "sweeps default to Q" for derived bounds. |
| Serendipitous discovery + materialisation | `catalog.SerendipitousSearch` + `docs.SerendipitousSweep` + `docs.migrate.MaterialiseSerendipitousWins` vs `research.BudBaseFactory` + `research.MaterialiseBudWins` | Second path is a 2026-06 one-off. |
| Closure engines | `RecursiveMaterialiser`+`SchemeSweep` (live) vs `search.FrontierClosure` (+`CachedMultisets`, `SchemeTemplates`, 1 071 lines, no caller) vs `search.MaterialiseGaps` (writes old `section{N}/derived_*` paths; `RecursiveMaterialiser`'s javadoc says it subsumes it) vs `search.RecursiveComposition` (tests only) vs `catalog.Compositions` (tests only) | Dead engines confuse anyone looking for "the" closure. |
| FMM-Lille Maple import | `io.ImportFmmLille17` (+`MapleSchemeParser`), `io.ImportFmmLille17LRP` (+`MapleLRPParser`, 403 lines), `docs.migrate.ImportFmmTensorArtifacts` (+`MapleTensorParser`, live via Quantavane), `FixFmmLille`, `tools/import_fmm_maple.py` | Only the tensor path is live. |
| Allocation search | `recombination.AllocationOptimizer` (default) vs `search.AssignmentOptimizer` (flag off by default) | Keep only if a benchmark shows a win; otherwise archive. |

### 1.5 God classes

| Class | Lines | Methods | Natural split |
|---|---:|---:|---|
| `search.RecursiveMaterialiser` | 2 456 | 61 | `MaterialiseOrchestrator` (memo, in-flight, persist, invalidate) · one `Builder` per rule (`KronBuilder`, `ConcatBuilder`, `RecombinationBuilder` incl. leaf-pairs/TA-fusion, `ProjectionBuilder` incl. scatter, `SerendipitousBuilder`, `CubeBuilders` for DIS09/LITA/PanTA) · `LeafRefs` (durable refs, orientation — merge with `ExactLeafRef`) · `StubCorruptionCheck` (`dfsCorruption`, cycle detection) |
| `catalog.SchemeIO` | 2 244 | 85 | `SchemeReader` (dense/sparse/reduced/complex/non-bilinear/stub/pin), `SchemeWriter`, `SchemeHash`, `SchemeFieldTags` (`fieldTags`, `isTernary`, `fieldsContradictedByCoefficients`, `narrowFieldsToCoefficients`). **Wait for `exact-rationals`.** |
| `recombination.BlockSplitSearch` | 1 998 | 50 | `StrategyDp` (`findBestStrategy*`, candidate kinds) → `search`; `RecombinationPools` (`defaultPool/extendedPool/rootPool`, `poolContentKey`) next to `RecombinationPoolConfig`/`ProvenOuterBases`; knobs → `SearchHeuristics`; `main` → `docs.explore`. **Wait for `pin-copies`/`wire-aviv`.** |
| `docs.SchemeSweep` | 1 624 | 16 | 6 `static volatile` mode flags; move flag parsing into a `SweepOptions` record so tests stop mutating statics (blocks `forkCount`-free test parallelism). |
| `verifiers.Verifier` | 1 470 | 66 | `TensorIdentity` (exact/residual), `SpotCheck` (random, Fp), `AdditionCount`, `Rationalize`. **Wait for `exact-rationals`.** |
| `catalog.FieldAwareLookup` | 1 369 | 46 | `CatalogIndex` (buildIndex + manifest fast path), `FieldInference` (lineage → field; merge its `classifyLeaf` with the replayer's), lookup API. |
| `catalog.SerendipitousBudProduct` | 1 104 | 30 | Bud detection (`findBuds`, `GridBud`) vs product assembly vs cost model. **Wait for `exact-rationals`.** |
| `catalog.Lineage` | 1 117 | — | 20 node records + parser + 3 printers (114 `case` arms). Move parser/printers to `LineageCodec`; keep the sealed tree. |

Lineage visitors: `Lineage` (114 arms), `FieldAwareLookup` (40), `LineageReplayer`/`LineageVerifier`/`LineageBudInference` (20 each), `BaseUsageStats` (14). `LineageReplayer` and `LineageVerifier` have no `default ->` (the compiler catches a new node type); `BaseUsageStats` (`default -> null`), `LineageBudInference` (2), `FieldAwareLookup` (1), `Lineage` (2) do. Adding a node type (e.g. `Reduce`, `KrReduce`, `Flip`) will silently fall through there — remove those `default` arms first.

### 1.6 Target layout

```
eu.solven.matmul
  model/          Shape, CanonicalShape, NonCubicBilinearAlgorithm, FactorMatrix, Sparse*, RowMajorFactor,
                  ComplexNonCubic…, NonBilinearAlgorithm, SymmetryTransforms, algebra/*
  lineage/        Lineage (nodes), LineageCodec, LineageReplayer, LeafRefs (= classifyLeaf + ExactLeafRef,
                  the ONE grammar), LineageBudInference, BaseUsageStats
  io/             SchemeReader/Writer/Hash (from SchemeIO), MatrixJsonFormatter, parsers, UpstreamPin*,
                  registry
  catalog/        FieldAwareLookup/CatalogIndex, SchemeResolver, provenance (KnownAlgorithmCatalog,
                  LowerBoundRegistry, PerminovKnownAttribution), CatalogPolicy/Limits
  construct/      one sub-package per rule: kron/, concat/, recombination/, projection/ (Projection,
                  Substitution, Vector, later Oblique + KrReduce), serendipitous/, reduce/ (new
                  post-assembly), flip/, methods/ (ConstructiveMethod + papers.* formula methods)
  closure/        StrategyDp, RecursiveMaterialiser (orchestrator), pools (RecombinationPoolConfig,
                  ProvenOuterBases, RecombinationPools), SearchHeuristics, SearchBudget
  verify/         Verifier pieces, SymbolicVerifier, LineageVerifier
  additions/      unchanged
  papers/         paper constructions only (no drivers)
  docs/           engines: SchemeSweep, SerendipitousSweep, FlipGraphSweep, Sweep2x2x2AllSupports
    sync/         (new) every driver run by sync-reference-catalogs / scan-upstream-sources
    generate/ verify/ migrate/ explore/   as today, with explore = genuinely throwaway
```

### 1.7 Safe sequence of moves

Each step is one PR, behaviour-neutral, guarded by the existing suite. Steps 1–5 touch no file
an in-flight branch edits.

1. **Delete phase 1** (§2.1) and the dead test-tree drivers; fix `scripts/mmc.sh` to call
   `docs.migrate.ReformatSchemes`; drop the stale `docs/VerifyAllSchemes.java` path filters in
   `verify-catalog.yml`/`regenerate-catalog.yml` (redundant with `**`, but misleading). S.
2. **Archive explore**: move the 59 uncalled `docs.explore` probes into an `archive/explore`
   source tree outside the Maven build (or delete; git keeps them). Keep the ones cited as repro
   commands in `research/*.md` or the fmm-gap skill, or rewrite those repro lines. S.
3. **Create `docs.sync`**: move `ProjectFmmGaps`, `ScanUpstreamSources`, `SyncReferenceCatalogs`,
   the 8 live importers/restampers, and `docs.VerifySchemes` → `docs.verify`; update the 4
   workflows + `mmc.sh` + CLAUDE.md layout section. Leave `UpstreamSchemeRepos` until
   `wire-aviv` merges. S.
4. **One leaf grammar**: `BaseUsageStats`, `VerifyScheme`/`CatalogKeepClosure`/`ComputeExplicitable`
   and `FieldAwareLookup.classifyLeaf` delegate to `LineageReplayer.classifyLeaf`; add
   `TestLeafGrammarAgreement` (all classifiers agree on a fixed corpus of refs: pinned 4/6/7-hex,
   bare shape, legacy stem, `naive-…`, `Upstream(...)`, oriented). Remove `default ->` arms in the
   lineage visitors. M.
5. **Verifier drivers**: decide between `VerifySchemes` and `VerifyScheme` (DAG order is the better
   design: `Project` goes big→small); keep one, delete the rest (`VerifyAllSchemes` too, since
   `--check=full` subsumes it). M.
6. After `exact-rationals`: split `SchemeIO` and `Verifier`; replace `denseU/V/W` (283 prod + 126
   test call sites) in the same branch family — not before. L.
7. After `pin-copies`/`wire-aviv`: extract `StrategyDp` and pools from `BlockSplitSearch`, the
   builders from `RecursiveMaterialiser`; move search operators from `catalog` to `construct.*`. L.

---

## 2. Dead code

Method: whole-word grep of each class name over `src/main`, `src/test`, `scripts`,
`.github/workflows`, `tools`, `pom.xml`, `*.md`; comments, imports and `{@link}` do not count as
callers. Classes: **A** no reference anywhere · **B** tests only · **C** `main()` only, run by no
workflow/script · **D** alive. Per package: root D11/B1/A2 · catalog D25/B5 · docs.explore D2/C60 ·
docs.generate D4/C8 · docs.migrate D21/C36 · docs.verify D11/C11 · io D10/C2 · search D22/C2/B1 ·
research D1/C2 · prospective B1.

### 2.1 High confidence — delete

| Item | Lines | Evidence |
|---|---:|---|
| `LinAlg` | 71 | no reference |
| `DenseFactorMatrix` | 91 | only a comment in `RowMajorFactor`; replaced by `SparseFactorMatrix` |
| `papers.waksman1970.Waksman1970Method` | 47 | javadoc import in `MethodCatalog` only; never registered |
| `AnalyticalMaskSearch.multisetKey` (`@Deprecated`) | — | 0 callers |
| `RosowskiBound.commutativeBoundNonBilinearDivFree` (`@Deprecated`) | — | 0 callers |
| `search.FrontierClosure` + `CachedMultisets` + `SchemeTemplates` | 1 071 | comment refs only; superseded by `SchemeSweep` |
| `search.MaterialiseGaps` | 126 | `RecursiveMaterialiser` javadoc: "subsumes MaterialiseGaps"; writes the pre-2026-06 layout |
| `papers.perminov2025.ImportPerminov58` | 181 | zero refs; `ImportPerminovSchemes` is live |
| `research.*` (`BudBaseFactory`, `BudConstructionDebug`, `MaterialiseBudWins`) | 395 | one-off 2026-06; package not in the layout; duplicated by `MaterialiseSerendipitousWins` |
| `io.ImportFmmLille17`, `io.ImportFmmLille17LRP` | 160 | one-shot ⟨17,17,17⟩ imports, superseded by pins |
| test-tree `catalog/ReformatSchemes` (duplicate of the canonical one), `MigrateSchemes`, `MigrateToStubs`, `RenameSchemesAddAdds`, `SparseSmoke`, `ReducedSchemeDiagnostic`, `docs/DebugF2Verify`, `docs/SpotCheckImportedAt`, `docs/Export*`, `commutative/DebugWaksman`, `research/Recheck*` | ~900 | old filename conventions / one-shot debugging; no references |
| `io/TestMapleLRPParserDebug` (only test is `@Disabled`, "diagnostic-only") | — | — |
| 59 `docs.explore` probes with no caller (list in §2.4) | ~7 000 | archive rather than delete when a research note cites them |

### 2.2 Medium confidence — decide

| Item | Lines | Status |
|---|---:|---|
| `docs.verify.VerifyScheme` + `CatalogKeepClosure` | ~700 | dead "successor"; either wire it (preferred design) or delete. `ComputeExplicitable` stays (used by `GenerateCatalogManifest`). |
| `docs.verify.VerifyAllSchemes` | — | live in CI but subsumed by `VerifySchemes --check=full`; its ETA weight regex never matches new filenames |
| `docs.verify` one-shot checkers: `VerifyBand11to16Candidates`, `VerifyConcat3314`, `VerifyGLCandidate`, `VerifySubBlocks`, `FindFallbackRefSources`, `FindRankNonConvexity`, `VerifyOneScheme`, `CompareDenseVsSparseSizes` | — | explore probes in the wrong package |
| `catalog.Compositions`, `search.RecursiveComposition` | 294 | tests only; `Compose` is the live path (README still advertises `Compositions`) |
| `catalog.LineageTrackingLookup`, `SubblockAnalyzer`, `algebra.MatmulProblem`, `algebra.FieldCompliance`, `catalog.StabilizerDetector` | ~690 | tests / test-tree drivers only |
| `isotropy.Isotropy222` + its `@Disabled` test | 333 | tests only |
| `recombination.FrontierRecombination`, `RecombFrontierIO`, `search.BaseFingerprint`, `catalog.SerendipityCeiling` | ~500 | only explore probes call them; `SerendipityCeiling` is a *certified* ceiling — keep if a guard can use it |
| `search.AssignmentOptimizer` | 256 | off by default (`USE_ASSIGNMENT_OPTIMIZER=false`) |
| `prospective.DisjointSumSearch`, `search.KnownTauIdentities` | 686 | τ-track, explicitly prospective; keep only if the τ track is still planned |
| `io.MapleLRPParser`, `MapleSchemeParser` | 713 | only the dead FMM-17 drivers + tests |
| `docs.FlipGraphSweep` | 343 | no reference; **keep** — it is the entry point for the kjhq-style item in §3 |
| `docs.migrate` one-shots that cannot recur: `DropZ2Key`, `MigrateBudToken`, `RegisterGLWin`, `StubDIS09Cubes`, `ReStampFieldsQ` | — | CLAUDE.md keeps migrators re-runnable, but these encode retired formats |
| `docs.generate` drivers with no schedule: `AdditiveComplexityReport`, `EnrichSchemeMetrics`, `GenerateBaseMultisetFrontier`, `GenerateSchemeFrontiers`, `GenerateSourceComparison`, `GenerateTaFamilyComparison` | — | check whether their outputs are still committed/read; if yes, add them to `regenerate-catalog.yml`, else archive |

### 2.3 Keep (paper reproductions, low confidence for deletion)

`papers.hopcroftkerr1971.HopcroftKerr2bc` / `HopcroftKerr2bcAsymmetric` / `LemmaOneAugmentation`
(2 592 lines, reachable only from the `GenerateHk2npConstructed` driver + tests), `Makarov22`,
`Rosowski21`/`RosowskiAlgorithm1`/`RosowskiTheorem2`, `Waksman1970` (+ `VerifyWaksman1970`),
`ImportKauers2026Structured`. Historical constructions are in scope for the catalog (CLAUDE.md);
move their test-tree `Materialize*` generators next to them as `docs.migrate` drivers instead of
deleting. `papers.khoruzhii2026.LitaTaConstruction` (1 066) is superseded at every N by
`LitaNpzCubes` but still replayed by `TA_lita(n)` lineage atoms — keep until those stubs are
re-pinned.

### 2.4 `docs.explore` probes with no caller (59)

By last-touched date (2026-12-11 is the package-move rewrite, so it says little):
- **2026-06:** AnalyzeFmmKinRows*, ProbeSerendipitySigmaTable, ProbeFlipBudHarvest, ProbeExplain689, ScanCubeProjectionCascade, ScanTwoSidedKron, ScanSerendipityWinPotential*, FmmSearchComparison, ProbeLabel, ProbeOrientedHash, ProbeGlVsFullPool, MapBehindBand, RankBasesByOmega, ProbeFmm5Gaps, ProbeBucket1Recheck, ProbeRecomb5x32x32, ProbeFrontierRecomb (productised), ProbeSerendipitousBaseWalk, ProbeAligningGreedy, ProbeProjectionWalkScaled338, ProbeProjectionWalk338
- **2026-07/08/09:** ProbeStructuredProjection*†, ScanProjectionFrontier*, ProbeReduceShape, ProbeProjectionMerge, ProbeSecondOrderMargin, ProbeVerifyShapes, ProbeAggTail, ProbeBoundaryKinPotential*, ProbeTaKinGraph, ProbeBoundaryReducible*, ProbeTaNew25, WarmBudRepair, ProbeSerendipBestRep, ProbeFindRank*, ProbeIssue8Recipes, ProbeSerendipStructure*
- **2026-12-11:** ScanProjectionMargin, BaseFingerprintLister (named in CLAUDE.md), AllocationSymmetryProbe, CraftBucketAKron, ProbeSerendipWalkGen*, CraftFmmRecombination, ProbeWinoUnbalanced, PrintSparseRowOriented, ProbePerfLarge, ProbeWinogradVsStrassen, ProbeGlVsAxisFlip, ProbeMultisetReach, ProbeRecombBnB, ProbeDuplicateProducts*, ProbeFlipWalkSerendip162028†, ProbeFlipWalkSerendip202425†, ProbeFrontierPool, ProbeFmmSerendip202425*, ProbeFairFrontier, ProbeStructuralFrontier, GLLargeSweep, CraftConcatResidue

`*` cited in `research/*.md` (archive, keep the repro reachable) · `†` cited by the fmm-gap skill
(update the skill first). `ProjectFmmGaps` and `ScanUpstreamSources` are live (move to
`docs.sync`); `DraftFirstPublicationMap` has a test.

### 2.5 Deprecated APIs still used

| API | Callers | Plan |
|---|---|---|
| `NonCubicBilinearAlgorithm.denseU/V/W` | 283 prod sites in 45 files (catalog 70, explore 37, verifiers 27, recombination 27, HK papers 24, migrate 21, …) + 126 test sites | **Do not touch** before `exact-rationals` lands — the same files change. Then migrate per package, dead code first (removing §2.1 and the explore archive removes ~40 of the sites for free). |
| `NonCubicBilinearAlgorithm(int,int,int,double[][]×3)` | 45 prod + 31 test calls; not annotated `@Deprecated`; `fromFactors` is the alternative | Same: belongs to the exact-rationals migration. |
| `FieldAwareLookup(String)` / `(String, Path)` | ~35 prod literal calls, ~98 test | Mechanical; do after phase-1 deletions. |
| `BlockSplitSearch.loadCatalogBestRanksForField(String)` | `GenerateDerivedBounds` ×3 and `MaterialiseGaps` with `"R"`; 6 tests | Migrate to the `Field` overload **and** check whether derived bounds should be computed over `Q` (sweep default) rather than `R`. |
| `RosowskiBound.commutativeBound(l,n,m)` | `CommutativeBounds` ×2, `GenerateDerivedBounds` ×1, 1 test | migrate, then delete |
| `SparseFactorMatrix.toDense()` | 3 (the `denseU/V/W` hatch) | goes with `denseU/V/W` |

---

## 3. Contributor techniques to adopt

All contributor repositories are wired for intake (`references/catalogs/upstream-repositories.json`
→ `references/WIRED_REPOSITORIES.md`), most as pins. What we lack are the **construction
techniques**: their records reach us as pinned leaves the closure cannot re-derive, so every
neighbouring shape is priced worse than it could be. None of items 1–7 below is in `ROADMAP.md`;
they live only in `research/DISCOVERIES_PENDING_ANALYSIS.md` (2026-12-11/12 entries) and
`research/FUTURE_WORK.md`.

| # | Source | Technique | Have it? | What adoption takes | Payoff | Prio |
|---|---|---|---|---|---|---|
| 1 | **Aviv Orly** (#32–#58, #64, #65; PR #75; REFERENCES [99]) | Uneven block recombination over outer bases we don't offer by default: from `r02..r10/PROVENANCE.tsv` (1 237 rows) ⟨3,4,6⟩:54 147 rows, ⟨2,5,6⟩:47 61, ⟨4,4,10⟩:115 12, ⟨3,7,5⟩:79 7 (plus in-pool ⟨2,4,4⟩:26 226, ⟨2,3,3⟩ 70, ⟨2,4,5⟩ 63, ⟨2,3,4⟩:20 39). Per-batch tags in PROVENANCE make the mechanism auditable. | Recombination yes (`Recombination`, `BlockSplitSearch`). Pool: `maxBaseDim=5`; `ProvenOuterBases` admits dim-6+ bases only if a committed lineage already names them; the 2026-12-12 note still finds ⟨3,4,6⟩:54 missing for ⟨16,18,19⟩ (check orientation/hash mismatch between the proven list and the offered base). | Curated admission list (or `maxBaseDim` per base family) in `RecombinationPoolConfig`; re-sweep stubs on those shapes; `TestSweepSpotsSota` row ⟨16,18,19⟩ ≤ 3144. Ingest `PROVENANCE.tsv` as structured lineage hints (base + block split) to seed `SchemeSweep --base=` runs. | ~1 000 pinned rows (991 below our best at intake) become derivable; ⟨16,18,19⟩ 3132 < Zortex 3144 < ours 3204 | **High** |
| 2 | Aviv — saving steps | After assembly (529 rows): (1) drop products structurally zero, possibly after an invertible basis change (193); (2) merge products sharing a factor on the final term list (385); (3) drop products vanishing on restriction of a padded scheme (12) | (1) trivial padded-zero peel only (`Recombination` ~l.145–170); (2) absent (only `ProbeProjectionMerge`; `FUTURE_WORK.md` "Composite reduction sweep"); (3) absent | `construct.reduce.PostAssemblyReduce` on materialised schemes + `Reduce` lineage node replayed by `LineageReplayer`; exact gate before persist. `FlipScheme`'s reduce already merges proportional products on integer schemes — reuse its logic. | Applies to every recombination stub, not only Aviv's shapes; also covers Shukla (#8) and Zortex's "support trimming" | **High** |
| 3 | Aviv — HK pair packing (#56/#58) | ⟨2,m,n⟩ from thin ⟨2,m',n'⟩ tiles along shared lines, basis changes so tiles share anchor products; integer variant replacing each crossed pair by 3 integer products | absent (`papers.hopcroftkerr1971` builds the formula ranks only) | `papers.hopcroftkerr1971.HkPairPacking` as a `ConstructiveMethod` | 205 ⟨2,m,n⟩ formats 1–5 below the HK71 formula | Med |
| 4 | **Zortex** (#31 open; PR #60; REFERENCES [98]) | Same uneven substitution + support trimming; 499 certificates up to dim 32 | technique = items 1–2; data pin-only (`explicitMaxDim=0`) although upstream is now MIT (commit `9efa990d`) | Review licence → `explicitMaxDim=16`, pin the rest; answer/close #31 | 381 in-scope formats | Med (intake), High via 1–2 |
| 5 | **Sidebottom** (`gsidebottom/mat_mul`; [93]) | Coordinate deletions from LITA squares + LITA "2-reduction" (Khatri–Rao null-space reduction); 910 shared-factor products; PLinOpt programs | 22 explicit ≤16; 1 007 large files listed only (pinning "not started"); KR reduction **absent** (spec only, `FUTURE_WORK.md` ~l.468–495) | `construct.projection.KrReduce(parent, mode)` (null space mod two 61-bit primes + rational reconstruction) + lineage node; re-price every `Project`/`SubstProject` stub; budgeted `--pin-large` drain; `io/PlinOptSlp` reader (low) | e.g. ℚ⟨16,17,17⟩ 2553 (FMM 2706), ⟨17,19,19⟩ 3354 (FMM 3633); 279 strict rows in scan #30 | **High** |
| 6 | **He 2026** ([94]) | Oblique hyperplane deletion (restrict to α^⊥ along β) + pivot-exchange KR reduction | `SubstitutionProjection` = the α=β=e_k case only, and not wired into `RecursiveMaterialiser.tryProjection` | Generalise to (α,β), wire into the materialiser, reuse `KrReduce` | large-band Q records, e.g. ⟨20,21,22⟩ 4897 vs ours 5035 | **High** (with 5) |
| 7 | **Yubin Kim** (#74; [106]) | LITA8 cube cuts + oblique deletion + full KR left-null-space elimination, 4-prime CRT lift | pinned (14) + 2 explicit; technique = 5+6 | — | up to −195 (⟨24,25,26⟩) | with 5 |
| 8 | **kjhq** (#57; [100]) | Flip-graph walk in exact rational arithmetic seeded with Sidebottom's Q schemes | `search.flip.*` exists but `FlipScheme` is integer-only (rejects non-integer seeds), sign-only flips, meta-moves deferred; `docs.FlipGraphSweep` unreferenced | `RationalFlipScheme` (after `exact-rationals`), general-λ flips, driver over pinned stubs (`io.UpstreamPinStubs`), `Flip` lineage node or explicit result through the exact gate | 1–10 products on each of 25 large formats (⟨22,24,24⟩ 6304→6294, ⟨26,28,28⟩ 9632→9623); also applicable to our own composed schemes | Med-High |
| 9 | **Rio Zelaya** (#78 open although PR #81 merged; [107]) | Multi-bud serendipitous products of small Perminov bases in exact fractions, e.g. ⟨7,14,32⟩ = ⟨2,4,7⟩:46 (23 buds) ⊗_S ⟨7,8,1⟩:56 | **operator exists** (`SerendipitousBudProduct` multi-bud, `GridBud`) yet the closure missed all 38 (each 1–53 below our best); no analysis recorded | Replay one recipe against our pool: is ⟨2,4,7⟩:46 or the ⟨n,m,1⟩ factor offered? bud selection order? dim cap? Then a guard row | 38 records + likely the family around them | **High** (cheap) |
| 10 | **Shukla 2026** ([97]) | Serendipitous merging of outer terms sharing a `w`-vector across *heterogeneous* block sums (ℤ⟨14,18,19⟩ = 2829) | bud product only at outer-base level; cross-component sharing absent (`FUTURE_WORK.md` "Serendipitous concat") | Same reducer as item 2, applied to concat/sum seams; start with a `ScanConcatSeamCollisions` scan | concat-heavy stubs | Med (folded into 2) |
| 11 | **Cloudroom Math** (#12; [91]) | "Hidden grids": combined buds visible only after an exact basis change inside a bud class (⟨4,6,15⟩=261 from ⟨2,3,15⟩:75); mod-3 flip walk + Hensel lift (⟨9,11,11⟩=710) | data yes (27, `discovery: true`); hidden grids absent (`GridBud` needs the grid in the given basis); mod-p flips/Hensel absent | GL re-basing on free factors before grid detection in `SerendipitousBudProduct`; mod-p `FlipScheme` + lift | serendipitous products across the catalog | Med (grids), Low (Hensel) |
| 12 | **mizopl / we\*star** (#20; [92]) | ZT rank lifts (sub-block seam conjugation + unimodular GL_g(ℤ) reduction; 10 ZT records); 48 addition-reduced SLPs (⟨3,3,7⟩:49 404→167 adds, ⟨5,7,7⟩:176 2535→680) | SLP storage/replay yes (`additions.*`, `MaterialiseFreshVarSlps`); our greedy minimiser far weaker; ZT lifting absent | Stronger SLP search (port their approach or PLinOpt-style); per-shape discovery audit of the 14 `mizopl_2026` files; reply on #20 | additions axis; ZT records | Low-Med |
| 13 | **Witteveen** ([90]) | ZT schemes ≤16 by search (10 any-ring records, e.g. ⟨7,7,9⟩=314, ⟨11,13,15⟩=1362) | data yes (`ImportWitteveenSchemes`, 3-hourly) | `RestampContributedProvenance` audit of release 1.3 (still `discovery: TBD`) | bookkeeping | Low |
| 14 | **Erik Peterson / metaflip-gf2** (#70, #71, both open, unanswered) | 38 GF(2)-only schemes; 13 Q/Z/ZT schemes, one with a 41-digit integer | no GF(2)-only intake (`ImportContributedSchemes` requires `isExactNonCubic` over Q, ~l.179–184); 41-digit integer silently rounded by `RankRowSchemeJson.coefficient` (`Double.parseDouble`) | `--field=F2` gate using `isExactNonCubicFp(alg,2)` stamping `fields=[F2]`; exact-rational parse | F2 records | Med |
| — | Canli/Quantavane, avecvu, Adriano (#7/#8), issue #1 | wired / done / stale feature request | — | close #1 or label it | — | Low |

**Issue hygiene.** #31, #32–#47 (16 aviv-stack intake issues still open although wired in PR #75),
#78, #70, #71, #20 need an answer or closure; stale "open" misreports the state to contributors.

---

## 3A. Deep dive: Aviv Orly's product sharing on ⟨2,m,n⟩

**Sources read.**
- `avivorly/matmul-explicit-schemes` at HEAD: the READMEs and `PROVENANCE.tsv` of r09, r10, r12 and r13, plus `INDEX.tsv` of every release.
- Issues #56, #58, #65 and #73.
- The five #73 files in `matmulcatalog-exact/target/aviv73/`, read-only.
- Two small integer schemes, `r12/2x6x7-r65.json` and `2x5x9-r71.json`, which I analysed product by product.

All counts below are bounds; none is claimed optimal, by Aviv or by us.

### 3A.1 What he does: three generations

| Release | Formats ⟨2,m,n⟩ | Construction (his words, condensed) | Below HK71 by |
|---|---|---|---|
| r09 (#56) | 205, m 7–32 | **HK pair packing with better tiles.** He assembles the HK71 ⟨2,m,n⟩ construction from tiles and replaces 1–5 tiles by an explicit public scheme that is itself 1 below HK: ⟨2,6,6⟩:56 (Kauers–Moosbauer 2023; HK 57) in 95 schemes, ⟨2,5,6⟩:47 (AlphaEvolve; HK 48) in 110. Each use saves exactly 1. | 1–5 |
| r10 (#58) | 200 + 6 integer | **Tiles that share anchor products.** He lays tiles of public ⟨2,m',n'⟩ schemes along shared lines and picks exact changes of basis so that adjacent tiles share "anchor" products, which are counted once. In the integer variant, unimodular frames replace each compatible crossed pair of products by 3 integer products. | a few |
| r12 / r13 (#64, #65) | 67 (r12) + 318 (r13), plus 204 + 77 with side 3 or 4 | **"Coordinates": no input scheme.** He works with signed ternary joins on point pairs, lines, 3×3 faces and cubes ("reuse all coordinate subfaces"; "two colours per point"; "coloured triangles"). He sieves the span modulo 65521, then solves exactly over ℚ ("coordinate completion"). | **up to 26** at ⟨2,16,16⟩ (366 vs 392) and 144 at ⟨2,32,32⟩ (1408 vs 1552) |

The fourth #73 file, ⟨4,13,14⟩:491, comes from r13. The four ⟨2,·,·⟩ files in #73 belong to the third generation (r12). Their structure is the key to the mechanism:

| File | U nnz | **V nnz** | W nnz | Integer coefficients | Largest denominator |
|---|---:|---:|---:|---:|---:|
| ⟨2,12,14⟩:244 | 1 887 | **36 273** (88 % of 244·168) | 1 732 | 96 % | 19 digits |
| ⟨2,12,15⟩:259 | 1 972 | 34 235 | 1 431 | 96 % | 10 |
| ⟨2,11,16⟩:254 | 3 298 | 44 704 | 1 327 | 97 % | 55 |
| ⟨2,13,13⟩:245 | 3 529 | 41 405 | 3 676 | 92 % | 112 |

So **U (A is 2×m) and W (C is 2×n) are sparse and ternary, and V (B is m×n) is dense with huge denominators.** V is the output of a linear solve, not a search variable. The first products of `2x6x7-r65` also show the HK skeleton directly:
- For every C column j there is one pair of products: (a_{0k})·(…)·(c_{0j}+c_{1j}) and (a_{0k}−a_{1k})·(…)·(c_{1j}).
- The rest are products whose A side combines two or three A columns of one row and whose C side combines two C columns: the "point pairs / lines / faces".

### 3A.2 The mechanism, mathematically

Write ⟨2,m,n⟩ trilinearly:

T = Σ_{k≤m, j≤n} b_{kj} ⊗ (a_{0k}⊗c_{0j} + a_{1k}⊗c_{1j}).

Each **point** (k,j) of the m×n grid of B entries carries a 2×2 identity block I₂ that couples A column k with C column j. A product (α·a)(β·b)(γ·c) puts the rank-1 matrix αγᵀ ∈ F^{2m×2n} on every point, weighted by β_{kj}. Slicing T along the B mode gives the classical criterion:

> **R(⟨2,m,n⟩) ≤ r ⇔ there are r rank-1 matrices α_tγ_tᵀ in F^{2m×2n} whose span contains the mn "point matrices" P_{kj} = E_{kj} ⊗ I₂.**
> Once the α_t and γ_t are fixed, the β_t (that is, V) are just the coordinates of each P_{kj} in that span: a linear solve.

This is why ⟨2,·,·⟩ is special and why the search can work:

1. **The search space is the thin factors only.**
   - α lives in F^{2m} and γ in F^{2n}; V would live in F^{mn}.
   - Fixing U and W makes the problem linear in V. Aviv's "coordinates" are a combinatorial family of sparse ternary (α,γ):
     - single points;
     - pairs on a row or column (lines);
     - 2×2 and 3×3 faces, cubes and grids;
     - with signs, and with "colours", meaning which of the two rank-1 halves of I₂ (e₀e₀ᵀ or e₁e₁ᵀ, after a basis change) a product serves.
   - The span test is a rank computation mod 65521; the exact V comes from a ℚ solve. Huge denominators are what you expect from solving a large sparse system over ℚ. They are not a sign of fragility (#73: 0 wrong cells).
2. **Why HK71 gives 3/2 per point.**
   - Naively each point needs its own rank-2 I₂: 2mn products.
   - Strassen on a 2×2 face {k,k'}×{j,j'} gives 7 rank-1 matrices whose span contains the 4 face points: 1.75 per point.
   - HK chains faces so that consecutive faces share rank-1 matrices (the anchors): 3/2 per point plus a boundary term max(m,n)/2. Hence ⌈(3mn+max(m,n))/2⌉.
   - HK proved this minimal only for one side ≤ 2, or for 3×3 (our `docs/lower-bounds.json` holds exactly those floors).
3. **Aviv's gain is denser sharing.**
   - Rank-1 elements on larger supports (3×3 faces, cubes, grids) each serve more points, and overlaps are counted once.
   - So the per-point cost falls below 1.5 and keeps falling with size: rank/(mn) is 1.556 at 6×6, 1.50 at 8×8, 1.458 at 12×12, 1.43 at 16×16, and 1.375 at 32×32 (1408/1024).
   - The saving against HK is therefore *super-linear* in the boundary and grows with mn: about 0.03 per point at 6×6, about 0.10 at 16×16, about 0.14 at 32×32.
   - Whether R(⟨2,n,n⟩)/n² has a limit below 3/2, and what it is, is open as far as this catalog's records go. We hold no ⟨2,n,n⟩ floor above n=3.
4. **Same idea, any thin side.**
   - For ⟨k,m,n⟩ each point carries I_k. For k=3 or 4 the thin factors still live in F^{km} and F^{kn}, so the same "search U,W combinatorially, solve V linearly" works.
   - Aviv's r13 already does it for sides 3 and 4: 204 formats from "signed ternary grids with two colours per point", and 77 with "lists of vectors per point".

**Comparison with what we have.**

| Ours | What it does | Relation to Aviv's sharing |
|---|---|---|
| `papers.hopcroftkerr1971.HopcroftKerr2bc` / `HopcroftKerr2bcAsymmetric` / `LemmaOneAugmentation` + `GenerateHk2npConstructed` | HK71 at the formula (square, banded and chained via Lemma-1 augmentation), triple-verified. Generated `schemes/constructed/*-hk71-*` (e.g. ⟨2,3,6⟩:30, ⟨2,4,6⟩:39, which Aviv uses as blocks). Adriano's #7 closed the g ≥ 6 gaps. | The HK baseline only. It cannot go below the formula. (So the cluster is *not* dead: it regenerates committed files. Its javadoc roadmap is stale.) |
| `HopcroftKerrBound` / `HopcroftKerr1971Method` | closed-form predictor | the formula |
| `isotropy.PairedSubProducts` | Pan's pairing of two cyclically rotated sub-products, abc+ab+bc+ca | Different: it helps *thick* shapes, and shares across two sub-problems, not inside a thin one. |
| `RecombinationWithPair`, `PairFusedRecombination`, TA fusion (`TaFusionExplainer`, `LitaTaConstruction`) | Pan / trilinear-aggregation fusion of block pairs inside a recombination | Shares correction terms between blocks of an outer base. Not a thin-factor span construction. |
| `SerendipitousBudProduct` | shares one identical factor among products of an outer base (buds) | The same spirit (one product serving several sub-products), but only for *identical* factors at the outer level. Aviv's anchors are shared after a solved change of basis. |
| `search.flip.*` | integer flip-graph walk | Could in principle descend from HK seeds, but it is integer-only and has never been run on ⟨2,m,n⟩. |
| *(none)* | "fix U,W; solve V exactly; drop a product if the slice space stays in the span" | **Absent.** The closest are the throwaway ALS probes (`WarmBudRepair`, the dead `LinAlg`). |

### 3A.3 Numbers: ours vs HK vs Aviv

Our column is the `docs/catalog.json` best over Q on master `3773708`, non-commutative. Aviv's is the lowest count in any release's `INDEX.tsv` (r09–r19), any field. Many of "ours" already *are* Aviv pins.

| ⟨2,m,n⟩ | HK71 | ours (Q) | Aviv | Aviv − HK |
|---|---:|---:|---:|---:|
| 6,6 | 57 | 56 | — | (KM23 56) |
| 6,9 | 86 | 83 | 83 | −3 |
| 7,7 | 77 | 75 | 75 | −2 |
| 8,8 | 100 | 96 | 96 | −4 |
| 9,9 | 126 | 121 | 121 | −5 |
| 10,10 | 155 | 148 | 148 | −7 |
| 10,16 | 248 | 234 | 234 | −14 |
| 11,16 | 272 | 264 | **254** (#73, refused) | −18 |
| 12,12 | 222 | 210 | 210 | −12 |
| 12,14 | 259 | 253 | **244** (#73) | −15 |
| 12,15 | 278 | 270 | **259** (#73) | −19 |
| 13,13 | 260 | 258 | **245** (#73) | −15 |
| 14,14 | 301 | 280 | 280 | −21 |
| 16,16 | 392 | 366 | 366 | −26 |
| 16,24 | 588 | 572 | 541 | −47 |
| 16,32 | 784 | 732 | 721 | −63 |
| 20,20 | 610 | 597 | 565 | −45 |
| 24,24 | 876 | 868 | 802 | −74 |
| 28,28 | 1 190 | 1 174 | 1 084 | −106 |
| 32,32 | 1 552 | 1 521 | 1 408 | −144 |

- Of the **411** ⟨2,m,n⟩ formats Aviv publishes, **209** are still below master's Q best.
- Four of these are the #73 refusals (exact rationals). The bulk are r12–r19 rows above dim 16 that are not yet pinned or not yet in the manifest; the large-file drain is budgeted.
- Our integer (Z) column lags further, e.g. ⟨2,16,16⟩ Z 377 vs Q 366. Aviv's ternary-integer rows (all of r12 "coordinates" side-2 rows are F2/F3/Z-valid) close part of it.

**Propagation to larger shapes.** I did not run the engine: this is an equal-block bound computed from the manifest. A ⟨2,a,b⟩ record feeds every target whose outer base splits an axis into blocks of 2. Equal blocks only, over ⟨2,2,2⟩:7, ⟨2,3,3⟩:15, ⟨3,4,4⟩:38 and a few other outer bases, already beat master on **20 shapes**:

| target | current | via | estimate | gain |
|---|---:|---|---:|---:|
| ⟨4,27,30⟩ | 2 033 | ⟨2,3,3⟩:15 × ⟨2,9,10⟩:134 | 2 010 | −23 |
| ⟨4,21,27⟩ | 1 460 | ⟨2,3,3⟩ × ⟨2,7,9⟩:96 | 1 440 | −20 |
| ⟨4,18,27⟩ / ⟨4,27,27⟩ | 1 262 / 1 832 | ⟨2,3,3⟩ × ⟨2,6,9⟩:83 / ⟨2,9,9⟩:121 | 1 245 / 1 815 | −17 / −17 |
| ⟨4,21,24⟩ | 1 288 | ⟨2,3,3⟩ × ⟨2,7,8⟩:85 | 1 275 | −13 |
| ⟨4,22,26⟩ | 1 482 | Strassen × ⟨2,11,13⟩:210 | 1 470 | −12 |
| ⟨4,22,22⟩, ⟨4,26,30⟩, ⟨4,18,30⟩, … | | | | −11 … −1 |
| ⟨6,32,32⟩ | 3 651 | ⟨3,4,4⟩:38 × ⟨2,8,8⟩:96 | 3 648 | −3 |

- The closure did not find these because the ⟨2,·,·⟩ records are pinned leaves, and pins were not yet offered as recombination blocks. See `DISCOVERIES_PENDING_ANALYSIS.md` 2026-12-16 ("full closure sweep over the new pins as leaves/bases — not done") and PR #84.
- Uneven blocks, and outer bases with a 2-split on two axes, would add more.
- **Action:** once pins are usable as leaves, re-sweep the ⟨4,·,·⟩ / ⟨6,·,·⟩ band, and add ⟨4,27,30⟩ ≤ 2010 as a `TestSweepSpotsSota` row.

### 3A.4 Ideas it opens

| # | Idea | Effort | Payoff | Notes |
|---|---|---|---|---|
| A | **Drop-one span test on every catalog scheme (all three modes).** For scheme (U,V,W) and product t, test whether every target slice along mode V lies in span{u_s w_sᵀ : s ≠ t}. If so, re-solve V without t: an exact −1 for free. Repeat; also try modes U and W. | **S** (rank mod p plus an exact solve; batchable, one scheme at a time) | Unknown but zero-risk; it is Aviv's "exact local reduction" in its simplest form, applied catalog-wide. Composed stubs (Kron / recombination) are the most likely to carry redundant products. | Needs exact rationals for the solve (`exact-rationals`); the mod-p rank test does not. A `Reduce` lineage node, or emit explicit. |
| B | **Thin-factor constructor `ThinSliceSolver` for ⟨k,m,n⟩, k ≤ 4.** Enumerate (α,γ) from a structured family (HK anchors, lines, faces, grids, coloured), test the span mod 65521, then solve V over ℚ. Start by reproducing ⟨2,6,7⟩:65 and ⟨2,5,9⟩:71 (integer, small); then ⟨2,16,16⟩:366. | M–L | Re-derives about 400 Aviv ⟨2,·,·⟩ and about 280 side-3/4 records, so they stop being pins. Extends to formats he did not publish (uneven m,n up to 32; F2-only variants by solving mod 2). | It is a construction family, so it belongs under `construct/thin` as a `ConstructiveMethod`. The rank predictor needs the search, so it is not a closed form. |
| C | **Pins as recombination blocks + targeted re-sweep** (§3A.3) | S (after PR #84) | ≥ 20 ⟨4,·,·⟩ shapes, up to −23 by equal blocks; more with uneven blocks | guard rows in `TestSweepSpotsSota` |
| D | **Cross-block sharing after recombination.** In a recombination whose blocks are thin (a 2-split on an axis), blocks that touch the same A rows or C columns are slices of one big thin problem. Run idea A (or B's solver seeded with the assembled U,W) on the *assembled* scheme instead of block by block. | M | This is Aviv's r10 "merge after exact basis change so products of different blocks share one" (165 rows) and r12's "layer pairs / corner alignment". | Natural home: the `PostAssemblyReduce` of §3 item 2. |
| E | **Better ⟨2,2,n⟩-free building blocks for Kron/TA.** ⟨2,n,n⟩ at about 1.375n² (n=32) is a strong thin block. Check Kron products ⟨2,a,b⟩⊗⟨2,c,d⟩ = ⟨4,ac,bd⟩ and DIS09/TA cubes that peel a thin layer (`PeeledViaTa`). | S (rank-only scan from the manifest) | cheap scan; likely a few ⟨4,·,·⟩ / ⟨8,·,·⟩ hits | rank arithmetic first, materialise only winners |
| F | **Field variants.** All r12 side-2 coordinate rows are integer ternary, valid over F2 and F3 and Z (ZT). Solving the same (U,W) families mod 2 or mod 3 could give F2/F3-only ranks below the char-0 ones. | S once B exists | F2 / F3 axes, where our ⟨2,·,·⟩ coverage is HK-level | field discipline: tag each result by its solve field |
| G | **Theory and lower-bound side.** Record the empirical per-point cost curve (1.5 down to 1.375 for n ≤ 32), and add any published ⟨2,n,n⟩ (border-)rank floors to `lower-bounds.json`, so the gap is visible (CLAUDE.md "lower bounds are first-class"). | S | paper / SPA value; tells us whether further search has headroom | no floor is recorded today for n ≥ 4 |
| H | **Rational flip walk seeded with Aviv's ⟨2,·,·⟩ files** (as kjhq did for Sidebottom) | M (after `exact-rationals`) | A local search around a strong seed; his dense ℚ V makes flips plausible after a basis change | |

**Priority inside this deep dive:** C (cheap, concrete, needs PR #84), then A (cheap and catalog-wide), then B (the real capability, which unlocks D and F). E and G are side scans.

---

## 4. Risks and high-leverage items

### 4.1 Silent-failure patterns found

| Risk | Evidence | Fix | Effort |
|---|---|---|---|
| Lookup trusts a generated artifact | `FieldAwareLookup.buildIndex` reads shape/rank/fields/commutative from `docs/catalog.json` keyed by relative path, with no size/hash/mtime check (~l.885–915). The manifest is in this repo and regenerated daily; the schemes are a submodule edited in place by `RestampStubRanks`, `NarrowFields`, `FreezeLineageLeaves`. Between an in-place restamp and the next regeneration, every lookup (and every sweep) sees the old rank/fields. | Store `size` (or the content `hash`) per manifest entry; on mismatch parse the file. Test: rewrite one file's `m`, assert the lookup sees the new value. | S |
| Exact gate loses precision | `Verifier.rationalizeToFraction` `DEN_CAP = 1_000_000` (~l.1227); `RankRowSchemeJson.coefficient` parses `a/b` and big integers through `double`. 251 schemes in `upstream-refusals.json`; 71 of them have ≤15-digit denominators — the cap is a separate, cheaper bug than the mantissa. | In flight (`exact-rationals`); until then raise/remove the cap and parse `a/b` with `BigInteger`. | S (cap) |
| Grammar divergence | §1.4: ≥6 leaf/ref grammars, filename parsing in 3 verify drivers and the materialiser. | §1.7 step 4 + agreement test. | M |
| `default ->` in lineage visitors | `BaseUsageStats` (`default -> null`), `LineageBudInference`, `FieldAwareLookup`, `Lineage`. Adding `Reduce`/`KrReduce`/`Flip` nodes (items 2, 5, 8) would be silently ignored there. | Make the switches exhaustive before adding nodes. | S |
| ETA weighting dead | `VerifyAllSchemes.weightOf` matches `[_-]NxMxP_(r|m)N`, which no current filename has → weight 1 for every file, i.e. the "shape-weighted ETA" CLAUDE.md asks for is a flat one. | Read `n`/`m` from content or delete the driver (§2.2). | S |
| Importers that WARN and move on | Unmapped Perminov subtrees, fraction-recovery and spot-check refusals logged at WARN (`RESYNC_PLAYBOOK.md` "it silently broke before"). | Have the sync fail (or open an `upstream-gap` issue) when the refusal / unmapped count grows versus the committed `upstream-refusals.json`. | S |
| Derived bounds over `R` | `GenerateDerivedBounds` calls the deprecated `loadCatalogBestRanksForField("R")` 3×, while CLAUDE.md makes `Q` the default and treats R-only derived stubs as field drift. | Switch to `Field.Q` (or emit both, labelled). | S |
| Pool vs catalog | `ProvenOuterBases` fixed the "pool can't re-derive the catalog" bug for bases already used; it cannot admit a base no lineage names yet (Aviv's ⟨4,4,10⟩:115). A pin's outer base is invisible to it. | Seed proven bases from upstream PROVENANCE/recipe metadata too (Aviv TSV, Rio recipes). | M |
| PR #84 open (pool no longer downloads pins) | `DISCOVERIES_PENDING_ANALYSIS.md` 2026-12-16 lists "full closure sweep over the new pins as leaves/bases" as not done. | Before merging, a guard: a pinned record is reachable as a leaf by `RecursiveMaterialiser` (≤ its rank at the pin's shape and one neighbour). | S |
| Stale entry docs | README "Code layout"/"Quick-start"/"Status": `io.cormoran.strassen.v3.*`, `sat`/`benchmark` packages (absent), `CoverageMatrixGenerator` (a test-tree driver), filename convention `{source}-{n}x{m}x{p}_m…` (superseded by `{n}x{m}x{p}-r{rank}-{note}-{hash7}`), "2,353 files", "78/78 tests". CLAUDE.md's first section still describes the old filename convention. | Rewrite from §1.2. | S |

### 4.2 Missing cross-checks between registries

- `ProvenOuterBases` ↔ `BaseUsageStats`: same question, two grammars → test they agree on the catalog.
- `KnownAlgorithmCatalog` ↔ catalog files: a curated construction claim with no scheme file and no cited-bounds entry should fail a test (the `LowerBoundRegistry` cross-check covers floors only).
- `upstream-repo-ranks.json` (listings) ↔ pinned stubs: every listed record strictly below our best should be either pinned, refused (in `upstream-refusals.json`) or explicitly deferred; today the 292 `base-candidate` rows in scan #30 are just counted.
- `research/DISCOVERIES_PENDING_ANALYSIS.md` "next steps" ↔ `ROADMAP.md`: the highest-payoff techniques (§3 items 1–8) are in neither the roadmap nor an issue.

### 4.3 Test-suite cost

- 259 test files; default job excludes `catalog-iterating`/`benchmark`/`slow` (11 + 13 tagged classes). `TestSweepSpotsSota` (~97 s locally) is the heaviest guard (see the CI-speed follow-up of PR #63).
- The blocker for `forkCount`-free parallelism is mutable statics: `SchemeSweep` (6 `static volatile` mode flags), `BlockSplitSearch` (5 public knobs), `SchemeResolver`/`FieldAwareLookup` caches. Moving knobs into option records (§1.5) is the precondition for in-JVM parallel tests.
- 113 test classes go through `SchemeResolver`/`FieldAwareLookup`, i.e. need the 1.1 GB submodule; a small fixture catalog (a dozen schemes + matching manifest) would let most unit tests run without it and catch the manifest-staleness bug of §4.1.
- Deleting the dead classes in §2.1/§2.2 removes their tests too (e.g. `TestIsotropy222`, `TestMapleLRP*`, `TestComputeExplicitableParametric` if `ComputeExplicitable` is folded into the verifier).

---

## 5. Prioritised action list

| Prio | Action | Effort | Depends on |
|---|---|---|---|
| P0 | Manifest staleness check in `FieldAwareLookup.buildIndex` + test | S | — |
| P0 | Remove `default ->` arms in lineage visitors | S | — |
| P0 | Diagnose the 38 missed Rio Zelaya serendipitous records; guard row | S | — |
| P0 | Pins as recombination blocks + re-sweep of the ⟨4,·,·⟩/⟨6,·,·⟩ band (§3A.3: 20 shapes, up to −23); guard ⟨4,27,30⟩ ≤ 2010 | S | PR #84 |
| P1 | Drop-one span test over the whole catalog, all 3 modes (§3A.4 A) | S | mod-p test now; exact re-solve after `exact-rationals` |
| P1 | `ThinSliceSolver` for ⟨k,m,n⟩, k ≤ 4 (§3A.4 B), seeded with Aviv's families | M–L | `exact-rationals` |
| P0 | Admit Aviv/Zortex outer bases (⟨3,4,6⟩:54, ⟨2,5,6⟩:47, ⟨4,4,10⟩:115, ⟨3,7,5⟩:79) + re-sweep + ⟨16,18,19⟩ guard | S–M | `wire-aviv` merged |
| P1 | Raise the 10⁶ denominator cap; BigInteger parse in `RankRowSchemeJson` | S | coordinate with `exact-rationals` |
| P1 | Dead-code phase 1 (§2.1), explore archive, test-tree drivers, `mmc.sh` ReformatSchemes fix, README rewrite | S | — |
| P1 | `docs.sync` package; `VerifySchemes` → `docs.verify`; single verify driver | S–M | `pin-copies` merged (touches `VerifySchemes`) |
| P1 | One leaf grammar + agreement test | M | — |
| P1 | `PostAssemblyReduce` + `Reduce` lineage node (Aviv steps 1–3, Shukla) | M | P0 visitor fix |
| P1 | `KrReduce` + oblique `SubstitutionProjection`, wired into `tryProjection` | L | P0 visitor fix |
| P2 | Rational flip walk on pinned large Q schemes (kjhq) | M | `exact-rationals` |
| P2 | GF(2)-only contributed-scheme gate (#70) | S | — |
| P2 | Hidden-grid re-basing in `SerendipitousBudProduct` (Cloudroom) | M | `exact-rationals` |
| P2 | HK pair packing for ⟨2,m,n⟩ | M | — |
| P2 | Split `SchemeIO`, `Verifier`; retire `denseU/V/W` + `double[][]` constructor | L | `exact-rationals` |
| P2 | Extract `StrategyDp`/pools from `BlockSplitSearch`, builders from `RecursiveMaterialiser`; `construct.*` packages; knobs into option records | L | `pin-copies`, `wire-aviv` |
| P3 | Stronger SLP minimiser / PLinOpt reader | M | — |
| P3 | Issue hygiene (#31, #32–#47, #78, #70, #71, #20, #1) and discovery audits (Witteveen, mizopl, Stapleton, Sidebottom) | S | — |
| P3 | Add §3 items 1–8 to `ROADMAP.md` | S | — |
