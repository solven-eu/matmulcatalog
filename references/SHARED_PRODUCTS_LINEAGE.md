# Shared products in schemes and lineages — making them visible

Design note, 2026-12-30. Companion to `docs/notes/kin-row-unification.md` (what kin products
are and why FMM's raw schemes hide them), `docs/notes/materialisation-and-overlap.md` (why generic
recombination never shares a product) and `references/SERENDIPITOUS_PARTIAL_PRODUCT.md` (the bud
product). Every item below is tagged **[exists]**, **[in progress]** (branch `product-merges`, another
agent's work, not merged on 2026-12-30) or **[proposed]**.

## 0. One object, several names

A bilinear scheme is a sum of rank-one terms `Σ_k u_k ⊗ v_k ⊗ w_k`. Every product-saving device in
this catalog that is *not* a better sub-scheme comes down to products that **share factor
directions** (equal up to a scalar):

| sharing | what it buys | where we meet it |
| --- | --- | --- |
| one factor (`u_k ∝ u_l`) — a **bud** | the group's slice `u ⊗ Σ c_k v_k⊗w_k` is an embedded `⟨1,1,k⟩` (or a matmul grid); against an inner shape it is realised by ONE enlarged inner scheme | serendipitous product (Smith 2002 eq. 69; Perminov Def 2.9–2.12; Kauers–Moosbauer–Wood 2026); Lyle's shared-U pair synthesis (§4) |
| one factor, slice rank-deficient | the group needs only `rank(S)` products | kin-row unification (Schwartz–Zwecher 2025); `AnalyzeFmmKinRows`; slice reduction |
| two factors (`(u,v)`, `(u,w)` or `(v,w)`) | two products are one (`rank(S) = 1`): the third factor is the sum | pair merge; "kin" when `(u,v)` (the same multiplication twice) |
| a zero factor | the product is dead | DCE (`Lineage.Dce`), projection |

Buds are shared products used **upward** (a product with an inner shape fuses each bud into one
block); slice/pair merges use them **in place** (the scheme loses products). The same census sees
both, which is why the manifest now carries both a bud profile and a merge count.

## 1. Where shared products come from

- **Published bases** carry buds by construction (Hopcroft–Kerr `⟨2,3,4⟩=20` has 4 proportional
  U-pairs; naive has nothing else). They essentially never carry *mergeable* products: an author
  would have merged them. Census 2026-12-30 (§6): 0 of 1,212 explicit files. *Imported* pins are
  another matter: 75 of 7,815 carry some (mostly one certificate repository).
- **Compositions create coincidences.** Kronecker, recombination and concatenation are
  block-substitutions: within one block the products stay distinct (`materialisation-and-overlap.md`),
  but a projection (`Project`, `SubstProject`, He's oblique projection) or an uneven allocation can
  make two products of *different* blocks read the same form — FMM's `⟨17,17,17⟩` 2934 → 2931 and
  `⟨27,28,28⟩` 10442 → 10413 are such cases, reached by SZ's de Groote construction, not by a
  post-hoc look (`kin-row-unification.md`: the raw 10442 has zero manifest kin).
- **Flip-graph walks** generate them on purpose (a flip preserves rank and can make two products
  coincide; the reduction then unites them).

## 2. The lineage today

| op | shared products | how they are recorded |
| --- | --- | --- |
| `SerendipitousProduct(base, n2,m2,p2, innerPins)` **[exists]** | the base's buds, each fused into one enlarged inner block | base + inner shape + the frozen inner blocks (`innerPins`, all 1,826 such lineages are frozen). **The bud grouping itself is not recorded**: replay re-derives it as the cheapest member of the structural family `SerendipitousBudProduct.candidateDecompositions` |
| `RecombinationWithPairN` (`PairFusedRecombination`) **[exists]** | one sub-product reused across two outer products | base + allocation + pair spec |
| `RecombinationTaN` / `PeeledViaTa` (Pan TA) **[exists]** | aggregation through a shared bilinear core | base + allocation; the fusion is re-derived (`TaFusionExplainer` re-derives the saving for the SPA's `ta_fusion` field) |
| `Dce` **[exists]** | dead products | no indices (re-derived: every zero product) |
| `Isotropy(p,q,r)` **[exists]** | none by itself; it is the de Groote move that *creates* coincidences | the three exact basis changes |
| `MergeShared(step)` **[in progress, `product-merges`]** | pair merges, slice reductions, dead products | explicit: dropped indices, per group the axis, product indices, exact scalars, the basis products and exact rational coefficients of the rewritten terms (`SharedFactorMerge.Step/Group`) |

Two re-derivations remain: the bud grouping of a serendipitous product, and the TA fusion. A
re-derivation is replayable only while the deriving code is unchanged — `SERENDIPITOUS_PARTIAL_PRODUCT.md`
§6 makes the family depend on the base alone for exactly that reason, and every improvement of the
family (CORE grids, fewest-options-first) silently changes which decomposition an old lineage replays.

## 3. Proposals

### (a) Record the serendipitous grouping [proposed]

Extend `SerendipitousProduct` with an optional `buds` list, one entry per non-trivial bud:

```json
{"op": "SerendipitousProduct", "n2": 3, "m2": 3, "p2": 2,
 "buds": [
   {"type": "U", "terms": [1, 19], "scale": [1, "-1/2"], "target": "2x3x4@1a2b3c4", "saved": 2},
   {"type": "grid", "a": 1, "b": 2, "c": 2, "terms": [3, 7, 11, 14], "target": "2x6x4@…", "saved": 3}
 ],
 "innerPins": {…}, "base": {…}}
```

- `terms`: base term indices (into the base as replayed); `type`: `U`/`V`/`W` or `grid` with its
  `⟨a,b,c⟩`; `scale`: the exact rational of each term's shared factor relative to the first (the
  factor the fusion uses — today recomputed as a double `proportionFactor`); `target`: the pinned
  fused block, `shape@hash` (the same node `innerPins` already freezes, keyed per bud instead of per
  shape); `saved`: `|terms|·R(inner) − R(target)`, so a lineage states its own saving.
- Terms not in a bud are lone `⟨1,1,1⟩` blocks (implicit).
- Replay with `buds` present applies the grouping as written (and checks each `scale` against the
  base: a mismatch is a corrupt lineage, never a silent re-derivation); without it, today's
  re-derivation (legacy).
- **Migration** of the 1,826 lineages: replay each through the current family with a recorder that
  captures the chosen `BudDecomposition` (`productViaBudsBest` already records the inners it used —
  `SerendipitousBudProduct.recording`), write `buds`, re-replay with the recorded grouping and require
  the stamped `hash`; a lineage whose re-replay differs is left legacy and listed (same contract as
  `FreezeLineageLeaves` for `innerPins`). `RestampStubRanks`/`VerifySchemes --check=rank` then guard
  that nothing moved.
- The same treatment applies to the TA fusion of `RecombinationTaN` (record the fused pairs).

### (b) Post-composition merge ops: one serialisation contract [in progress + proposed]

The `product-merges` branch builds `MergeShared` (pair merge, slice reduction, dead products) with
`Dce` and `Isotropy` as siblings. The contract every such node should meet — and which any future
op (Lyle's lane-merge, a flip sequence) should reuse rather than invent:

1. **Explicit indices** into the child's products as replayed (never "every product such that…").
2. **Exact scalars**, integer or `"a/b"` strings (never doubles); the node is replayed over any field
   whose characteristic divides no denominator, and `ProvenFields` re-proves the result.
3. **Pinned replacement blocks** when a merge substitutes a block (`shape@hash`), like `innerPins`.
4. **A per-node `saved`** (products removed), computable from the record alone
   (`Lineage.savedProducts`), so the SPA and the manifest can sum savings by mechanism without a replay.
5. **Determinism**: replay applies, never searches. A greedy that *chose* the merges lives in the
   writer; the node stores its choices.

Already true of `MergeShared` on the branch for 1, 2, 4, 5. `Dce` is the exception (re-derived, but
it is canonical: "drop every zero product" has one answer).

### (c) Manifest and SPA

- **`buds`** [exists, coverage widened 2026-12-30] — greedy display decomposition, e.g.
  `3×U⟨1,1,2⟩ + 1×V⟨2,1,1⟩ + 15×⟨1,1,1⟩`, with `buds_certainty` `exact` (measured) or
  `structural-estimate` (lineage inference through concat/recombination). Stamped at write time on
  stubs (`ProvenMetrics`), with `bud_classes` (independent class sizes) so a lineage naming the scheme
  as an atom infers its own profile without a decode. Two notions share the field: a measured scheme
  shows the greedy partition (each term in one bud), an inferred one the independent class sizes (a
  term counted on each axis it shares) — the SPA tooltip should say which.
- **`mergeable_products`** [exists, 2026-12-30] — dead products + the best axis's slice saving
  (`SharedProductCensus`): realisable by one merge layer, a **bound** on what merging saves (not the
  optimum: merging can create new coincidences on another axis). Absent = not computed.
- **`shared_savings`** [exists for the merge mechanism, 2026-12-31] — an integer: the products the
  `MergeShared` layers of the file's *own* lineage saved (`Lineage.mergeSharedSavings`, summed `saved`),
  i.e. the rank under the merges minus the scheme's rank. Read from the lineage record, no replay; not
  inherited through pinned leaves; omitted when 0. Guard: `TestManifestSharedSavings` (replays both
  sides). A per-mechanism split (`{"serendipitous": 12, "merge": 3, "ta": 8, "pair_fused": 2}`) is
  still proposed; `ta_fusion` carries the TA part (re-derived).
- **SPA** — the rank cell shows a `−k shared` badge when `shared_savings > 0`, and the sort menu has
  "shared savings ↓" [exists, 2026-12-31]. Proposed: a `mergeable_products` column with a filter "has
  mergeable products" (the free-record hunting list); in the lineage view, fusion and merge nodes
  highlighted with their `saved` (a serendipitous node lists its buds → target blocks).

### (d) Related external techniques

- **Lyle 2026** (repository `waydelyle/fmm-49-tensor-records-and-obstructions`, `paper/FINAL_REPORT.md`
  §1.4, 2026-12-29): (1) *lane-independent oblique shared-factor block synthesis* — project the outer
  block tensor along lane hyperplanes `(u_k, v_k)` **before** instantiating the inner schemes, then
  merge 2- and 3-term collinear shared factors across lanes (46 of his 49 records): an oblique
  projection followed by exactly the slice/pair merges of §0, at the block level; (2) *shared-U pair
  synthesis* — `7x7x16:496` has 24 disjoint U-pairs (up to sign) and 448 singletons; lifting
  singletons by `⟨2,4,2⟩:14` and pairs by `⟨2,4,4⟩:26` gives `⟨14,28,32⟩ = 448·14 + 24·26 = 6896`:
  this **is** a U-bud serendipitous product (`SerendipitousProduct(7x7x16, 2,4,2)`), reachable by our
  engine whenever that base is held; (3) depth-2 oblique projection then 3-mode rank reduction.
- **He 2026** (`he-oblique` source, REFERENCES [94]): oblique hyperplane projection deletion — replace
  an index space by `α^⊥` along `β`; products whose transformed factor falls in `span(α)`/`span(β)`
  die; then a pivot-exchange 2-reduction (a pair merge). Our `SubstitutionProjection` is the coordinate
  case. Shared products are its *output*: the census should run on every projected stub.
- **Schwartz–Zwecher 2025** (arXiv:2508.01748): kin-row unification — a de Groote transform of an
  embedded `⟨2,2,2;7⟩` makes products kin with aggregation products, then unites them.
  Construction, not search (`kin-row-unification.md`).
- **Smith 2002 / Perminov** (buds, combined buds; *Meta Flip Graph meets Serendipitous Product*): the
  bud decomposition and the serendipitous product; KMW 2026 search for bud-rich bases by flips.
- **Missing tool: flip search scored by bud structure.** Partly exists as probes:
  `ProbeSerendipWalkGen` (walks a base's flip graph at fixed rank, objective = the serendipitous
  family's product cost; found the ⟨4,5,7⟩ representative behind five records, 2026-10-13) and
  `ProbeFlipBudHarvest` (budScore proxy vs real cost). Not a pipeline stage: nothing runs it over the
  catalog's bases, and no walk targets *mergeable* coincidences (objective = `mergeable_products` after
  a composition, or slice-rank deficiency of selected groups). Proposed: a `docs.explore` → `search`
  promotion with two objectives (bud product cost; post-projection merge count), seeded from the
  bases `ProvenOuterBases` lists.

## 4. What the 2026-12-30 work changed [exists]

- `ProvenMetrics` — write-time intrinsics funnel (sibling of `ProvenFields`), called by
  `SchemeIO.writeStub` (every pin writer and every stub writer): `additions`, `zt` (only with `Z`),
  `has_buds`/`buds`, `bud_classes`, `projection_margin`, `mergeable_products`.
- `SharedProductCensus` — the exact census (analysis only; the rewriting op is `MergeShared`).
- `StampProvenMetrics` — the backfill + census driver (one decode per scheme).
- Manifest: a stamped pin is not decoded (`ManifestIntrinsics.needsDecode`), so it needs no metrics-cache entry; the cache (#125) stays the fallback for unstamped files; lineage bud inference resolves
  `shape@hash`, `Upstream(…)` and `naive-…` atoms from stamps (`ManifestBudResolver`);
  `mergeable_products` forwarded.

## 5. Optimality tiers

`mergeable_products`: **bound** (one greedy layer, best axis). Bud profiles: `exact` when measured, a
**structural estimate** when inferred through concat/recombination (misses coincidental merges —
precisely what the census measures). The serendipitous decomposition: **bound** (cheapest of a
structural family). None of these is an optimum over merge or bud partitions.

## 6. Census results (2026-12-30)

10,449 schemes decoded (every pin, every explicit file, every derived stub ≤ 16, 300 sampled larger
stubs): 124 carry mergeable products, 1,108 products in all; 0 of 1,212 explicit published files.
Five give records once merged (verified exact), led by Zortex's ⟨20,23,30⟩ 7626 → 7608 (ternary,
every field). Details, candidates and repro: `research/SHARED_PRODUCTS_CENSUS.md`; data
`research/shared-products-census-2026-12-30.tsv`. The ⟨20,23,30⟩ case is the argument for (c): a
−18 record sat in a pinned file with no manifest field to say so.
