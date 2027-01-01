# Kin-row reduction on block recombinations: what Orly does beyond DCE (2026-12-30)

Issue #33 left two of Aviv Orly's rows out of reach after #116 (dead-product removal):
Q⟨7,13,13⟩ = 793 (ours 794) and Q⟨17,22,28⟩ = 5887 (ours 5894). This note says where his
extra products are saved, and what we built to save them. Every count here is a **bound**
(greedy planner, bounded allocation list), never an optimum.

## 1. Diagnosis

**His own words.** The issue-33 text: "removes products that read zero regions after
invertible changes of basis, and merges products that share a factor". His release r10 README
(github.com/aviv-stack/matmul-explicit-schemes) is more precise: "the merging of products that
share a factor, often after exact changes of basis in the blocks chosen so that products of
different blocks share one or vanish on a joint restriction of coordinates (165 rows)", plus
"shared-factor compression" of whole parents (⟨11,24,27⟩ 4066 → 4055, ⟨12,24,26⟩ 4124 → 4108).
The issue-33 schemes themselves have no PROVENANCE row (they predate the repository's
releases); the counts below come from the files.

**Counters on the files** (`docs.explore.ProbeSharedFactorMerges`, exact):

| scheme | r | groups sharing a factor direction (U/V/W classes > 1) | savable by merging as is |
|---|---|---|---|
| Orly ⟨13,7,13⟩ (gist) | 793 | 17 / 23 / 9 | 0 (already merged) |
| ours 7x13x13-r794-derived-9c88fc5 (Strassen, 4+3 / 7+6 / 7+6) | 794 | — | 0 |
| ours 7x13x13-r794-perminov_Q | 794 | — | 0 |
| Orly ⟨28,22,17⟩ (gist) | 5887 | — | 0 |
| ours 17x22x28-r5894-derived-a1932ea | 5894 | — | 0 |
| ours 11x11x20-r1510-derived_dce | 1510 | — | 0 |

So no scheme on either side contains a free merge: coincidences are not found, they are
**made**. His ⟨13,7,13⟩ block supports split the axes 6|7, 3|4, 6|7 (best-separating
coordinate partitions), i.e. an uneven ⟨2,2,2⟩ tiling with the *second* block larger on every
axis, not our 794's orientation (first block larger everywhere).

**Why our 794 cannot merge.** In a recombination, leaf product t of base product k reads the
form `X_k = Σ α_k(IJ) A_IJ` (blocks embedded top-left). On uneven blocks a leaf cell is reached by
a subset of those blocks; call a cell an *agreement cell* of (k, k') when k and k' read
proportional forms there (e.g. row 3 of `A11 + A22` with A11 4×7, A22 3×6 reads A11 only — the
same as `A11` itself). Two instances (k,t), (k',s) merge when two of their three factors lie on
agreement cells of (k,k') and coincide (the third factors add). Our 794 tiling has 7 distinct leaf
shapes, no dead cell and **no pair (k,k') with agreement on two factors** (the bigger blocks cover
every cell the smaller ones do, and the leaf trimming removes the rest): zero merge room. The
merge room exists on other orientations of the same split, at a higher plain price.

**What reaches 793.** The Winograd ⟨2,2,2⟩:7 rep (`winograd_1971-511df05`, orientation pnm) on
3+4 | 7+6 | 6+7 prices **797** plain; changes of basis of its leaves kill **2** products (DCE)
and make **1** pair of instances of products of two different leaves read the same (u, v): they
merge. 797 − 2 − 1 = **793**, Orly's count. (Several other reps/orientations give the same.)
So Orly's step is: uneven recombination, leaf isotropies chosen to create dead products *and*
kin products, then merge — exactly the "kin-row unification" of Schwartz–Zwecher
(`docs/notes/kin-row-unification.md`): create kinship by an equivalence transform of a
sub-block, then unite.

**⟨17,22,28⟩.** The perminov_cr15_cn24 / solven-orbit ⟨2,2,2⟩:7 reps on 9+8 | 10+12 | 16+12 price
**5904** plain; the planner reaches **5872** (−32: one dead product and 28 merge groups; the greedy
places a few merges and kills, and the compression then merges whole slices, which is where most of
the saving comes from) — **below
Orly's 5887**. (The cheapest 40 tilings, all 14+14 on the last axis, have no merge room: the
plain-cheapest tiling is not the merge-cheapest one.)

**Other mechanisms checked.** Lyle 2026 (fmm-49 records) uses (a) oblique lane projection +
collinear merges and (b) U-buds of a flipped base. Orly's provenance names neither; (b) is our
bud product (`SerendipitousBudProduct`) with base choice as the variable — a flip search scored
by bud structure is a separate follow-up, not built here.

## 2. What we built

- `recombination.SharedFactorMerge` — exact shared-factor compression. Products whose factor on
  one axis is the same direction form a slice `u ⊗ S`; `S` is rewritten with `rank(S)` terms
  (the two-factor merge is `rank(S) = 1`). Greedy to a fixpoint, *recorded* as layers.
- `Lineage.MergeShared(child, step)` — one recorded layer; replay (`SharedFactorMerge.apply`)
  applies it and checks it (shared direction, slice identity), never re-derives it. JSON:
  `{"op":"MergeShared","drop":[i…],"groups":[{"axis":"U","products":[i…],"scale":[q…],
  "basisV":[i…],"basisW":[i…],"coefV":[[q…]…],"coefW":[[q…]…]}…],"child":…}`. Product
  indices refer to the child's product order; `q` exact rationals. `Lineage.savedProducts` /
  `mergeSharedSavings` count the products a layer / a lineage saves by this mechanism.
- `recombination.KinRowReduction` — the planner. Agreement cells from the base and allocation;
  candidates = kills (a rank-one factor onto a dead cell) and merges (two instances onto the
  same agreement cells, two factors); each placement is a set of *column* / *dual* constraints on
  the leaf's change-of-basis matrices (`u = a bᵀ` on cell (i,j): `P⁻ᵀe_i ∝ a`, `Q e_j ∝ b`; v and w
  give dual constraints), solved exactly (`Space.solve`); greedy with restarts, the result built
  and compressed — the build is the truth. Lineage:
  `MergeShared(…MergeShared(Recombination(base, allocs, [Isotropy(leaf, P, Q, R)…])))`.
- Drivers: `docs.migrate.MaterialiseMergeRecombinations` (targets × bases × allocations, top-K
  re-priced, replayed, verified, written), `docs.migrate.ApplyMergePlanToStubs` (post-pass over
  existing recombination stubs), `docs.explore.ProbeSharedFactorMerges`, `ProbeKinRowReduction`.

**Tractability of the isotropy search.** It is not an enumeration of GL(n) elements: each
placement is a linear feasibility problem (nullspaces of ≤ dim vectors, exact rationals), so a
leaf of side ≤ 16 is planned in milliseconds; a ⟨17,22,28⟩ allocation (leaves ~9×12×16, 1000+
products) in about a second. The limit is the allocation list (plain-cheapest ≠ merge-cheapest),
not the planner.

**Not in the closure.** Like DCE (#116) it runs as a driver step (playbook), not inside
`RecursiveMaterialiser`: the closure prices millions of allocations by rank arithmetic, the
planner needs the leaves' coefficients.

## 3. Measurements

All numbers are Q bounds, exact (`Verifier.isExactNonCubic` on the replayed lineage), 2026-12-30.

**Band sweep** (`MaterialiseMergeRecombinations --top=60 --restarts=8`, ⟨2,2,2⟩:7 reps, all 455
shapes 4 ≤ n ≤ m ≤ p ≤ 16, ~17 min). On the best tiling of each shape a kill or merge fired on 104
shapes (419 products saved against the plain price). 110 ties with the catalog, **9 new bests**:

| shape | was (catalog = FMM = Perminov) | now | mechanism | fields |
| --- | --- | --- | --- | --- |
| ⟨5,7,11⟩ | 277 | **276** | 1 merge, 1 kill | F3,Q,R,C |
| ⟨5,7,13⟩ | 324 (FMM/Perminov 325) | **322** | 2 merges, 1 kill | F3,Q,R,C |
| ⟨5,8,11⟩ | 312 | **310** | 1 merge, 1 kill | F3,Q,R,C |
| ⟨5,9,11⟩ | 353 | **352** | 1 merge | F3,Q,R,C |
| ⟨5,10,11⟩ | 386 | **385** | merges already in the plain build | F2,F3,Z,Q,R,C |
| ⟨5,13,16⟩ | 717 (Orly r10: 715) | **711** | 5 merges, 1 kill | F3,Q,R,C |
| ⟨5,16,16⟩ | 868 | **864** | none: a plain tiling the closure had not priced | Q,R,C |
| ⟨7,7,16⟩ | 539 (Orly r10: 535) | **534** | 2 merges, 1 kill | Q,R,C |
| ⟨7,13,13⟩ | 794 | **793** = Orly #33 | 2 kills, 2 merges | F3,Q,R,C |

**Stub post-pass** (`ApplyMergePlanToStubs`: unwrap each recombination stub, re-plan its own
allocation). ≤ 16: 523 stubs, 2 shrink (−3), none beat the catalog (the band sweep had already taken
the room). Dims 17–32, a stride sample of 120: **18 shrink, 113 products saved** (histogram
saved→stubs {1:4, 3:3, 4:2, 5:2, 6:1, 7:1, 8:1, 10:1, 11:1, 16:1, 24:1}), 5 beat the catalog:

| shape | was | now |
| --- | --- | --- |
| ⟨19,22,25⟩ | 5912 (= FMM) | **5911** |
| ⟨21,28,29⟩ | 9376 (= FMM) | **9352** (24 coincidental merges, no isotropy) |
| ⟨17,31,31⟩ | 8832 (FMM 8832) | **8811** |
| ⟨17,22,32⟩ | 6615 (FMM 6644) | **6610** |
| ⟨25,31,32⟩ | 12872 (FMM 13169) | **12861** |

plus ⟨17,22,28⟩ **5872** (Orly 5887, FMM 5940) from the targeted run. Most shrunk large stubs stay
above the catalog best, because the best is another construction: the room is real but needs the
allocation search, not just the stub's own allocation. The full ~22k-stub post-pass was not run.

**Free merges in third-party schemes** (shared-products census, `research/SHARED_PRODUCTS_CENSUS.md`
on branch `shared-products`; registered here with `MergeSharedOnSchemes`, child = the pin's own
`Upstream` lineage): ⟨20,23,30⟩ Zortex 7626 → **7608** (every field, still ternary),
⟨14,30,32⟩ Orly 7298 → **7296**, ⟨13,19,22⟩ Orly 3201 → **3200**, ⟨21,23,25⟩ our 6494 → **6493**.

**Bug found while measuring** (guarded by `TestRecombMerges`): the bridge oriented a sorted leaf by
first shape match while the lineage it wrote used the explicit axis map; on a leaf with repeated dims
the two differ and the lineage replayed to a non-scheme. Merges already present in the plain build
were also dropped from the recorded steps (⟨5,10,11⟩ planned 385, replayed 389).

## 4. Full pass over dims 17–32 (2026-12-31)

Every derived stub of max dimension 17–32 (15,629 files) went through `ApplyMergePlanToStubs --all-stubs`
(3 threads; order: the 29 stubs with `mergeable_products > 0`, then the 5,149 recombination stubs, then the
10,451 others, catalog-best first). Recombination stubs with recorded leaves are re-planned (`plan`); every
other stub is replayed and its free merges taken (`free`: `SharedProductCensus` gate, then
`SharedFactorMerge`, child = the stub's own lineage). A shrink is written when it beats the catalog-best of its
shape over **any** field it is proven valid over (Z, Q, R, C, F₂, F₃), through `writeStub` (ProvenFields).
Every count is a **bound**.

| | stubs |
| --- | --- |
| planned (`plan`) | 3,381 |
| replayed for free merges (`free`) | 10,264 |
| F₂-only (out of the rational planner's scope; 424 of them first reported as errors, now `skip-field`) | 1,984 |
| shrunk | 1,694 (26,262 products) |
| written as a new best in some field | 582 (489 kept after pruning stubs a later one dominates) |

Histogram (products saved → stubs): 1: 262, 2: 186, 3–5: 341, 6–10: 261, 11–20: 248, 21–50: 276,
51–100: 98, 101–200: 21. The large savings are free merges on **projection** stubs (`⟨…⟩ ∖[…]`): a
projection zeroes rows, and products that then coincide or share a factor are not merged by the closure (the
census of `research/SHARED_PRODUCTS_CENSUS.md` had seen it on FMM's ⟨27,28,28⟩). Most of the Z/F₂ records
come from there: the merge keeps integrality whenever the slice rewrite has ±1 ratios.

Gaps run (`MaterialiseMergeRecombinations --top=30 --restarts=4 --threads=3`, the 303 shapes of dims 17–32
where an FMM / Perminov / upstream-repository rank is below ours, almost all Orly 2026 thin shapes): 2 new
bests, Q⟨7,8,17⟩ 632 (FMM 635) and Q⟨8,22,23⟩ 2432 (= FMM 2432, a plain tiling the closure had not priced).
The ⟨2,2,2⟩ tilings do not reach Orly's thin-shape ranks (⟨3,23,29⟩: 1490 vs his 1436).

Cascade (concat / Kron on the parents of the new bests, `SchemeSweep --mode=materialize
--strategies=concat,kron`, candidate shapes chosen by exact rank arithmetic, iterated to a fixpoint per field):
1,486 more stubs, almost all Z (the integer catalog above dim 16 is thin: ⟨3,24,26⟩ had no Z scheme at all).

Discovery verdicts (`StampDiscoveryVerdicts`, per field, against this catalog on master and the FMM-Lille,
Perminov and upstream-repository rank snapshots in `references/catalogs/`): Q 106 below every published
rank, 17 matched by one (Orly 2026 thin shapes, FMM ⟨8,22,23⟩); Z / F₂ / F₃ records are `true` when no
external rank is lower, `TBD` when only an upstream rank of unknown field is.

**Exactness.** A planned recombination is verified in full (`Verifier.isExactNonCubic`). A free merge is not:
its replay proves exactly that each recorded group shares its factor, preserves its slice and drops only zero
products (`SharedFactorMerge.apply`), so the merged scheme computes the child's tensor; the child is a catalog
stub. The full modular check took 5–10 min per candidate on the dense projection stubs of dims 20–32, so it is
not run. Since 2027-01-01 a free merge is still checked before its write: an exact random matmul over
GF(1 000 003) for Z/Q/R/C and over GF(2) / GF(3) for F₂ / F₃, in every field it will be stamped with
(`Verifier.spotCheckFailuresOverFields`, about a second per stub; the same check as `VerifyMergeSharedStubs`,
#141, which found all 506 MergeShared stubs of schemes ad8cdba OK). A failure refuses the write. Guard:
`TestApplyMergePlanToStubs.corrupted_free_merge_is_refused_before_the_write`.

**Bug found** (guarded by `TestRecursiveMaterialiserZGate`): a `--field=Z` materialise sweep offered the
DIS09 / Pan-TA cube (denominators) for ⟨18..32⟩ cubes; the characteristic-0 spot-check accepted it and the
sweep wrote ten "wins" over the Z catalog stamped `fields_not [F2, Z]`. `verifiesOver(Z, …)` now requires
integer coefficients and `writeToDisk` refuses any stamp without the sweep's field (it did only for F₂/F₃).
The nine of those cubes that beat the F₃ catalog are kept as F₃ records; the ⟨18,18,18⟩ one beat nothing and
was deleted.

**Not done.** F₂-only stubs (1,984) need a characteristic-2 planner. 133 shrunk stubs that are not the best of
their shape are pinned leaves of 319 other stubs; those users were scanned by the same pass, nothing to add.
