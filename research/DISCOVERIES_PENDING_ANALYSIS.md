# Discoveries pending analysis

Scratch file for experimental results that should NOT be lost if a
process is killed mid-investigation. Once a finding here is digested
into the catalog (cited-bounds.json / derived-bounds.json / a
materialised scheme JSON), move it from here to its permanent home.

---

## 2027-01-02 — shared-product merges on the Q coverage stubs at dims 33–48: only projections gain; the band is far from its concat/Kron fixpoint (PARTLY DIGESTED, PR pair `merge-pass-coverage-33-48`)

**Claim.** The coverage sweeps (schemes#46/#49/#52) built their dim 33–48 Q stubs by concat/Kron and never priced
`SharedFactorMerge`. A stratified sample shows concat/Kron/SumInner stubs have no unpriced shared products; only
`Project` stubs do (written by the #46 pilot before #152 priced projections after their free merges).

**Repro.** `MergeSharedOnCoverage --field=Q --min=33 --max=48 --sample=300` (sample), then
`--op=Project --execute` (apply); cascade candidates from the coverage DP (`predict.py`, concat/Kron over
catalog ranks) with and without the new stubs, swept by `SchemeSweep --mode=materialize --strategies=concat,kron`.

**Breakdown** (12 877 catalog-best Q stubs at max dim 33–48; sample 257, 11 strata by band × top lineage op):

| Top op | Sampled | With a saving | Mean saved / stub | Max |
| --- | ---: | ---: | ---: | ---: |
| ConcatCols / ConcatRows / KronProduct / SumInner / Atom | 229 | 0 | 0 | 0 |
| Project (30 in the band, all at dims 33–40) | 27 | 23 (85 %) | 11.2 | 30 |

- Time: median 0.3–12 s per stub, up to 75 s (one ⟨46,46,46⟩:40832 replay ran out of a 6 GB heap).
- Applied to all 30 `Project` stubs: 24 shrink (−307 products), 22 kept as records (2 were then beaten by
  the cascade of their own shape). Best: Q⟨14,18,35⟩ 5028 → 4998, Q⟨16,16,35⟩ 4969 → 4941, Q⟨16,28,35⟩ 8643 → 8615.
- Cascade: the DP names 62 shapes whose prediction the new bests lower; one sweep round wins 46 of them
  (e.g. Q⟨29,35,45⟩ 22755 → 22541, Q⟨30,35,42⟩ 21477 → 21285); a second prediction finds nothing more.
  68 new stubs, −2 782 products in total (merges −277, cascade −2 505). All bounds.
- Recombination planner (`KinRowReduction`): no candidate — the 93 stubs in the band holding a
  `Recombination` node hold it under Concat/Kron, never at the top.

**Status / follow-ups.**
- **The band is not at its concat/Kron fixpoint against today's catalog:** the same DP predicts 3 397 Q shapes
  at max dim 33–48 improvable, about 111 000 products in total, independent of this pass. The cause is the
  ≤ 32 records that landed after the bands were swept (closure #50, projection #55, pin neighbours #56). A
  re-cascade of 33–48 is the biggest open gain here.
- Q 49–56 (schemes#57, in progress): expect gains only on `Project` stubs, if any.
- Z/F3/F2 33–48 (in progress): same expectation for Z; for F2/F3 run the merge mod p
  (`MergeSharedOnCoverage --field=F2|F3`), where more products coincide; not measured.

## 2027-01-02 — snap and solve on the C-only schemes: Kaporin ⟨4,4,4⟩=48 has REAL points, no rational one found yet (OPEN)

**Claim.** The catalog holds no R-only scheme and 3 C-only ones. None of them could be turned into a
new exact Q scheme by snap and solve in a ~1.5 h attempt, but Kaporin's ⟨4,4,4⟩=48 family has real
points (so R⟨4,4,4⟩=48 holds inside it), and it is **not** the DPS family.

| C-only scheme | Q counterpart at the same rank | Outcome |
| --- | --- | --- |
| AlphaEvolve ⟨3,4,7⟩=63 | DPS 2025 (`3x4x7-r63-dumas_pernet_sedoglavic_2025`, Q/F3) | Historical only: DPS *is* its rationalisation by an isotropy action (identical rank profile, see below). A real-point homotopy from it stalled (residual 5e-3 at μ = 1e-3) and was stopped. |
| AlphaEvolve ⟨4,4,4⟩=48 | DPS 2025 | Skipped: already rationalised by DPS. |
| Kaporin 2024 ⟨4,4,4⟩=48 | DPS 2025 and Paprzycki 2026 are Q, but a **different** family | Real point found; rational point not found. |

**Invariants (rank profile).** Multiset of `(rank U_r, rank V_r, rank W_r)` over the products, an
isotropy invariant:
- DPS ⟨4,4,4⟩=48 and AlphaEvolve ⟨4,4,4⟩=48: 32 × (1,1,1) + 16 × (2,2,2).
- Kaporin ⟨4,4,4⟩=48 and its real point: 32 × (1,1,1) + 16 × (4,4,4). Not equivalent to DPS.
- AlphaEvolve and DPS ⟨3,4,7⟩=63: the same profile (10·(1,1,1), 12·(1,2,1), 12·(1,3,1), 2·(1,4,1),
  6·(2,1,2), 15·(2,2,2), 6·(2,3,2)), consistent with DPS's isotropy projection.

**What worked.**
1. Kaporin's file is numerical (residual 5.7e-12); Levenberg–Marquardt polishes it to 4.6e-16.
2. Homotopy toward the reals (penalty μ‖Im z‖², μ = 1e-4 → 100): at μ = 0.1 it lands on a **real**
   solution, residual 3.9e-16, max |Im| 1e-24, same rank profile. Fully dense (no zero coefficient).
3. Local dimension at that point: Jacobian nullity **151** = 142 trivial (GL₄³ mod scalars: 46;
   per-product rescaling: 96) + **9 genuine moduli**.

**Where it got stuck.** Fixing coordinates one at a time to simple rationals (0, ±1/4, ±1/2, ±3/4),
re-projecting after each, reaches an isolated point after 151 fixes, but the other 2,153
coordinates are then algebraic, not rational (2,145 of them are not within 1e-10 of any fraction
with denominator ≤ 64). Zeros first: only 46 coordinates could be driven to 0 before the next jump
(0.34) failed. Reason: generic coordinates are not a rational parametrisation of the family, so the
0-dimensional fibre has degree > 1. The trilinear trick (U, V rational ⇒ W by an exact linear solve,
`SnapAndSolve.solveW`) only helps once U and V are both rational and on the variety.

**Next ideas (not tried).**
- Keep Kaporin's Z₃ cyclic symmetry through the homotopy (a third of the unknowns), then normalise
  the 32 rank-one products with GL₄³ (rational gauge: four generic vectors to the standard basis).
- Look for a rational point on the 9-dimensional moduli directly: choose the fixed set so that the
  remaining unknowns enter linearly (fix V and W of a product block, solve U exactly, alternate).
- Hensel/p-adic: a solution mod p on the same component (flip-graph search over F_p seeded with the
  profile), lifted and rationally reconstructed.

**Repro.** `research/snap-and-solve/` (Python, numpy + scipy): `run_kap.py`, then
`snap.py kap_mu0.1.npy 0` and `snap_zero.py kap_mu0.1.npy 1 kapzero`. The exact last step and its
tests: `eu.solven.matmul.search.SnapAndSolve`, `TestSnapAndSolve` (recovers DPS ⟨4,4,4⟩=48 exactly
from a copy with 1e-10 noise on U and V; refuses a (U, V) no W completes).

**Status.** OPEN. Nothing registered: a real point with algebraic coefficients is not an exact scheme
(exact-only rule), and no rank changes.

---

## 2027-01-01 — FMM-Lille gap census after schemes#38–#41 (+ open #39): 4 index rows left, none backed by a valid FMM artifact; ⟨4,18,21⟩ newly audited `index_only` (OPEN)

**Claim.** Counted from scheme content (not the manifest) on schemes master `c2b7ac133` plus the files
schemes#39 (`closure-2026-12-31`) adds, FMM-Lille beats our best R/Q (non-commutative) rank on exactly
**four** shapes — every one an FMM "serendipitous with correction terms" row:

| shape | ours | FMM | FMM recipe |
|---|---:|---:|---|
| Q⟨4,18,21⟩ | 975 | 974 | (⟨2,6,7⟩:65 − 2) ⊗ ⟨2,3,3⟩:15 + ⟨4,3,3⟩:29 |
| Q⟨8,27,30⟩ | 3750 | 3744 | (⟨4,9,10⟩:250 − 12) ⊗ ⟨2,3,3⟩:15 + 6⟨4,3,3⟩:29 |
| Q⟨16,20,28⟩ | 4960 | 4936 | (⟨4,5,7⟩:104 − 17) ⊗ ⟨4,4,4⟩:48 + 8⟨4,4,8⟩:95 |
| Q⟨20,24,25⟩ | 6474 | 6466 | (⟨5,12,5⟩:204 − 42) ⊗ ⟨4,2,5⟩:32 + ⟨16,2,5⟩:126 + 2⟨4,6,5⟩:90 + 16⟨4,4,5⟩:61 |

The other rows of the 2026-12-31 list closed elsewhere: the imports (Q⟨2,13,13⟩ 245 via schemes#41,
Q⟨13,14,15⟩ 1643 Sidebottom pin), the projection rows (closure, #39), ⟨7,7,17⟩/⟨7,8,17⟩/⟨8,22,23⟩
(kin-row, #40), ⟨20,24,25⟩'s neighbours and ⟨4,28,30⟩.

**Diagnosis (exact bud census, `ProbeFlipWalkSerendipGeneric` + a rational span check).**
- **⟨4,18,21⟩ (new here) is the ⟨8,27,30⟩ case at minimal scale.** The ⟨4,3,3⟩ block is an n-axis
  enlargement of ⟨2,3,3⟩, so it needs a **V-bud** (two products sharing the 6×7 form) in a rank-65
  ⟨2,6,7⟩. The only rank-65 representative we can fetch (Orly r12, pinned twice: Orly's repo and
  Perminov's ZT mirror, same bud profile) has one **U**-bud (shared 2×6 form); a shared-U pair fuses
  along the 7-axis into ⟨2,3,6⟩:30 = 2·15, no saving. No orientation swaps the roles (the bud's
  internal axis is the one the shared form does not live on, in every orientation). FMM credits the
  65 to Orly, whose repo holds only that file, so FMM's representative — if its recipe is faithful —
  is a re-derived one nobody publishes in a repository (checked: Orly, Perminov `known/tensor`, every
  wired repo, Perminov's serendipitous catalog). Nothing to pin.
- **No single flip creates a V-bud** from either base: for every shared-U pair (a,b), no other
  product's V-form lies in span(V_a, V_b) (exact rational check), so the plateau walk has no one-step
  exit.
- **Flip walks, serendipitous objective, inner ⟨2,3,3⟩:** ⟨2,6,7⟩:65 from Orly — 6×40k, 6×500k with
  rank excursions ≤ +2, 4×2M with ≤ +3 and worse-accept 0.2: best stays 975. ⟨4,9,10⟩:250 from
  Perminov — 4×30k, 3×300k (≤ +2), 1×1M (≤ +3, worse-accept 0.2; a second seed was stopped, the shape being audited `artifact_invalid` anyway): best stays 3750.
- **⟨16,20,28⟩ / ⟨20,24,25⟩:** `MaterialiseSerendipitousWins` finds nothing; priced every ⟨4,5,7⟩:104
  representative we hold (8 Perminov `serbase`/`c92x` reps + our flip-walked one) — best 4960 (ours),
  the Perminov serendipity bases 4964–4978; both ⟨5,5,12⟩:204 reps in every orientation — best 6474.
  Consistent with the 2026-07 findings below (⟨16,20,28⟩ display term-count inconsistent; ⟨8,27,30⟩'s
  real artifact is a cross-slot "fusion kernel", not buds).

**FMM's own artifacts (downloaded for analysis only, scratch, never committed):** ⟨4,18,21⟩ = **989**
triads — the recipe on FMM's ⟨2,6,7⟩ file, which has **66** triads and one B-side pair (64·15 + 29);
the 974 index re-prices it with Orly's 65, which cannot carry it. ⟨8,27,30⟩ 3736 triads (audited
`artifact_invalid` 2026-10-13), ⟨16,20,28⟩ / ⟨20,24,25⟩ placeholders — unchanged. So no published,
valid scheme beats ours on any of the four; ⟨4,18,21⟩ is recorded in `references/fmm-artifact-audit.json`
(`index_only`, index 974, artifact 989), which takes it off `FmmCrossCheck`'s WORSE list while the index
stays at 974.

**What is missing (all four).** Not an op we can add in Rational and wire: the savings need either a
representative nobody publishes (⟨4,18,21⟩, ⟨20,24,25⟩), or the fusion-kernel device (⟨8,27,30⟩,
probably ⟨4,18,21⟩ too) whose decisive test (self-contained joint-tail pair vs cross-slot cancellation,
2026-07-10 entry) is still open, or span-compressed buds that the base cannot carry (⟨16,20,28⟩).
Next step if resumed: run the 2026-07-10 decisive test on ⟨4,18,21⟩ — its σ=1 makes it the smallest
kernel (one unit) — by slot-frame projection of FMM's artifact (analysis only, never copied).

**Repro.** `mvn -q -o exec:java -Dexec.mainClass=eu.solven.matmul.docs.explore.ProbeFlipWalkSerendipGeneric
-Dexec.args="<base.json> ABC->ABC 2 3 3 <steps> <seeds> <target> <label> [maxRankAbove worseAccept coefCap]"`.

## 2026-12-31 — exact import gate: 668 Aviv Orly files + Sidebottom ⟨13,14,15⟩:1643 pinned, 177 concat/Kron records (DIGESTED, PR pair `exact-import-gate`)

**Claim.** The 668 Aviv Orly files ledgered in `upstream-refusals.json` for precision (exact rational
schemes, denominators up to ~100 digits) all pass the exact gate and are pinned (Q⟨2,13,13⟩=245, was 254;
Q⟨4,26,31⟩=1945, was 2022; Q⟨4,25,32⟩=1930, was 2003; …). Sidebottom's `oblique/` directory (2026-11-29)
was outside the registry pattern; its Q⟨13,14,15⟩=1643 (FMM-Lille's `Sidebottom:2026aa`) is pinned, the rest
of `oblique/` follows on the 3-hourly sync. A concat/Kron pass over the 513 shapes a DP on per-field bests
predicted (`--field=Q`) wrote 177 stubs below the catalog (e.g. Q⟨28,29,32⟩ 12320 → 12240).

**Repro.** `ImportUpstreamSchemeRepos --repo=aviv --pin-large --retry-refused` (and `aviv-stack`);
`--repo=sidebottom --pin-large --max-dim=15`; `SchemeSweep --mode=materialize --field=Q
--strategies=concat,kron --shape-file=…`. Discovery verdicts: `research/discovery-audits/` (TSV + generator),
stamped by `StampDiscoveryVerdicts`: all 668 are firsts against the state at their commit dates.

**Status.** Digested (schemes + code PR pair). Upper bounds, not optima.

## 2026-12-31 — closure after the 2026-12-30 imports: F2 recombination 17–32 still open past rank 1500 (OPEN)

**Claim.** Concat/Kron is at a fixpoint in Q, F3, Z and F2 for every shape with max dim ≤ 32. A DP
over the per-field bests (sum over axis splits, product over factorisations) predicts 0 strict
improvements in each field. That is optimal within that rule set, not a rank claim. F2 recombination
over a directed pool (F2⟨4,4,4⟩:47, ⟨4,4,5⟩, ⟨4,4,8⟩ + small integer bases, `--stagnation=20000`) was
still winning ~70% of shapes per 150-shape chunk when it was stopped for time at relative-gap rank 1500
of the 3,957 shapes where F2 > Q. Ranks 1–300 had been swept on 2026-12-30.

**Repro.** Shape lists come from the per-field bests read from scheme content (`fields[]`, `m`, `n`).
They are sorted by (F2 − Q)/Q. Then run
`SchemeSweep --mode=materialize --field=F2 --strategies=recomb --stagnation=20000
--base=2x2x2,2x2x3,2x3x3,3x3x3,2x4x4,4x4x4,4x4x5,4x4x8 --shape-file=<chunk> --threads=2`.
After each chunk, run concat/Kron on the shapes the DP predicts.

**Breakdown (schemes PR `closure-2026-12-31`, 2,870 stubs).** Q 8 shapes (three below FMM-Lille by
`SubstProject`: ⟨29,32,32⟩ 14053, ⟨31,31,32⟩ 14115, ⟨31,32,32⟩ 14147). F3 115. Z 1,686, of which
1,252 shapes had no Z scheme. Two Z bugs had hidden them (`TestZClosure`). F2 1,081.

**Status.** Open: F2 ranks 1501–3957. Z and F3 recombination gave 0 and 1 wins at dims ≤ 16 and 0 of
13 on the worst F3 gaps above 16, with the directed pool. The Z > Q gaps look structural: Z has no
⟨4,4,4⟩:48. FMM-Lille is still better (R, NC) on 10 shapes. They need reaction bases (serendipitous
recipes) or are imported atoms.

---

## 2026-12-30 — free records from mergeable products: ⟨20,23,30⟩ 7626 → 7608 and four more (OPEN — to register via `MergeShared`)

**Claim.** Five held schemes lose products to a single exact shared-factor merge layer and land below
every rank we know (catalog, FMM, Perminov, upstream digests): ⟨20,23,30⟩ 7626 → **7608** (Zortex pin;
valid over every field, still ternary), ⟨14,30,32⟩ 7298 → 7296 (Orly pin, Q), ⟨13,19,22⟩ 3201 → 3200
(Orly pin, Q), ⟨21,23,25⟩ 6494 → 6493 (our derived stub, Q), ⟨5,7,13⟩ 324 → 322 (our DCE stub, Q).
Each checked: `SharedFactorMerge.compressWithStats` (branch `product-merges`) then
`Verifier.isExactNonCubic` = true.

**Repro.** `StampProvenMetrics --census=…` (census) — full table, the unverified F₂ candidate and the
side finding (⟨2,12,15⟩ / ⟨2,11,16⟩: Perminov's Q 259 / 254 not held) in
`research/SHARED_PRODUCTS_CENSUS.md`; data `research/shared-products-census-2026-12-30.tsv`.

**Status.** Not registered: the recording op (`Lineage.MergeShared`) is on the unmerged
`product-merges` branch; its agent registers them (pins stay pins — lineage over the `Upstream(…)` atom).

---

## 2026-12-26 — stub hash drift: 1,118 stubs no longer rebuilt their stamped hash (DIGESTED, schemes PR `stub-hash-drift`)

**Claim.** A stub's `hash` names the matrices its lineage built when it was written. A
cold replay of all 18,072 stubs (`ScanStubHashDrift`) found, above dim 16, 1,112 stubs
replaying at their recorded `m` to OTHER matrices, 5 replaying lower, 1 failing on a
dangling pin; ≤16 was clean (the 2 F2-only stubs only failed through the Q lookup).
No HIGHER replay (false claim) among the originals; 3 appeared transiently while
restoring parents and were restored back.

**Causes.** The #100/#109 freezes pinned each moving part to what it resolved to on the
freeze day — the before/after guard checked "the freeze does not change the replay",
never "the replay is the stamp". Restored per cause: legacy filename stems pinned to
the catalog-best instead of the file they name (284, `HISTORY_STEMS`); an exact leaf or
serendipitous inner block frozen on a same-rank sibling (405, `SUBSTITUTION`); an outer
stub stamped from what an inner pinned stub replayed before that inner one moved (130,
`DEEP_SUBSTITUTION`); an earlier lineage version (5). 85 of those 824 were collateral:
stubs stamped from a parent's drifted content, broken by the parent's restore and
restored onto a twin that keeps that content (47 twins kept, every one pinned). 69 healed
when their parent was restored. 311 were unreachable and restamped to what they build
(`RestampStubRanks --hash-drift --direction=all`): 306 same rank, 5 lower; 7 of them are
Aviv Orly upstream pins whose stamps predate the exact-rational hash tokens (#73); no
field claim lost (39 widened by the coefficients).

**New record (bound).** Q⟨20,24,29⟩ = 7498 (was 7499): `20x24x29-r7499-derived-d4c4153`
replays to 7498 (ConcatCols of the pinned ⟨9,20,24⟩=2480 and ⟨20,20,24⟩=5018 stubs) and
was restamped. Fields `[F3,Q,R,C]`. The other restamped-lower ones are not records
(⟨23,30,30⟩ 10986 vs 10984, ⟨3,31,31⟩ 2090 vs Orly's 2029).

**Repro.** `ScanStubHashDrift --out=…` (all stubs), `RestoreStubHashes --files=… --execute
--twins` layer by layer (rescan the stubs that pin a changed one between layers), then
`RestampStubRanks --hash-drift --direction=all --files=…`. Guard: `VerifySchemes
--check=rank` (daily) reports hash drift.

---

## 2026-12-25 — MetaFlip's 38 GF(2) certificates pinned (issue #70; follow-ups OPEN)

- **Claim:** 38 F₂ ranks from `tungsten-lang/metaflip-gf2` `index.tsv` (pinned at 4c7404c, `class=F2`,
  exact identity mod 2 each); 37 below every F₂ rank known from another source (17 formats had none),
  F₂⟨3,21,21⟩=972 above our ℤ 969. Each `fields_not: [F3, Z, Q, R, C]`. Audit in each stub's `discovery_note`.
- **Repro:** `ImportUpstreamSchemeRepos --repo=metaflip --pin-large` (about 1 min; ⟨23,31,32⟩:11988 gates in 6 s).
- **RESOLVED (#111) — under-claimed ℚ pins:** MetaFlip's ℚ⟨2,22,29⟩=899 (`8dc0506`) and ℚ⟨3,28,31⟩=1826 (`0158d53`) carry
  `fields: [Q, R, C]`, yet every denominator is odd and their image mod 2 is, term by term, the F₂ certificate
  at the same rank: they are F₂-valid (F₃ not checked). Likely cause: the modular residual reads the
  coefficients as doubles (`Verifier.residualNonCubicFp` → `denseU()`), which a 41-digit integer defeats.
  Confirmed and fixed in #111 (exact denominators in the F_p gates); both pins now claim F₂.
- **Open 2 — F₂ neighbours:** `PinNeighbours` now skips `class=F2` pins (an F₂ rank is no ℚ bound); projecting
  them onto their F₂ neighbours (and the F₂ closure in general) is not wired.
- **RESOLVED (#111) — `upstream_seen` stringified:** 4611 pin stubs carry `"upstream_seen": "{no_later_than=…}"` (a
  string; `SchemeIO.putValue` stringified maps until this branch). `StampReproductions` reads
  `upstream_seen.no_later_than` and finds nothing on them. Repaired by `FixUpstreamSeenStrings` (#111): 4 611 fixed.

---

## 2026-12-25 — lineage drift: explicit files' lineages and rank-drifted stubs (PARTLY DIGESTED; follow-ups OPEN)

- **Claim:** (1) of 1 274 explicit files with a lineage, 251 no longer replay to their own matrices
  (147 same rank, 102 better, 2 worse; 6 more do not replay). One better replay is a record:
  **F₃⟨13,13,16⟩ 1704 → 1703** (Q best stays 1693, Orly 2026, not F₃-valid). (2) 75 stubs replay off
  their recorded `m` (74 below, 1 above), not the 13 the #100 freeze reported. Restamping the 54 whose
  lower rank does not depend on the replayer gives **22 Q records** (largest ⟨23,23,26⟩ 7108 → 7050,
  ⟨23,29,30⟩ 10707 → 10661, ⟨22,28,29⟩ 9637 → 9593). All bounds. (An apparent F₂⟨3,22,24⟩ 1158 was a
  carried-over F₂ claim the replay does not hold; fields of all restamped stubs re-verified exactly.)
- **Cause:** moving parts still in the lineages: legacy filename stems that resolve to the catalog-best
  (moved by the Orly 2026 ⟨2,m,n⟩ import), `Recombination` sub-blocks resolved to the best of the day
  (leaves ignored), unpinned `SerendipitousProduct`s.
- **Repro:** `ReplayExplicitLineages --out=target/explicit-replay.tsv` (40 s);
  `MaterialiseExplicitLineageRecords --execute <13x13x16-r1709-derived-c95de64.json>`;
  `RestampStubRanks --direction=all` (dry, 55 min) then `--direction=loose --files=<54> --execute`.
- **Side finding (fixed):** `RestampStubRanks`, `RepinDanglingLineageRefs` and `GenerateHk2npConstructed`
  called `passesRandomMatmulSpotCheck(alg, 2_000, 42L)`: the third argument is ε, not a seed, so the
  check accepted wrong schemes and took hours on ⟨20..32⟩ stubs. Guard: `TestSpotCheckScale`.
- **Open:** the 22 Q records and 49 restamped stubs are today's *legacy* Recombination resolution: they
  hold only if freeze-recombination-leaves pins that resolution before honouring leaves (under its WIP
  replay they build up to +414 above). 21 drifted stubs (incl. `26x28x32-r12219`, which leaf-honouring
  restores to 12219) were deliberately not restamped. 251 explicit files keep lineages that do not
  describe their matrices. Details: `research/EXPLICIT_LINEAGE_DRIFT_2026-12-25.md`.

---

## 2026-12-22 — Aviv's ⟨2,m,n⟩ bases in the ⟨4,m,n⟩ band: 100 + 184 Q records (DIGESTED, schemes#11, #12)

- **Claim:** 100 strictly better Q ranks among the 351 shapes ⟨4,m,n⟩, 7 ≤ m ≤ n ≤ 32;
  881 multiplications below the best file held per shape (bounds, optimal-within-scope of
  the sweep's rules). Largest: ⟨4,29,32⟩ 2324→2282, ⟨4,27,31⟩ 2125→2086,
  ⟨4,27,27⟩ 1852→1815, ⟨4,28,31⟩ 2180→2150.
- **Why it worked:** 77 of the 100 stand on Aviv Orly's pinned ⟨2,m,n⟩ schemes
  (review §3A: sparse U/W, V solved linearly), recombined over small ⟨2,·,·⟩ outer
  bases or concatenated. The equal-block estimate predicted ~20 wins; the sweep found 100.
- **Repro:** `SchemeSweep --mode=materialize --field=Q --threads=4 --shape=<4xMxN list>`,
  `-Xmx8g`, about 2 h on schemes `b7ef7e51`.
- **Side finding:** the materialize report printed "—" as the incumbent for 48 of the
  wins (`lookup.find` skips stubs); fixed with `SchemeSweep.catalogBaseline`
  (`TestSchemeSweepBaseline`).
- **⟨3,m,n⟩ band (schemes#12):** 195 wins, 184 kept (11 already held by open PRs #9/#10),
  1,099 multiplications saved, 130 on Aviv's pins. Largest ⟨3,31,32⟩ 2153→2116.
- **Next:** re-sweep MetaFlip ⟨3,28,31⟩=1826's neighbours once #93/#94 land (exact reader;
  ⟨3,28,32⟩ ≤ 1910 < 1920); ⟨5..8,m,n⟩ with the same bases; re-run after #10's restamp so pins over F3
  can carry F3 into these stubs.

---

## 2026-12-22 — catalog repair: field claims of pins and stubs, closure, OOM (follow-ups OPEN)

**Done (branch `catalog-repair`, schemes + code PRs).** Q pin stubs re-stamped from their bytes
(`RestampPinModularFields`: 1,422 of 2,148 gain F₃ and/or F₂; the importer now keeps a verified F₂/F₃,
`UpstreamPin.stubFields`). `VerifySchemes --check=rank` also tests a stub's Z/F₂/F₃ against its replayed
coefficients: 239 derived stubs over-claimed (423 claims), narrowed by `RestampStubFields --narrow-only`.
4 loose stub ranks restamped. Max-dim ≤ 17 one-level closure: 32 stubs; 3 pin neighbours projected.

**Open.**
- *Who wrote the 239 over-claims?* Not traced. The write-time narrowing
  (`SchemeIO.narrowFieldsToCoefficients`) exists, so either a writer skips it or a stub's lineage moved
  after the write (bare / pinned-stub leaves re-resolving). The daily `--check=rank` now catches both.
- *Lineage field inference under-claims over F₃-valid Q pins.* `FieldAwareLookup.atomFields` gives an
  `Upstream(...)` leaf its class (`Q → [Q,R,C]`), not its stub's stamped F₂/F₃, so stubs composed of
  Orly's F₃-valid pins are stamped `[Q,R,C]` (honest, but F₃ is lost). Reading the pin stub's own
  `fields[]` (it is now coefficient-verified) would recover it; then `RestampStubFields` over the
  stubs standing on those pins.
- *Closure beyond max-dim 17.* The new 17-band stubs (e.g. ⟨2,13,17⟩ 338 → 323, ⟨14,14,17⟩
  2010 → 1989) were not propagated to 18–32: run the playbook's step 4 sweep on that band.

---

## 2026-12-22 — MetaFlip (issue #71): two exact Q schemes wait for an exact rank-row reader (DONE)

**Claim.** ℚ⟨2,22,29⟩=899 and ℚ⟨3,28,31⟩=1826 from `tungsten-lang/metaflip-gf2` (commit 4c7404c,
REFERENCES [108]), below every rank we know (Orly's index: 904 and 1828; this catalog: 972 and 1879).
**Status.** Refused by our gate (`exact=false, spot-check=true`) only because `RankRowSchemeJson` reads
coefficients as doubles: ⟨2,22,29⟩ has a 41-digit integer, ⟨3,28,31⟩ has 13,161 fractions that are not
exact doubles (denominators up to ~2.7e8). An independent `fractions.Fraction` check of the full tensor
identity passes for ⟨3,28,31⟩. Ledgered in `references/catalogs/upstream-refusals.json` with reason
"pending exact-rationals". **Repro / next.** Once the exact-rationals reader lands: delete the two
ledger entries, then `ImportUpstreamSchemeRepos --repo=metaflip --pin-large` (or `--retry-refused`)
and stamp `discovery` as for the other 11.
**Done 2026-12-22** (branch `metaflip-exact-import`, stacked on #93): `--retry-refused` pinned both
(`2x22x29-r899-metaflip_2026-8dc0506`, `3x28x31-r1826-metaflip_2026-0158d53`), exact gate passed,
`VerifyAllSchemes` 2/2. FMM Lille's live pages list 972 and 1894, so both are records (−5 vs Orly's 904,
−2 vs Orly's 1828); `discovery: true`. Ledger entries removed.

---

## 2026-12-16 — new contributors via Perminov's tracker; pinned-leaf field over-claims (IN PROGRESS)

**Sources.** `scripts/scan-perminov-contributors.sh` (now weekly in `scan-upstream-sources.yml`) found
six unregistered sources: avecvu (ℤ⟨4,11,16⟩=477, not a record: Aviv 474), Aviv Orly's releases r01–r10
(`aviv-stack`, 1,245 files, not covered by the `avivorly` index), and the addition-reduced programs of
minimumnz, Mizar-107, viftode4 and weihaoyang. Six `schemes/known/<sub>` mirror folders were unmapped,
i.e. silently not imported. Imported: 35 explicit (all exact). `aviv-stack`: 84 explicit + 1,160 pins,
of which 991 beat our catalog-best over Q, 17 tie, 152 are worse (dry run). Its fork needed a distinct
name (`solven-eu/aviv-stack-matmul-explicit-schemes`, `UpstreamPin.MIRROR_OVERRIDES`).

**Field bug.** `FieldAwareLookup.atomFields` read a pinned leaf (`shape@hash`) as its shape's
catalog-best, and an `Upstream(...)` leaf as the shape in its path. `AuditPinnedLeafFields` over 8,625
stubs: 96 candidate over-claims; the coefficient replay (`RestampStubFields`) confirmed 65 stubs
stamped Z and/or F₂ without support, and repaired 520 field sets in all (1,537 stubs scanned).
Guards: `TestBornStampedStub` (both directions).

**Verifier.** The F_p check was a dense dimU·dimV·dimW·r loop (≈100 s per dimension-30 pin, one core);
now sparse, slabbed and parallel (`TestVerifierFpSparse`: same wrong-cell count as the dense loop).

Next: finish the pins → `RestampStubRanks --direction=all` → `StampReproductions --execute` (881 notes
before the pins) → manifest → full closure sweep over the new pins as leaves/bases.

## 2026-12-15 — who published a composed rank first? (DECIDED 2026-12-16: we don't attribute)

**Question** (raised while wiring Aviv Orly [99] and kjhq [100]): when we, Sedoglavic (FMM-Lille)
or an outside contributor reach the same composed `K⟨n,m,p⟩ = r`, who gets the credit?

**Tried**: a first-publication pass. It dated every claim as an interval: commits in our schemes
repository, our snapshots of FMM-Lille and Perminov, the wired repositories' own git histories,
paper years and arXiv months. A party was "first" only when its latest date preceded every rival's
earliest. On 5 467 formats: 1 088 undetermined, and most "firsts" among composed ranks only
reflected when each catalog happened to be snapshotted. For example, ~650 formats were present in
both our catalog and FMM-Lille's at our 2026-06-16 root.

**Decision (user, 2026-12-16)**: composed schemes are not attributed, ours included. Many are common
knowledge; DIS09 computed many it never listed; FMM-Lille derives many without saying which were new;
we did the same. The README states this ("Attribution of composed schemes"), authors are free to claim
their own, and the README lists the people who have worked on the composition approach (as FMM-Lille's
main page does). `CLAUDE.md` records the rule. Explicit search-found schemes keep `discovery` /
`attribution_for_rank`.

**Draft kept** (user, 2026-12-16): `docs.explore.DraftFirstPublicationMap` rebuilds the map into
`target/first-publication-draft.json`, wired nowhere. It could become useful with past FMM-Lille
snapshots (from its maintainer, or Wayback captures of the per-format pages), the pre-2026-06-16
history in `matmulcatalog-archive`, and Perminov's per-format sub-sources.

**Declared dates first** (user, 2026-12-16, refined the same day): contributors declare dates in a
per-scheme `contribution` section of the index format (`found`, `published`, `by`, `evidence`;
spec decisions 1–5 taken, in its own PR), which we stamp as their statement. Until a source declares
one, the importer stamps the weak `upstream_seen.no_later_than` (commit date of the revision read),
and git archaeology is acceptable as a labelled "no later than" step, never a discovery date. Our own
schemes carry `contribution.found` and `reproduces` notes. Asking Perminov and Zortex waits until the
spec is merged and our own digest publishes it.

## 2026-12-12 — pinned schemes were never projected onto their neighbours (24 formats, 1 594 products)

**Claim.** Dropping a row, a column or a slice never adds a product, so each pinned scheme
⟨n,m,p⟩:r bounds the formats just below it. Nothing applied that to the pins: from 2026-11-29
(He 2026's 48 large schemes) the catalog kept recording 24 neighbour formats worse than a
projection of a pin, or of a stub standing on one. Found while testing the ⟨3,4,6⟩:54 base on
⟨16,18,19⟩ (issues #31–#58 entry below): the materialiser built ⟨16,18,19⟩=**3105** by
projecting He's ⟨17,18,19⟩=3133, against 3204 in the catalog.

**Repro.**
```bash
mvn -q -ntp exec:java -Dexec.mainClass=eu.solven.matmul.docs.explore.ProjectFmmGaps \
    -Dexec.args="--pin-neighbours --passes=2"   # 1-/2-step neighbours of every pin
```
Committed to `matmulcatalog_schemes` as `369bbecc` (24 `Project` stubs, each spot-checked when
written; `VerifySchemes --check=rank,lineage,coefficients` green). A second run is a fixpoint.

**Breakdown, against every rank we know of** (FMM-Lille, and the listings of the wired
repositories in `upstream-repo-ranks.json`); all are **bounds** (projections of upstream
schemes), parents mostly He 2026:

| tier | formats |
|---|---|
| strictly below every listed rank | ⟨15,19,19⟩ 3209 (Sidebottom 3229), ⟨17,17,19⟩ 3098 (3106), ⟨17,21,21⟩ 4228 (4258), ⟨19,21,22⟩ 4877 (4914), ⟨19,23,23⟩ 5445 (5480) |
| no listing at all | ⟨12,21,29⟩ 4139, ⟨13,15,29⟩ 3384, ⟨13,19,27⟩ 3983; ⟨9,17,23⟩ 2097 and ⟨9,17,29⟩ 2648 equal their He parent (monotonicity fill, no saving) |
| better than our catalog only | 14 formats where Sidebottom publishes lower (e.g. ⟨16,18,19⟩ 3102 vs our 3105, ⟨17,20,21⟩ 3997 vs 4072): his ≥17 files are not all pinned yet; the budgeted, records-first sync (PR #67) drains them |

Attribution: the parent pins' authors (He 2026, Zortex 2026), projected by us; `discovery`
of each stub follows its lineage.

**Fix.** `PinNeighbours` lists the pins and their neighbours. `ProjectFmmGaps --pin-neighbours
[--pin-files=…]` projects them, and the 3-hourly sync runs it on the pins each run adds. The guard is
`TestPinNeighboursProjected` (catalog-iterating): no format one step below a pin may
stand above it.

**Status.** Committed (schemes) + PR (code, pointer). Still open from the same probe:
⟨3,4,6⟩:54 alone prices ⟨16,18,19⟩ at **3132** by recombination (below Zortex's 3144). The
default pool does not offer it (dim 6 > `maxBaseDim` 5); admitting it and re-sweeping is the
next step of the entry below.

## 2026-12-11 — issues #31–#58: which outer bases win, and three tricks our engine lacks (NEXT STEP, not started)

**Claim.** The 28 intake issues of 2026-12-08..11 come from three authors. Two of them
(Zortex #31, Aviv Orly #32–#56 and #58) are **our own uneven block recombination**,
run over outer bases our default pool does not offer and followed by saving steps we do
not run. The third (kjhq #57) is a flip-graph walk on Sidebottom's schemes. Every one of
their records is a record our closure *could* reach. Which ones it misses tells us what the
pool and the engine lack.

**Outer bases that produced records.** From Aviv's `r02..r10/PROVENANCE.tsv` (1 237 rows,
`aviv-stack/matmul-explicit-schemes`); the orbit is merged by hand:

| outer base | rows | in our default pool? |
|---|---:|---|
| ⟨2,4,4⟩:26 | 226 | yes (root base since issue #8) |
| **⟨3,4,6⟩:54** (all orientations: 68+50+29) | **147** | **no**: dim 6 > `maxBaseDim` 5, offered only via `ProvenOuterBases` |
| ⟨2,5,6⟩:47 / ⟨2,6,5⟩ | 61 | no (dim 6) |
| ⟨2,3,3⟩:15 / ⟨3,3,2⟩ | 70 | yes |
| ⟨2,4,5⟩:32 / ⟨2,5,4⟩ | 63 | yes |
| ⟨2,2,2⟩:7 (Strassen orbit, 2-way uneven cuts) | 41 | yes |
| ⟨2,3,4⟩:20 (Perminov's serendipitous base) | 39 | check: `cubicOnly=false` pools only |
| ⟨2,5,5⟩:40, ⟨3,4,5⟩:47 | 38 | yes |
| **⟨4,4,10⟩:115** | 12 | **no** (dim 10) |
| ⟨3,7,5⟩:79 | 7 | no (dim 7) |

Zortex #31 names ⟨3,4,6⟩:54 too (⟨16,18,19⟩=3144 over ⟨4,3,6⟩ with blocks
(4,4,4,4)×(6,6,6)×(4,3,3,3,3,3)).

**Saving steps after assembly** (529 of Aviv's rows carry one):
1. *Structurally zero products* (193 rows): a product whose U or V reads only padded zeros,
   possibly **after an invertible change of basis**, is dropped. We drop the trivial case
   only, if at all; to be checked.
2. *Merging products that share a factor* (385 rows): the serendipitous mechanism applied
   **after** assembly, on the term list, not only at the outer-base level as our bud
   product does.
3. *Products vanishing on restriction* (12 rows): products that become zero after projecting
   a padded scheme back to the target format.
4. *Hopcroft–Kerr pair packing* for ⟨2,m,n⟩ (405 rows, #56/#58): thin tiles of public
   ⟨2,m',n'⟩ schemes laid along shared lines, with changes of basis chosen so tiles share
   anchor products, which are counted once; plus an integer variant that replaces each crossed
   pair by three integer products. This is a construction family of its own.
5. *Flip-graph walk on large schemes* (#57): our `search/flip/FlipGraphWalk` exists but was
   never run on Sidebottom's ⟨≥17⟩ schemes; kjhq takes 1–10 products off 25 of them over Q.

**Next steps, in order.**
- Reproduce one record per mechanism with our engine. The first is ⟨16,18,19⟩=3144: offer
  ⟨3,4,6⟩:54 as a root base (`--base=`) and compare with 3204. Any miss becomes a guard
  test (`TestSweepSpotsSota` style, `≤`).
- Admit ⟨3,4,6⟩:54, ⟨2,5,6⟩:47 and ⟨4,4,10⟩:115 to the default pool, or raise `maxBaseDim`
  for non-cubic bases. Then re-sweep the stubs standing on those shapes (cf. issue #8).
- Implement saving steps 1–3 as a post-assembly pass on materialised schemes, gated exactly.
- Run the flip walk on the pinned Sidebottom / He schemes.

**Data intake (done separately).** Zortex is wired as `UpstreamSchemeRepos.ZORTEX`, pinned
only because the repository has no licence. Aviv's repository is CC BY 4.0 (sparse catalog
JSON, `r*/orly_2026-*.json`) and kjhq's is Apache-2.0 (`schemes/*_m*_Q.json.gz`). Both can
be wired the same way.

## 2026-11-02 — issue #20 (mizopl / we*star): ZT records, addition-reduced programs, and additions as a first-class axis

**Source:** `github.com/mizopl/we-star` (`solutions/fast-matrix-multiplication/`, MIT), issue #20,
REFERENCES [92]; registered as `UpstreamSchemeRepos.MIZOPL` (3-hourly sync) and as a
Perminov-layout source of the weekly scan.

**Rank schemes (11, all pass the exact gate; ZT = every coefficient in {−1,0,1}):**
ten new ZT records — ⟨3,5,6⟩ 70→68, ⟨6,12,14⟩ 666→654, ⟨9,10,13⟩ 771→763, ⟨9,10,16⟩ 924→920,
⟨9,12,14⟩ 960→954, ⟨10,15,15⟩ 1395→1389, ⟨10,15,16⟩ 1488→1484, ⟨11,15,16⟩ 1641→1629,
⟨12,15,15⟩ 1650→1640, ⟨14,15,15⟩ 1905→1894 (five of them tie the Z best; none moves the Q best) —
plus the ⟨12,13,16⟩ pair (ZT 1546, Z 1541) already surpassed by Perminov's ZT 1518 (synced
2026-10-28). Perminov had merged four (`known/mizopl/`, 2026-10-19); his `status.json` credits nine.
`discovery: TBD` on every file until the per-shape audit (`RestampContributedProvenance`).

**Addition-reduced programs (48, all replay exactly, `SlpJson.fromFreshVars` → `SchemeSlp.reconstructs`):**
45 attached to the Perminov ZT files with identical matrices (`min_additions` + object-layout `slp`,
tier `bound`, `slp.source` = `mizopl 2026`), 3 written as new schemes (⟨2,3,3⟩=15, ⟨2,6,6⟩=56, a second
⟨2,4,7⟩=45). Every attached count is below what the file held (greedy CSE bound or none).
Examples: ⟨3,3,7⟩=49 404 flat → 167; ⟨5,7,7⟩=176 2535 → 680; ⟨3,3,3⟩=23 122 → 55.

**Backfill through the same codec (`MaterialiseFreshVarSlps`):** 88 legacy Perminov `_reduced` files carry a
`u_fresh`/`v_fresh`/`w_fresh` program the manifest never surfaced (only the naive `additions`); all 88 replay,
77 attached (source `Perminov 2023`), 11 kept the lower mizopl program.

**Three silent failures found on the way (each with a guard, see `research/RESYNC_PLAYBOOK.md`):**
`SchemeIO` read the pair-list `u_sparse` spelling (`[[index, value], …]`) as an EMPTY object — seven valid
mizopl schemes came back all-zero and "did not pass the gate" (now read, unknown rows refused);
`ImportContributedSchemes.write` rewrote an identical existing file from its matrices (wiping `min_additions`/`slp`);
the weekly scan was Q-only, so ZT/Z records at a shape whose Q rank we match never alerted (Z and ZT axes added,
reading `fields[]` and `SchemeIO.ternaryOf`). Plus the #16 noise: the scan crashed (unmerged truncation fix) and
`if: always()` re-posted the stale committed report (steps gated, file untracked).

**Status:** imported and verified (`VerifySchemes --check=lineage,coefficients,slp`), manifest regenerated,
SPA shows the schedules (entry modal) and sorts / represents by effective additions. Open: the
per-shape discovery audit of the 14 `mizopl_2026` files; a reply on #20 (draft in the PR description).

---

## 2026-07-16 — fmm-gap ⟨13,19,29⟩ Q:m: engine exhausted at 4249, FMM 4248 is a recursive-growth base gap (NEGATIVE)

**Target:** `Q⟨13,19,29⟩:m` — ours **4249**, FMM **4248**, gap **+1**
(field Q, non-commutative). Random pick from the WORSE list (now only 6:
⟨7,11,30⟩+2, ⟨8,27,30⟩+6, ⟨13,19,29⟩+1, ⟨14,14,29⟩+1, ⟨17,17,19⟩+1,
⟨19,19,31⟩+1). Member of the overlap-1 shared-mul endgame family
(⟨17,17,19⟩ witness class, see 2026-07-09 entry).

**FMM construction (per https://fmm.univ-lille.fr/13x19x29.html):** the
"Algorithm definition" is a *single-base recursive* build —
`⟨13×19×29:4248⟩` from `⟨6×9×15:529⟩` (no other ⟨⟩ ingredient terms; the
rest is the trilinear Trace expansion). Structural signature:
`13 = 2·6+1, 19 = 2·9+1, 29 = 2·15−1` and `4248 = 8·529 + 16`
(ours `4249 = 8·529 + 17` — the +1 is the correction-term difference).
Reads as a dimension-growth / tensor-plus-correction construction
(≈ ⟨6,9,15⟩⊗⟨2,2,2⟩=7·529=3703 on ⟨12,18,30⟩ then grow n,m by a unit
and shrink p by a unit) — NOT in our Kron/concat/recombination/GL rule set.

**We hold the base:** `known/section15/6x9x15-r529-perminov_Q-5fdb986.json`
(529/Q). So this is a base-*construction* gap, not a base-*import* gap —
copying nothing.

**Reactions run (all field=Q):**
- `ProjectFmmGaps --shapes=13x19x29 --passes=2` → **0 wins** (nothing
  larger projects below 4249; 6 parent replays margin-pruned).
- `VerifyGLCandidate 13 19 29` → best **4249** across Strassen/Winograd/
  GL222_win ⟨2,2,2⟩ bases (1512 allocs); verdict "tie (eval not
  reproduced)".
- `SchemeSweep --mode=materialize --field=Q --shape=13x19x29
  --config=thorough --strategies=recomb,serendip,proj` → **0 wins, 1
  no-improvement** over **506 bases / 1.8M allocations**, best 4249.

Our current 4249 = `Recombination(base=2x2x2, allocA=[7,6],
allocB=[9,10], allocC=[14,15])` (7·607). Engine is **exhausted at 4249**
under the present rule set.

**Status:** OPEN base-construction gap. Closing it needs the recursive
dimension-growth engine feature (grow ⟨2n′,2m′,2p′⟩ from a base by
adding/removing a unit dimension with correction blocks) — same missing
mechanism flavour as the span-compressed-bud gaps. Do NOT re-run the
above three engines on this shape; they plateau. Next lever if
revisited: implement/verify the ⟨6,9,15⟩→⟨12,18,30⟩⊗7 → unit-grow path,
or report to FMM only if their 4248 artifact fails re-verification.
FMM attribution TBD (source column empty; catalog, not discoverer).

## 2026-07-10 — FUSION-KERNEL PROGRAM session 1: ⟨8,27,30⟩'s kernel = FIVE two-slot "joint-tail" units (8+8+13 = 29 vs 30) — full anatomy extracted

**Confirmed base attribution:** the 3736 artifact is EXACTLY FMM's
⟨4,9,10⟩:250 ⊗ ⟨2,3,3⟩:15 with: 229 slots at full plain 15; the base's
U-pair directions plain; and a kernel of 65 products organised as **five
13-product units**, each tied to a slot pair — (19,238), (23,129), (25,202),
(42,36), (138,175). Unit anatomy (exact, from Kron-rank fingerprinting —
reshape U as (base 4×9)×(inner 2×3), likewise V/W):
- both slots keep 8 of their 15 plain inner products (7 missing each; the
  9 partial slots do NOT miss the same 7 — per-slot inner variants, 24
  distinct inner U-directions across the artifact);
- 13 mixed products cover the missing 7+7: **U-side rank-2** (combines
  u_s⊗inner and u_t⊗inner; 9 of 13 span both slots), **V-side rank-1 and
  attributed to the CENTER slot only**, W-side ~5/13 cross-mixed (leaks to
  neighbour slots like 48);
- net: 29 products where independent inners cost 30 — σ=1 per unit ×5,
  plus pair-direction bookkeeping → σ=14 total ✓.

**Two competing readings, one decisive experiment left:**
(a) *self-contained joint-tail pair*: the 29 products compute the disjoint
sum of two ⟨2,3,3⟩ slot-problems — would give a reusable primitive
"R(⟨2,3,3⟩⊕⟨2,3,3⟩) ≤ 29" (a constructive additivity violation at minimal
scale — extraordinary; treat with suspicion) directly pluggable into our
leaf-pairing machinery (any two same-shape ⟨2,3,3⟩ leaves: 29 not 30);
(b) *cross-slot cancellation*: the W-leakage to neighbour slots cancels
against terms of OTHER units/plain products — the diffuse-sharing device,
requiring whole-kernel (not pairwise) construction.
**Decisive test (next session):** slot-frame projection — express the unit's
29 products in the dual basis of (u_s,u_t)⊗inner etc. and check external
components cancel WITHIN the unit. If (a): implement the 29-scheme as a
constant (extract once, verify exactly, embed like PanPairProduct — the
⟨17,17,19⟩-class ±1 rows likely fall to the analogous ⟨8,9,9⟩-level units).
If (b): the builder must instantiate whole kernels; parameterization unclear.

Probes for this session: Kron-rank fingerprint + base attribution + unit
decomposition (throwaway python over the cached artifacts; fold into tools/
if the program continues).

---

## 2026-07-09 — ⟨8,27,30⟩ artifact DECODED (Kron-rank fingerprint): a 13-base-product FUSION KERNEL at the base⊗inner level, σ=14 — the last-6 rows are one research program

**Method (new, reusable):** reshape each product's U-column as a
(base 4×9) × (inner 2×3) matrix and rank-test — Kron-rank 1 = plain
base⊗inner product. FMM's ⟨8,27,30⟩:3736 (real artifact, BEATS both its own
broken display 3744 and our 3750 = plain ⟨4,9,10⟩:250 ⊗ ⟨2,3,3⟩:15 Kron):
**3676 rank-1 + 60 rank-2 products.** Clusters: 229 clean Kron blocks of 15
+ 4 proportional-u base pairs (plain) + an irregular FUSION KERNEL covering
the remaining 13 base products with 181 products instead of 195 (σ=14);
the 60 rank-2 products have STRUCTURED base footprints ({3,4,9,12} cells).
This is the round-10 "product-space fusion" hypothesis made concrete: the
device mixes base⊗inner terms across ~13 base products — beyond bud/pair
semantics, but this artifact is far more readable than the flip-soup ones.

**Conclusion on "gaps we can still fill":** the remaining 6 rows (four −1
diffuse-sharing, ⟨7,11,30⟩ −2, ⟨8,27,30⟩ −6) are ONE research program:
extract a product-level fusion kernel from a readable artifact
(⟨8,27,30⟩ = best specimen: biggest σ, cleanest structure; ⟨17,17,19⟩ =
smallest), formulate the identity, build+search. No remaining row is
closable by existing engines or their parameterizations — verified
exhaustively across this campaign. Kron-rank fingerprint probe worth
folding into tools/ if the program proceeds.

---

## 2026-07-09 — v2 pairing PROVABLY UNPROFITABLE for the ±1 family (checked before building); ⟨9,11,22⟩ CLOSED via support-rep import; WORSE 7 → 6

**v2 transpose-pairing arithmetic check (saved a wasted build):** for every
candidate pair on the ±1 rows the Pan pair LOSES — ⟨8,9,9⟩ pair 873 vs 860
separate, ⟨9,9,10⟩ 1071 vs 1068, ⟨8,8,15⟩ 1264 vs 1256, ⟨9,9,15⟩ 1566 vs
1520, ⟨10,10,16⟩ 2020 vs 2016; ⟨13,19,29⟩'s repeats aren't pairable at all
(3 distinct dims). Pairing wins only when R(leaf) > (abc+ab+bc+ca)/2 — true
for the 11-cubes, false for all near-cubic ±1 leaves. Their −1 is the
DIFFUSE sharing the ⟨17,17,19⟩ fingerprint measured (84-for-83 across six
leaves), not a pair. Also tested the cheapest alternative device on our own
replayed 3267 — coinciding u⊗v products across leaves (mergeable, −1 free):
ZERO found (`ProbeDuplicateProducts`, kept). The ±1 family therefore needs
representative-level search or the SZ-style construction — parked with
precise arithmetic this time.

**⟨9,11,22⟩ = 1374 (exact tie, exact symbolic proof):** decoded as base
⟨3,4,4⟩:38 with allocs [3,3,3 | 3,3,3,2 | 6,6,6,4] (the display's sorted-leaf
ambiguity resolved); our 38-reps lack the support profile — imported FMM's
(bud-bases/section4, attribution TBD), `--baseFilter=3x4x4` closed it
immediately. Third instance of the SUPPORT-REPRESENTATIVE pattern
(⟨2,5,5⟩→⟨3,29,29⟩, ⟨3,4,4⟩→⟨9,11,22⟩). Guard row added. **WORSE 7 → 6.**

**Remaining 6 (campaign endgame):** ⟨17,17,19⟩/⟨13,19,29⟩/⟨14,14,29⟩/
⟨19,19,31⟩ (−1 each, diffuse sharing) + ⟨7,11,30⟩ (−2, same family) +
⟨8,27,30⟩ (−6, FMM display broken — upstream report). Total remaining
deficit: 12 ranks across 6 shapes, vs 1476 shapes where we lead.

---

## 2026-07-09 — LEAF-LEVEL PAN PAIRING SHIPPED: ⟨20,23,23⟩ 5945→5906 (the −39, exact tie) and ⟨19,19,22⟩ 4538→4536 CLOSED; WORSE 9 → 7

**The decode that unlocked it (user pushback on my "naive-8" claim):** FMM's
⟨20,23,23⟩:5906 is a plain ⟨2,2,2⟩:7 recombination — 5 explicit leaves + TWO
⟨11,11,11⟩ leaves computed jointly as a Pan pair (1694 vs 2·873 = 1746);
display sums reconcile: 6676 naive-8 > 5958 this variant unpaired > 5945 our
old best > 5906 paired. KEY THEORY POINT: leaf-level pairing is valid for ANY
two slots of ANY recombination — leaves are formally independent bilinear
problems and bilinear schemes are closed under input substitution — so the
engine's naive-grid-only pairing gate rested on a false belief ("a combining
base cannot carry a pair"). My earlier chain-aggregation/absorption reading
(and the "certifies naive-8" argument) were WRONG for this row; retracted.
The Schwartz–Zwecher port remains future work only if rows survive pairing.

**Implementation (all guarded green):**
- `PairedSubProducts.applyPairingWithMatching` — buildable (same-shape CUBIC)
  pairs only, returns the full slot assignment so predicted ≡ built;
- pairing sweep in `findBestStrategy` extended from naive grids to every
  base with rank ≤ `PAIRING_SWEEP_MAX_BASE_RANK` (16); the candidate carries
  its `Matching`;
- `RecursiveMaterialiser.tryBuildLeafPairs` — builds via the pre-existing
  `RecombinationWithPair.constructWithPairing` (solo leaves NC-pinned +
  recorded; pair slots formula-deterministic); elected BEFORE the TA path;
- `Lineage.RecombinationWithPairN` extended with allocs (no legacy usage —
  verified zero such nodes in the catalog); SchemeIO parse/serialize updated;
  `LineageReplayer.replayRecombinationWithPair` implemented (build ≡ replay).
Two legacy research drivers updated for the new record shape.

**Results:** ⟨20,23,23⟩ = 5906 (tie, was the biggest remaining gap at −39);
⟨19,19,22⟩ = 4536 (tie — the round-8 white whale). Both replay exactly and
spot-check (dense); guards: `TestLeafPairFusion` (matching unit test +
replay-exact tests) + 2 rows in `TestSweepSpotsSota`. **WORSE 9 → 7,
BETTER 1476.** Remaining 7: ⟨17,17,19⟩/⟨13,19,29⟩/⟨14,14,29⟩/⟨19,19,31⟩
(pairs are TWO-EQUAL-DIMS, e.g. ⟨8,9,9⟩+⟨9,9,8⟩ — panPairable via transpose
but v1 builds same-shape-cubic only → **v2: extend constructWithPairing to
transposed cyclic pairs**), ⟨7,11,30⟩, ⟨8,27,30⟩ (dubious display),
⟨9,11,22⟩ (undecoded).

---

## 2026-07-09 — DEVICE DECODED FROM SOURCE (KMW 2026): "recursive calls sharing an input/output are treated as a SINGLE larger multiplication"; ⟨20,23,23⟩ needs the Schwartz–Zwecher staggered TA

**Primary source found** (we hold the PDF): Kauers–Moosbauer–Wood 2026
(arXiv:2602.11041, §1): *"If some recursive calls share one of the inputs or
have an output that is used in multiple positions, then they are treated as a
single matrix multiplication of larger size."* — the FMM display semantics,
verbatim. The block-operand sharing that blocked every hand-derivation IS the
mechanism: shared-input leaves merge along the free axis, shared-output
leaves merge along the contraction axis (SumInner). Lineage-wise, merges are
plain concat/SumInner — the GUILLOTINE subset of box tilings is exactly our
existing concat closure (already fixpointed), so pure merging adds nothing
new: verified on ⟨20,23,23⟩ — best merge-tiling with our ranks (e.g.
⟨20,11,11⟩=1529 covering the two cube cells) totals 6617, far above our
combining-base 5945.

**The remaining device** (⟨20,23,23⟩ 5906, ⟨19,19,22⟩ 4536, and the ±1
family): TA(⟨k,k,k⟩,⟨k,k,k⟩) = the DISJOINT-SUM rank
`R(⟨k,k,k⟩⊕⟨k,k,k⟩) ≤ k³+3k² (pairCost)` — confirmed numerically: no merged
shape prices 1694; 1694 = 11³+3·11² exactly — with REAL-DATA pads staggering
three grid blocks (⟨9,11,11⟩+⟨11,11,11⟩+⟨11,11,12⟩ ≈ 2510 worth) through the
two cube slots. Provenance chain: Schönhage 1981 observed Pan's algorithm
admits this; **Schwartz–Zwecher 2025 (arXiv:2508.01748, PDF held) is the
explicit modern construction** KMW cite — the ⟨20,23,23⟩-class FMM entries
are its outputs. Merged-shape rank hunt also showed ⟨11,11,22⟩: ours 1647 <
fmm 1666 (already a BETTER row).

**Next session (well-defined port):** read SZ 2025 §3/appendices; port the
staggered/disjoint-sum TA pair as a ConstructiveMethod
(`buildStaggeredPair(blocks…)`) with exact-verify gates (buildPeeledViaTa
port pattern); integrate as a recombination candidate (a "pair-slot" device
the alloc search can elect). Closes up to 6 rows incl. the −39.

---

## 2026-07-09 — ⟨20,23,23⟩ investigation (gap 39, biggest remaining): absorbing-pad TA at full scale; artifact flip-soup; implementation spec

**Display decode** (`⟨9,12,12⟩:800 + 2·⟨9,11,12⟩:738 + 2·⟨11,12,12⟩:968 +
TA(⟨11,11,11⟩,⟨11,11,11⟩):1694 = 5906`): 2×2×2 grid [9,11 | 11,12 | 11,12] —
SEVEN terms covering EIGHT blocks. With our leaf ranks (all match FMM's):
independent blocks = 6676; our current 5945 = same grid over a
⟨2,2,2⟩:7 combining base (`R[2x2x2; 11,9|11,12|11,12]`); FMM 5906. The
device: (a) TA-pair the two near-cubes — pad ⟨9,11,11⟩→⟨11,11,11⟩, pair with
the native cube at pairCost(11)=1694 (saves 52 vs 2·873); (b) the pads carry
REAL data so the aggregation's cross-terms compute the absorbed eighth block
⟨11,11,12⟩:922 for free; (c) one ⟨11,11,12⟩ padded to ⟨11,12,12⟩:968.
Combined worth ≈ 770 vs the independent grid — absorption dominates, the
TA-vs-2-cubes saving is minor. NOT closable by zero-padded pairing (checked:
padded pairCosts 1837/1992 exceed the leaf sums they'd replace) — the
real-data pads are the entire game.

**Artifact:** flip-soup under every split ordering tested (80/5906 pure
products; classes touching all four blocks of every operand) — not minable,
like ⟨19,19,22⟩. The ⟨17,17,19⟩ witness remains the only readable specimen
of the family.

**Implementation spec (the one remaining engine feature, now fully scoped):**
`PanPairProduct.build(a,b,c)` already constructs the exact fused pair
⟨a,b,c⟩+⟨b,c,a⟩; `RectangularTrilinearAggregation.buildPeeledViaTa` already
does absorbing-pads for the ⟨N,N+s,N+s⟩ peel (cube + corner + TA cross-pair).
The needed generalisation: the DEFICIENT 2×2×2 grid — TA pair over padded
near-cubes where pad rows/cols are the adjacent blocks' real operands, and
the aggregation corrections route the pad cross-terms into the absorbed
block's outputs. Port pattern: buildPeeledViaTa (deterministic in the block
dims + the two sub-schemes; verify exact at every step). Targets it would
close: ⟨20,23,23⟩ (−39), ⟨19,19,22⟩ (−2), likely ⟨13,19,29⟩/⟨14,14,29⟩/
⟨19,19,31⟩/⟨17,17,19⟩ (−1 each) and the ⟨27,28,·⟩ family if their index
ranks are real. Est. 1–2 focused days with verification gates.

---

## 2026-07-09 — INDEX-RECIPE decode #2: SEVEN more closed (two BEAT FMM) — most of the "absorbing class" was the POOL-CAP pattern in disguise; WORSE 16 → 9

**Key decode:** in FMM's sum displays, **leaf count = outer base rank**. The
"unreadable" 40/68/127/150-leaf displays are plain heterogeneous
recombinations over bases our `maxBaseDim=5` pool cap excludes:
⟨3,5,6⟩:68 (four rows!), ⟨5,5,7⟩:127, ⟨5,6,7⟩:150 — NOT shared-mul devices.
Closed via `--base` runs, all exact-verified where in term-cap:
- ⟨11,20,23⟩ **3035 — BEATS FMM 3039** (their own recipe re-priced with our
  leaves lands below their index!), exact proof;
- ⟨20,20,27⟩ **5986 — BEATS FMM 6006 by 20**, spot-check;
- ⟨12,20,23⟩ 3184 (tie, proof), ⟨11,20,24⟩ 3114 (tie, proof),
  ⟨15,25,29⟩ 6188 (tie, proof), ⟨20,23,28⟩ 7100 (tie, spot);
- ⟨3,29,29⟩ **1840** (tie, exact proof) — base ⟨2,5,5⟩:40 is in-pool but our
  hk71 rep has the wrong SUPPORT profile (per-product leaf dims); imported
  FMM's rep to bud-bases/section5 (the support-representative sibling of the
  bud-representative caveat). Guard rows for all four base families.
Cascade pass: 0 further (fixpoint). **WORSE 16 → 9, BETTER 1474 → 1476.**
Verification: 5 exact proofs + 2 spot-checks, 0 failures.

**The REAL remaining 9:** ⟨17,17,19⟩/⟨13,19,29⟩/⟨14,14,29⟩/⟨19,19,31⟩
(overlap-1 shared-mul family — the quantified ⟨17,17,19⟩ witness class),
⟨19,19,22⟩/⟨20,23,23⟩ (TA-family), ⟨7,11,30⟩ (overlap-2), ⟨8,27,30⟩
(dubious display, axis-mismatched recipe), ⟨9,11,22⟩ (display leaf-sorting
ambiguity, base undecoded — 38 leaves, sum exact; possibly ⟨3,4,4⟩:38 with
axis-permuted leaves, concentration run found nothing).

---

## 2026-07-09 — FmmCrossCheck now splits WORSE into artifact-backed (16) vs UPSTREAM-UNVERIFIED (20)

`FmmCrossCheck` consumes the new curated `references/fmm-artifact-audit.json`
(17 index_only + 3 placeholder shapes from the artifact audit) and moves those
rows out of `## WORSE` into a `## UPSTREAM-UNVERIFIED` section — named without
the word "WORSE" so the fmm-gap skill's section-scoped random picker never
selects them. Headline now honest: **WORSE=16 (real, artifact-backed),
UNVERIFIED=20, BETTER=1474**. Guard: `TestFmmArtifactAudit` (audit JSON
well-formed, keys sorted n≤m≤p — an unsorted key would silently fail to match
and fall back into WORSE). Skill §1 updated (re-audit rule on digest refresh).
The 16 real rows are the shared-correction-recombination frontier (see the
ANATOMY entry below) minus the already-blocked serendip stragglers.

---

## 2026-07-09 — CORRECTION (user catch): ⟨4,9,10⟩/⟨4,7,8⟩ "base-level mismatches" were OUR mirror artifacts; ⟨8,27,30⟩ recipe found unrealizable from FMM's published base

**User checked fmm.univ-lille.fr/4x9x10.html** (Perminov-credited, rank 250)
against our claim of an FMM artifact at 255. The 255 was PERMINOV'S GitHub
mirror copy — `tools/import_fmm_maple.py` prefers the mirror and only falls
back to FMM on 404. FMM's own artifacts, re-downloaded directly: ⟨4,9,10⟩ =
**250** and ⟨4,7,8⟩ = **161**, both exactly their index ranks — both
"base-level mismatch" lines RETRACTED from the report
(`fmm-artifact-audit.md` CORRECTION section). Provenance re-check: all 14
non-parametric PHANTOM rows 404 on the mirror → their audit counts came from
FMM's own files; the phantom classifications STAND. (Residual upstream-of-
upstream note: Perminov's own tensor/ mirror carries a 255 where FMM credits
him with 250.)

**⟨8,27,30⟩ follow-up with the genuine 250:** bud census (exact directions)
= **6 size-2 U-classes, zero V, zero W**. The index recipe
`(⟨4,9,10⟩:250 − 12) ⊗ ⟨2,3,3⟩:15 + 6·⟨4,3,3⟩:29 = 3744` needs six
shared-B (V-direction) classes — ⟨4,3,3⟩ is an n-axis enlargement; the
artifact's U-classes fuse to ⟨2,3,6⟩:34, a LOSS (vs 2·15=30). And no
orientation can swap the roles (all dims distinct; only (4,9,10) divides
(8,27,30) per-axis). So the display recipe is NOT realizable from FMM's own
published base — the ⟨16,20,28⟩ display-inconsistency class, sneakier
variant: the "−12" COUNT matches the artifact's bud census but the AXIS
doesn't. ⟨8,27,30⟩ moves from "flip-walk viable" to the dubious-display
report list. Bucket-3 remainder: ⟨20,24,25⟩, ⟨16,20,29⟩ only.

---

## 2026-07-09 — ABSORBING-CLASS ANATOMY: the device is CROSS-LEAF CORRECTION SHARING (first quantified witness, ⟨17,17,19⟩:3266)

**Method:** block-support fingerprint of downloaded FMM artifacts
(`tools/fingerprint_fmm_artifact.py`, NEW): partition a scheme's products by
which 2×2 blocks their U/V/W supports touch under the display's axis splits.

**⟨17,17,19⟩:3266 (display: 7 leaves summing 3267, so a 1-saving):** under
splits A=8/B=8/C=9 the artifact IS display-faithful — **7 main clusters**
sized 519/499/482/422×3/417, each at or BELOW its standalone leaf rank
(422 vs R(8,9,9)=430 ×3; 417 vs R(8,8,10)=427; 499/519 vs R(9,9,10)=534 ×2;
482 = R(8,9,10) exactly), plus **83 residue products** with cross/subset
signatures. The books close exactly: Σ(leafRank − clusterSize) = 24+10+35+15
= 84 products of leaf work replaced by 83 shared corrections — **saving
exactly the 1** separating 3267 from 3266. THE DEVICE: recombination whose
leaves are NOT independent sub-schemes; a small correction set is shared
across leaves (our engine prices leaves independently, hence can never
express this class). Some clusters combine 3 blocks per operand (not plain
Strassen — likely a GL-orbit/flip variant of a ⟨2,2,2⟩:7 base).

**⟨19,19,22⟩:4536:** NOT display-faithful under any split order (largest
class: 1460 products spanning 3 blocks on every operand) — basis-mixed
flip-graph output; the display is a post-hoc description. Artifact-anatomy
extraction only works on the faithful ones — fingerprint FIRST.

**Status / next steps (dedicated session):** (1) proper residue→leaf
attribution needs bilinear algebra (W-output attribution), not support
masks (my containment heuristic left 16 products ambiguous); (2) recover
the outer base (which ⟨2,2,2⟩:7 orbit member) and the per-cluster basis;
(3) formulate the sharing identity; (4) generic builder + search
integration ("shared-correction recombination"). Also drafted the user's
upstream report note for the inconsistent ⟨16,20,28⟩ display:
`references/fmm-report-16x20x28.md`.

---

## 2026-07-09 — fmm-gap INDEX-RECIPE sweep: SIX closed at exact ties (⟨6,25,32⟩ 2870, ⟨9,30,32⟩ 4851, ⟨8,21,21⟩ 2156, ⟨12,20,28⟩ 3782, ⟨18,20,21⟩ 4259, ⟨20,21,21⟩ 4967); WORSE 42 → 36; 20× sweep concurrency

**Method:** parsed FMM's INDEX-page `<td content=description>` cells (unquoted
attrs; fresher than the detail pages) for all 42 WORSE rows and priced every
recipe with OUR ingredient ranks. 9 serendipitous recipes priced exactly
FMM's rank; 7 plain sums priced consistent. Engine attempts: the 9 serendip
rows all failed on OUR base representatives (bud-representative gap) →
imported the 5 distinct FMM bases; TWO were useless (⟨4,9,10⟩ artifact 255
vs recipe's 250, ⟨4,7,8⟩ 164 vs 161 — MORE index-vs-artifact staleness, added
to the report material; our own catalog already holds 250/161). The THREE
matching bases (⟨3,5,8⟩:90, ⟨4,7,7⟩:144, ⟨3,5,7⟩:79 — bud-bases/, Kauers–Wood
era, attribution TBD from biblio) closed SIX rows at exact ties, one
(⟨20,21,21⟩) again requiring the ambiguous-orientation fix
(OrientAs(⟨5,3,7⟩)). ⟨3,5,7⟩:79 alone pays for three rows. The 7 sum rows: 0
wins (absorbing-class structures, as before). ⟨20,24,25⟩/⟨16,20,28⟩ still
blocked (known bud-representative / inconsistent-recipe cases). Verification:
1 exact proof (⟨8,21,21⟩) + 5 spot-checks (dense), 0 failures. Cascade pass:
0 (fixpoint). **WORSE 42 → 36.**

**Concurrency (user flagged low CPU):** three fixes, all guarded green —
(1) `bestViaAllocationOptimizer` now fans the per-base B&B over a parallel
stream (AtomicLong shared incumbent for cross-base pruning; deterministic
(rank, pool-index) pick); (2) `RecursiveClosureSota` made concurrent-safe
(ConcurrentHashMap cache — getRank is pure so duplicate computes are benign;
cycle-guard moved to ThreadLocal so sibling computations don't false-positive
to directRank); (3) `SchemeSweep.runMaterialize` submits heaviest-volume
shapes FIRST (the dim-27+ stragglers ran the tail near-single-threaded).
Measured: 72% → ~1700% CPU (0.7 → 17 of 18 cores) on the same 36-row sweep.

---

## 2026-07-09 — fmm-gap ⟨21,28,30⟩ + ⟨4,18,30⟩: CLOSED (ties 9473 / 1394) — NEW root cause: AMBIGUOUS-ORIENTATION masking in budBasesAt; ⟨16,20,28⟩ recipe proven inconsistent; WORSE 44 → 42

**Trigger:** user pointed at FMM's INDEX-page description for ⟨21,28,30⟩:
`(⟨7,7,5⟩:176 − 21) ⊗ ⟨3,4,6⟩:54 + ⟨15,4,6⟩:263 + 8·⟨6,4,6⟩:105 = 9473` —
arithmetic exact with OUR ingredient ranks (all match), base = the round-6
Kauers–Wood ⟨5,7,7⟩:176 import. Yet the engine stopped at 9477.

**Root cause (engine, silent):** ⟨7,7,5⟩ is reachable from a ⟨5,7,7⟩ file by
TWO distinct S₃ orientations (dims repeat) with DIFFERENT bud profiles —
probe: BCA orientation prices 9487, CBA prices **9473**. `budBasesAt` offered
only `orientAs`'s first match (BCA), so the σ-paying sibling was never fed to
the search. **Fix:** budBasesAt now offers EVERY S₃ orientation reaching the
target dims (`ORIENT_PERMS` loop); `BudBase` carries the exact perm; the pin
records an explicit `axisMap` OrientAs (new `durableLeafRef(…, exactPerm)`
overload) so replay is dim-repeat-deterministic — stub
`21x28x30-r9473-f794828` pins `OrientAs(axisMap=pmn, 5x7x7@a88ab92…)`.
Guards: `TestSerendipitousStubInner.ambiguous_orientation_offers_both_bud_profiles`
+ `…_stub_replays_exactly`; rows ⟨21,28,30⟩≤9473, ⟨4,18,30⟩≤1394.
Broad re-harvest (WORSE ∪ perm-multiples, 185 shapes): +1 collateral,
**⟨4,18,30⟩ = 1394** (tie with FMM index, BEATS their published artifact
1397). Verification: 1 exact proof (⟨4,18,30⟩) + 1 spot-check (⟨21,28,30⟩,
dense), 0 failures. **WORSE 44 → 42.**

**Audit revision:** "phantom" rows split — where an INDEX-page recipe
verifies, the right upstream report is "stale artifact", not "index
over-claim" (⟨21,28,30⟩ and ⟨4,18,30⟩ now reproduced by us; artifacts 9782 /
1397 are stale). See `references/fmm-artifact-audit.md` REVISION section.

**⟨16,20,28⟩ dig (user suggestion — recipe despite placeholder artifact):**
slice-rank analysis of FMM's published ⟨4,5,7⟩:104 base (exact rationals):
U-classes = 7×size-2 + 1×size-3 = **exactly 17 terms** (matches the "−17"),
but every class is slice-rank-TIGHT (the size-3 class's M_u has rank 3 → no
⟨1,1,2⟩ embedding exists), and 8×⟨4,4,8⟩ can hold at most 16 terms. So the
displayed recipe `(104−17)⊗48 + 8·96 = 4944` is TERM-COUNT INCONSISTENT and
unattainable from this base under bud semantics (best expressible: 4989 via
7×⟨4,4,8⟩ + 1×⟨4,4,12⟩). Either the display is corrupted (add to the FMM
report — its artifact is also a placeholder) or the true device fuses in the
PRODUCT space (base⊗inner term level — a finer mechanism than base-level
buds; unexplored).

---

## 2026-07-08 — fmm-gap BATCH: full WORSE-list gap-tree census; the ⟨2,2t,3t⟩ "HK family" rows are FMM INDEX-ONLY OVER-CLAIMS (their artifacts match or LOSE to ours)

**Scope:** user directive "more FMM gaps until all gaps are done" → recursive
gap-tree diagnosis of all 44 WORSE rows (leaves fetched from per-shape FMM
pages, compared to our ranks, deficient chains followed).
**Census tally (by root class): 23 OVERLAP** (sub-additive constructions —
absorbing-pad / staircase family, incl. the ⟨27,·,·⟩ run whose 2-leaf concats
save 18–26 below plain sums), **11 SERENDIP** (mostly span-compressed-bud
blocked, see previous entry), **4 TA-family, 4 unparsed (⟨27,28,·⟩ family
pages), 2 mis-classified "closable"** (⟨3,29,29⟩/⟨9,11,22⟩ — their 38/40-leaf
lists cannot come from any partition grid: an all-single-A-support rank-40
⟨2,5,5⟩ would direct-sum to ≥50; absorbing family again).

**The ⟨2,2t,3t⟩ t=6…10 + ⟨2,24,30⟩ rows (6 rows) — RESOLVED as
NOT-OUR-GAP:** all six FMM index ranks (333/452/588/743/915/1095) are exactly
the HK71 closed form `⌈(3pn+max)/2⌉`; their page "decompositions" are
fallback displays summing 1–5 HIGHER. Downloaded FMM's actual maple tensor
artifacts: `⟨2,12,18⟩` artifact = **334 = ours** (+1 over index);
`⟨2,16,24⟩` artifact = **592, WORSE than our 590** (+4 over index). Perminov
carries none of the six. So the index ranks are UNATTAINED formula citations
— consistent with our task-#9 impossibility results
(`research/hopcroft-kerr-2np/CONSTRUCTIVE_METHOD.md`: the g ≥ 6 triangle
family is formula-impossible within the local-atom framework; the arc-sum +
(3,3,bridge) theorems). FMM's own artifacts sitting at exactly our ranks is
empirical corroboration. **Action items:** (1) these six rows should be
EXCLUDED from actionable-WORSE (or FmmCrossCheck should annotate index-vs-
artifact discrepancies — extend `fmm-lille-discrepancies.md` tooling);
(2) worth reporting upstream to Sedoglavic (user's contact) — either the
index cites HK's paper bound optimistically, or an unpublished attaining
scheme exists and the artifact link is stale; (3) task #9's "resume points"
gain urgency only if upstream confirms an attaining scheme exists.

**Conclusion of the batch pass:** ZERO remaining WORSE rows are closable
with current engines — every row is blocked on one of: (a) absorbing-pad /
overlap constructions (~27+2 rows, biggest class), (b) span-compressed buds
(~11), (c) TA-family builder (4), (d) the 6 index-only HK rows (not real
gaps). "All gaps done" now means: build (a) and (b) as engine features, and
reclassify (d). Analysis imports were kept OUT of the catalog trees and
deleted after use per policy.

**Follow-up (same session) — FULL ARTIFACT AUDIT of all 44 rows**
(`references/fmm-artifact-audit.md`): downloaded every row's FMM tensor
artifact and compared its true rank to the index. **14 rows are PHANTOM**
(artifact ≥ ours; e.g. ⟨21,28,30⟩ artifact 9782 vs our 9477; the three
⟨27,28,·⟩ artifacts equal ours exactly) — the index over-claims and the
cross-check overstates our deficit. **≥3 rows are recipe-only placeholders**
(`Tensor:=Tensor:`, no data: ⟨16,20,28⟩/⟨16,20,29⟩/⟨20,24,25⟩). **≈25 rows
are REAL** (artifact attains index — explicit schemes exist that our engines
can't derive; the downloaded artifacts are the raw material for extracting
the absorbing-pad/overlap device). 5 downloads failed (⟨27,·,3x⟩ family +
⟨4,18,30⟩, likely placeholders too — re-check). Action items in the audit
doc: annotate phantoms in FmmCrossCheck, report upstream, mine the real
artifacts for the device.

---

## 2026-07-08 — fmm-gap ⟨16,20,29⟩→⟨16,20,28⟩: NOT closed — needs SPAN-COMPRESSED bud support in the serendipitous engine

**Target:** `Q⟨16,20,29⟩:m` (ours 5272, FMM 5264) = naive ⟨16,20,1⟩:320 +
`Q⟨16,20,28⟩:m` (ours 4986, FMM 4944, +42) — the whole gap is the ingredient.

**Diagnosis:** FMM's ⟨16,20,28⟩:4944 = `(⟨4,5,7⟩:104 − 17) ⊗ ⟨4,4,4⟩:48 +
8·⟨4,4,8⟩:96` (base = Kauers–Wood arXiv:2505.05896). 17 terms absorbed into
8 blocks of ⟨4,4,8⟩ — since size-2 buds save ZERO here (⟨4,4,8⟩=96=2·48), the
48-saving requires at least one 3-term class fused into a ⟨4,4,8⟩ block:
**span compression** (the class's enlarged width collapses below k·p₂ via
linear dependence among the factor vectors). Our `findBuds`/`costOf` are
span-BLIND (enlarged width = class SIZE × p₂), so: imported base's best
greedy σ → 4989; both catalog 104s → 4989; flip-graph walk (§4c.4 playbook,
3 seeds × 4 rngs × 30k steps, `FlipObjectives.serendipitous(Q,4,4,4)`)
plateaued at 4986 = incumbent. KEY NEGATIVE INSIGHT: the walk CANNOT succeed
while the objective itself is span-blind — even on FMM's exact representative
it would price 4989. Imported bud base purged per PURGE_REFCOUNT_POLICY
(produced nothing); `ProbeFlipWalkSerendip162028` kept as the negative record.

**Future work (well-defined engine feature):** span-compressed buds in
`SerendipitousBudProduct` — findBuds detects classes whose enlarged block
collapses (rank of the spanned factor subspace < class size), costOf prices
the collapsed width, productFromDecomposition builds the recombined block.
Would re-open ⟨16,20,28⟩ (−42), cascade to ⟨16,20,29⟩ (−8), and likely other
serendip-census rows.

---

## 2026-07-08 — fmm-gap ⟨7,14,32⟩ + ⟨14,17,30⟩: CLOSED (ties 2017 / 4180) — TWO more stub-blindness holes: diskBest leaf fetch + the overlay's oriented-hash pin; WORSE 46 → 44

**Targets:** `Q⟨7,14,32⟩:m` (ours 2020, FMM 2017) and collateral
`Q⟨14,17,30⟩:m` (4184 → 4180). All bounds. Re-scoped from ⟨17,17,19⟩ after
the overlap census (see the ⟨19,19,22⟩ entry below).

**Root cause #1 (diskBest stub-blind):** FMM's ⟨7,14,32⟩ = plain concat
`⟨7,14,2⟩:152 + ⟨7,14,30⟩:1865` — both ingredients ours (1865 is a round-7
stub). The scorer priced it (search incumbent 2018 visible in the round-7
logs) but the composed build threw `construct: missing sub-algorithm for
⟨7,14,30⟩`: `RecursiveLookup.find → diskBest → findWithSource` skips
lineage-only stubs — pricing includes stubs, the build couldn't fetch them
(the recombination-builder sibling of the serendipitous stub-blindness).
**Fix:** `diskBest` now detects stub-is-best (`findRank <` best dense file)
and resolves via the stub-replaying `resolveParentHit`, pinning the leaf with
`durableLeafRef`. Guards: `TestDiskBestStubLeaf` + row ⟨7,14,32⟩≤2017 in
`TestSweepSpotsSota`.

**Root cause #2 (dangling oriented-hash pin):** with #1 fixed, ⟨14,17,30⟩
built at 4180 but persist REFUSED: the overlay's corrupt-lineage fallback
pinned the ⟨8,9,12⟩ leaf by `contentHash(oriented alg)` — stamped on NO file
→ DANGLING (exactly the anti-pattern trySerendipitous's comment documents).
**Fix:** `diskBest` re-pins corrupt-lineage files by FILE hash via
`durableLeafRef` before the overlay ever sees them.

**Sweep to fixpoint over the 46-row list:** ⟨7,14,32⟩=2017 (tie, leaf
born-pinned to the 7x14x30 stub by full content hash), ⟨14,17,30⟩=4180
(tie); final pass 0 wins, 0 errors. Verification: **1 exact symbolic proof
(⟨7,14,32⟩) + 1 spot-check (⟨14,17,30⟩, dense), 0 failures**.

**Net cross-check: WORSE 46 → 44 (−2), BETTER 1474 (unchanged).**

**Addendum — overlap sub-census of the 31 block rows** (extends the census
below): 21 ZERO-overlap (plain leaf sums; after this round's fixes the
survivors are genuine INGREDIENT gaps — our best rank for some leaf exceeds
FMM's; each needs its own neighbour-diff chase). 10 POSITIVE-overlap
(sub-additive: the ⟨2,2t,3t⟩ t=6…10 run is the unported Hopcroft–Kerr
⟨2,m,n⟩ closed-form parities — porting them would close 5 rows at once;
⟨17,17,19⟩ / ⟨7,11,30⟩ are 1–2-saving overlaps of the same flavour as the
TA-family rows).

---

## 2026-07-08 — fmm-gap ⟨19,19,22⟩: NOT closed (gap 2 stands) — needs an ABSORBING-PAD Pan-pair builder; mechanism census of the WORSE list

**Target:** `Q⟨19,19,22⟩:m` — ours 4538, FMM 4536 (+2). All bounds.

**Diagnosis (decoded, construction not attempted):** FMM's 4536 =
`⟨9,9,12⟩:600 + ⟨9,9,10⟩:534 + ⟨10,10,12⟩:766 + ⟨10,9,12⟩:668 + ⟨9,10,12⟩:668
+ TA(⟨10,10,10⟩,⟨10,10,10⟩):1300` — 7 terms for a 2×2×2 grid's 8 blocks
(A=[9,10], B=[9,10], C=[12,10]). Our leaf ranks match ALL five explicit leaves
exactly. The TA pair (10³+3·10²=1300) covers the two cross-blocks
⟨9,10,10⟩/⟨10,9,10⟩ *padded to cubes with REAL data* such that the
over-computation absorbs the eighth block ⟨10,10,10⟩ — plain-sum accounting
(pair 1180 + solo 651) prices 5067, so the padding-absorption isload-bearing.
Note ⟨19,19,22⟩ = ⟨2n−1,2n−1,2n+2⟩ at n=10 — a parametric family.

**Why our engines can't reach it:** `PairFusedRecombination` is explicitly an
all-cubic MVP (uniform ⟨k,k,k⟩ leaves over cubic targets); the naive-grid
pairing sweep (`PairedSubProducts.applyPairing`) prices exact-rotation pairs
only — no padding, no absorption. `buildPeeledViaTa` covers only the
⟨N,N+s,N+s⟩ peel. Fired the cheap engines anyway: GL-orbit probe → tie 4538;
projection scatter → 0; recomb/serendip/proj thorough sweeps already visited
this shape twice in the 2026-07-08 rounds. Our 4538 = Strassen-style
`R[2x2x2; 9,10|10,9|12,10]`.

**Future work (logged, not started):** generalise
`RectangularTrilinearAggregation.build` to the deficient 2×2×2 grid
(absorbing-pad Pan pair) and register it as a `ConstructiveMethod`.
**Mechanism census of the 46-row WORSE list** (per-shape FMM pages):
**3 TA-family** (⟨19,19,22⟩, ⟨20,23,23⟩, ⟨22,23,23⟩ — all need this builder),
**32 block decompositions** (engine-reachable in principle; each needs
individual ingredient diagnosis), **10 serendipitous**, 1 other. Census
script + results: `$CLAUDE_JOB_DIR/tmp/worse8-mechanisms.txt` (job-local).

---

## 2026-07-08 — fmm-gap ⟨14,27,27⟩: CLOSED (tie 5862) — NEW root cause: allocation B&B STAGNATION-STARVED on wide axes; WORSE 85 → 46

**Target:** `Q⟨14,27,27⟩:m` — ours was 5889, FMM 5862 (+27). All bounds.
(Context: the CI merge `994d0bb3` refreshed the FMM digest — 80 shapes improved
UPSTREAM, which moved the cross-check from 57 to 85 WORSE / 1493→1469 BETTER
with no regression on our side. FmmCrossCheck now orders sections
shape-lexicographically, per user request — families read as runs.)

**Diagnosis:** FMM's 5862 = plain ⟨2,3,3⟩:15 grid `[8,6 | 9,9,9 | 9,9,9]` =
9·⟨8,9,9⟩:430 + 6·⟨6,9,9⟩:332 — and BOTH ingredients were already ours (the
332 arrived in the same CI merge). Pure closure gap, yet thorough AND
`--baseFilter=2x3x3` sweeps returned "no materialisable strategy".

**Root cause (engine, systematic):** `AllocationOptimizer`'s nested A→B→C
sweep with balance-first per-axis order + `ALLOC_STAGNATION=100k`. For a
⟨·,27,27⟩ target the B×C completion space under a SINGLE A-allocation is
C(26,2)² ≈ 105k nodes > the whole stagnation window — the B&B dies inside the
balanced A=[7,7] subtree (returns 5940) and A=[6,8] is NEVER tried. Every
target with two ~27-wide 3-part axes was starved the same way; the fresh
FMM ranks in the ⟨17–18,·,·⟩ band were exactly such grids. Diagnosis method
(fast, after the user pushed back on slow probing): call
`AllocationOptimizer.optimize` directly with a disk-only SotaResolver —
uncapped finds `[6,8|9³|9³]=5862 exhaustive=true` (1.38M nodes ≈ full space);
the sweep's stagnation budget stops at 100k with balanced 5940.

**Fix:** coordinate-descent SEEDING in `AllocationOptimizer.optimize` —
before the nested sweep, price every one-axis deviation from the greedily
updated incumbent (|uA|+|uB|+|uC| ≈ hundreds of cost() calls). Single-axis-
unbalanced optima (FMM's standard grid shape) become the incumbent regardless
of the stagnation cap, and the tightened threshold sharpens all downstream
pruning. The exact B&B is unchanged (pure seeding). NOT implemented (noted as
the principled alternative): global total-imbalance ordering via lazy
sorted-sums heap — it would break the nested-prefix lower-bound structure.
Guards: `TestAllocationOrdering` (hermetic, 0.07s — spells the per-axis visit
order literally + proves seeding finds a single-axis optimum under a 1-node
sweep budget), `TestAllocationOptimizer.stagnation_capped_run_finds_single_axis_unbalanced_optimum`,
rows ⟨14,27,27⟩≤5862 / ⟨17,22,29⟩≤6125 in `TestSweepSpotsSota`.

**Collateral (full-strategy sweep over the 85-row WORSE list, fixpoint at
pass 2):** target + **39 pass-1 wins** — the seeding-unlocked ⟨17–18,·,·⟩ band
en bloc (⟨17,22,29⟩ 6125, ⟨15,22,31⟩ 5844, ⟨22,27,31⟩ 9936, …), re-taking the
upstream-refreshed FMM ranks at parity. Pass 2: 0 (fixpoint). Zero errors.

**Net cross-check: WORSE 85 → 46 (−39), BETTER 1469 → 1474 (+5).**
Verification over the 40 new stubs: **3 exact symbolic proofs + 37
spot-checks (dense dim-27+ composites), 0 failures.** All born-pinned.

---

## 2026-07-08 — fmm-gap ⟨20,28,28⟩: CLOSED and beaten (8440 → 8434, FMM 8438) — NEW root cause: STUB-BLIND serendipitous search; WORSE 86 → 57

**Target:** `Q⟨20,28,28⟩:m` — ours was 8440, FMM 8438 (+2). All bounds.

**Diagnosis:** FMM's page states `⟨20,28,28⟩:8438 = (⟨5,7,7⟩:176 − 5) ⊗
⟨4,4,4⟩:48 + ⟨4,4,20⟩:230` — a serendipitous product whose base (Kauers–Wood
2025, arXiv:2505.05896) carries a size-5 ⟨1,1,5⟩ U-bud (5·48 − 230 = 10 saved).
Our catalog's rank-176 representative (perminov_c2535_ZT) tops out at
`U⟨1,1,4⟩` (saving 4 → 8444): the bud-representative caveat. Imported the FMM
base to `bud-bases/section7/fmm-lille_5x7x7_r176_a3315.json` (exact-verified;
discovery:false, attribution Kauers–Wood). Its profile prices **8434 < 8438**:
the U×5 bud (−10) PLUS a V×4 bud FMM's own recipe leaves unfused (−4 via
⟨4,4,16⟩:188, surfaced by the V-first orderings).

**Root cause (engine, silent):** even fed the base, `SerendipitousSearch`
returned EMPTY. It priced candidates with a `findWithSource`-based oracle and
built through `findWithSource` — both blind to lineage-only STUBS, so any
candidate whose enlarged fusion target exists only as a stub (⟨4,4,20⟩=230 is
a ConcatCols stub) was silently dropped (predict = −1) or threw at build.
Serendipitous search has been quietly weakened catalog-wide since stubs became
the norm for derived shapes. **Fix:** predict via `findRank` (stub-inclusive,
= `costOf`'s oracle); build via a new `SerendipitousBudProduct.InnerResolver`
hook — `RecursiveMaterialiser` passes its stub-replaying `resolveParentHit`,
`LineageReplayer` passes `resolveShape` (so serendip stubs with stub inners
replay), Phase-2 catches unbuildable candidates and falls through. Two
supporting fixes: `StampImportHashes` (NEW driver — stamps content `hash` on
8 hash-less old-convention imports so `durableLeafRef` can pin them) and
content-hash fallbacks in the persist audit's `findFileByHash` + the manifest's
`existingPinnedKeys` (both were filename-token-only → resolvable pins flagged
DANGLING). Guards: `TestSerendipitousStubInner` (3 tests: bestFor builds
through the stub inner ≤8434; default resolver doesn't crash; the persisted
stub replays to exactly 8434) + rows ⟨20,28,28⟩≤8434, ⟨21,25,28⟩≤8118 in
`TestSweepSpotsSota`.

**Collateral (serendip harvest over 141 candidates = perm(5,7,7)-multiples ∪
WORSE list, then full-strategy recomb/serendip/proj sweep over the 86-row
WORSE list, both to fixpoint at pass 2):** 37 collateral wins. Serendip pass 1:
10 (⟨10,21,28⟩ −36, ⟨21,25,28⟩ −24, ⟨21,28,30⟩ −13, ⟨16,27,32⟩ −10, ⟨20,21,28⟩
−9, ⟨14,20,28⟩ −7, … — several from PRE-EXISTING bases the stub-blindness had
been suppressing, e.g. 2x4x7 → ⟨10,21,28⟩). Full sweep pass 1: 27 more (the
⟨19,2x,2x⟩ recomb family en bloc, ⟨28,31,31⟩ 14028, ⟨25,29,31⟩ 12064,
⟨25,29,32⟩ 12410, ⟨3,29,29⟩ 1843, ⟨12,12,29⟩ 2404, ⟨9,15,28⟩ 2232, …).
Pass 2 both engines: 0 (fixpoint). Zero errors.

**Net cross-check: WORSE 86 → 57 (−29), BETTER 1482 → 1493 (+11).**
Verification over all 38 new stubs: **14 exact symbolic proofs + 24
spot-checks (dense, above the 30M-term exact cap), 0 failures.** All stubs
born-pinned (base = `5x7x7@a88ab92…` content hash).

**Follow-up:** `VerifyOneScheme` batch mode — verifying 38 stubs cost 38 JVM
starts × ~15s lookup-index builds (monothreaded, user flagged it); a
multi-file mode building the index once (+ optional thread pool) would cut
the batch ~10×.

---

## 2026-07-07 — fmm-gap ⟨7,14,24⟩: CLOSED (tie 1514) — NEW root cause: pool starvation of the per-base alloc budget; WORSE 95 → 86

**Target:** `Q⟨7,14,24⟩:m` — ours was 1519, FMM 1514 (+5). All bounds.

**Diagnosis:** FMM's 1514 = outer **⟨2,4,4⟩:26** with the two-axis-uneven alloc
`[4,3 | 4,4,3,3 | 6,6,6,6]` (leaves 8×⟨4,4,6⟩:73 + 8×⟨4,3,6⟩:54 + 7×⟨3,4,6⟩:54 +
3×⟨3,3,6⟩:40). The base is dim-4 — IN the default pool (both content-distinct 26s)
— so this is NOT the pool-cap pattern. Root cause: **pool starvation** — under the
full thorough pool (~3.3k entries) the per-base allocation B&B budget prunes deep
two-axis-uneven allocs; a `--baseFilter=2x4x4-r26`-concentrated run (6-entry pool)
finds 1514 in seconds (`R[2x4x4; 3,4 | 3,4,3,4 | 6,6,6,6]`, exact-verified,
born-pinned). Skill §4b updated with the caveat.

**Collateral (concentrated per-family sweeps over the 95-row list):**
`2x4x4-r26` → 8 wins (⟨5,22,23⟩ 1649, ⟨6,23,23⟩ 1940, ⟨7,23,25⟩ 2517, ⟨5,23,23⟩
1718, ⟨5,23,25⟩ 1865, ⟨7,14,32⟩ 2020, ⟨3,16,32⟩ 1136, ⟨7,23,23⟩ 2321);
`2x4x5-r32` → 1 (⟨14,20,29⟩ 4708); `2x3x3-r15`/`3x3x4-r29`/`3x4x4-r38`/`3x4x5-r47`
→ 0 (already exhausted); cascade pass → 0 (immediate fixpoint).

**Net cross-check: WORSE 95 → 86 (−9), BETTER 1476 → 1482 (+6).** Guard row
⟨7,14,24⟩≤1514. Verification: **9 exact symbolic proofs + 1 spot-check
(⟨14,20,29⟩, dense), 0 failures** over the 10 stubs.

---

## 2026-07-07 — fmm-gap ⟨3,20,30⟩: CLOSED (tie 1300); dim-6/7 base battery drops WORSE 128 → 95

**Target:** `Q⟨3,20,30⟩:m` — ours was 1320, FMM 1300 (+20). All bounds.

**Diagnosis:** FMM's 1300 = outer **⟨2,5,6⟩:47** with deficient A-split 3=2+1
(30×⟨2,4,5⟩:32 + 17×⟨1,4,5⟩:20 — 17 of 47 products isolate the width-1 A-block).
Fifth pool-cap instance; ⟨2,5,6⟩ was a base never yet swept across the list.

**Reaction:** target closed at **1300 (tie)** via `--base=2x5x6`
(`R[2x5x6; 2,1 | 4×5 | 5×6]`, our 47 carries the same 17-isolation profile).
Then the full 8-base battery of previously-unswept dim-6/7 bases
(`2x5x6,3x3x6,2x4x7,3x3x7,2x6x6,2x5x8,2x6x7,4x4x6`) + cascade pass with all
strategies over the 128-row WORSE list at 10g: **39 collateral wins** (pass 1:
20 — mostly the thin-A ⟨3,·,·⟩/⟨5,·,·⟩ band, incl. ⟨7,20,24⟩ 2088→2086 closing a
leftover; pass 2: 19 cascades; pass 3: fixpoint, 0). Zero errors.

**Net cross-check: WORSE 128 → 95 (−33), BETTER 1460 → 1476 (+16).** Guard row
⟨3,20,30⟩≤1300 added. Verification (`verifyAuto`-tiered batch over the 40 stubs):
**39 exact symbolic proofs + 1 spot-check, 0 failures** (thin-A stubs are sparse
enough for the exact term-map).

---

## 2026-07-07 — fmm-gap ⟨14,28,29⟩: CLOSED and beaten (6506 → 6494, FMM 6498); 66-stub collateral harvest drops WORSE 187 → 128

**Target:** `Q⟨14,28,29⟩:m` — ours was 6506, FMM 6498 (+8). All bounds.

**Diagnosis (from FMM's 14x28x29.html, leaf-multiset arithmetic):** their 6498 =
outer **⟨3,4,6⟩:54** block-recursive with TWO deficient axes — 14=[5,5,4],
28=[7,7,7,7], 29=[5,5,5,5,5,4] — leaves 40×⟨5,7,5⟩:127 + 10×⟨4,7,5⟩:104 +
2×⟨5,7,4⟩:104 + 2×⟨4,7,4⟩:85. A dim-6 outer base: FOURTH instance of the
`maxBaseDim=5` pool-cap pattern. We held every ingredient at identical ranks.

**Reaction:** `SchemeSweep --shape=14x28x29 --base=3x4x6,3x4x7,2x5x7` → **6494**
(same splits, our AlphaEvolve ⟨3,4,6⟩ representative prices richer isolation:
saving 364 vs FMM's 360). Exact-verified, born-pinned. **Beats FMM by 4.**

**Collateral (3 sweep passes over the 187-row WORSE list with
`--base=3x4x6,2x5x7[,3x4x7]`):** 66 further stubs. Pass 1 (recomb-only, 4g):
32 wins — 12 BEAT FMM (⟨15,28,31⟩ 7269→7134 vs 7266 = −132(!), ⟨9,31,32⟩ −63,
⟨9,32,32⟩ −61, ⟨13,25,28⟩ −49, ⟨13,19,28⟩ −34, ⟨13,18,24⟩ −26, ⟨14,18,24⟩ −18,
⟨11,16,26⟩ −15, ⟨21,26,28⟩ −12, ⟨13,18,23⟩ −6, ⟨11,28,29⟩ −3, ⟨11,16,23⟩ −1),
18 exact ties, 2 narrowed. Pass 2 (all strategies, 4g): 12 cascade wins but 92
worker OOMs (17 parallel proj/serendip workers at 4g — heap dump
java_pid62063.hprof). Pass 3 (same, 10g): 22 more wins, 0 errors (recovered the
OOM-aborted shapes, e.g. ⟨28,28,32⟩ 12503, ⟨22,23,23⟩ 6476, ⟨20,25,29⟩ 8024).

**Net cross-check: WORSE 187 → 128 (−59), BETTER 1437 → 1460 (+23).**
Guard row added (⟨14,28,29⟩≤6494). Verification (batch `verifyAuto`-tiered):
**40 exact symbolic proofs + 26 randomised spot-checks, 0 failures** over the 66
stubs (spot-check = dense dim-28+ composites whose exact term-map exceeds
`DEFAULT_MAX_EXACT_TERMS`; a real proof for those needs a streaming verifier).

**Verifier OOM lesson (same session):** unconditional `isExactNonCubic` on dense
dim-28+ composites builds a `HashMap<Long,BigInteger>` term-map of
`Σₖ|Uₖ||Vₖ||Wₖ|` entries → OOM even at 20g (22 GB dumps in target/oom-dumps/).
`Verifier.verifyAuto` (already existed) gates on `estimateExactTerms` and reports
the tier honestly; `VerifyOneScheme` now routes through it.

---

## 2026-07-07 — fmm-gap ⟨28,29,31⟩: CLOSED (tie 13091) via a 3-level upstream chain; 4 upstream WORSE rows closed too

**Target:** `Q⟨28,29,31⟩:m` — ours was 13097, FMM 13091 (+6). All ranks are bounds.
FMM's 13091 is an INDEX-ONLY bound (`rank == naive_rank`, no refs, no tensor; their
detail page documents a stale 13134) — nothing to import, pure closure gap.

**Diagnosis (math-first, from both catalogs' neighbour ranks):**
`FMM 13091 = ⟨28,28,29⟩:11319 + ⟨3,28,29⟩:1772` (p-concat 31=28+3). We lagged on
both ingredients, each with its own cause:
- `⟨28,28,29⟩` ours 11334 vs 11319 = `⟨28,28,28⟩:10535 + 784`: we HOLD 10535 (tie)
  — our concat closure was simply **stale** after 10535 landed. Same for
  `⟨28,28,31⟩` (12256 vs 12241 = 10535+1706).
- `⟨3,28,29⟩` ours 1782 vs 1772 = `252 + ⟨3,25,28⟩:1520`; the real root is
  `⟨3,25,28⟩` ours 1540 vs 1520 = **outer ⟨2,5,7⟩:55 with deficient A-split 3=2+1**
  (35×⟨2,5,4⟩:32 + 20×⟨1,5,4⟩:20) — ANOTHER dim-7 base the `maxBaseDim=5` pool
  cap excludes (the ⟨12,16,27⟩ pattern, third instance).

**Reaction:** 3-pass fixpoint sweep over the 5-shape chain with
`--base=2x5x7,3x4x7 --strategies=kron,concat,recomb,serendip,proj`:
pass 1 → ⟨3,25,28⟩ 1520, ⟨28,28,29⟩ 11319, ⟨28,28,31⟩ 12241; pass 2 → ⟨3,28,29⟩
1772; pass 3 → **⟨28,29,31⟩ 13091 (tie)**. All 5 stubs born-pinned; the two small
ones exact-verified; the three dim-28+ ones replay+spot-check verified (compose-time
write-gate) — exact `isExactNonCubic` OOMs at 16g on r≥11k dim-28 schemes (heap
attempt escalation recorded). Explicitable caveat: ⟨3,28,29⟩/⟨28,29,31⟩ read
`explicitable:false` because their DAG crosses the LEGACY stub `3x28x4-r252-a097e49`
(pre-pinning `ext[...] :: CANONICAL` base ref — replays as best-at-shape, so the
classifier is RIGHT to flag it). They flip to true when the planned legacy re-pin
pass rewrites that ancestor. Related classifier fix landed: parametric constructor
refs (`TA_lita(n=N)`, `DIS09Lemma4(n=N)`) are deterministic formula rebuilds and now
count as explicit (`LineageReplayer.isParametricRef`, shared with
`ComputeExplicitable`; guard `TestComputeExplicitableParametric`) — that alone
flipped ~130 TA-descendant stubs to true (⟨28,28,28⟩=10535 among them). Beating 13091 was checked and priced out: the m-split route
(10535+1706+868=13109) and all other 31-splits land at ≥13091; a strict win needs a
strictly better ⟨28,28,29⟩ or ⟨28,29,30⟩≤12278.

**Repro:** chain shapes in `tmp/chain-shapes.txt` pattern above; guards extended in
`TestSweepSpotsSota.retains_fmm_gap_dim7_base_wins` (⟨3,25,28⟩≤1520,
⟨28,29,31⟩≤13091). Lesson recorded: FMM index-only bounds come from their
combination generator over ingredients — when a gap has `rank==naive_rank`+no refs,
diff the NEIGHBOUR ranks first; the gap is usually upstream, and fixing the
deepest ingredient cascades for free.

---

## 2026-07-07 — fmm-gap ⟨12,16,27⟩: CLOSED and beaten (2988 → 2964, FMM 2984); 11 collateral wins via the dim-7 outer base ⟨3,4,7⟩

**Target:** `Q⟨12,16,27⟩:m` — ours was 2988, FMM 2984 (+4). All ranks below are
**bounds** (recomb closure output), not proven optima.

**Diagnosis (from FMM's 12x16x27.html, one read):** their 2984 = outer ⟨3,4,7⟩:63
block-recursive with uneven p-split 27=6·4+3 — 59×⟨4,4,4⟩:48 + 4×⟨4,4,3⟩:38
leaves (4 of 63 outer products isolate the deficient p-block; 3024−4·10). Our
2988 was the SAME mechanism mirrored — `Recombination(base=⟨4,4,4⟩:48,
allocC=[7,7,7,6], leaves ⟨3,4,7⟩:63/⟨3,4,6⟩:54)` = 3024−4·9 — because
`RecombinationPoolConfig` caps NON-cubic pool bases at `maxBaseDim=5`, so
⟨3,4,7⟩ (dim 7) could never be the OUTER base. Root cause: pool cap, not a
missing scheme or a representative gap.

**Reaction:** `SchemeSweep --mode=materialize --field=Q --shape=12x16x27
--config=thorough --strategies=recomb --base=3x4x7` → WIN 2964
(`Recombination(base=⟨3,4,7⟩:63 [DPS ac0e1ad], allocC=[4,4,4,4,4,4,3],
leaves ⟨4,4,3⟩:38/⟨4,4,4⟩:48)` = 3024−6·10). Exact-verified
(`VerifyOneScheme` → `isExactNonCubic=true`). **Beats FMM by 20.**

**Math-first support census of DPS ⟨3,4,7⟩:63** (one-sided isolation: a product
needs only a ⟨4,4,3⟩ leaf if EITHER its V p-support OR its W p-support sits in
the deficient block — V-side ⇒ zero padded column, W-side ⇒ truncated output):
per-axis one-sided counts n:15(!) m:3 p:7. The engine priced 6 of the 7
p-axis candidates → possible extra −10 (2954) if its isolation rule is the
one-sided OR; worth checking `AllocationOptimizer`'s leaf-pricing rule. The
n-axis count 15 is why the ⟨11,·,·⟩ shapes below fell so hard.

**Collateral (same base over the 203-shape WORSE list; 11 further wins, all
exact-verified):** ⟨16,28,28⟩ 6905→6860 (FMM 6902, −42), ⟨9,28,29⟩ 4221→4161
(FMM 4202, −41), ⟨12,18,20⟩ 2494→2460 (FMM 2493, −33), ⟨11,21,32⟩ 4383→4365
(−17), ⟨12,18,23⟩ 2854→2842 (−11), ⟨9,23,23⟩ 2841→2830 (−5), ⟨11,16,31⟩
3289→3287 (−1), ties with FMM at ⟨11,28,28⟩ 5069, ⟨11,16,28⟩ 2894, ⟨14,16,28⟩
3674; ⟨11,16,30⟩ 3174→3158 narrows (FMM 3126 still ahead, gap 48→32).
Net: 8 WORSE rows flipped to BETTER, 3 tied, 1 narrowed.

**Follow-ups:** (a) the same `--base` probe with other dim-6/7 non-cubic bases
the maxBaseDim=5 pool excludes (⟨3,3,6⟩, ⟨2,5,6⟩, ⟨3,4,8⟩, ⟨4,4,7⟩…) over the
WORSE list; (b) check whether the recomb leaf-pricing implements one-sided
isolation (potential ⟨12,16,27⟩ 2954); (c) consider a pool preset that admits
a curated dim-6/7 base list without the full cost of raising maxBaseDim.

**Repro:** commands above; guard `TestSweepSpotsSota.retains_fmm_gap_dim7_base_wins`
(disk-presence: lookup ⟨12,16,27⟩≤2964, ⟨11,16,28⟩≤2894 — NOT compute-pipeline rows,
since the default pool's maxBaseDim=5 cannot re-derive these; a CSV-row guard was
tried first and burned 70 min before failing at 3004).

**Lineage pinning (2026-07-07, user request):** the original stubs recorded the
outer base as the `--base` pool label (`base<3x4x7>=63`) — a best-at-shape ref
that re-resolves against future catalogs (`explicitable:false`). Fixed
`SchemeSweep.userBasePool` to stamp `originLineage` = `{storedShape}@{contentHash}`
(OrientAs-wrapped for non-native orientations), deleted + re-swept the 12 stubs
(identical ranks, base now `3x4x7@ac0e1ad…`), all re-verified exact and now
`explicitable:true`. Guard: `TestSchemeSweepUserBasePool`. **Going-forward pinning is now total**
(user 2026-07-07): rootPool's six synthetic AxisSplit/Naive entries pin as
`naive-NxMxP` (content-hash-identical to the naive schemes —
`TestRootPoolOrigins.axis_split_bases_are_content_identical_to_naive`), and
`RecursiveMaterialiser`'s null-origin fallback now pins by content hash when the
base resolves in the catalog, else WARNs loudly before writing a label ref.
Guards: `TestRootPoolOrigins` (root/default/thorough pools all carry origins).
The ~2.1k OLDER derived stubs with unpinned refs (bare `base=NxMxP`,
`ext[...] :: CANONICAL` labels) remain; agreed plan: a later **re-sweep driven by
the current partial lineage** — replay each stub's recorded base-shape/alloc/leaf
structure as search hints so the full pinned lineage regenerates quickly rather
than from scratch.

---

## 2026-07-06 — fmm-react ⟨20,24,25⟩: gap +8 NOT closed (FMM 6466 vs our 6474); 28 collateral serendipitous wins landed in the 20–25 band

**Target:** `Q⟨20,24,25⟩:m` — ours 6474 (stub `Serendipitous(⟨5,12,5⟩ ⊗ˢ ⟨4,2,5⟩)` = 204·32−54),
FMM 6466 (+8). Closure-gap diagnosis (max-dim 25, cross-check "small gaps = 0").

**What was tried (all Q, all failed to close the target):**
- `ProjectFmmGaps --shapes=20x24x25 --passes=2` → 0 wins (7 parent replays margin-pruned;
  all FMM parents ≥ 6924, projection hopeless — math confirms).
- `SchemeSweep --mode=materialize --field=Q --shape=20x24x25 --config=thorough
  --strategies=recomb,serendip,proj` → no improvement (18-base recomb pool; predictor
  correctly prunes ⟨2,2,2⟩: brute-force over ALL uneven Strassen block splits with
  today's catalog ranks bottoms out at 6750 = 5·⟨10,12,13⟩:990 + 2·⟨10,12,12⟩:900).
- `SerendipitousSweep --baseCap=12 --secondCap=5 --targetMin=20 --targetCap=25 --field=Q`
  → no ⟨20,24,25⟩ win, but 35 collateral target-wins (see below).
- `VerifyGLCandidate 20 24 25` (GL×GL×GL frontier of ⟨2,2,2⟩, 36 members) → tie:
  best eval 6528, materialises back to catalog 6474. No GL win here.

**FMM's 6466 construction (site came back mid-session — from their 20x24x25.html):**
`⟨20,24,25⟩:6466 = (⟨5,12,5⟩:204 − 42) ⊗ ⟨4,2,5⟩:32 + ⟨16,2,5⟩:126 + 2·⟨4,6,5⟩:90
+ 16·⟨4,4,5⟩:61` — the SAME serendipitous pairing as ours, cut deeper. In bud
language the removed 42 terms form `1×⟨4,1,1⟩ + 2×⟨1,3,1⟩ + 16×⟨1,2,1⟩` sub-matmuls
= bud profile **16×W2 + 2×W3 + 1×V4** (σ = 16·3 + 2·6 + 1·2 = 62; ours: 18×W2 → 54;
the σ-arithmetic reproduces both numbers exactly).

**Key finding — it's a bud-REPRESENTATIVE gap, not an engine gap:** we imported FMM's
own published ⟨5,5,12⟩:204 tensor (their page attributes it to Perminov FMM GitHub,
Feb 2026; verified `isExactNonCubic=true`; **0 shared triads** with our
`perminov_ZT-61a6cb7` 204) into
`bud-bases/section12/fmm-lille_5x5x12_r204_a2326.json`. Direction-class scans (Java
`SerendipitousBudProduct.findBuds`/`independentClassSizes` under ALL_ORDERINGS +
an independent Python up-to-scaling scan) agree: **both** 204 representatives carry
only 18×(size-2) classes — no size-3, no size-4, no second axis. Direction classes
are axis-permutation-invariant, so the representative FMM actually composed with is a
THIRD rank-204 scheme (flip/GL-moved) whose bud profile is richer than either
published one. Probe: `docs.explore.ProbeFmmSerendip202425`.

**Flip-walk follow-up (RAN, no win at this budget):**
`docs.explore.ProbeFlipWalkSerendip202425 30000 4` — flip-graph walk from both 204
seeds under the DIRECT objective `FlipObjectives.serendipitous(Q, 4,2,5)`. All
8 walks (2 seeds × 4 rngs × 30k steps, ~30 s each) plateaued at predicted 6474.
Bounded negative — NOT proof the richer representative is flip-unreachable. Next
escalations, in order: (a) longer walks / more seeds / larger `maxRankAbove`,
(b) seed from OTHER 204-adjacent schemes (5x5x12 at 207/208/213…, walking rank back
down), (c) parse FMM's composed `20x24x25_tensor.mpl` (site is back up) and factor
the base representative out of it directly — the 42 cut terms and their patch
blocks are identifiable in the composed scheme's term structure.
The imported base `bud-bases/section12/fmm-lille_5x5x12_r204_a2326.json` is retained
as the seed for these escalations (PURGE_REFCOUNT_POLICY: delete it if the follow-up
is abandoned).

**Collateral wins (LANDED, bounds not optima):** 28 serendipitous stubs persisted via
`MaterialiseSerendipitousWins --shapes=…` (driver extended this session to accept
`--shapes=NxMxP,…`), sections 20/21/24/25, e.g. `Q⟨20,20,25⟩:m` 5614→5611,
`Q⟨21,25,25⟩:m` 7304→7293, `Q⟨14,25,25⟩:m` 5039→5030, `Q⟨9,9,21⟩:m` 1060→1058,
`Q⟨4,20,14⟩:m` 755→736 (biggest single drop, −19). All spot-check-verified at compose
time; 7 further sweep hits resolved through orientation twins landed in the same run.
`TestSweepSpotsSota` green after landing.

**Repro:** commands above; the win list is the `< sota` lines of the
SerendipitousSweep run (baseCap=12 secondCap=5 targetMin=20 targetCap=25, field=Q).

**Stamper side-effect cleanup (2026-07-07):** the tree-wide stamper pass run for
the FMM import's backfill exposed two silent bugs, both fixed + regression-tested:
(1) `StampSource` on NEW-convention filenames (shape-first) fell back to the whole
stem and stamped 7,681 filename echoes (`"source": "10x3x3-R69-Derived-79abb2c"`) —
reverted by `docs.migrate.FixFilenameEchoSources`, stamper now skips shape-first
stems (`TestStampSource`); (2) `NarrowFields.expandFromBase` returned a hardcoded
chain for the strongest base tag, stripping VERIFIED F3 from 3,730 Q schemes with
power-of-2 denominators above the verify cap — files restored from HEAD, expansion
is now a union (`TestNarrowFields`). Kept: the legitimate widening of 88 Z-only
Perminov CI imports to `[F2,F3,Z,Q,R,C]`. Catalog count moved 9283→9233 (+28
session stubs, −78 `known/` duplicates that the widening exposed to the by-design
per-(format,field,comm,rank) dedup election — files remain on disk as witnesses).

**Status:** target OPEN (+8). Blocked on FMM site availability for their construction;
our in-scope closure mechanisms (projection / recomb / serendip / GL-frontier) are
exhausted at 6474.

---

## 2026-06-25 — VERIFIED R⟨17,19,20⟩=3780 (−17 vs catalog 3797) via GL-orbit frontier of ⟨2,2,2⟩

**Claim:** `R⟨17,19,20⟩ = 3780`, beating the catalog's 3797 by 17. The win comes
from a GL-orbit frontier member of the ⟨2,2,2⟩ Strassen base — a change-of-basis
support the live pool's AXIS_FLIP expansion cannot reach (it only does
row-reversals; this needs full `GL×GL×GL`).

**Status: REGISTERED to the catalog (2026-06-25).** Written as a lineage stub
`schemes/derived/section20/17x19x20-r3780-derived-1dd1c50.json` via
`docs.migrate.RegisterGLWin 17 19 20` (lineage = Recombination of base
`2x2x2@511df05…` = **Winograd_1971**, allocA=[9,8] allocB=[10,9] allocC=[12,8] +
Project leaves). `docs/catalog.json` regenerated (`findRank(17,19,20)=3780`).
Independently replay-verified from the COMMITTED catalog alone (no injected base):
`VerifyOneScheme` → replayed r=3780 (151 ms), `isExactNonCubic = true` (154 s).
`TestSweepSpotsSota` 16/16 still green. The superseded `…-r3797-…b4e28ce.json`
remains on disk (harmless — `findRank` picks the 3780 min). Manifest flags it
`explicitable=False` (conservative for >16 stubs) but the disk-only replay proves
it explicitable. Field-stamp note: tagged `[R,C]` (old 3797 was `[Q,R,C]`) — may
under-claim Q; not yet audited.

**Breakdown** (single-level ⟨2,2,2⟩ GL-member recombination, all sub-blocks
`find()`-buildable, maxDim ≤ 12 so not stub-blind):
`2×⟨9,10,12⟩=668 + 1×⟨9,9,8⟩=430 + 1×⟨8,9,12⟩=560 + 2×⟨8,10,8⟩=427 + 1×⟨9,9,12⟩=600 = 3780`.

**Repro:**
- `mvn -q -o -ntp exec:java -Dexec.mainClass=eu.solven.matmul.docs.verify.VerifyGLCandidate -Dexec.args="17 19 20"`
- Discovered by `eu.solven.matmul.docs.explore.GLLargeSweep` (band 17–32, ⟨2,2,2⟩
  base, full GL frontier vs `FieldAwareLookup.findRank`): 2 strict wins + 480
  shapes where the single ⟨2,2,2⟩ GL frontier re-derives catalog SOTA exactly.

**Second candidate (UNVERIFIED): R⟨18,30,31⟩=8970 (−18 vs 8988).** Rests on
sub-blocks ⟨9,18,18⟩/⟨9,18,13⟩/⟨9,12,18⟩ that are `find()=none` — but maxDim=18>16,
so this is the `find` vs `findRank` stub-blindness case, NOT proven phantom.
Needs a materialiser build to confirm or reject. `VerifyGLCandidate 18 30 31`
materialise was too slow to finish in-session (huge >16 sub-blocks).

**To register R⟨17,19,20⟩=3780:** re-run the materialise with `writeNewSchemes=true`
into `schemes/derived/section20/`, lineage = recombination of the GL ⟨2,2,2⟩
member; then regenerate `docs/catalog.json` and run `TestSweepSpotsSota`.
Deferred pending user OK (autonomous session avoided catalog mutation).

**Methodology note — three bugs this run surfaced (see also memory):**
1. `SchemeIO.read` didn't dispatch the Perminov "reduced"/compact format → 168
   files (incl. NC integer bases ⟨4,4,4⟩=49, ⟨2,4,4⟩=26) unloadable. **FIXED**
   (`read(JsonNode)` now branches `isReduced`), +3 regression tests.
2. `Recombination.catalogResolver` returns CUBIC `a·b·c` for shapes outside its
   small hardcoded `KnownAlgorithmCatalog` (⟨9,9,9⟩→729 not 486) — invalidated the
   absolute numbers of every AllocationOptimizer probe (relative same-sota
   comparisons survive). Use `FieldAwareLookup.findRank`-backed sota instead.
3. `RecombinationMultisetOrbit.enumerateSampled` over-reports the frontier (226 vs
   exact 170 for ⟨2,3,3⟩) — canonicalization mismatch; harmless for win-finding
   (duplicates, build-verified) but wrong for any exhaustiveness claim. NOT fixed.

---

## 2026-06-12 — Kaporin 2024 C⟨4,4,4⟩=48 predates AlphaEvolve 2025 (attribution audit)

Imported Kaporin's explicit complex `(4,4,4;48)` scheme from *Semi-analytical
solution of Brent equations*, Doklady Mathematics 518(1):29–34 (**2024**)
— REFERENCES.md [87], scheme
`schemes/known/section4/4x4x4-r48-kaporin_2024-8a17320.json`. Extracted from the
author's `test444r48.for` and **re-verified exactly** (`Verifier.isExactComplex`,
residual ~4.7e-15). Coefficients are complex floats (numerical, not rationals);
the scheme **differs from AlphaEvolve's C=48 original**.

**Pending analysis (discovery="TBD"):**
1. **Chronology / attribution.** This is an explicit C⟨4,4,4⟩=48 published a year
   *before* AlphaEvolve 2025 — so AlphaEvolve is NOT the originator of 48 over C.
   The canonical field-discipline example ("48/C (AlphaEvolve 2025)") in
   `CLAUDE.md` and the SPA legend should be revisited to credit Kaporin 2024 (and
   the Li–Zhang–Ke 2023 existence conjecture, arXiv:2310.11686). **Not yet edited
   CLAUDE.md** — load-bearing doc, surface to user first.
2. **Rationalisation.** Does Kaporin's numerical 48 rationalise to Q/R like the
   Dumas–Pernet–Sedoglavic 2025 rationalisation of AlphaEvolve's 48? Open.
3. **C⟨2,4,5⟩=32** (also in the paper, below-HK) is **not yet loaded** — the .for
   only carries the (4,4,4;48). Would need the (2,4,5;32) coefficients from the
   author.

---

## 2026-06-08 — FMM ⟨27,28,28⟩=10413 is NOT a stronger projection (kin-row gap is global)

Investigated why the FMM cross-check lists `⟨27,28,28⟩` as WORSE
(ours 11718 vs FMM 10413). Findings (all from
`ProbeStructuredProjection.java`, `AnalyzeFmmKinRows.java`, and the
downloaded `references/fmm-lille/27x28x28/27x28x28_raw.mpl`):

1. **Our coordinate projection already equals FMM's published scheme.**
   FMM's `27x28x28_raw.mpl` has **10442 products** — exactly our
   exhaustive coordinate-drop projection of the held ⟨28,28,28⟩=10556
   PanTA cube (μ=114 → 10442, verified). FMM's `[[1,0],[0]]` projection
   is **not** stronger than ours.
2. **The headline 10413 is `10442 − 29` "kin-row unification"**, which is
   NOT realised in FMM's own published raw scheme. We attempted to
   reproduce it and **falsified every local mechanism**:
   - stronger/linear projection (quotient an aggregation direction
     `e_a±e_d`): kills 0 extra products;
   - pairwise rank-1 merge (two products sharing 2 of 3 factor
     directions u/v/w): **0** on every axis-pair;
   - per-left-factor slice re-decomposition: the 27 size-3 shared-left
     groups (27 = the reduced dim) all have **full-rank** slices → **0**
     savings.
   ⟹ the 29-product gap is a **global tensor-rank reduction** (or the
   headline comes from a different construction the `_raw` export does
   not realise). Not closeable by any cheap local op.

**Actionable takeaway (NOT a missing projection capability):** most of
the 2083 "WORSE" FMM gaps are simply that the **downward projection
closure has not been run** over the 17–32 band — our operator reaches
FMM's *real* published ranks (e.g. ⟨27,28,28⟩ 11718 → 10442) once the
closure runs. Tracked by the `ProjectFmmGaps` projection sweep. The last
~0.3% (kin-row unification) is parked as open research; do not treat it
as a projection deficit.

Repro: `mvn -q exec:java -Dexec.mainClass=eu.solven.matmul.docs.explore.AnalyzeFmmKinRows`
and `…ProbeStructuredProjection -Dexec.args="28"`.

---

## 2026-06-04 — SchemeSweep band 11-16 (evaluate, stagnation cap) — 5 composition-beats-catalog candidates

First completed sweep of the band `11 ≤ maxDim ≤ 16` (515 shapes, R,
config=simple) after wiring balance-first ordering + a stagnation cap
into `AllocationOptimizer` / `BlockSplitSearch` (so large-base targets
terminate instead of timing out). The composition-vs-catalog section
reports **better: 5 / tie: 300 / worse: 210**. The 5 "better" rows —
single-base, non-recursive recombination strictly below the on-disk
catalog SOTA (NC, R):

| shape | composition | catalog | Δ |
| --- | ---: | ---: | ---: |
| ⟨2,10,15⟩ | 233 | 234 | −1 |
| ⟨2,10,16⟩ | 248 | 249 | −1 |
| ⟨2,12,16⟩ | 296 | 298 | −2 |
| ⟨3,3,14⟩ | 95 | 98 | −3 |
| ⟨3,3,15⟩ | 103 | 105 | −2 |

Repro:
```
mvn -q -o exec:java -Dexec.mainClass=eu.solven.matmul.docs.SchemeSweep \
  -Dexec.args="--mode=evaluate --field=R --band=11-16 --config=simple \
  --stagnation=1000000 --out=target/sweep-band11-16.md"
```
(see the "## Composition vs catalog" section of the output md.)

Status: **[3 false positives + 2 REAL WINS] (verified 2026-06-04).**

UPDATE 2026-06-04 (after explicit build+Verifier, `VerifyConcat3314`):
the 5 split into two groups, NOT all false:

- **⟨2,10,15⟩ / ⟨2,10,16⟩ / ⟨2,12,16⟩ — FALSE POSITIVES.** Came from the
  HK1971 formula PREDICTOR (unverified). Fixed: `ConstructiveMethod.Prediction`
  now carries a `verified` flag; `HopcroftKerr1971Method` sets it false;
  `findBestStrategy` no longer elects unverified predictions
  (`TestUnverifiedBoundsIgnored`). After the fix these shapes elect a real
  `concat-p` at 234/249/298 = catalog. No win.
- **⟨3,3,14⟩=95 and ⟨3,3,15⟩=103 — REAL & VERIFIED, but RE-DISCOVERIES of
  FMM-Lille (NOT novel).** FMM-Lille catalog AND Sedoglavic FMM-SOTA both
  already list ⟨3,3,14⟩=95 and ⟨3,3,15⟩=103 (see `references/fmm-lille-catalog.json`
  entries + `references/sedoglavic-fmm-sota.json`). Our on-disk best was the
  worse Perminov import (98 / 105) — a **catalog-completeness gap**, not a
  discovery. attribution_for_rank = FMM-Lille; our construction is the obvious
  column-block concat (below). ⚠ The FMM cross-check (task #180) should have
  flagged these FMM-better ranks and did not — investigate (subset of shapes? /
  ran before FMM listed them?).
  Plain column-block concat of on-disk NC atoms:
  - ⟨3,3,14⟩ = ⟨3,3,2⟩(=⟨2,3,3⟩=15, alphatensor_Z) ⊞ ⟨3,3,12⟩(=80, fmm_lille)
    = **95** < catalog 98 (Perminov). `isExactNonCubic`=true.
  - ⟨3,3,15⟩ = ⟨3,3,3⟩(=23, Laderman) ⊞ ⟨3,3,12⟩(=80) = **103** < catalog 105.
  The recursive materialiser MISSED these because it could not orient
  ⟨2,3,3⟩→⟨3,3,2⟩ and fell back to naive ⟨3,3,2⟩=18 (18+80=98). This implies
  a SYSTEMIC materialiser orientation gap — likely more such concat wins exist
  catalog-wide.
  TODO: (1) check FMM/Perminov for ⟨3,3,14⟩/⟨3,3,15⟩ < 95/103 to set
  attribution (discovery vs re-discovery); (2) materialise + register the two
  concat schemes (lineage = concat ⊞ of the named atoms); (3) fix the
  materialiser/atom-lookup orientation so concat sub-shapes orient through the
  6-fold matmul symmetry.

--- original (pre-build) note below, kept for history ---

Verified via `VerifyBand11to16Candidates` (materialise each with the
recursive materialiser, `balancedOnly=false`, no disk write, then
`Verifier.isExactNonCubic`):

| shape | evalComp | best strategy | catalog | materialised+verified | fromDisk |
| --- | ---: | --- | ---: | ---: | :--: |
| ⟨2,10,15⟩ | 233 | `HK1971` | 234 | **234 ✓** | yes |
| ⟨2,10,16⟩ | 248 | `HK1971` | 249 | **249 ✓** | yes |
| ⟨2,12,16⟩ | 296 | `HK1971` | 298 | **298 ✓** | yes |
| ⟨3,3,14⟩  | 95  | `concat-p[2,12]` | 98 | **98 ✓** | yes |
| ⟨3,3,15⟩  | 103 | `concat-p[3,12]` | 105 | **105 ✓** | yes |

Root cause — **predictor-tier ranks that are not buildable**:
- The ⟨2,·,·⟩ trio: best strategy is the **HK1971 formula PREDICTOR**
  (upper-rank tier), which claims 233/248/296 but yields no factor
  matrices; the materialiser can't realise it, so the verified scheme is
  the **Perminov-imported** ⟨2,b,c⟩ at 234/249/298 (task #111).
- ⟨3,3,14⟩/⟨3,3,15⟩: `concat-p` splits off ⟨3,3,12⟩ (real,
  `fmm_lille-3x3x12_m80`, buildable) **+ ⟨3,3,2⟩ (= ⟨2,3,3⟩), which has
  NO on-disk scheme** — its resolver rank is again an HK1971 prediction.
  So the concat prediction 95/103 isn't materialisable → falls back to
  the real ⟨3,3,14⟩=98 / ⟨3,3,15⟩=105.

Consequence (real bug, follow-up): **`SchemeSweep.catalogComparison`'s
"better" count is unsound when the SOTA resolver contains predictor-tier
ranks** — it compares a *predicted* composition cost against a *buildable*
catalog scheme. Fix: count "better" only when the composition is
buildable (sub-shape ranks come from constructors / on-disk schemes, or
the result passes `Verifier`). Until then, treat evaluate "better" rows
as candidates requiring materialisation, exactly as done here.

Open sub-question worth a look: HK1971 *predicts* ⟨2,10,15⟩=233 — one
below the Perminov import 234. Hopcroft–Kerr 1971 is constructive, so
either the predictor formula is optimistic for this format, or there is a
genuine HK construction at 233 we have not materialised. Settle by making
the HK constructor emit factor matrices for ⟨2,10,15⟩ and `Verifier`-ing
the result; only then is it a real improvement.

---

## 2026-06-01 — Schwartz-Zwecher 2025 import

Imported 7 explicit cubic schemes from the supplemental .npz of
arXiv:2508.01748 ("Towards Faster Feasible Matrix Multiplication by
Trilinear Aggregation", Schwartz & Zwecher, Hebrew University):

- `Q⟨20,20,20⟩:r=4378` — `section20/schwartz-zwecher-2025_20x20x20_r4378_a521506_Q.json` (6.1 MB)
- `Q⟨22,22,22⟩:r=5596` — `section22/...` (8.6 MB)
- `Q⟨24,24,24⟩:r=7020` — `section24/...` (12 MB)
- `Q⟨26,26,26⟩:r=8666` — `section26/...` (16 MB)
- `Q⟨28,28,28⟩:r=10550` — `section28/...` (21 MB) **discovery**
- `Q⟨30,30,30⟩:r=12688` — `section30/...` (27 MB) **discovery**
- `Q⟨32,32,32⟩:r=15096` — `section32/...` (35 MB) **discovery**

Status of pending analysis:

- **n=20..26 are NOT new discoveries.** At those n, DIS09's Pan TA
  bound is slightly better (n=20: 4340 vs SZ 4378; etc.). The .npz
  files for those n are provided in the supplemental zip for
  completeness — the TA-New25 construction produces the same scheme
  shape for every even n≠16, but only beats Pan starting at n=28.
  Their `attribution_for_rank` is set to "Pan 1982" and
  `discovery: false`.
- **n=28, 30, 32 ARE new discoveries** matching the paper's Table 1.
- **n=34..50 deferred.** See ROADMAP entry "Schwartz-Zwecher 2025 —
  n=34..50 import deferred" — sizes grow rapidly (n=44 alone would be
  hundreds of MB), and per project policy we prefer to derive these
  ourselves via the kin-row unification constructor (TBD).
- **Derivation follow-up tracker.** Every imported JSON carries
  `"derivation_task": "TBD-SZ2025-kin-row-constructor"`. Implementing
  the constructor (paper §3, Theorem 2.22 + 3.4) is filed in ROADMAP
  under "Schwartz-Zwecher 2025 — kin-row unification constructor".

Verification: all 7 schemes pass `Verifier.passesRandomMatmulSpotCheck`
(5 random A,B sample residual < 1e-9). `SymbolicVerifier.verifyBilinear`
is intractable at this scale (`O(n⁶·r)` BigInteger multiplies), so we
rely on the fast random-input verifier. The float→Q rationalisation
in the import script
(`tools/sz2025-import/import_schwartz_zwecher_2025.py`) cross-checks
against the algorithm by re-running the spot check on the snapped
matrices — all 7 schemes pass after snapping.

Supplemental data: `src/main/resources/catalog/external/schwartz-zwecher-2025/trilinear_aggregation_algorithms_decomposed/`
(retained on-disk; .npz files plus README and sample.py).

Cited-bounds: 13 SZ entries added to `docs/cited-bounds.json` via
`GenerateCitedBounds.java` (covers n=28..50 + n=60).

---

## 2026-05-28 — DIS09 ⟨n,n,n⟩ comparison — PER-FIELD CORRECTED

**Important field-discipline note**: DIS09 Table 3 is the
**non-commutative** upper bound, applicable to any non-commutative
ring (equivalently: it must hold over a generic ring, so it's the
strict upper bound for R/Q/Z). DIS09 Table 4 is the **commutative**
version — different bounds, NOT compared in this report.

For each target field we apply the same SOTA resolver pipeline
(catalog ∪ Pan TA) but filter the catalog to the schemes valid for
that field:

- **R**: integer / rational / real schemes (Z, Q, R, ZT-tagged).
  Excludes F₂-only (AlphaTensor, ATf2-composed), complex-only
  (AlphaEvolve 0.5xC, AE2 composed), and commutative-only
  (Waksman, Rosowski, Makarov86).
- **C**: R-friendly ∪ complex-only (AlphaEvolve `_0.5xC`).
- **F2**: F₂-native (AlphaTensor `_F2_`, ATf2-composed).
  Note: integer schemes also reduce to F₂ mod 2, but this is NOT yet
  included in the F₂ filter — see "Known gaps" below.

**Repro commands**:

```bash
mvn -q -o test -Dtest=TestDIS09FullScan#dis09_full_comparison_R_4_to_30_unbalanced
mvn -q -o test -Dtest=TestDIS09FullScan#dis09_full_comparison_C_4_to_30_unbalanced
mvn -q -o test -Dtest=TestDIS09FullScan#dis09_full_comparison_F2_4_to_30_unbalanced
```

**Pool** (S₃-orbit-expanded, 21 entries):
Strassen `⟨2,2,2⟩=7` ×6, Laderman `⟨3,3,3⟩=23` ×6, mul211/mul121/mul112 ×3 each.

### Field R (R/Q/Z, non-commutative) vs DIS09 Table 3 — 15 wins, 12 ties, 0 losses

| n  | DIS09 | ours | source                            |
|----|-------|------|-----------------------------------|
| 4  | 49    | 49   | = Strassen[2,2]³                  |
| 5  | 100   | 93   | AlphaEvolve Z (Perminov)          |
| 6  | 161   | 153  | Perminov ZT direct                |
| 7  | 258   | 250  | Sedoglavic Strassen[3,4]³         |
| 8  | 343   | 343  | = Strassen[4,4]³ (TIE)            |
| 9  | 522   | 486  | Perminov ZT direct                |
| 10 | 700   | 651  | Strassen[5,5]³                    |
| 11 | 923   | 873  | Strassen[5,6]³                    |
| 12 | 1125  | 1068 | Perminov ZT direct                |
| 13 | 1450  | 1421 | Perminov Q direct                 |
| 14 | 1728  | **1720** | Strassen[7,7]³ + paired ⭐    |
| 15 | 2108  | 2058 | Perminov ZT direct                |
| 16 | 2401  | 2304 | fmm-lille Q direct                |
| 17 | 2972  | 2955 | Strassen[8,9]³ + paired ⭐        |
| 18 | 3306  | 3306 | = Pan TA bound (TIE)              |
| 19 | 4073  | **4030** | Strassen[9,10]³ + paired ⭐    |
| 20 | 4340  | 4340 | = Pan TA bound (TIE)              |
| 21 | 5365  | **5258** | Strassen[9,12]/[9,12]/[10,11] non-balanced ⭐⭐⭐ |
| 22 | 5566  | 5566 | = Pan TA bound                    |
| 23 | 6806  | **6731** | Strassen[11,12]³ + paired ⭐  |
| 24 | 7000  | 7000 | = Pan TA bound                    |
| 25 | 8448  | 8448 | = Pan TA bound                    |
| 26 | 8658  | 8658 | = Pan TA bound                    |
| 27 | 10330 | 10330| = Pan TA bound                    |
| 28 | 10556 | 10556| = Pan TA bound                    |
| 29 | 12468 | 12468| = Pan TA bound                    |
| 30 | 12710 | 12710| = Pan TA bound                    |

Aggregate: 113,825 vs DIS09 114,466 (−0.56%). All ⭐ rows are
**genuine new bounds** attributable to this repo (n=14, 19, 21, 23).

### Field C (complex) — 17 wins, 10 ties, 0 losses

| n | DIS09 | ours | source                          |
|---|-------|------|---------------------------------|
| 4 | 49    | **48**  | AlphaEvolve 0.5×C            |
| 5 | 100   | 93   | (same as R)                     |
| 7 | 258   | **249** | Strassen[3,4]³ + paired      |
| 8 | 343   | **336** | Strassen[4,4]³ + paired      |
| (others same as R)               |
Aggregate: 113,816 (−0.57% vs DIS09).

**Note**: Most wins over R also apply over C since R ⊂ C. The
additional C-specific wins (n=4: 48, n=7: 249, n=8: 336) come from
AlphaEvolve's `⟨4,4,4⟩=48` lifting into the recursion.

### Field F2 — 10 wins, 12 ties, 5 losses (current state)

| n  | DIS09 | ours | source                            |
|----|-------|------|-----------------------------------|
| 4  | 49    | **47**  | AlphaTensor F₂ direct          |
| 5  | 100   | 96   | AlphaTensor F₂                    |
| 7  | 258   | 248  | Strassen[3,4]³ + paired           |
| 8  | 343   | 329  | Strassen[4,4]³                    |
| 9  | 522   | 513  | Strassen[4,5]³                    |
| 10 | 700   | 672  | Strassen[5,5]³                    |
| 11 | 923   | 895  | Laderman[4,3,4]/[3,4,4]/[4,4,3]   |
| 12 | 1125  | 1081 | Laderman[4,4,4]³                  |
| 13 | 1450  | **1487** (+37) | LOSS — F₂ catalog gap   |
| 14 | 1728  | **1750** (+22) | LOSS — F₂ catalog gap   |
| 15 | 2108  | **2208** (+100) | LOSS — F₂ catalog gap  |
| 16 | 2401  | 2209 | AlphaTensor F₂² (47²)             |
| 19 | 4073  | **4178** (+105) | LOSS — F₂ catalog gap  |
| 21 | 5365  | **5388** (+23) | LOSS — F₂ catalog gap   |
| (Pan TA matches DIS09 from n=18 onward except above)            |

Aggregate: 114,408 (−0.05% vs DIS09 — essentially break-even).

**The F₂ losses are a filter issue**, not a real algorithmic gap.
Integer-coefficient schemes (Z, ZT) reduce to F₂ mod 2 and would
re-introduce the wins seen in R. The current F2 filter only matches
F₂-tagged files. Fix is a one-line filter change — see "Known gaps".

### Known gaps / things to fix

1. **F2 filter missing integer schemes**. `loadCatalogBestRanksForField("F2")`
   currently includes only files tagged `f2`/`z2`. Any Z/ZT/Q-integer
   scheme reduces mod 2 and should also count. Concrete fix:
   ```java
   case "F2" -> loadCatalogBestRanksFiltered(name ->
       isF2(name) || isRfriendly(name));
   ```
   But: Q schemes with denominators (½, ⅓) DON'T reduce. Need to read
   JSON `.field` metadata and check whether coefficients are integral.
2. **JSON metadata not consulted**. Filter relies only on filename
   conventions. 2,318 of 2,381 schemes have no `field` key in JSON.
   Would need a metadata audit pass to canonicalise.
3. **Commutative comparison absent**. DIS09 Table 4 (commutative
   ⟨n,n,n⟩) was not reproduced. Catalog has Waksman, Rosowski 2019,
   and Makarov 1986 commutative schemes — would need a separate scan
   pipeline.

---

## 2026-05-28 — DIS09 Table 4 (COMMUTATIVE) comparison

**13 wins, 9 ties, 5 losses** vs DIS09 Table 4. Total ours = 109,872
vs DIS09 = 110,213 (**−0.31%**).

**Commutative SOTA**: min of
- NC catalog (R-filtered, any NC scheme is also a commutative upper bound)
- Waksman 1970 family (`WaksmanBound.forShape` over all 3 axis orientations)
- Rosowski 2019 commutative bilinear (`RosowskiBound.bestCommutativeBound`,
  all 6 axis perms; includes the `⟨3,3,3⟩=21` formula — non-bilinear
  scheme is in `references/rosowski-algorithms.md`)
- Pan TA closed form (NC ≥ commutative as upper bound)

**Repro**:
```bash
mvn -q -o test -Dtest=TestDIS09Table4Commutative
```

### Highlights

| n  | DIS09 Cmt | ours | source                                        |
|----|-----------|------|-----------------------------------------------|
| 5  | 93        | **85**  | mul211 + [2,3]/[5]/[5] — Rosowski ⟨5,3,5⟩=51 + Waksman ⟨5,2,5⟩=34 ⭐ |
| 7  | 235       | **217** | mul211 + [2,5]/[7]/[7]                       |
| 9  | 472       | **441** | mul211 + [2,7]/[9]/[9]                       |
| 11 | 825       | **781** | mul211 + [2,9]/[11]/[11]                     |
| 13 | 1318      | **1261**| Strassen[6,7]³                               |
| 14 | 1525      | **1519**| Strassen[7,7]³                               |
| 15 | 1941      | **1891**| Strassen[7,8]³                               |
| 17 | 2762      | **2673**| Strassen[8,9]³                               |
| 19 | 3757      | **3673**| Strassen[9,10]³                              |
| 21 | 4938      | **4861**| Strassen[10,11]³                             |
| 23 | 6382      | **6315**| Strassen[11,12]³                             |
| 25 | 8083      | **7993**| Strassen[12,13]³                             |
| 27 | 9994      | **9985**| Strassen[13,14]³                             |

### Losses (where DIS09 used Hopcroft332 or mul121 + commutative tricks we don't replicate)

| n  | DIS09 | ours | gap |
|----|-------|------|-----|
| 18 | 3060 (Hopcroft332) | 3087 | +27  |
| 20 | 4158 (Strassen)    | 4165 | +7   |
| 22 | 5440 (mul121)      | 5467 | +27  |
| 24 | 6900 (Hopcroft332) | 7000 | +100 |
| 29 | 12109 (mul121)     | 12237 | +128 |

These losses come from DIS09 using **Hopcroft-Kerr ⟨3,3,2⟩=15** as a
recursive base (which we don't have in the multi-base pool) and from
more aggressive mul121 recursion. The Hopcroft332 base would close
n=18 and n=24.

### Wins note

The dominant pattern is **mul211 + axis-split + Rosowski formula** —
DIS09 didn't have Rosowski 2019 (paper appeared 10 years after DIS09),
so any sub-product shape where Rosowski's `n(lm+l+m−1)/2` beats
Waksman gives us a free win. Specifically the `(b odd)` Rosowski
branch is tighter than Waksman's `(b−1)/2 + ac` for many shapes.

---

### Genuinely new bounds vs DIS09 Table 3 (all R/Q/Z)

These come from this repo on top of DIS09's framework:

- **n=14 R(⟨14,14,14⟩) ≤ 1720** via Strassen[7,7]³ + Pan paired sub-products
- **n=19 R(⟨19,19,19⟩) ≤ 4030** via Strassen[9,10]³ + paired
- **n=21 R(⟨21,21,21⟩) ≤ 5258** via non-balanced Strassen[9,12]/[9,12]/[10,11]
- **n=23 R(⟨23,23,23⟩) ≤ 6731** via Strassen[11,12]³ + paired

Emitted to `docs/derived-bounds.json` tagged `solven-strassen [30]`.

---

## 2026-05-28 — AT bulk-import provenance audit (TBD)

**Problem**: every `alphatensor-F2_*.json` and `alphatensor-Z_*.json`
scheme was imported with `source: "AlphaTensor"`, but the Fawzi 2022
Nature paper only highlights a subset as actual discoveries. The
rest match known bounds (Smirnov 2013, Strassen-recursion derivatives,
Pan, Hopcroft-Kerr) that AlphaTensor reproduced but did not discover.

**Impact**: catalog rows tagged "AlphaTensor 2022" for non-discovery
ranks misattribute the historical record. Concrete example: AT-Z
`⟨2,3,3⟩=15` is genuinely Hopcroft-Kerr 1971 (proven tight that year);
AT found the same rank computationally — not an improvement.

**Fix required**:

1. Read AlphaTensor Supplementary Table 2 — colour codes mark
   improvements vs matches.
2. For each `alphatensor-*.json`:
   - If improvement → add `"discovery": true`.
   - Else → add `"discovery": false, "attribution_for_rank": "..."`
     pointing to the actual originator (Smirnov 2013, Strassen 1969 +
     Sedoglavic 2017 recursion, Hopcroft-Kerr 1971, Pan, etc.).
   - If unsure → `"discovery": "TBD"` with a `"notes"` field
     describing what to investigate.
3. Update `GenerateCitedBounds.attributionLabel` and Pages display
   logic to prefer `attribution_for_rank` when `discovery: false`.
4. Apply the same audit to other bulk imports (`perminov-*` from
   FastMatrixMultiplication may have similar issues — that catalog
   aggregates schemes from many original authors).

**Out of scope for now** — flagged in CLAUDE.md as a project
convention. Track as a follow-up PR.

---

## How to use this file

- **Add to top** of the relevant section as new findings appear.
- Each entry should be self-contained: claim, repro command,
  breakdown, status.
- When a finding is digested into the permanent catalog
  (`docs/cited-bounds.json` / `docs/derived-bounds.json` / a
  materialised scheme JSON), DELETE the entry from here with a brief
  note in the commit message.
- If a finding becomes superseded by a later result, mark it
  `[SUPERSEDED by …]` rather than deleting — keeps history.

## Serendipitous sweep (2026-06-05, #159 Phase 1)

**Run:** `SerendipitousSweep --baseCap=8 --secondCap=6 --targetCap=18 --field=Q`
(205 bud-rich bases of 2439 catalog files).

**Result: no genuinely new wins in range.** The one flagged hit —
`⟨18,18,18⟩=3200 via fmm_lille-3x6x6_m80 ⊗ ⟨6,3,3⟩` (verified) — is a
**re-derivation** of a rank we already hold (`composed_kron_concat-18x18x18_m3200`,
`composed_recursive-18x18x18_m3200`). It was flagged only because
`FieldAwareLookup.findWithSource(18,18,18)` returns the dense `dis09_Q` **3306**
instead of the on-disk **3200** — the 3200 files are *stubs* (maxDim 18 > 16) and
the lookup skips them.

**Takeaways:**
- The serendipitous engine correctly re-derives a known catalog best (good validation).
- **Bug to fix:** the SOTA comparator under-reports for stub shapes → spurious "wins".
  Future sweeps should compare against the stub rank (parse `_m{R}` from stub
  filenames or expand), not just `findWithSource`.
- Real new wins likely need (a) wider caps and (b) the Phase-2 multi-scheme store
  (bud-rich suboptimal bases), since the rank-optimal catalog base often has fewer buds.

### Correction (2026-06-05): the ⟨18,18,18⟩=3200 flag was a FALSE POSITIVE

3200 is a **plain Kronecker** product `⟨3,3,6⟩=40 ⊗ ⟨6,6,3⟩=80 = 3200`
(FMM `18x18x18.html` states exactly this; both bases on disk). Serendipitous
adds **nothing** for it. The sweep flagged it because its keep-criterion is too
weak: it compares `r_s` only against (a) the per-base naive Kronecker — whose
`R(⟨6,3,3⟩)` came back > 40 from a lookup orientation-miss — and (b) the
stub-skipping lookup SOTA 3306. Neither is the true target best.

**Net: zero genuine serendipitous wins in the sweep.** Required fix before any
sweep result is trustworthy: compare `r_s` against the *true* target SOTA,
computed consistently — including plain Kronecker over **all** factorisations
and orientations, plus stub ranks (parse `_m{R}`). Only then does a reported
"win" mean `r_s` < everything else we can already build.

---

## 2026-06-06 — Bud-base factory (serendipitous product) — 6 verified wins over catalog

First run of `BudBaseFactory` (serendipitous product from bud-rich
bases, cost via `SerendipitousBudProduct.serendipitousCost`, then
build+`Verifier.passesRandomMatmulSpotCheck`). It predicted **29**
serendipitous results below the current catalog; the **8 smallest were
built and spot-checked**, of which **6 CONFIRMED** (valid scheme,
strictly below catalog) and 2 unconfirmed (see caveat).

| shape | serendipitous | catalog (was) | Δ | base ⊗ inner |
| --- | ---: | ---: | ---: | --- |
| ⟨6,9,21⟩ | **709** | 715 | −6 | ⟨2,3,7⟩ ⊗ ⟨3,3,3⟩ |
| ⟨6,12,24⟩ | **1029** | 1040 | −11 | ⟨2,4,8⟩ ⊗ ⟨3,3,3⟩ |
| ⟨6,16,24⟩ | **1383** | 1404 | −21 | ⟨2,4,8⟩ ⊗ ⟨3,4,3⟩ |
| ⟨6,20,15⟩ | **1136** | 1141 | −5 | ⟨2,5,5⟩ ⊗ ⟨3,4,3⟩ |
| ⟨4,18,24⟩ | **1119** | 1120 | −1 | ⟨2,6,6⟩ ⊗ ⟨2,3,4⟩ |
| ⟨4,21,28⟩ | **1518** | 1520 | −2 | ⟨2,7,7⟩ ⊗ ⟨2,3,4⟩ |

All wins are **rectangular, flat-axis bud-bases** (a "2" axis), as the
serendipitous theory predicts — the inner enlargement is sub-additive
there, unlike the cube. These are the first ranks the bud-base lever
found that the recombination/Kronecker pool missed.

Repro:
```
mvn -q -ntp exec:java -Dexec.mainClass=eu.solven.matmul.research.BudBaseFactory
```

CAVEAT (optimality discipline — predictions are UPPER BOUNDS, verify
each): `serendipitousCost` sums `findRank` of the enlarged inners
(which may be a stub rank), while the actual build uses `findWithSource`
(materialised) — so a predicted cost can be optimistic vs the buildable
rank. A bisection (`BudConstructionDebug`) showed the bud-block
construction itself is sound for U/V/W types (all verify), so the 2
unconfirmed cases are cost-optimism / orientation edges, NOT a uniform
construction bug. The build+verify gate is therefore mandatory; the 6
above passed it.

Status: **[6 REAL WINS, verified 2026-06-06] — not yet materialised to
disk JSON.** Next: materialise + register the 6 as scheme files; verify
the remaining 21 predictions; debug the cost-vs-build gap.

---

## Projection gap: non-cubic neighbours of strong cubes (2026-06-07)

**Claim.** FMM beats us at ⟨29,30,30⟩ (FMM 12588, ours 13902). FMM's 12588
is a **projection [[1,0],[0]] of a ⟨30,30,30⟩=12710** scheme (per their
page). We hold the *same* best cube FMM does — `Schwartz:2025aa` =
`schwartz_zwecher_2025-30x30x30_m12688` (the digest lists FMM's own best 30³
as **12688**; the 12710 they cite is just the projection-parent for this
format, not their best cube). So we do NOT have a better cube — we have the
**same** one — but we never project it (or a 12710-class parent) down to the
non-cubic neighbour, so we carry a recombination 13902 instead of ≤~12588.

**Correction (2026-06-07):** an earlier draft of this note wrongly said "we
hold a *better* cube (12688 < 12710)". The FMM *digest*
(`references/fmm-lille-catalog.json`) reflects ⟨29,30,30⟩=12588 and
⟨30,30,30⟩=12688 correctly — nothing stale there; the gap is ours to close
by projecting, not a digest error.

**Why we don't find it — two root causes:**
1. **Scope.** The closure's default scope is *cubic-only*
   (`SchemeSweep` CLOSURE: `non-cubic off`). So non-cubic targets like
   ⟨29,30,30⟩ are never handed to `projectInto`, even though
   `PROJECTION_MAX_DELTA=1` and a delta-1 parent (⟨30,30,30⟩) exists.
2. **Heavy dense projection.** The SZ cubes store their matrices in an
   external `source_data_file` and densify to ~270 MB of `double[][]`
   (rank≈12.7k, dim 30). A single `--shape=29x30x30 --strategies=projection`
   probe ran > 6 min without completing (load + densify + project).
   Projection over the large-dim band is impractical with the current
   dense operator → ties to the **sparsity-in-NonCubicBilinearAlgorithm**
   ROADMAP item (a sparse/lazy projection would make this cheap).

**Repro:** `--mode=materialize --field=Q --shape=29x30x30
--strategies=projection --improve=true` (heavy; needs sparse projection
to be practical).

**Status: open gap, representative of many FMM-better non-cubic shapes
that are projections of cubes we already match/beat.** Fix path: (a) widen
projection to non-cubic shapes; (b) sparse/lazy projection so large-dim
parents are affordable. NOT a blanket "discard FMM" — 1888 formats remain
genuinely FMM-better (see `target/fmm-gap-report.md`).

## VerifyAllSchemes memory: throttle heavy dense schemes (2026-06-07)

**Symptom.** A full `VerifyAllSchemes` over the grown catalog (11328 files)
GC-thrashed near a 5 GB cap (5421/11328 in 38 min, then ~4 h projected) and
an earlier `-Xmx10g` run left a 10 GB OOM dump.

**Cause.** Large *dense* schemes (SZ n≥24 / FMM cubes) densify to hundreds
of MB of `double[][]`; all 15 worker threads loading one at once blows the
heap. (The earlier 10 GB OOM was pre-stub-fix — it densified the big STUBS
too; the compositional `LineageVerifier` stub path fixed that half.)

**Fix (applied).** Size-gated concurrency: schemes with
`weight = r·(nm+mp+np) > 10M` are throttled to `nThreads/4` concurrent
(`Semaphore`), small schemes (the majority) run unthrottled. Peak heap is
now bounded (~3 heavy × ~270 MB). CI `verify-catalog` heap bumped to 6 GB,
timeout to 120 min, with heap-dump-on-OOM + artifact upload.

**Status: fix committed to working tree; full local re-verify NOT re-run
(70+ min) — CI will exercise it. If still slow, next lever is descending-
weight scheduling or skipping unchanged raw imports (change-tracking).**

## 2026-07-30 — ⟨22,23,23⟩ Q:m: Pan-TA gap, compositional engine plateaus (NEGATIVE)

**Target:** `Q⟨22,23,23⟩:m` — ours **6442** (improved from 6476 by the 17–28 band
resweep), FMM **6435**, gap **+7**.

**FMM construction (index `description`):**
`3 ⟨11×12×12:968⟩ + TA(⟨11×11×11⟩,⟨11×11×11⟩) + TA(⟨11×11×12⟩,⟨11×12×11⟩)` — Pan
**trilinear aggregation** over an n=11+11, m/p=11+12 block split. We hold every
ingredient (⟨11,12,12⟩=968 etc.).

**Reactions (field=Q):**
- thorough recomb+serendip+proj, `--baseFilter=2x2x2` (40 bases, 52k allocs): **6442**, 0 wins.
- `VerifyGLCandidate 22 23 23` (GL222_win): **6486** (worse than on-disk 6442).
- Our best is already a pair-fused recombination `R*[2x2x2; 11,11|11,12|11,12; pairs=[[3,6]]]`.

**Status:** OPEN Pan-TA construction gap. Our `recomb` strategy does single-pair fusion,
not Pan's full `TA(A,B)` aggregation; `PanTrilinearAggregationMethod`/`TrilinearAggregations`
exist but are NOT wired as a sweep strategy (no `ta` token). Closing +7 needs a targeted
Pan-TA derivation of ⟨22,23,23⟩ (TA of the ⟨11,·,·⟩ pairs), not a recombination sweep.
Do NOT re-run recomb/GL here — all plateau at 6442.

## 2026-08-06 — SZ TA-New25 cubic port: research complete, WIP implementation (rank-correct, tensor-wrong: φ-transform)

**Target (user-chosen):** port Schwartz–Zwecher 2025 (arXiv:2508.01748) TA-New25
cubic constructor (kin-row unification of Pan's diagonal ⟨2,2,2;7⟩ traces),
`tNew = n0³/3 + 15/4 n0² + 61/6 n0 + 8`, even n0≠16 — to regenerate the dense SZ
imports ⟨28³/30³/32³⟩ as stubs + build un-held n0=34…50.

**Done:** full construction extracted (Appendix B), clean R(i) 7-product formula
(ar5iv, cross-checked vs PDF), exact set definitions (Ŝ/Ṡ/Ṡ1/S̃/S̃1), spec at
`references/SZ_TA_NEW25_PORT_SPEC.md`. First-pass impl
`papers/schwartzzwecher2025/TaNew25Construction.java` (WIP, compiles, NOT wired).

**Status:** rank CORRECT (build(4)=130=tNew) — family structure/counts verified.
Tensor WRONG — exact residual n0=4 (γ=−2): 848/4096 mismatches, values in 1/d,
1/d². Transpose test rules out a C→output transpose (800 vs 848). **Root cause =
φ-transform**: code uses uniform φ=(I2⊗L)X(I2⊗R) for A,B,C; the VERIFIED
`PanTrilinearAggregationBuilder.runEven` uses asymmetric A←L·A·R, B←L·B·Lᵀ, C
padded+`remapPaddedToOutput`. NEXT: fix Bstar→L·B·Lᵀ, build Cstar in padded
space + reuse the Pan C-remap, re-run `docs.explore.ProbeTaNew25` residual to 0,
then wire `SZ.build`. Repo policy: not wired until n0=4 verifies EXACTLY.

## 2026-08-06 (cont.) — SZ TA-New25 port: transform pinned, residual 848→416, structural C-recovery issue identified

Resumed the port (user "keep going"). ~11 residual-guided iterations on n0=4
(exact, γ=−2 dyadic). Confirmed: rank 130=tNew; transform A←L·A·R, B←L·B·Lᵀ
(uniform/swap strictly worse); Strassen-trace family (c) re-derived cleanly;
R(i) better than a plain diagonal trace. Best residual 848→**416/4096**.
REMAINING (structural, not tweakable): residuals are multiples of 1/d,1/d² — the
Appendix-B families use C\*=φ(C) (transformed output) but recovery uses a raw
padded index-pick; φ=L·C·R is a RECTANGULAR embedding so needs φ⁻¹/projection.
**Recommendation: pivot to building TA-New25 as a DELTA on the VERIFIED
`PanTrilinearAggregationBuilder`** (handles transform+padding+recovery already):
swap the diagonal ⟨2,2,2;7⟩ traces for the kin-unifier (Cor 3.2) + unite. WIP not
wired. Harness `docs.explore.ProbeTaNew25`; spec `references/SZ_TA_NEW25_PORT_SPEC.md`.

## 2026-08-06 (cont.²) — SZ TA-New25 port: recovery made CONSISTENT; defect proven to be in the family forms (block-patterned residual); from-scratch route STOPPED

Resumed once more (user "keep going"). Key correction to the prior entry's
"φ⁻¹/projection" framing: **the recovery was the confusion, not a genuine
rectangular-embedding problem.** U/V are already pulled back to original A,B space
by `star` (via PL/PR). For consistency W must use the SAME pullback: coeff of
C[x][y] in Σγ_pq C\*_pq = Σ_pq γ_pq·PL[p][x]·PR[y][q], onto output (AB)_{yx}
(trace dual). Implemented — `toAlg` now does exactly this. The earlier "integer"
`(I2⊗Lᵀ)C\*(I2⊗L)` variant (residual 332) was INCONSISTENT with U/V and only
looked better because Lᵀ/L are ±1; **fractional W-entries are legal — "fractions"
was never the bug.** Correct-recovery residual = **360/4096** (256 fractional).

**Defect localised to the FAMILY FORMS, not the recovery** (this is the new,
load-bearing finding). `ProbeTaNew25` now buckets residual per output-cell (x,y);
for n0=4 (half=2) the pattern is BLOCK-structured:
```
 36 38  8  8     intra-half cells (x,y both in {0,1} or {2,3}): 36–38 errors
 38 36  8  8     cross-half cells: only 8
  8  8 36 38     near-uniform across all four families, mostly fractional
  8  8 38 36
```
That signature = a systematic transcription error in the core φ ⊗ block algebra
(the `1/d` from PR failing to cancel across a block because a family C-form is
off), NOT one mistranscribed product — so residual-poking cannot localise it
further. **Two clean routes remain, both gated on the clean SZ/HS source:**
(1) coefficient-level diff of families (a)/(b)/(c)/(d) — esp. the R(i) γ-powers
and the R "[transpose per the paper]" orientation — against the arXiv LaTeX
**e-print** `arxiv.org/e-print/2508.01748` (PDF text garbles these); (2) the
Pan-builder-delta route (recommended). STOPPED the residual-guided debugging (~18
iterations, not converging — it is a source-transcription issue now, not a code
tweak). Value is **provenance-only** (LITA strictly beats SZ rank). WIP still not
wired; code left in its mathematically-consistent state. Spec + class-header
updated with the block-pattern finding.

## 2026-08-06 (cont.³) — SZ TA-New25 port RESOLVED: verifies exactly, WIRED

Fetched the arXiv LaTeX **e-print** (`arxiv.org/e-print/2508.01748` → `main.tex`,
freely available, not paywalled) and diffed families (a)/(b)/(c)/(d) coefficient-by-
coefficient against §"Explicit Description of Our Algorithms". Two bugs surfaced
immediately — exactly the source-transcription class the block-pattern residual
predicted:
1. **Transform must be UNIFORM φ for all three**: `A*=B*=C*=(I2⊗L)X(I2⊗R)`. My
   "asymmetric" `B←L·B·Lᵀ` (from an earlier residual-guided guess under a wrong
   recovery) was wrong. `Tr(φA·φB·φC)=Tr(ABC)` because `R·L=I`. Fixing it dropped
   the residual 360→208 and made it perfectly block-diagonal (cross-half cells → 0).
2. **Family (b) C-form transpose**: third term is `C*_{q,s}` (=`C*_{j,k}`), not
   `C*_{s,q}`. Hit all 51 family-(b) products. Fixing it: residual **208→0**.
The other families were already correct (verified term-by-term vs source: family (a),
the 7 Strassen-trace W-forms of family (c), and all 7 R(i) products).

**Result:** `TaNew25Construction.build(n0)` reconstructs matmul EXACTLY — n0=4/6/8
exact-verified, n0=10..32 spot-checked, rank==tNew throughout (28/30/32 →
10550/12688/15096 = the held dense imports). WIRED: `TrilinearAggregations.SZ`
now `canBuild`/`build`s; `LineageReplayer` resolves the `TA_sz(n=N)` atom;
`RecursiveMaterialiser` can use it. Guards: `TestTaNew25Construction` (exact n0=4/6/8,
domain rejection, rank formula) + SZ rows in `TestTrilinearAggregations`. All 53
TA/lineage regression tests green.

**Method-first lesson (worth remembering):** the residual block-pattern correctly
localised the defect to "core φ⊗block transcription", and the fix required the clean
LaTeX source — residual-poking alone would never have found the two index bugs.
Diff against the arXiv **e-print** (`/e-print/<id>` → tarball → `main.tex`), never
the PDF text, for coefficient-exact ports.

**Deferred (provenance-only cleanup):** retire the 3 dense `known/` SZ imports →
`TA_sz(n=N)` stubs. They are load-bearing lineage parents (pinned by 28x28x29 /
30x30x31 / 30x32x32), so it needs the `RetireDerivableImports` re-pin; LITA already
beats SZ at every one of these shapes, so no SOTA gain. Not urgent.

## 2026-08-12 — TA `15/4·N²` floor: four-lever analysis (negative, but complete) → `references/TA_N2_FLOOR_ANALYSIS.md`

Investigated whether TA can be improved past SZ/LITA. Full write-up:
`references/TA_N2_FLOOR_ANALYSIS.md`. Summary: the `N³/3` and `15/4·N²` coefficients
have not moved since HS 1982; SZ/LITA only improve the linear+constant terms.
Diagnostic (`ProbeAggTail`): the `2·N²` half of `15/4` is ENTIRELY the two-equal
"boundary" aggregation triples (generic triples contribute 0 to `N²`). Four levers to
move it, all closed:
1. **Better correction base** — provably worse: correction is a 2-D block tiling,
   cost `R_g/g²`, minimized at `g=2` by `rank⟨g,g,g⟩ ≥ 2g²−1` (⟨2,2,2⟩=7 meets it).
2. **Harvest leftovers** — provably empty: 0 shared factor-directions (transformed +
   pulled-back), both SZ & LITA (`ProbeTaKinGraph`).
3. **Compress the boundary** — `rank(R_bd)` tight for n₀=6,8 (`ProbeBoundaryReducible`);
   n₀=4's 48→36 reduction is a dyadic-γ degeneracy.
4. **Engineer kin (LITA-inspired φ / correction-orbit search)** — structurally closed:
   boundary products are `±1`-rigid AND support-isolated (0 shared 2-axis support at
   n₀=6/8/10, `ProbeBoundaryKinPotential`), so no tuning can create a unification.
Structural reason: SZ's kin trick needs a tunable block co-located with the target;
the 1-D diagonal has one, the 2-D boundary does not. Open path: a different aggregation
skeleton giving the boundary a co-located tunable block — a from-scratch construction,
not a search. Instrumentation added to `TaNew25Construction` (`buildSymbolicForms`,
`buildTagged`, `buildSymbolicTagged`); `build()` remains exact-verified. Value: settles
a recurring "can we beat SZ/LITA" question with rigor; prevents re-running dead levers.

## 2026-08-16 — CI fixes: SchemeIO complex-rational read (FIXED) + TA cross-fusion detection regression (FIXED)

Two failing CI jobs, both PRE-EXISTING (surfaced, not caused, by f41406af "Improve code and doc around TA" — which touches no reader/recombination code):

**1. "Verify catalog" — FIXED.** `4x4x4-r48-kaporin_2024` (a COMPLEX ⟨4,4,4⟩=48 scheme
with mixed double / rational-string components like `["-1/4", -0.433]`) became
UNREADABLE: Jackson-3 `JsonNode.asDouble()` THROWS on a non-numeric string (Jackson-2
returned 0.0). The complex-pair readers (`readComplexTransposed`,
`readComplexWColMajor`, non-bilinear sparse) bypassed the rational-aware `parseCoef`
the REAL readers use. Fix: route those 3 reads through `parseCoef`. Regression:
`TestSchemeIO.complex_reader_parses_string_fraction_coefficients`.

**2. "Tests" — `TestTaPeelDecomposition` — FIXED (scoring/materialisation pairing mismatch).**
The ⟨1,2,2⟩-peel TA cross-fusion was no longer detected in SCORING: `findBestStrategy(26,29,29)`
returned the un-fused concat 11808 instead of the fused 11687 (core ⟨26,26,26⟩=8652 +
cross-pair 2860 + corner ⟨26,3,3⟩=175). Deep root cause: **scoring and materialisation used
DIFFERENT pairing matchers.** Scoring (`findBestMultiBaseSplit` → `PairedSubProducts.applyPairingWithMatching`)
only matches SAME-SHAPE CUBIC pairs, but the ⟨26,29,29⟩ cross-pair is ⟨26,26,3⟩+⟨26,3,26⟩ —
NON-cubic cyclic rotations. Materialisation (`RecursiveMaterialiser.tryBuildTaFusion` →
`Recombination.constructWithTaFusion` → `findTaPairs`) DOES fuse the non-cubic rot²/block-disjoint
pair. So scoring under-priced what materialisation builds; a `[skip ci]` catalog import
(⟨26,26,26⟩ 8658→8652 + a better ⟨26,29,29⟩=11620) merely shifted the concat/peel margin
enough to expose it (Tests re-ran at f41406af because those imports were `[skip ci]`).
**Fix:** in `findBestMultiBaseSplit`, for naïve-grid + no-peel allocations, also price the
non-cubic fusion via the existing public rank-only `Recombination.describeTaFusion` (the same
decision `constructWithTaFusion` makes) and take the min — aligning SCORED with BUILT. The
candidate keeps `pairing=null`; materialisation recomputes the pairs from the allocation.
Both guards re-enabled and pass (build log: "rank 11687 = 8827 leaves + 2860 fused; Pan-TA
saved 136"). `TestTaPeelDecomposition` restored to its original committed form.

## 2026-09-30 — Issue #7 (Marcos Adriano): the six g ≥ 6 ⟨2,p,n⟩ shapes at the EXACT HK formula, over ℤ — verified + IMPORTED (task #9 closed externally)

**Claim (issue [#7](https://github.com/solven-eu/matmulcatalog/issues/7),
2026-09-24, attachment `hk-task9-schemes.zip`):** explicit integer schemes at
`⌈(3pn+max(p,n))/2⌉` for exactly the six shapes our HK emitter provably cannot
reach in-framework: `⟨2,12,18⟩=333` (ours 334), `⟨2,14,21⟩=452` (453),
`⟨2,16,24⟩=588` (590), `⟨2,18,27⟩=743` (745), `⟨2,20,30⟩=915` (918),
`⟨2,24,30⟩=1095` (1096). FMM-Lille lists these ranks index-only
(`fmm-cross-check.md` "UPSTREAM-UNVERIFIED").

**Verified — all six, exactly.** New driver
`docs.migrate.ImportContributedSchemes` (dry-run, then `--execute`): exact
BigInteger symbolic (`Verifier.isExactNonCubic`) ✓, random spot-check ✓, fields
from coefficients `[F2,F3,Z,Q,R,C]` (all-integer, max |c| = 9/10/19/63/35/17,
NOT ternary), canonical-disk round-trip ✓. Gate sanity: a one-sign-flip copy is
rejected. ~4.6 s total. `VerifyOneScheme` on the committed files:
`EXACT_SYMBOLIC = true`.

**Repro:**
```
mvn -q -ntp exec:java -Dexec.mainClass=eu.solven.matmul.docs.migrate.ImportContributedSchemes \
  -Dexec.args="<unzipped dir> --meta=references/contributions/issue7-adriano-2026.meta.json --field=Q --execute"
```

**Registered (permanent home):** `schemes/known/section{n}/2x{p}x{n}-r{formula}-adriano_2026-{hash7}.json`
(`source: "Adriano 2026"`, `discovery: false`, `attribution_for_rank` → HK71 for
the value + contributor for the first explicit scheme, `verified: true`, Phase-2
metrics stamped). The emitter's `constructed/` files (334…1096) stay on disk
(chronology). Record: `references/contributions/issue7-adriano-2026-hk-task9.md`;
REFERENCES.md [88]; notes updated in `research/hopcroft-kerr-2np/*`, ROADMAP,
`references/hopcroftkerr1971/README.md` banner, `paper/sections/hk71.tex`
(checkpoint paragraph + `adriano2026hk`). Guards:
`TestImportContributedSchemes`, `TestSweepSpotsSota.retains_issue7_hk_task9_formula_schemes`.

**Breakdown (contributor's construction — reported, NOT re-derived here):**
methods as tori / eigenline pairs (Lemma 2 = 3 products iff the tori share
exactly one line); tripartite method graph + non-cyclic locally-unimodular
Lemma-1 windows (5 shapes, no bridges); ⟨2,24,30⟩ via a virtual-row bridge
`ā_i+ā_b` = a 3-product `(3,3,bridge)` completion over the **12-product**
reusable set (never with 6 or 9 per his exhaustive F₂/F₃/F₅ — consistent with
our 9-product theorem). Also claims a rational pencil-of-tori construction at
the formula for ALL `2 ≤ p ≤ n ≤ 32` (496/496) — unverified.

**Status / follow-ups (open):**
1. Ask the contributor for the generator; port into `HopcroftKerr2bcAsymmetric`
   (integer tripartite tiling + virtual-vertex bridge; optionally the rational
   pencil) so the family is emitted + certified by us beyond n ≤ 32.
2. Re-run the closure sweep (`SchemeSweep --field=Q`) over shapes consuming
   these six as ingredients — derived stubs `2x16x24-r591`, `2x18x27-r746`,
   `2x20x30-r919`, `2x24x30-r1100` and their consumers are now improvable.
3. Regenerate `references/fmm-cross-check.md` / `docs/comparison/*` so the six
   UPSTREAM-UNVERIFIED rows become ties.

## 2026-09-30 — Issue #8 (Marcos Adriano): 22 FMM-Lille recipe ranks — RE-DERIVED by our engine, 13 BEATEN (−14…−46), ⟨2,4,4⟩=26 registered as a root base

**Claim (issue [#8](https://github.com/solven-eu/matmulcatalog/issues/8),
2026-09-24, `lille-recipes-22-schemes.zip`, 321 MB unzipped):** explicit
schemes at 22 FMM-Lille table ranks with no public witness — the table's own
recipes executed (outer ⟨2,4,4⟩:26 HK for 14 shapes, Strassen for 8, unequal
blocks, each product at the smallest size its sides need). 170 mults below our
catalog in total.

**Verified:** all 22 explicit files pass the `ImportContributedSchemes` gate
(exact BigInteger symbolic + spot-check; dry-run). NOT imported (dim > 16
compositions of pieces we hold → lineage stubs, not 321 MB of matrices).

**Re-derived (`docs.explore.ProbeIssue8Recipes` → `SchemeSweep --mode=materialize`):**
22/22 stubs written and re-verified (16 exact symbolic, 6 spot-check above the
exact cap). Strictly below the recipe — and below FMM's index — on 13 shapes:
⟨10,19,31⟩ 3492 (FMM 3532), ⟨10,22,25⟩ 3288 (3308), ⟨10,22,29⟩ 3772 (3795),
⟨10,23,23⟩ 3146 (3183), ⟨10,23,26⟩ 3534 (3571), ⟨10,23,27⟩ 3648 (3688),
⟨10,23,30⟩ 4036 (4076), ⟨10,23,31⟩ 4150 (4193), ⟨10,25,26⟩ 3850 (3864),
⟨10,26,26⟩ 4014 (4028), ⟨10,26,27⟩ 4144 (4172), ⟨10,27,27⟩ 4276 (4322); ties on
⟨6,14,25⟩ 1322, ⟨10,26,29⟩ 4482 and the 8 Strassen-outer ⟨13/15,·,·⟩ (which only
needed Perminov's ⟨7,12,16⟩=876 / ⟨7,15,16⟩=1081 pieces + re-materialisation).
552 mults below the previous catalog in total. Tier: **bound** (B&B node-capped).

**Mechanism:** the outer ⟨2,4,4⟩:26's product SUPPORTS decide the tiling; the
Perminov-ZT rep (`2x4x4-r26-perminov_ZT-a4ed740`) tiles the ⟨10,·,·⟩ family far
better than FMM's/our hk71 rep, the AlphaTensor-Z rep wins ⟨6,14,25⟩ / ⟨10,26,29⟩.
Neither was a `rootPool()` base (`--base=2x4x4` pins ONE file via findWithSource
— the wrong one). **Fix:** both reps registered in `BlockSplitSearch.rootPool()`
(kept distinct by `poolContentKey`). Guards: `TestRootPoolContents.poolHasTwoContentDistinct244Roots`,
`TestSweepSpotsSota.retains_issue8_lille_recipe_ranks` + `compute_pipeline_reaches_6x14x25_1322_via_244_root`.

**Repro:**
```
# probe (read-only)
mvn -q -ntp exec:java -Dexec.mainClass=eu.solven.matmul.docs.explore.ProbeIssue8Recipes -Dexec.args="--field=Q"
# materialise
… SchemeSweep --mode=materialize --field=Q --config=rectangular --baseFilter=2,4,4 --strategies=recomb --maxNodes=60000000 --shape=6x14x25,10x19x31,…
… SchemeSweep --mode=materialize --field=Q --config=simple --baseFilter=2,2,2 --strategies=recomb --shape=13x23x31,…,15x31x32
```
Record: `references/contributions/issue8-adriano-2026-lille-recipes.md`; REFERENCES.md [89].

**Open:** (1) re-run the 17–32 closure with the two ⟨2,4,4⟩ reps now in the
default pool — every existing ⟨2,4,4⟩-outer stub was optimised against hk71's
support only; (2) ⟨6,14,25⟩ FMM index 1320 (index-only) vs ours 1322; (3) the
contributor's other 14 recipes (piece sums above table rank / non-smallest-size
allocations / DIS09-style Kronecker-with-correction, e.g. ⟨16,20,28⟩=4944).

---

## 2026-09-30 / 10-01 — Full resync with FMM-Lille and Perminov: 529 → 0 backed FMM gaps, 621 → 0 in Perminov's 17–32 band; why CI had synced none of it (PR #11)

**Ask:** "do a full resync with Perminov and FMM, so make sure we do tie or
improve everywhere", then "analyse why these were not synced automatically by
the CI regular jobs". Root-cause document:
[`research/CI_SYNC_GAP_ANALYSIS_2026-09-30.md`](CI_SYNC_GAP_ANALYSIS_2026-09-30.md)
(14 fixes shipped, follow-ups listed). Field `Q` throughout, NC.

**Headline numbers** (`FmmCrossCheck`, `CompareReferenceCatalogs`, and
`scratchpad/perm-compare.sh` = `ProbeFindRank` over the 971 formats of
`references/perminov-serendipitous-17-32.json`):

| | before | after |
| --- | ---: | ---: |
| FMM-Lille WORSE rows (index) | 529, Σ 114 815 | 11 index-side rows, **0 backed by a valid artifact** |
| FMM-Lille BETTER | 1 275 | 1 818 |
| Perminov 17–32 band WORSE | 621, Σ 11 465 | **0** |
| Perminov 17–32 band tie / better | 350 | 789 / 182 |

**What closed the FMM side** (in order of effect): the KGP LITA cubes
13³–32³ (509 of the 529 rows were `Proj` descendants of the 20 cube heads);
the projection scatter over the WORSE list (`ProjectFmmGaps --passes=2`,
repaired to pin native `shape@hash` parents and skip divergent candidates);
`SchemeSweep --mode=materialize --field=Q --config=simple --strategies=concat,kron,recomb --shape-file=target/fmm-worse.txt`;
the Witteveen 2026 imports (⟨11,13,15⟩, ⟨11,14,14⟩); the two FMM artifacts
⟨7,11,30⟩=1493 and ⟨13,19,29⟩=4248 (`ImportFmmTensorArtifacts`).

**The 11 FMM rows that remain, audited against FMM's own artifact**
(`references/fmm-artifact-audit.md`, 2026-09-30 section): 8 are *index-only*
— the artifact and the page title state a rank ≥ ours (⟨7,7,17⟩ 573 = ours,
⟨11,13,13⟩ 1205 = ours, ⟨6,14,25⟩ artifact 1346 vs ours 1322, …), i.e. the
digest index runs one or two ahead of anything FMM publishes; ⟨8,27,30⟩'s
current artifact (3736 triads) **does not compute matmul** (95/240 output
cells wrong; the July audit had decoded a valid 3744 one) — index 3744 is
unbacked; ⟨16,20,28⟩ / ⟨16,20,29⟩ are recipe-only placeholders whose page
recipe (4944 / 5264) IS a real gap of +30 / +16 — span-compressed buds, see the
2026-07-08 entry; the combined buds below do not reach it.

**What closed the Perminov band.** Three engine/importer defects, each
silent:
1. the importer kept at most ONE serendipitous base per `(shape, rank)` (37 of
   281 held) → keyed by upstream path, 244 imported (`bud-bases/`);
2. degenerate products `base ⊗ˢ ⟨1,b,c⟩` were priced but unbuildable (no file
   for a unit-axis shape) → naive fallback; ⟨13,20,21⟩ = 3165 as the guard;
3. **combined buds** (Perminov §2.6.4): 41 of the last 45 recipes carry a
   `⟨1,2,2⟩`-type grid of four terms fusing into one doubly-enlarged inner.
   `SerendipitousBudProduct.GridBud` + a structural decomposition family
   (`candidateDecompositions`: grid strategies `NONE/ALL/CLOSED/KEEP_U,V,W/CORE/UW/UV/VW`
   × six type orderings × {class-at-a-time, fewest-options-first}) — math and
   tier (bound) in `references/SERENDIPITOUS_PARTIAL_PRODUCT.md` §6. The
   remaining two recipes needed the exact verifier to read denominators above
   1024 (`3866/3705`).
   Canonical instance: ⟨9,9,18⟩ = 15·⟨6,3,3⟩ + 2·⟨12,3,3⟩ + ⟨6,6,6⟩:153 = **913**
   (single-type buds: 920). Repro:
   `MaterialiseSerendipitousWins --shapes=9x9x18`;
   `ProbeSerendipStructure bud-bases/section3/3x3x3-r23-perminov_serbase_ZT-86f228f.json 3 3 6`.

**Beyond Perminov** (bound tier, our family's choice differs from his):
⟨12,16,20⟩ 2242 vs his 2244, ⟨16,20,20⟩ 3619 vs 3624 — serendipitous stubs,
lineage `Serendipitous(⟨3,4,5⟩:47 ⊗ ⟨4,4,4⟩)` / `(⟨4,5,5⟩:76 ⊗ ⟨4,4,4⟩)`.
Eighteen formats went from tie-or-worse to BELOW his published serendipitous rank
in the same passes (all bound-tier serendipitous stubs; each `WIN, persisted` line
in `scratchpad/cycle{3,4}-ser.log`): ⟨6,14,24⟩ 1240→1232, ⟨8,10,26⟩ 1328→1326,
⟨8,22,32⟩ 3328→3318, ⟨8,24,28⟩ 3141→3140, ⟨8,32,32⟩ 4608→4605, ⟨12,16,20⟩
2250→2242, ⟨12,20,22⟩ 3061→3055, ⟨12,22,32⟩ 4756→4753, ⟨14,15,32⟩ 3947→3920,
⟨14,20,26⟩ 4246→4230, ⟨14,24,32⟩ 6048→6032, ⟨14,25,26⟩ 5243→5221, ⟨16,20,20⟩
3630→3619, ⟨16,22,28⟩ 5500→5498, ⟨16,26,32⟩ 7296→7284, ⟨20,24,28⟩ 7191→7173,
⟨20,27,28⟩ 8192→8190, ⟨20,28,28⟩ 8434→8422. And ⟨6,14,25⟩ = 1316 by concat of
the new ⟨6,14,24⟩ — below FMM's index (1320).

**Not done / open:** span-compressed buds (⟨16,20,28⟩ family); a cost-aware
bud-partition optimiser (needs the decomposition recorded in the lineage
node); three-axis buds; KGP archive licence; the two divergent sweep
candidates ⟨23,28,28⟩ (9679 priced, 10179 built) and ⟨23,29,29⟩ (10470 vs
10720) were never diagnosed.

### Addendum 2026-10-11 — resync before merge (PR #11)

Ten days of upstream movement, all absorbed in one pass (`ImportWitteveenSchemes`,
`ImportPerminovSchemes`, `ImportContributedSchemes --meta=…cloudroom-math-2026.meta.json`,
`ImportKhoruzhiiLita`, `ProjectFmmGaps --passes=2`, then the generators):

- **Witteveen release 1.3** (2026-09-30 13:41Z): ten formats now the best known over
  every ring — ⟨7,7,9⟩=314, ⟨6,11,13⟩=572, ⟨8,10,13⟩=684, ⟨8,10,14⟩=724,
  ⟨7,11,15⟩=769, ⟨9,11,13⟩=833, ⟨10,13,14⟩=1150, ⟨11,13,15⟩=1362, ⟨11,14,14⟩=1367,
  ⟨13,13,15⟩=1591. Pulled by the scheduled importer exactly as designed.
- **Cloudroom Math 2026** (REFERENCES [91], release 2026-10-08, Apache-2.0, 27
  explicit schemes found by Claude Opus 5.5 agents): 7 below this catalog —
  ⟨4,6,15⟩=261 ("hidden grids": combined buds after an exact re-basing of the free
  factors — the next step past `GridBud`), ⟨9,11,11⟩=710 (mod-3 flip walk + core
  Hensel lift), ⟨4,9,22⟩=548, ⟨6,9,22⟩=737, ⟨4,12,30⟩=954, ⟨4,9,30⟩=742,
  ⟨8,9,22⟩=994 — and 20 exact ties with what the combined-bud passes had reached
  here on 2026-10-01/02 (⟨6,14,20⟩=1073, ⟨6,14,24⟩=1232, ⟨8,13,28⟩=1796, …). Their
  CONTENTS.md cites this catalog ("Lacelle") among the previous-best sources.
  Perminov started mirroring it on 2026-10-09; the importer's unmapped-subtree
  warning fired on the first run and the subtree is now mapped.
- **KGP LITA, 2026-10-07** (Serafin, "Improve even LITA construction"): every even
  cube one lower, 14³=1593 … 32³=14196, which had put 200 formats (the cubes and
  their `Proj` families) below FMM's index again. Imported as new stubs on the
  rank-qualified atom `TA_lita_npz(n=N,r=R)`; both archive generations are kept.
- Perminov ≤ 16: one new ZT record, ⟨8,10,12⟩=628.

---

## 2026-10-12 — Issue #12 (Cloudroom Math Campaign): 27 explicit schemes below the catalog — all loaded (PR #11), `discovery: true` after audit

**Source:** GitHub issue #12 (2026-10-09, @matyasstoch) for the dataset
`matyasstoch/cloudroom-math` (release 2026-10-08, Apache-2.0; REFERENCES [91]) —
27 schemes found by Claude Opus 5.5 agents orchestrated in Cloudroom, each with a
manuscript and a baselines table over every source. Record:
`references/contributions/issue12-cloudroom-math-2026.md`.

**Status.** The 27 files had already been pulled from the origin repo on
2026-10-11 during the resync of PR #11 (the contributed-scheme gate: all 27 exact,
7 below our catalog at import — ⟨4,6,15⟩=261, ⟨9,11,11⟩=710, ⟨4,9,22⟩=548,
⟨6,9,22⟩=737, ⟨4,12,30⟩=954, ⟨4,9,30⟩=742, ⟨8,9,22⟩=994 — and 20 exact ties with
our combined-bud stubs of 2026-10-01/02). This entry closes the audit: against
the issue's table (this catalog at its 2026-10-05 data commit, FMM's live page)
and the dataset's `verification/baselines.md` (Perminov too), every one of the 27
was below every published rank on its release date → `discovery: true` for all
27, stamped by the new `RestampContributedProvenance` (content-selected by
`source`, remove-then-add through the canonical writer; guard
`TestRestampContributedProvenance`). The 20 ties are two independent searches —
theirs is the earlier publication, ours stays as independent lineage.

**Mechanism worth copying:** "hidden grids" — a combined bud that appears only
after an exact change of basis inside a bud class (their ⟨4,6,15⟩: two hidden
2×3 grids in Perminov's ⟨2,3,15⟩:75, blocks at `R(⟨2,4,3⟩)=20` instead of 24).
Our `GridBud` needs the grid visible in the given basis. Engine follow-up.

**Not done:** a scheduled pull from `matyasstoch/cloudroom-math` (like
`ImportWitteveenSchemes`); Witteveen's release-1.3 files could get the same
`RestampContributedProvenance` audit (their README's "previous best" column
supports `true` for all ten).

---

## 2026-10-13 — Resync over every source: nothing new upstream; the pass is now one sequence

Ran the full pass (`research/RESYNC_PLAYBOOK.md`) from `master` after PR #11/#13:
digests refreshed, `ImportPerminovSchemes` 0 imported, `ImportUpstreamSchemeRepos`
0 (Witteveen 31 files, Cloudroom 27 — all held), `ImportKhoruzhiiLita --download`
0 (20 archives upstream, all vendored), `FmmCrossCheck` WORSE 0 / UNVERIFIED 13 /
BETTER 1841, `CompareReferenceCatalogs` tie 4353 / better 1074 / worse 13 (the
audited rows), Perminov 17–32 band worse 0, `ScanUpstreamSources` strict gaps 0
on Sedoglavic / FMM / Perminov.

Two silent faults surfaced and were fixed on the way:
- Sedoglavic's digest changed layout on 2026-10-09 (`{"entries": [{format, rank}]}`);
  the scan's map-only parser read it as 0 entries and reported 0 gaps / 0 better /
  0 missing. Both layouts are read now, and 0 entries warns.
- The scan counted the 13 audited (index-only / invalid / placeholder) FMM rows
  as strict gaps, which would have opened an `upstream-gap` issue every week;
  it now shares `FmmArtifactAudit` with the cross-check.

---

## 2026-10-13 — The 13 worst cases read from FMM's pages: 2 are ingredient drift, 8 are page = ours, 3 are representative-only recipes — one of them walked: ⟨16,20,28⟩ 4967 → 4960 (+4 more records from the same base)

**Question:** of the 13 rows still above FMM's index after the resync, which are
real, which are closable, which are upstream claims?

**Method:** (1) re-run the engines on the 13 shapes with today's ingredients —
`SchemeSweep --strategies=concat,kron,recomb` and `MaterialiseSerendipitousWins`:
0 wins; (2) re-fetch every FMM page and read what it constructs *today*; (3) for
the three serendipitous recipes, price every representative we hold
(`ProbeSerendipStructure`), FMM's own base artifacts (`4x5x7`, `5x5x12`, `4x9x10`
`_tensor.mpl.bz2` → `MapleTensorParser`) and then flip-walk the base
(`ProbeSerendipWalkGen`, structural-family objective + σ-potential tie-break).

**Findings** (full table in `references/fmm-artifact-audit.md`, re-audit 2026-10-13):

| row | verdict |
|---|---|
| ⟨16,20,28⟩ 4936 / ⟨16,20,29⟩ 5256 | **ingredient drift**: the index is the page's recipe re-priced with ⟨4,4,8⟩ = 95 (page text says 96). The recipe `(⟨4,5,7⟩:104 − 17) ⊗ 48 + 8·⟨4,4,8⟩` puts 17 base products into 16 slots — does not balance under bud semantics (would mean ⟨4,5,7⟩ ≤ 103); artifact is a placeholder. **Walked**: ⟨16,20,28⟩ = 4960. |
| ⟨20,24,25⟩ 6466 | balanced recipe (one V-quad + two W-triples + sixteen W-pairs on ⟨5,12,5⟩:204); every public representative has eighteen pairs → 6474. Walk (three seeds × 8 rng, 200k steps) never left the plateau. **Representative-only.** |
| ⟨8,27,30⟩ 3744 | balanced recipe (six B-side pairs on ⟨4,9,10⟩:250, σ = 1 each); FMM's own base artifact and Perminov's file have six *A-side* pairs (σ = 0) → 3750; the ⟨8,27,30⟩ artifact (3736) is invalid. Walk found no B-side pair. **Representative-only.** |
| ⟨22,30,30⟩ 10534, ⟨21,28,32⟩ 10134 | the pages build 10705 / 10477; ours 10555 / 10143 beat both (⟨22,30,30⟩ is the *same* 7-block recombination with FMM's own ⟨10,15,15⟩ = 1385). Index below anything published — **upstream claim**. |
| ⟨7,7,17⟩ ⟨7,9,19⟩ ⟨7,9,25⟩ ⟨9,19,25⟩ ⟨11,11,17⟩ ⟨11,13,13⟩ (+1/+2), ⟨7,8,17⟩ (+1) | page = ours (⟨7,8,17⟩: page 637 > ours 636); no ingredient drift (⟨7,7,17⟩'s seven leaves are all at index value). **Upstream claims.** |

**The closure that worked — representative search.** The ⟨4,5,7⟩:104 walk
(seed: Z-best catalog rep, 8 rng × 200k steps, ~15 min) reached a representative
with 8 U-pairs, 2 U-triples, 4 V-pairs, 6 W-pairs and **two ⟨2,1,2⟩ grids** —
every one of our eleven held reps tops out at one grid (4967). Persisted as
`bud-bases/section7/4x5x7-r104-flipwalk_serendip-4c05684.json` (reaction base,
`discovery:false`). Priced against every inner ≤ 32 it gives five records, all
built exact and persisted as pinned stubs:

| shape | was | now | FMM index | inner |
|---|---:|---:|---:|---|
| ⟨16,20,28⟩ | 4967 | **4960** | 4936 | ⟨4,4,4⟩ (80·48 + 6·95 + 2·95 + 2·180) |
| ⟨8,15,21⟩ | 1552 | **1548** | 1558 | ⟨2,3,3⟩ |
| ⟨8,25,28⟩ | 3306 | **3302** | 3319 | ⟨2,5,4⟩ |
| ⟨12,21,30⟩ | 4153 | **4146** | 4160 | ⟨3,6,3⟩ |
| ⟨16,21,30⟩ | 5576 | **5572** | 5592 | ⟨4,6,3⟩ |

Tier: bound (anytime walk; the family pricing is exact for the decomposition
chosen). Guard: `TestSweepSpotsSota.retains_flipwalked_4x5x7_reaction_base_records`
(records + the family must keep pricing the base ≤ 4960 against ⟨4,4,4⟩).

**Why the engines could not do this before:** every serendipitous engine takes the
base *as held* and optimises the partition; the rank-204 / 250 / 104 schemes we
hold are the ones Perminov/FMM published, and FMM's recipes were computed on
representatives that were never published (placeholder artifacts). The walk moves
through the flip graph at fixed rank, which is the only operator that changes
class structure.

**Open / next:**
- A catalog-wide walk campaign: every bud base × every inner that lands on a
  catalog shape (24 cores; ~15 min per ⟨4,5,7⟩-sized base, ~50 min for
  ⟨5,5,12⟩). The one base walked here moved five shapes — the expected yield is
  large, and the ⟨5,5,12⟩ / ⟨4,9,10⟩ plateaus want longer walks or seeds from
  other reps (two more ⟨5,5,12⟩ seeds + four ⟨4,5,7⟩ seeds were still running
  when this was written; results, if any, are materialised by the same two
  commands).
- Report upstream (user's call): the index/page disagreements that are not
  ingredient drift (⟨22,30,30⟩ −21, ⟨21,28,32⟩ −343, the seven ±1/±2 rows), the
  invalid ⟨8,27,30⟩ artifact, and the ⟨16,20,28⟩ recipe arithmetic (17 → 16).

---

## 2026-10-14 — "Are there false schemes?" Full exact pass: every explicit scheme computes matmul; 2 of 8 358 stubs recorded a rank BELOW their replay (false claims) — repaired, and the daily job now checks rank honesty

**Question (user):** if false schemes exist, fix them and find how they got in.

**What was checked, catalog-wide, on 2026-10-14 (branch `worst-cases-2026-10-13`):**

| population | check | result |
|---|---|---|
| 4 739 explicit scheme files (matrices on disk) | exact full-tensor residual (`Verifier.exactDiscrepancyNonCubic`, not the spot-check) over char-0; exact modular identity for every F₂/F₃ claim; recorded `n`/`m` vs the matrices | **0 failures** (final, 2026-10-18: 13 097 files in 89 min; 14 schemes with r > 2 500 spot-checked only — the dense modular check is O(r·n²m²p²) there; CI covers them through the char-0 identity, which reduces mod p) |
| 8 358 lineage-only stubs | replay the lineage today (`LineageReplayer.replayFromFile`), spot-check the replayed product, compare replayed shape/rank with the recorded `n`/`m` | **0 replay failures, 0 non-matmul products, 2 over-claims, 510 loose** |
| lineage refs (`AuditLineageRefs`) | pinned refs that no longer resolve | 4 dangling pins in 3 explicit files (⟨8,8,8⟩ 329, ⟨10,10,10⟩ 651, ⟨16,16,16⟩ 2209 — matrices on disk, so provenance display only); the tool's "UNRESOLVABLE 17 859" is its own stale resolver (it flags bare `9x11x15` and `naive-1x1x1`, both of which the replayer resolves — every stub replayed) |

(A first driver reported 555 explicit "failures": its F₂/F₃ check was the integer-only
`residualNonCubicF2/F3`, which rejects every rational scheme that legitimately
carries an F₂/F₃ tag; with `isExactNonCubicFp` the count is 0. Recorded here so the
next audit does not repeat it.)

**The two false claims** — both `Project` stubs, both pinned to their parent by hash:

| stub | recorded | replays | parent | why it drifted |
|---|---:|---:|---|---|
| `derived/section17/13x13x17-r1876` | 1876 | 1879 | `13x14x17@435178c` = `R[2x3x3…; 5,4,4 \| 7,7 \| 6,6,5]` with **legacy filename-stem refs** (`4x5x7-r104-perminov_ZT-4a1b410`, `5x6x7-r150-kauers_2026-…`, `ext[…]`) | the stems resolve through the replayer's shape fallback to the catalog-best of the day; the parent still replays at 1923 but with different matrices, so the projection dead-code-eliminates 44 products instead of 47 |
| `derived/section30/20x26x30-r8590` | 8590 | 8594 | `20x27x30@440674e` = `5x5x9@0972b0d ⊗ˢ ⟨4,3,6⟩` | a `SerendipitousProduct` re-derives its decomposition against today's inner ranks; the parent's product structure moved, so the projection removes 4 fewer products |

Neither was the catalog-best for its shape (⟨13,13,17⟩ = 1805, ⟨20,26,30⟩ = 8529), so no
comparison, bound or report was wrong — but both files stated a rank their own
lineage cannot reproduce.

**How they lurked in.** A stub's `m` is a snapshot of a replay. The materialiser fails
loud only *at write time* (`assertRebuildNotWorse`); afterwards the lineage can move —
bare / legacy refs follow the catalog-best, serendipitous nodes re-derive, and a pinned
ref to another **stub** pins that stub's lineage, not its matrices — and nothing re-read
the recorded rank: the daily `VerifyAllSchemes` certifies that a stub's lineage *is a
valid matmul scheme* (compositional: exact leaves + trusted operators) and never
compares the replayed rank with the recorded one. `AuditStubReplayRanks` existed
(READ-ONLY, from the 2026-06-15 ⟨4,16,20⟩ 822→832 finding) but was never wired to CI.
The 510 "loose" stubs are the same mechanism in the harmless direction (the lineage now
replays *below* the record).

**Fix.**
- `VerifySchemes --check=rank` (new; also in `all`): for a stub, replay and require
  replayed shape == recorded and replayed r ≤ recorded m; for explicit files, `m` must
  equal the stored product count. The driver's file loop is now parallel (the check
  replays every stub). Wired into `verify-catalog.yml` on the daily schedule /
  manual dispatch (not per-PR: ~minutes on 24 cores, longer on the runner).
- `docs.migrate.RestampStubRanks` (new; dry-run, `--execute`, `--direction=over|all`):
  rewrites a drifted stub at its replayed rank — same lineage and `fields[]`,
  provenance keys carried, computed metrics (additions, buds, zt, …) dropped for the
  enrichment stampers to recompute, file renamed to the new rank/hash, old file
  deleted. Run with `--direction=over`: the two stubs are now
  `13x13x17-r1879-derived-ec1513b` and `20x26x30-r8594-derived-c4545a0`.
- Guards: `TestVerifySchemes.rank_check_flags_a_stub_recorded_below_its_replay`
  (honest / loose / over-claiming stub on a real `Project` of the pinned ⟨2,2,2⟩),
  `TestRestampStubRanks` (rewrite keeps lineage + provenance, is honest afterwards).

**Not done (follow-ups):** tighten the 510 loose stubs (`RestampStubRanks
--direction=all --execute`: churn of 510 files + renames; harmless as is); re-pin the
4 dangling refs in the 3 explicit files; fix `AuditLineageRefs`' resolver (it
predates the content-driven lookup).

**Upstream (not ours to fix, reported in the 2026-10-13 audit):** FMM's ⟨8,27,30⟩
artifact (3 736 triads) does not compute matmul and was rejected by our import gate;
FMM's ⟨16,20,28⟩ recipe text puts 17 base products into 16 slots.

---

## 2026-10-18 — Leftovers of the false-schemes audit: 510 loose stubs tightened (114 were hiding a record at 104 shapes), the "dangling" pins were F₂ files under a char-0 lookup, the materialiser's unpinned stems were the drift mechanism and now pin, the lineage-ref audit shares the replayer's grammar

**Exact pass, final.** The catalog-wide exact pass of the 2026-10-14 entry finished:
13 097 files in 89 min, **0 failures**; 14 schemes with r > 2 500 were spot-checked only
(that entry now carries the final count).

**Loose stubs were hidden records.** The 2026-10-14 pass left 510 stubs recorded ABOVE
what their lineage replays today — honest as upper bounds, stale as records. Replaying
all 8 358 stubs and comparing each replay with the catalog-best at its shape:
**114 of the 510 replay below the best rank the catalog reported for their shape**
(104 distinct shapes, all in sections 21–32; gains 1–21):

| shape | catalog-best before | the loose stub replays | gain |
|---|---:|---:|---:|
| ⟨23,27,32⟩ | 10575 | 10554 | 21 |
| ⟨7,17,32⟩ | 2422 | 2410 | 12 |
| ⟨17,20,32⟩ | 6126 | 6117 | 9 |
| ⟨7,14,32⟩ | 2017 | 2008 | 9 |
| ⟨14,25,32⟩, ⟨16,19,28⟩, ⟨16,20,26⟩, ⟨16,21,31⟩, ⟨16,22,31⟩, ⟨16,25,26⟩, ⟨16,26,29⟩, ⟨19,26,28⟩, ⟨7,16,31⟩ | | | 8 |
| ⟨19,21,23⟩ | 5195 | 5188 | 7 |
| … 99 more | | | 1–6 |

The catalog already owned these bounds and did not state them — the same mechanism as
the two false claims, in the direction nobody looks at (bare / legacy-stem leaves follow
the catalog-best, and every import since 2026-06 moved them). Drift magnitudes: 1–4
for 290 of the 510, up to 615 for the eight whose serendipitous parent re-derived.

Fix: `RestampStubRanks --direction=all --execute`, now in three phases — write the honest
stub next to the stale one; re-point every lineage that pinned the stale stamped hash
(95 files) to the new hash, exact by construction since the stub's lineage is
unchanged; delete the stale files. Every rewrite passes the matmul spot-check before it is
written. Of the 510: 339 were rewritten at their replayed rank and **171 turned out to be pure
duplicates of content the catalog already held** at that rank — a sibling stub, or a
known import the derivation merely re-wraps (`Project(ConcatCols(naive, X)) = X`: the
derived ⟨28,28,28⟩ was LITA 9846 itself). The first run overwrote such twins (lineage
swapped, computed metrics dropped) and, by re-wrapping a known cube as a derived twin
that pinned back into its own projection, created a replay cycle that the rank check
caught (18 "false claims" that were the fallback replaying the worse materialised scheme);
the catalog was reset and the run redone with the tool as it is now: a loose stub whose
content already exists is removed, its twin untouched
(`TestRestampStubRanks.a_loose_duplicate_of_an_existing_honest_stub_is_removed_not_overwritten`).
The catalog has 8 187 stubs afterwards (8 358 − 171 duplicates). After the run: `RestampStubRanks` dry-run **0 drifted**, `VerifySchemes
--check=rank` **0 failures** (12 926 files).

**The "4 dangling pins" were never dangling.** `AuditLineageRefs` and
`RepinDanglingLineageRefs` judged every file under a single C lookup, whose fallback
chain (C ⊃ R ⊃ Q ⊃ Z) cannot see F₂ files. The pins — `4x4x4@258e5b7` (AlphaTensor F₂
47), `2x2x2@89207d8` (AlphaTensor F₂ 7), `5x5x5@9728dd0` (AlphaEvolve 93) — all
resolve; the two F₂ Kron products that cite them, ⟨8,8,8⟩=329 and ⟨16,16,16⟩=2209, are
valid and untouched. Both tools now resolve under the file's own `fields[]` (C for any
char-0 tag, F₂ / F₃ as their own universes); the repin dry-run reports fixpoint at pass 1, no file needs repair (the two F₂ Kron products included).

**The audit's 17 859 "UNRESOLVABLE" refs all replayed.** Three grammar gaps, fixed by
deleting the audit's grammar: `AuditLineageRefs.classify` now calls the new
`LineageReplayer.classifyLeaf`, and `resolveLeaf` dispatches on that same
classification, so audit and replayer cannot disagree. The gaps: (1) 419 distinct
canonical filename stems `NxMxP-r…-note-hash7` (shape first — the audit's legacy pattern
wanted a source prefix first); (2) parametric names with underscores (`TA_lita(n=N)`,
`TA_lita_npz(n=N,r=R)`); (3) pool labels with an orbit suffix
(`Strassen<2,2,2>=7 :: CANONICAL`, in 2 347 files). Re-run after the fix:

| class | refs | meaning |
|---|---:|---|
| PINNED_OK | 19 629 | `shape@hash` → a materialised file |
| PINNED_OK_STUB | 1 760 | `shape@hash` → a stub (its lineage is replayed) |
| PINNED_DANGLING | 0 | — |
| LEGACY_STEM | 17 146 | canonical / legacy stems and `… :: CANONICAL` labels: resolved by shape (the drift class) |
| BARE | 17 | bare `NxMxP`: resolved by shape |
| NAIVE | 7 861 | built in code |
| PARAMETRIC | 124 | `DIS09Lemma4(n=N)`, `TA_lita*(…)` |
| UNRESOLVABLE | 17 | 14 `RosowskiTheorem2(l,n,m)` leaves of explicit *constructed* files (a constructor the replayer has no builder for — provenance only, matrices on disk) and 3 older files whose defect predates this work (e.g. `derived/section20/17x19x20-r3780`, the R-only drift example of CLAUDE.md, carries an `@ref?:L0` placeholder from an older tool) |

Sampled compositional verification: 160 / 160 OK. Before the fix the same audit reported UNRESOLVABLE 17 859 and PINNED_DANGLING 4.

**Where the stems come from — fixed at the source.** `Lineage.atomFromFilename` is what
the materialiser emits as the leaf for a disk hit without its own lineage. For a
canonical name it produced the whole stem, which the replayer resolves by SHAPE (the
catalog-best of the day). It now emits the pinned ref `shape@hash7` — the name's hash7 is
the content-hash prefix by construction (`SchemeIO.canonicalName`) — so a new stub replays
exactly what it was built from and its recorded rank cannot drift; improvements are found
by re-running the sweep, not by silent re-targeting. Existing lineages are untouched
(their stems still resolve by shape, now at honest ranks).

**A parser bug the rewrite exposed.** `SchemeIO.readLineage` parsed a Recombination's
`leaves` before its `base`, while `Lineage.toJson` renders the base first and writes a
shared subtree once with `{"op":"","id":"L0"}` back-references; a leaf's
back-reference to the shared base therefore came out as a literal `Atom("?:L0")`,
and the rewrite persisted that in 39 files (the catalog already had one such file from
an older tool). The parser now collects the definitions first and resolves a
back-reference on demand, whatever the field order (`TestLineageJsonSharedNodes`: the
nested base is the same instance as the outer base, and write → read → write is stable);
the 39 files were rebuilt from their original JSON and replay to the same rank and hash.

**Operational.** Phase 1 (the replays) now runs in parallel into a staging directory
outside the catalog — 3 min instead of an hour — and the phases are ordered so that a
kill between them leaves the tree consistent (a `nohup` JVM started from the Bash tool
died with a session restart at 403/510; the detached rerun resolved the half-written
state by recognising the already-placed files as twins).

**Retired:** `AuditStubReplayRanks` (sampled, swallowed replay failures; a strict subset
of `VerifySchemes --check=rank` + `RestampStubRanks`).

**Guards:** `TestLineageAtomFromFilename` (canonical name → pin, and the pin replays that
exact file), `TestAuditLineageRefs` (audit verdict ⇔ replayer behaviour for every ref
kind; an F₂ pin dangling under Q is fine under F₂),
`TestRestampStubRanks.pins_to_a_restamped_stubs_old_hash_are_rewritten`. Playbook step 4
now ends with `RestampStubRanks --direction=all --execute` (bare / stem-leaf stubs replay
lower after every import).

**Reports after regeneration:** `CompareReferenceCatalogs` tie 4320 / better 1107 / worse 13 (was 4349 / 1078 / 13 — **29 formats moved from tie to better-than-both**), `FmmCrossCheck` WORSE 0, UPSTREAM-UNVERIFIED 13 (the audited rows), BETTER 1867 (was 1841).

---

## 2026-10-21 — Base strategy: the pool is now cap + proven-useful list; the ⟨2,4,4⟩ two-rep re-sweep gives 129 records

**Question (user):** the serendipitous walk is unlikely to find more with the current
algorithm; is there a clear strategy for which bases the engines use, given that the
recent results came from bases outside the default set?

**Finding: three engines, three unrelated base rules, none fed by evidence.**

- **Recombination** — `defaultLarge` = 18 hand-curated root entries + every explicit NC
  leaf ≤ dim 5 (cubic ≤ 8). Nine dim-6/7 files introduced by one-off `--base=` runs
  (July 2026) or by older, wider sweeps carry 73 committed lineages (⟨3,4,6⟩ 32, ⟨2,5,6⟩
  17, ⟨3,4,7⟩ 12, ⟨3,5,6⟩ 4, ⟨2,5,7⟩ / ⟨2,6,6⟩ / ⟨2,4,7⟩ 2 each, ⟨5,5,7⟩ / ⟨5,6,7⟩ 1); the
  default pool could never offer them again, their guards are disk-presence only, and
  the playbook's closure step ran `--config=simple` (six cubic bases). The July
  follow-up "a preset admitting a curated dim-6/7 list" was never built.
- **Serendipitous products** — no selection at all: every bud-bearing file at each
  divisor shape. Of the 255 imported bud-bases, 55 are used (203 uses) and 199 have
  never won a product; the wins stand on Perminov's `known/` ZT files (104 files,
  1 121 uses). Importing more serendipitous bases is not the lever; the representative
  is (2026-10-13), and only where a published recipe says so.
- **Representatives** — one-off walks seeded by hand (1 flipwalk base, 3 metaflip
  bases); no record of what was walked. `--base=` pins: six runs in this log, recorded
  nowhere else.
- Issue #8 registered two ⟨2,4,4⟩=26 reps in the root pool; the 360 shapes whose best
  stub stands on a ⟨2,4,4⟩ outer had only ever been optimised against the hk71 rep
  (the planned re-run never happened).

**Built (PR #19):**

1. `search.ProvenOuterBases` scans every lineage under the schemes root (prefix parse,
   9 576 files, ~3 s), collects every recombination node's base — the all-unit
   "identity" recombinations the materialiser uses to spell a leaf are skipped (they
   inflated an earlier count to ~500 "stubs on dim-6/7/8 bases") — and resolves it
   through `LineageReplayer.classifyLeaf`: pins by hash, legacy
   `ext[stem] / <shape>=rank :: ORBIT` labels by the stem's hash7 and by today's
   shape-best, bare refs by the best materialised NC file under the file's fields →
   51 proven base files, 0 unresolved. `BlockSplitSearch.buildPool` admits them above
   the dimension cap (label `proven[…]`, `--baseFilter=proven[`), prefers a proven file
   over a support-equivalent twin walked earlier, and logs the admitted set. C pool:
   4 554 entries, 9 files / 384 entries above the cap.
   Guard `TestProvenOuterBases`: every outer base of every committed lineage is offered
   by the default pool — by hash or by a support-equivalent twin, the pool's own
   identity (AlphaTensor ⟨3,5,5⟩=58 is represented by the derived ⟨5,3,5⟩ twin that also
   carries a pin); no unresolvable outer base; a dim-7 leaf enters only once a lineage
   pins it; `cubicOnly` still drops it.
2. Playbook step 4 runs the rectangular tier and the default pool after `simple`, and
   re-sweeps the stubs standing on a newly registered root base.
3. **The ⟨2,4,4⟩ re-sweep:** `SchemeSweep --mode=materialize --field=Q
   --config=rectangular --baseFilter=2,4,4 --strategies=recomb --maxNodes=60000000
   --threads=12` over the 360 shapes: **129 records, 3 482 multiplications in total,
   20 s wall-clock** (incumbent-bound prune); 125 stand on the Perminov-ZT rep, 4 on
   the AlphaTensor-Z rep. Largest: ⟨7,31,31⟩ 4146 → 4108, ⟨7,29,31⟩ 3899 → 3871,
   ⟨10,23,32⟩ 4290 → 4264, ⟨10,23,29⟩ 3939 → 3916, ⟨10,21,31⟩ 3861 → 3838, ⟨10,23,28⟩
   3785 → 3762, ⟨14,20,23⟩ 3785 → 3762. Tier: bound (B&B node-capped).
   `VerifySchemes --check=rank` over the 129 shapes: 279 files, 0 failures.
4. **First record from the proven list itself:** `TestSweepSpotsSota`'s ⟨5,32,32⟩ row (includeDerived
   pool) now finds **3308** — catalog and FMM 3320 — through the proven ⟨2,4,7⟩=45 AlphaEvolve
   base that the capped pool never offered (`R[2x4x7; …]`, exact-verified, pinned stub). The
   guard was tightened to check the ⟨2,4,4⟩ route on its own sub-pool, since the full-pool
   winner's label no longer identifies it. A catalog-wide closure with the default pool is
   the obvious next campaign (playbook step 4).
   `FmmCrossCheck`: BETTER 1905 (was 1867), UNVERIFIED 13, WORSE 1 (⟨14,14,25⟩ 2962 vs 2960 — arrived with the 2026-10-20 upstream sync on master, not from this work). `CompareReferenceCatalogs`: tie 4272 / better 1154 / worse 14 (was 4320 / 1107 / 13; the +1 worse is the same row).

**Not done, next:** the ledger — a generated base registry from the manifest's
`used_as_base` plus a tried-ledger for `--base=` runs and walks (base, inner/target,
budget, outcome), in `research/PENDING_TASKS.md`. Walks only where an upstream recipe
names the representative (⟨20,24,25⟩, ⟨8,27,30⟩). The old `17x19x20-r3780` stub still
carries a `@ref?:L0` placeholder inside an identity recombination; it replays (r = 3780,
spot-check true) and was left alone.

## 2026-11-09 — Issue #23 (44 FMM rows): the closure that no CI job runs, and FMM's `ProjOfAlongMode`

**Claim.** The weekly scan's 44 FMM strict gaps (issue #23) were 61 index moves FMM-Lille made
on 2026-11-04..06, all re-pricings of products we already held; the sync/regenerate/scan
workflows detect gaps and import explicit upstream files but never run the closure (playbook
step 4), so nothing was ever going to close them. Closing them by hand exposed that the FMM
operator behind the wave, `ProjOfAlongMode(⟨parent⟩, mode)`, is NOT the coordinate projection
the closure runs but **Lemma 1 of fmm.univ-lille.fr/projalongmode.html**: from any ⟨n,m,p+1⟩
decomposition of rank r, ⟨n,m,p⟩ at r−m (m-drop: r−n, n-drop: r−p), by substituting the
dropped slice's variables so that m chosen products vanish — from ANY representative. Every
move checks out (1600−9=1591, 1591−17=1574, 1800−21=1779, 1593−14=1579, 2723−17=2706, …).

**Repro.**
```bash
M="mvn -q -ntp exec:java -Dexec.mainClass="
$M eu.solven.matmul.docs.explore.ScanUpstreamSources -Dexec.args="--refresh --out generated/UPSTREAM_SCAN.md --gaps-out generated/upstream-gaps.json --shapes-out generated/upstream-gaps.txt"
$M eu.solven.matmul.docs.explore.ProjectFmmGaps -Dexec.args="--shapes-file=generated/upstream-gaps.txt --passes=2"
$M eu.solven.matmul.docs.SchemeSweep -Dexec.args="--mode=materialize --field=Q --config=simple --strategies=concat,kron,recomb --shape-file=generated/upstream-gaps.txt --threads=12"
$M eu.solven.matmul.docs.SchemeSweep -Dexec.args="--mode=materialize --field=Q --config=rectangular --baseShape=rectangular --strategies=recomb --shape-file=generated/upstream-gaps.txt --threads=12"
$M eu.solven.matmul.docs.SchemeSweep -Dexec.args="--mode=materialize --field=Q --strategies=recomb --shape-file=generated/upstream-gaps.txt --threads=12"
$M eu.solven.matmul.docs.migrate.MaterialiseSubstitutionProjections -Dexec.args="--shapes-file=generated/upstream-gaps.txt --execute"
$M eu.solven.matmul.docs.SchemeSweep -Dexec.args="--mode=materialize --field=Q --config=simple --strategies=concat,kron,recomb --shape-file=generated/upstream-gaps.txt --threads=12"
$M eu.solven.matmul.docs.migrate.MaterialiseVectorProjections -Dexec.args="--shapes-file=generated/upstream-gaps.txt --execute"
$M eu.solven.matmul.docs.migrate.RestampStubRanks -Dexec.args="--direction=all --execute"
```

**Breakdown (field Q, non-commutative; every rank a bound).**

1. *Detection hand-off.* `ScanUpstreamSources --gaps-out/--shapes-out` writes
   `upstream-gaps.json` (every row merged across sources, classified from FMM's recipe cell:
   `closure-candidate:{projection,kron,block-sum,serendipitous}` / `base-candidate` /
   `upstream-unverified` / `missing` / `coefficient-class`) and `upstream-gaps.txt` (leading token
   `NxMxP`, read unchanged by `SchemeSweep --shape-file` and `ProjectFmmGaps --shapes-file`); the
   weekly workflow uploads both and the issue says how to run the closure. Two silent scraper
   drifts fixed on the way: the FMM recipe cell is `data-col="description"` now (every digest
   `description` had been null) and the naive-rank regex read the fast rank (`naive_rank == rank`
   on every row); `TestSyncReferenceCatalogs` guards both.
2. *Playbook step 4 as it stood* (projection scatter, simple / rectangular / default-pool
   recombination, restamp) closed 11 of the 44 and set records on the way — projection:
   ⟨13,21,23⟩ 3764→3720 (FMM 3755), ⟨8,15,23⟩ 1714→1700 (1713); default pool: ⟨9,23,29⟩
   3557→3507 (3551), ⟨15,17,18⟩ 2712→2640 (2705), ⟨12,17,21⟩ 2520→2468 (2508), ⟨9,22,23⟩
   2715→2676 (2706), ⟨9,17,32⟩ 2942→2895 (2933), ⟨12,17,18⟩ 2160→2112 (2148), ⟨11,18,21⟩
   2520→2490 (2499), ⟨6,21,23⟩ 1800→1776 (1779), ⟨21,23,28⟩ 7403→7379 (7382). WORSE 44 → 33.
3. *Why the ⟨9,17,k⟩ family stayed.* Every ⟨3,3,6⟩=40 representative we hold (and FMM's own
   artifact, and the ⟨9,18,18⟩ Kronecker stub, and FMM's own June artifact of it) has
   coordinate AND direction projection margin 0 on every axis, so the scatter pruned the parent
   (correctly) and `VectorProjection` (GL rebase of a common rank-1 direction into a coordinate)
   could not help either — one win only, ⟨12,23,24⟩ 3790→3776 (FMM 3788) via a rebased
   ⟨3,3,6⟩ ⊗ ⟨4,8,4⟩ (`margin-bases/section6/`). Negative result recorded in
   `TestVectorProjection`.
4. *The lemma.* `catalog.SubstitutionProjection` + lineage node `SubstProject(child, axis,
   index)` (replays bit-for-bit) + `docs.migrate.MaterialiseSubstitutionProjections` (every
   one-larger parent on disk, every axis order, greedy best index per step). 12 wins over the
   33, nine strictly below FMM: ⟨9,17,17⟩ 1600→1570 (FMM 1574: p-then-m, 1600−18−12),
   ⟨9,17,18⟩ 1600→1588 (1591), ⟨13,14,14⟩ 1582→1578 (1579), ⟨15,16,16⟩ 2223→2219 (2220),
   ⟨6,18,29⟩ 1880→1859 (1862), ⟨14,14,27⟩ 3175→3171 (3172), ⟨15,17,21⟩ 3160→3136 (3145),
   ⟨15,21,23⟩ 4160→4133 (4139), ⟨16,16,31⟩ 4459→4455 (4456), ⟨17,18,27⟩ 4631→4601 (4622);
   ⟨6,15,23⟩ 1265 and ⟨9,21,23⟩ 2499 tie FMM. The result is rational in general (integer parents
   lose `Z` / `F2`; fields stamped from the coefficients). Then the concat tier over the new
   parents: ⟨17,17,26⟩ 4293 (4297), ⟨22,23,31⟩ 8301 (8331), ⟨21,23,27⟩ 7171 (7174), ⟨13,17,18⟩
   2392 (2395), ⟨11,17,18⟩ 2056 (2059), ⟨9,17,19⟩…⟨9,17,27⟩ all 3 below FMM, ⟨6,19,29⟩ 2033
   (2036), ⟨6,29,30⟩ 3123 (3126), ⟨6,29,32⟩ 3373 (3376), and ⟨9,23,23⟩ 2821, ⟨21,23,30⟩ 7894,
   ⟨21,23,31⟩ 8102, ⟨23,23,32⟩ 8830 at FMM's figures. Guards: `TestSubstitutionProjection`
   (lemma exact on ⟨3,3,6⟩ / Strassen; ⟨9,18,18⟩ → ⟨9,17,17⟩ ≤ 1573), 
   `TestMaterialiseSubstitutionProjections` (⟨13,14,14⟩ ≤ 1579, ⟨9,17,17⟩ ≤ 1574 from the
   catalog's own parents).
5. *Status after the pass.* `FmmCrossCheck`: **WORSE 0** (was 44 on 2026-11-07, 33 after step
   2), UNVERIFIED 13 (the audited rows, unchanged), **BETTER 1934** (was 1895), MISSING 0.
   `CompareReferenceCatalogs`: 5440 formats — tie 4244, better 1183, worse 13 (the audited
   rows). Default-pool pass over the new parents added ⟨6,19,29⟩ 2037→1990 (FMM 2036),
   ⟨6,18,29⟩ 1859→1856, ⟨6,29,32⟩ 3381→3354 (3376); the restamp cascaded eight stubs standing
   on the new parents (⟨25..28,31,32⟩ −4 each, ⟨14,14,27⟩, ⟨16,16,31⟩). `VerifySchemes
   --check=lineage,coefficients,slp`: 13 170 files, 0 failures. Not done: wiring `SubstitutionProjection` into
   `RecursiveMaterialiser.tryProjection` / the scatter (it should replace the coordinate drop
   there — every `Project` stub in the catalog is a candidate for re-pricing by the lemma, a
   catalog-wide campaign); a merge-aware second-order pass; the choice of WHICH m products to
   kill (greedy first-independent today) is a free parameter worth optimising.

## 2026-11-24/25 — Issue #25 (112 scanned gaps) and Perminov's issue #18: five new scheme sources, the closure, and what stays open (326 large schemes listed, not held)

**Claim.** The weekly scan's issue #25 (52 FMM/Sedoglavic rows + 6 Perminov rows on 2026-11-23,
71 FMM rows by 2026-11-24) was two things: nine `base-candidate` rows whose explicit schemes sat
in repositories we did not read — six of them mirrored by Perminov under `known/gsidebottom/` and
`known/arhancanli/`, which the sync job had been *warning* about every three hours since
2026-11-16 (`known/stapleton/` since 2026-11-12) — and 43 rows FMM prices by recipe (block sums, products, projections), most of them over
those very bases. Perminov's issue #18 (Haotian He, 2026-11-24) added a
fourth repository and pointed at Sidebottom's as a fifth; FMM's `Shukla:2026aa` citation was a
sixth. With the five sources wired in and the closure run, **every index source is at zero**:
FMM-Lille WORSE 0, Sedoglavic strict gaps 0 (we are below its index on 2002 formats, 1918 on
2026-11-23), Perminov Q and Z axes 0.
What remains is new and now visible: **326 explicit schemes for formats with a dimension above
16 that Sidebottom (279) and He (47) publish below our ranks and that we list but do not hold.**

**Repro.**
```bash
M="mvn -q -ntp exec:java -Dexec.mainClass="
$M eu.solven.matmul.docs.migrate.ImportUpstreamSchemeRepos            # all eight registry repos; writes references/catalogs/upstream-repo-ranks.json
$M eu.solven.matmul.docs.explore.ScanUpstreamSources -Dexec.args="--refresh --out generated/UPSTREAM_SCAN.md --gaps-out generated/upstream-gaps.json --shapes-out generated/upstream-gaps.txt"
G=generated/upstream-gaps.txt
$M eu.solven.matmul.docs.SchemeSweep -Dexec.args="--mode=materialize --field=Q --config=simple --strategies=concat,kron,recomb --shape-file=$G --threads=12"
$M eu.solven.matmul.docs.migrate.MaterialiseSubstitutionProjections -Dexec.args="--shapes-file=$G --execute"
$M eu.solven.matmul.docs.SchemeSweep -Dexec.args="--mode=materialize --field=Q --config=simple --strategies=concat,kron,recomb --shape-file=$G --threads=12"
$M eu.solven.matmul.docs.SchemeSweep -Dexec.args="--mode=materialize --field=Q --config=rectangular --baseShape=rectangular --strategies=recomb --shape-file=$G --threads=11"
$M eu.solven.matmul.docs.migrate.RestampStubRanks -Dexec.args="--direction=all --execute"
for m in he-2026-oblique shukla-2026 canli-2026; do
  $M eu.solven.matmul.docs.migrate.RestampContributedProvenance -Dexec.args="--meta=references/contributions/$m.meta.json --execute"; done
```

**Breakdown (field Q, non-commutative; every rank an upper bound — none is a claim of minimality).**

1. *Sources* (REFERENCES [93]–[97], `UpstreamSchemeRepos`). 116 schemes imported through the
   exact gate, 27 of them below the catalog's rank at import:
   - **He 2026** (`heht24-cyber/fmm-oblique-records`, MIT; Perminov issue #18): 10 —
     ⟨9,11,11⟩ 702, ⟨9,11,15⟩ 949, ⟨11,11,16⟩ 1224, ⟨12,13,13⟩ 1270, ⟨13,14,15⟩ 1644,
     ⟨14,14,15⟩ 1709 (ours was 1789), ⟨14,15,15⟩ 1836, ⟨14,16,16⟩ 2110, ⟨15,15,16⟩ 2105,
     ⟨15,16,16⟩ 2173 (2219). `discovery: true` (dataset table + FMM's citation + our rank at import).
   - **Sidebottom 2026** (`gsidebottom/mat_mul`, Apache-2.0): 22 with max dimension ≤ 16 —
     records ⟨4,11,13⟩ 397, ⟨4,11,14⟩ 426 (integer), ⟨4,11,16⟩ 477, ⟨4,13,14⟩ 498, ⟨8,11,13⟩ 749,
     ⟨9,11,16⟩ 987, ⟨11,13,16⟩ 1444, ⟨13,13,14⟩ 1477, ⟨13,13,15⟩ 1577, ⟨13,14,14⟩ 1538,
     ⟨13,15,15⟩ 1762, plus eleven ranks He or Sidebottom himself has since lowered (kept for the
     chronology). `discovery` stays TBD (per-file verdicts needed). His PLinOpt programs
     (operation-count records) are **not** imported — no PLinOpt reader here.
   - **Shukla 2026** (`chandanshukla1989/fmm_decompositions`, FMM's `Shukla:2026aa`): 2 integer
     schemes, ⟨14,18,19⟩ 2829 (2890) and ⟨10,19,24⟩ 2723 (2754) — built from Perminov
     components *taken from this catalog*, by merging outer terms that share a `w`-vector.
     `discovery: true`.
   - **Canli 2026** (`arhancanli/quantavane-fmm-records`, via Perminov's JSON mirror): 2 —
     ⟨9,10,11⟩ 640 (644), ⟨9,11,11⟩ 708 (710). `discovery: true`.
   - **Stapleton 2026** (Perminov's `known/stapleton/additions_reduced_ZT/`): 80 ternary schemes
     carrying addition-reduced programs (replayed on import; addition counts are bounds). TBD.
2. *Two layouts the importer could not read.* Sidebottom's `large/` + `products/`, He's and
   Shukla's files are gzipped **rank-row** sparse JSON (`w` has one row per product — not
   Perminov's `_reduced` layout, where `w` has one row per output position), with three
   spellings. `io.RankRowSchemeJson` reads them; the output index convention (`i·p+j` vs
   `j·n+i`), stated by neither Sidebottom nor He, is decided by the identity and a file that is a
   scheme under neither is refused. Sidebottom's `schemes/` folder is Perminov's dense layout;
   the importer dispatches on the file's structure (the first run refused 21 files loudly).
3. *The exact gate did not terminate in useful time.* `Verifier.exactDiscrepancyNonCubic`
   accumulated every tensor coefficient in a `HashMap<Long, BigInteger>`. He's ⟨14,16,16⟩:2110
   (dense rationals, ~10⁹ monomials) was still accumulating after 30 minutes; the 3-hourly sync
   would have retried it — and timed out — on every run. Above 5·10⁷ monomials the identity is
   now decided on residues over a dense array (`modularDiscrepancy`): moduli are taken until
   their lcm exceeds twice the coefficient bound `Σ_k max|Uₖ|·max|Vₖ|·max|Wₖ| + D³`, so
   agreement modulo each is equality — a proof, no primality assumed. Same scheme: 29 s.
   `TestVerifierModularExact` (both paths agree on exact / corrupted schemes; a perturbation by
   the first modulus is still refused).
4. *A silent pruning bug in the substitution-projection closure.* `bestFor` skipped a parent that
   could not win with "twice the guaranteed saving", the saving taken as the *smaller* of the
   two other dimensions. The lemma saves a specific one (p-drop: `m`), so ⟨6,24,30⟩:2520 was
   never tried for ⟨6,24,29⟩ (2520 − 24 = 2496 = FMM) and the run said "no parent drops below
   it" — the root of four of the last eleven rows. Fixed (`hopeless`, an over-estimate);
   re-running the step over the 303 then-open shapes gave **22 records the old rule had
   skipped** (⟨4,22,31⟩ 1772 → 1754, ⟨20,22,22⟩ 5118 → 5092, ⟨22,24,25⟩ 6991 → 6963,
   ⟨24,26,26⟩ 8024 → 7994, …). The 2026-11-09 run of issue #23 used the same rule.
   `TestSubstitutionProjectionPruning`.
5. *Closure.* Simple-pool sweep over the 364 scanned shapes: 80 records (block sums / products
   over the new bases — ⟨14,14,17⟩ 2031 → 2010, ⟨14,14,19⟩ 2265 → 2241, ⟨15,16,17⟩ 2446 → 2413,
   ⟨14,14,27⟩ 3171 → 3131); substitution projections 59; second sweep 14; rectangular tier 7 —
   ⟨23,27,28⟩ 9252 (FMM 9260), ⟨23,27,29⟩ 9584 (9592), ⟨23,27,31⟩ 10248 (10274), ⟨22,29,31⟩
   10698 (10701) below FMM, ⟨23,27,30⟩ 9852, ⟨22,28,29⟩ 9654, ⟨23,29,30⟩ 10721 at FMM; then the
   22 of item 4 and 3 more block sums. FMM/Sedoglavic strict gaps 71 → 11 → 0.
   `RestampStubRanks --direction=all`: 132 loose stubs tightened (the new bases lowered what
   their bare-shape leaves replay to).
6. *The scan had no view of a repository beyond what the importer had pulled.* Sidebottom and
   He publish 1055 schemes above dimension 16 (rational, rank 2000–12000; ~420 MB gzipped,
   several GB as canonical JSON) — too many and too large for explicit catalog files, so the
   two registry entries carry `explicitMaxDim = 16`. So that the cap does not make them
   invisible, the importer writes `references/catalogs/upstream-repo-ranks.json` (lowest rank
   per sorted shape that each repository publishes, read from its file listing) and
   `ScanUpstreamSources` reads it as a source: a repository row that is the lowest rank of its
   shape is a `base-candidate` whatever FMM's recipe says. Result: `sidebottom` 279 strict rows
   (and 205 where we are below him), `he-oblique` 47.

**Status.** Index sources closed (FMM WORSE 0, 13 UNVERIFIED rows unchanged and audited;
Sedoglavic 0; Perminov Q/Z 0). Open:
- **326 `base-candidate` rows from the two capped repositories** (ranks named by a filename,
  not verified here). Two ways to hold them, a decision not taken in this pass:
  (a) *archive-backed stubs* — vendor the upstream `.json.gz` under
  `src/main/resources/catalog/external/` and pin a data-backed lineage atom, the `TA_lita_npz` pattern
  (He: about 27 MB for 48 schemes; Sidebottom: 390 MB for 1007);
  (b) *derive them* — both families are **coordinate / oblique deletions from the LITA squares
  followed by a Khatri–Rao null-space reduction** (drop a product for every linear dependency
  among the `Uₖ⊗Vₖ`, `Uₖ⊗Wₖ` or `Vₖ⊗Wₖ`; Sidebottom's certificates list the pivots). We hold
  the squares and the deletion; the reduction is the missing operator. As a lineage node it
  would reproduce ⟨16,17,17⟩ 2553 (FMM 2706), ⟨17,19,19⟩ 3354 (3633) and the like from
  `TA_lita_npz` stubs a few hundred bytes long, and would re-price our own projections.
- The Perminov ZT axis still lists ⟨4,8,12⟩ 272 and ⟨6,8,9⟩ 296: we hold both ranks as
  serendipitous-product *stubs*, and the axis counts explicit ternary files only (unchanged
  since 2026-11-16; upstream has no explicit file for either).
- Sidebottom's PLinOpt programs (⟨3,3,3⟩:23 with 55 additions, ⟨4,4,4⟩:48 with 201
  operations, ⟨4,4,4⟩:47 over F₂ with 166 XORs) and Canli's intermediate schemes are not imported.
- `discovery` TBD on the 22 Sidebottom and 80 Stapleton files.

## 2026-11-28/29 — Large schemes held upstream (pinned stubs); He's 48 ⟨17..30⟩ records; two silent verifier refusals

**Claim.** The 292 open `base-candidate` rows of the 2026-11-26 scan are schemes above dimension
16 that Sidebottom and He publish but this repository cannot hold explicitly (several GB as
canonical JSON). They are now held as **stubs on a pinned external atom**
`Upstream(repo,class,commit,path,sha256)` (`io.UpstreamPin`, ~4 KB each), replayed on demand from
the origin or our `solven-eu` mirror fork. **He 2026: all 48 `schemes_large/` files pinned at
`heht24-cyber/fmm-oblique-records@8822c8e8`** (192 KB in the repo; 12 MB of cached bytes), 47 of
them below the catalog's previous rank over Q (e.g. ⟨20,21,22⟩ 4897 vs 5035, ⟨21,21,22⟩ 4991 vs
5095, ⟨18,19,20⟩ 3772 vs 3878). Every rank is an upper bound; `discovery` stays TBD.

**Repro.**
```bash
M="mvn -q -ntp exec:java -Dexec.mainClass="
$M eu.solven.matmul.docs.migrate.ImportUpstreamSchemeRepos -Dexec.args="--repo=he-oblique --pin-large"
scripts/sync-upstream-mirrors.sh     # tags pin-<sha12> on solven-eu/fmm-oblique-records, checks reachability
```

**Breakdown.**
1. *Durability.* Pin = commit + sha256 of the raw file (a branch name would follow force-pushes).
   Copies: origin at the commit; fork `solven-eu/<name>` holding a `pin-<sha12>` tag on it (the
   only write — fork branches are never synced); Software Heritage save requested per new pin.
   The 3-hourly sync pins up to 3 new large schemes per run and tags/checks every pin
   (`MIRROR_TOKEN` secret needed for the tags; without it the job only checks).
2. *Silent refusal #1 — fraction recovery.* The exact gate reads coefficients as doubles and
   recovers fractions with `SymbolicVerifier.fractionOf`, whose window stopped at denominators
   of 10⁶ and whose 1e-12 float window accepted wrong convergents for order-1 values
   (2125597/3226944 → 447082/678731). 9 of He's `_Q` files (denominators up to 102 760 448)
   failed `exact` while passing the spot-check. Fix: `fractionOfExactDouble` — continued fraction
   of the double's exact binary value, accepting only a convergent that rounds back to the same
   double, with the magnitude-dependent uniqueness cap `q < 1/√ulp(v)`; run before the float
   loop (noisy composed doubles still reach it unchanged). `TestFractionOfLargeDenominators`.
3. *Silent refusal #2 — spot-check tolerance.* `passesRandomMatmulSpotCheck` used an absolute ε
   (~10⁻⁶ here); with coefficients up to ~10³ and heavy cancellation, correct schemes exceeded
   it under both output conventions, so `RankRowSchemeJson` refused 5 files as "not a scheme we
   can read". Fix: ε + 10⁻¹²·‖Σₖ|Wₖ·αₖβₖ|‖ (scale of the summed terms). `TestSpotCheckScale`.
   Both refusals were fail-safe (never a wrong scheme accepted) but silent: the sync logged a
   WARN per file and moved on.

**Status.** He done. Open: Sidebottom's 1007 large files (279 strict rows) — same command with
`--repo=sidebottom`, a long run (ranks up to ~12 000 at dimension 32; not started); a
`MIRROR_TOKEN` secret for CI tagging; the scan should now show He's 47 rows closed once the
manifest is regenerated.
