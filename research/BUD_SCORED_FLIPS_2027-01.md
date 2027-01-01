# Bud-scored flip search for recombination bases (2027-01-01)

Question: does steering a flip walk by base *structure* (bud classes, kin-row merge room) give
outer bases whose composites in dims 17–32 come out cheaper than composites built on rank-only
variants? Every number here is a **bound**: heuristic walks, a greedy merge planner and a bounded
tiling list. Nothing here is an optimum.

## 0. What was already known (do not re-derive)

- `references/BUD_STRUCTURE_THEORY.md` and `references/SERENDIPITY_RANK_TRADEOFF.md` (2026-06)
  cover the serendipitous bud product. A size-k bud saves σ(k) = k·R(I) − R(k-enlarged inner).
  The catalog's sub-additivity ceiling keeps σ-density below the rank exchange rate R(I), so
  buying a bud with +1 base rank never pays. At optimal rank the bases are bud-sterile (HK71
  rigidity). Over Q ≤ 32, 0 of 21,136 screened goals survive. **Serendipity self-improvement
  by bud-richer bases is closed; this note does not reopen it.**
- `ProbeFlipBudHarvest` (2026-06-11) showed that maximising raw `budScore` *worsens* the
  serendipitous cost. The flip engine (`search.flip`) already has `maxBudScore`, `serendipitous`
  and `projectedTo` objectives.

So the open mechanism is the one added on 2026-12-30: **kin-row merges in uneven
recombinations** (`KinRowReduction`, `research/KIN_ROW_REDUCTION_ORLY_2026-12-30.md`). There the
outer base's coefficient structure, not only its rank, decides how many leaf instances merge or
die. On ⟨2,2,2⟩ the base is unique up to isotropy (de Groote), so only the representative
matters. Larger outer bases (⟨2,3,4⟩:20, ⟨2,4,4⟩:26, ⟨3,3,3⟩:23, …) have genuinely different
rank-optimal schemes connected by flips. That is the variable a structure-scored walk can move.

## 1. The score (math first)

In a recombination with allocations `aA | aB | aC`, product `k`'s factor `U_k = Σ α_k(I,J) A_IJ`
is read, at a leaf cell `(i,j)`, only through the blocks whose allocated extent covers the cell:
rows `I` with `aA[I] > i`, columns `J` with `aB[J] > j`. As `i` grows, the covering rows are the
largest blocks first. So **the block set a cell reads is a prefix × prefix of the blocks sorted
by decreasing size**, one prefix per axis.

Two base products `k, k'` *agree* on a slot when, for some such prefix × prefix set, their
restricted factors are nonzero and proportional. These are the agreement cells of
`KinRowReduction`. Two leaf instances merge when they agree on **two** of the three slots (the
third factors add). The allocation is a free choice of the search, so:

    kinPairs(B) = max over size orderings (σ_n, σ_m, σ_p) of
                  Σ_{k<k'} C(#slots of (k,k') that agree under those orderings, 2)

(`FlipObjectives.kinPairs`, exact integer arithmetic; `maxKinPairs` = rank first, then
kinPairs↑). It **over-counts**: it ignores whether the two instances land on the same leaf
shape, and whether the leaf offers the rank-one factors a placement needs. It is a proxy, and
section 3 measures how well it tracks the planner instead of assuming it does.

Why this and not `budScore`: a bud (identical direction on a *whole* factor) is the
full-prefix special case of agreement. Kin-row merges also use partial agreement, which
`budScore` never sees.

**Exchange rate, the same trap as serendipity.** One extra base product costs a whole leaf
(≈ R(leaf), tens of products at dims 17–32). A kin merge saves one product. So the walk must
stay at the base's optimal rank (`maxRankAbove = 0`), and a structure gain is only worth having
*at equal rank*.

## 2. Protocol

`docs.explore.ProbeBudScoredFlips --base=… --targets=…`:

- **Seeds:** every integer catalog representative of the base shape at its best rank.
- **Arms:** each gets W walks of S steps from the same seeds (round-robin).
  - `rank`: a plateau walk that accepts any flip not raising rank; the variant is the final vertex.
  - `bud`: `FlipGraphWalk` with `maxBudScore`.
  - `kin`: `FlipGraphWalk` with `maxKinPairs`.
  - `catalog`: the seeds themselves.
- **Variants:** deduplicated by exact product multiset.
- **Currency:** each variant is priced on every target by
  `MaterialiseMergeRecombinations.searchWithBase`. That covers all orientations and the `--top`
  cheapest plain tilings, re-priced by the kin-row planner, as in the production driver.
- **Reported:**
  - per arm and target, the best merge-priced rank, against the catalog-best (all mechanisms);
  - per arm, the mean planner saving (plain − merged);
  - Spearman correlation of `budScore` and `kinPairs` with the realized saving, over all variants.
- **Targets:** shapes whose catalog-best lineage is a recombination on that base shape, plus a
  few dim 17–24 shapes.

## 3. Results

Runs of 2027-01-01, over Q. Each run: 32 walks × 4,000 steps per arm; `--top=12 --restarts=4`;
3 threads; 6 GB. Raw rows are in `target/bud-flips-<base>.tsv` (not committed). Repro:
`ProbeBudScoredFlips --base=<b> --targets=<list> --walks=32 --steps=4000`.

**Flip mobility at optimal rank** (sign-class pivots per catalog seed):
- ⟨2,3,3⟩:15: all 4 reps rigid, 0 pivots. The walk cannot move at rank 15, so there is no run.
  This is the most-used non-⟨2,2,2⟩ base in dims 17–32 (703 + 67 recombinations).
- ⟨2,4,4⟩:26: 4 of 8 reps rigid.
- ⟨2,3,4⟩:20, ⟨3,3,3⟩:23, ⟨2,2,3⟩:11, ⟨3,3,4⟩:29: mobile.

**Best merge-priced rank per target, by arm.** The `catalog*` column is the catalog-best over
*all* mechanisms. The other columns are the best recombination on that base's variants alone.

| base | targets | catalog* beaten? | arms' best vs catalog reps |
|---|---|---|---|
| ⟨2,3,4⟩:20 | 8 (6x18x13 … 7x9x17) | no (gaps 6–24) | identical on all 8 |
| ⟨2,4,4⟩:26 | 8 (6x11x22 … 5x12x24) | no (gaps 9–41) | catalog reps best; walks worse on 4 targets (rank +0…+6, bud +0…+17, kin +0…+15) |
| ⟨3,3,3⟩:23 | 8 (9x17x5 … 15x17x19) | no (gaps 18–204) | rank = kin = catalog; bud worse on all 8 (+10…+60) |
| ⟨2,2,3⟩:11 | 8 (9x17x5 … 6x18x10) | no | identical on all 8 |
| ⟨3,3,4⟩:29 | 6 (9x13x17 … 6x9x17) | no | identical on all 6 |

**Mean planner saving (plain − merged) per (variant, target):**

| base | catalog | rank | bud | kin |
|---|---:|---:|---:|---:|
| ⟨2,3,4⟩ | 0.94 | **1.35** | 0.56 | 0.57 |
| ⟨2,4,4⟩ | 1.13 | **2.31** | 1.78 | 2.04 |
| ⟨3,3,3⟩ | 0.80 | 2.05 | 0.88 | **2.80** |
| ⟨2,2,3⟩ | 0.30 | 0.85 | 0.32 | **1.42** |
| ⟨3,3,4⟩ | 0.04 | 0.04 | 0.08 | **0.14** |

**Proxy vs realized saving** (Spearman over all variants of a base):

| base | budScore | kinPairs |
|---|---:|---:|
| ⟨2,3,4⟩ | −0.22 | 0.04 |
| ⟨2,4,4⟩ | −0.08 | 0.36 |
| ⟨3,3,3⟩ | −0.40 | 0.03 |
| ⟨2,2,3⟩ | −0.49 | **0.78** |
| ⟨3,3,4⟩ | 0.22 | 0.46 |

**Direct-currency arm.** The walk minimises Σ merge-priced target ranks itself, memoised per
vertex: 6 walks × 150 steps, on 4 targets each for ⟨2,3,4⟩ and ⟨2,2,3⟩. No walk went below the
best catalog representative's total. The one walk that improved (Σ 2907 → 2897 on ⟨2,3,4⟩)
only reached the best seed's value.

## 4. Verdict

**Bud scoring did not beat rank-only walks, and no composite improved: 0 records, nothing to
register.** In more detail (all bounds):

1. **`budScore` is the wrong score for recombination bases too.** Its correlation with the
   realized kin-row saving is negative on 4 of 5 bases. On ⟨3,3,3⟩ the bud arm's bases priced
   10–60 above the others on every target. This is the recombination analogue of the 2026-06
   `ProbeFlipBudHarvest` lesson for serendipity.
2. **`kinPairs` does measure merge room, weakly.** It correlates positively on 5 of 5 bases
   (0.78 on ⟨2,2,3⟩). The kin arm has the highest mean saving on 3 of 5 bases. But the savings
   are 0–3 products per composite.
3. **The saving never reached the target's best rank.** On these bases the winning tiling is
   decided by the plain price. That price depends on each base product's *support* (which
   sub-block shapes its leaves get), and the catalog's representatives already have the
   cheapest supports. Walks either keep them or make them worse. A 1–3 product merge saving
   does not buy back a support that costs a leaf more.
4. **The gap to catalog-best is not a base-structure gap.** It is 6–204 products on every
   target, because the winning constructions there use other mechanisms and other bases (the
   ⟨2,2,2⟩ reps, projection, concat). Base variants at fixed rank cannot bridge it.
5. **The most-used base is frozen.** ⟨2,3,3⟩:15 has no flips at optimal rank, so a flip search
   cannot vary it at all. Varying it costs +1 base rank, which is a whole leaf per composite,
   the same exchange-rate wall as serendipity (section 1).

**What would have to change for this to pay.** The score must price *supports*, not
agreements, since plain price dominates. Or the search must vary what the flip graph cannot:
isotropy orbits of rigid bases (the ⟨2,2,2⟩ rep mechanism, already in `KinRowReduction`'s rep
list) and uneven tilings. Kept for reuse:
- `FlipObjectives.kinPairs` / `maxKinPairs`, tested in `TestFlipKinPairs`;
- `MaterialiseMergeRecombinations.searchWithBase`;
- `ProbeBudScoredFlips`, including its `--direct-walks` arm.

F2 was not run: the integer walks are characteristic-agnostic. But the merge planner prices
over the catalog field, and the Q result already shows the mechanism does not pay.
