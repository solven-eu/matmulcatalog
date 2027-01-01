# Serendipitous tensor product — Schönhage borrow-and-correct (#159)

> **CORRECTION (2026-06-05) — most of the model below is WRONG; read this first.**
> Perminov's draft (*Meta Flip Graph meets Serendipitous Product*, Def 2.9–2.12,
> §2.6) defines the serendipitous product **exactly and combinatorially** — NOT
> as subset-deletion (§3 here) and NOT as border rank (§4.6, `BORDER_RANK_LAYER.md`).
> The real mechanism:
> - A **bud** = a pair/group of rank-one terms sharing the SAME `u` vector (or
>   `v`, or `w`), where the shared vector is ANY linear combination (up to
>   scaling), not a basis vector.
> - Buds decompose a scheme into **elementary matmul tensors**:
>   `T = Σ Sᵢ⟨Nᵢ,Mᵢ,Pᵢ⟩`, `r = Σ Sᵢ·NᵢMᵢPᵢ`. `U`-bud→`⟨1,1,2⟩`, k-way→`⟨1,1,k⟩`;
>   `V`-bud→`⟨2,1,1⟩`; `W`-bud→`⟨1,2,1⟩`; lone term→`⟨1,1,1⟩`.
> - **Serendipitous product** (**Smith 2002, eq. (69)**; re-derived Perminov
>   Def 2.12 / Sedoglavic): `T₁ ⊗ ⟨n₂,m₂,p₂⟩ = Σ Sᵢ⟨Nᵢn₂,Mᵢm₂,Pᵢp₂⟩`, each
>   block at its BEST known rank ⇒ `r_s = Σ Sᵢ·R(Nᵢn₂,Mᵢm₂,Pᵢp₂)`.
>   This is the **same objective as the recombination/block-split search** —
>   `min Σ R(sub-shapes)` over a decomposition, given a SOTA oracle `R(·)`. The
>   recombination decomposition is a freely-chosen ALLOCATION (B&B-searched);
>   the serendipitous decomposition is the base's BUD STRUCTURE (non-unique —
>   we take the greedy one, so `r_s` is an upper bound). An optimal-bud-structure
>   search would be the dual of the allocation search.
>
> **Verified:** HK `⟨2,3,4⟩=20` has 4 proportional `U`-buds (`{1,19},{5,17},
> {8,16},{10,15}`) ⇒ `12·⟨1,1,1⟩ + 4·⟨1,1,2⟩`; `⊗⟨2,4,2⟩` →
> `12·⟨2,4,2⟩@14 + 4·⟨2,4,4⟩@26 = 272`. EXACT, combinatorial, no border rank.
>
> **Why my recognizers found nothing:** they searched for axis-aligned matmul
> *subtensors* (`u`=basis vector); buds need only `u^(i) ∝ u^(j)` as vectors.
>
> **Correct engine (replaces §1–§5 below):** (1) bud recognizer — group the r
> terms by proportional `u`/`v`/`w` columns → elementary `⟨N,M,P⟩` blocks;
> (2) §2.6 bud-block constructor (shared `u₁⊗u₂`, sum `v`/`w` across the k
> sub-blocks — Perminov Figs 1–3); (3) `Verifier.isExactNonCubic`. No ALS/SAT/ε.
> `SerendipitousProduct.build`'s contiguous-offset embedding is too restrictive
> (buds are non-axis-aligned) and needs the general bud-block construction.
> `BorrowBlockRecognizer`/`GeneralBorrowRecognizer` search the wrong object —
> replace with the bud recognizer. The text below is kept only as a record of
> the wrong turns.

---

Design note (2026-06-04, SUPERSEDED — see correction above). The constructive
engine for the "serendipitous tensor product" composition. Companion to
`KnownTauIdentities` (rank-prediction tier) and `references/MULTISET_FRONTIER.md`.

## 0. Provenance — say exactly what this is, and is NOT

- **Origin**: Schönhage 1981, *Partial and total matrix multiplication*
  (SIAM J. Comput. 10). Textbook: **BCS97 §14–16** (ref [65]). The
  asymptotic engine behind the τ-theorem / asymptotic-sum inequality, here
  used at **fixed small size**.
- **FMM naming**: "serendipitous tensor product" is Sedoglavic's (FMM-Lille)
  label. It appears verbatim on `fmm.univ-lille.fr/4x8x12.html`:
  `⟨4×8×12:272⟩ = (⟨2×3×4:20⟩ − 8) ⊗ ⟨2×4×2:14⟩ + 4⟨2×4×4:26⟩`.
- **NOT DIS09.** Drevet–Islam–Schost 2009 (ref [10]) is *sparseness-aware
  recursive padding* (prune zero/unneeded sub-products of a padded scheme),
  which the repo already implements (`Recombination` peel #87 + output-side
  zero masks #86). My earlier "DIS09 use partial products" was wrong —
  retracted. The two techniques are different: DIS09 *subtracts* useless work
  from an exact padded scheme; serendipitous *borrows* (deletes good work) and
  *adds back* a cheaper correction.

## 1. The identity

A bilinear algorithm `A` for `⟨a,b,c⟩` is the matmul tensor as a rank-`rA`
sum `T_A = Σ_{ℓ=1}^{rA} uℓ ⊗ vℓ ⊗ wℓ`. Kronecker of algorithms realises
`T_⟨a,b,c⟩ ⊗ T_⟨d,e,f⟩ = T_⟨ad,be,cf⟩` at rank `rA·rB`.

**Borrow-and-correct.** Pick a subset `S ⊆ {1..rA}`, `|S| = k`. Split
`T_A = T_A^{kept} + P_S` where `P_S = Σ_{ℓ∈S} uℓ⊗vℓ⊗wℓ` (rank ≤ k). Then for
any full `B = T_⟨d,e,f⟩`:

```
T_target = T_A ⊗ T_B
         = T_A^{kept} ⊗ T_B   +   P_S ⊗ T_B
           └── (rA−k)·rB ──┘     └─ the DEFECT D ─┘
```

This is an **exact identity, always true** — the content is purely the COST.
The construction wins iff the defect `D = P_S ⊗ T_B` admits a decomposition
cheaper than its naive `k·rB`:

```
R(target) ≤ (rA − k)·rB + cost(D),   serendipitous ⇔ cost(D) < k·rB.
```

The "serendipity": this only happens for special `(A, S, B)`. The cheapest
`cost(D)` arises when **`D` is a direct sum of matmul tensors**.

### 1.1 The key simplification

If `P_S` is itself a **direct sum of matmul tensors** in disjoint index blocks,
`P_S = ⊕ⱼ T_⟨aⱼ,bⱼ,cⱼ⟩`, then

```
D = P_S ⊗ T_B = ⊕ⱼ T_⟨aⱼd, bⱼe, cⱼf⟩      (direct sum of matmuls)
cost(D) = Σⱼ R(⟨aⱼd, bⱼe, cⱼf⟩).
```

So the whole construction reduces to: **find a subset of `A`'s products whose
removed part `P_S` is a direct sum of (smaller) matmul tensors.** That is the
"borrow block". The 4×8×12 instance: `A=⟨2,3,4⟩:20`, `S` with `k=8`,
`P_S = T_⟨2,?,?⟩`-block s.t. `P_S ⊗ ⟨2,4,2⟩ = 4·⟨2,4,4⟩` ⇒
`(20−8)·14 + 4·26 = 168 + 104 = 272 < 280`. (`⟨6,8,9⟩=296` is the same recipe
with `B=⟨3,3,2⟩`, aux `⟨3,3,4⟩` — already in `KnownTauIdentities.FMM_6_8_9_296`.)

## 2. The recognizer (the hard core)

**Problem.** Given the rank-`rA` decomposition `{uℓ⊗vℓ⊗wℓ}` of `A`, find a
subset `S` such that `P_S = Σ_{ℓ∈S} uℓ⊗vℓ⊗wℓ` is a direct sum of matmul
tensors, maximising the saving `k·rB − Σⱼ R(⟨aⱼd,bⱼe,cⱼf⟩)`.

**Why hard.** Recognising whether an arbitrary 3-tensor is (a direct sum of)
matmul tensors *up to basis change* is a structural decomposition problem
(matmul tensors are characterised, but recognition up to the GLₐ×GL_b×GL_c
action is nontrivial). Brute force over `2^{rA}` subsets is infeasible for
`rA ≥ 20`.

**Tractable restriction (do this first).** Require the blocks to be
**axis-aligned** in `A`'s natural index basis: a partition of the row index
`[a]`, mid index `[b]`, col index `[c]` into blocks, with `P_S` supported on a
union of `(rowblk × midblk × colblk)` cells that each carry a *complete* matmul
tensor. FMM's instances are axis-aligned in the natural Kronecker basis, so
this restriction is expected to cover them. Algorithm:

1. For each candidate sub-shape block `⟨a',b',c'⟩` aligned to index sub-ranges
   of `⟨a,b,c⟩`, compute the matmul subtensor `T_block` it would carry.
2. Test whether `T_block` is **spanned by a subset of `A`'s rank-1 terms**
   exactly (solve: is `T_block = Σ_{ℓ∈S'} uℓ⊗vℓ⊗wℓ` for some `S'`? — a
   support/linear-membership test over the term set).
3. Greedily/exactly select disjoint blocks maximising the saving; emit.

### 2.1 Worked structure of 4×8×12 (the recognizer's concrete target)

With `B = ⟨2,4,2⟩` ⇒ `(d,e,f) = (2,4,2)`. The correction `⟨2,4,4⟩ = ⟨aⱼd,bⱼe,cⱼf⟩`
forces `(aⱼ,bⱼ,cⱼ) = (1,1,2)` (since `1·2=2, 1·4=4, 2·2=4`). Multiplicity 4 ⇒
**the borrow is 4 disjoint `⟨1,1,2⟩` sub-matmuls of `⟨2,3,4⟩`**. Each `⟨1,1,2⟩`
has rank 2, so `k = 4·2 = 8` ✓, and each completes to `⟨1,1,2⟩⊗⟨2,4,2⟩ = ⟨2,4,4⟩`
(rank 26). Saving `= k·rB − Σ R = 8·14 − 4·26 = 112 − 104 = 8` ✓.

So the recognizer's job here is concrete and small: in a `⟨2,3,4⟩=20` base, find a
subset `S` of 8 terms that splits into 4 disjoint `⟨1,1,2⟩` matmul subtensors
(one `a`, one `b`, two `c`'s, each `C[a,c]=A[a,b]·B[b,c]`). **Caveat (the real
serendipity):** whether such clean sub-blocks exist depends on the SPECIFIC
`⟨2,3,4⟩` decomposition — a generic rank-20 scheme need not contain them. So the
search ranges over `⟨2,3,4⟩` base schemes (and their orbit) too; finding one with
the removable blocks IS the discovery. Self-certified by the symbolic verifier,
so a wrong guess fails verification rather than lying.

### 2.2 Self-certification (no FMM import — approach ii)

The constructor emits a standard flatten `(U,V,W)` `NonCubicBilinearAlgorithm`
(partial-A⊗B columns ++ offset-embedded correction columns). `Verifier.
isExactNonCubic` is an **independent oracle**: any recognizer mistake yields a
scheme that fails verification, never a silent wrong answer. The scheme is also
an SLP (R columns = R multiplications + U/V/W linear-combination adds), so the
#190 additive-complexity machinery applies directly. Ground-truth FMM data is
NOT needed.

**Honesty tier (CLAUDE.md optimality discipline).** The axis-aligned
recognizer is *optimal-within-scope* (axis-aligned blocks only); a full
up-to-basis recognizer would be needed to call any negative result "no
serendipitous form exists". Label outputs `optimality: "optimal-within:
axis-aligned-borrow-blocks"`.

## 3. Construct + verify layer (the unambiguous foundation — build first)

`SerendipitousProduct.build(A, S, B, List<Correction>)`:
- **Partial A**: drop columns `S` from `A.U/V/W` → `(rA−k)`-term factor set.
- **Kronecker** with `B` (reuse `Compose.kroneckerGeneral`) → a
  `(rA−k)·rB`-term partial scheme for `⟨ad,be,cf⟩` (computes `target − D`).
- **Corrections**: each `Correction` = (matmul scheme `Cⱼ` for
  `⟨aⱼd,bⱼe,cⱼf⟩`, row/mid/col block offset). Append its columns, mapped into
  the target `U/V/W` index space at the block offset (disjoint ⇒ no overlap).
- **Verify**: `Verifier.isExactNonCubic` on the assembled scheme. Self-check
  before any persistence.

This layer is testable independent of the recognizer: with `S = ∅` it must
reproduce `Compose.kroneckerGeneral(A,B)` exactly (regression anchor).

## 4. Lineage

New node (or reuse) for replay:
`BorrowAndCorrect(baseA, removedColumns[], baseB, corrections[(ref, blockOffset)])`.
Renders compact as `(A ⊖ k) ⊗ B ⊕ Σ cⱼ·Cⱼ`. Promotes the existing
`KnownTauIdentities.BorrowAndCorrect` **predictor** record into a **replayable
constructor** — the predicted rank and the constructed rank must agree (a
divergence is a catalog inconsistency, same contract as the
DisjointSum/Sedoglavic pair).

## 4.5 Findings (2026-06-04) — engine built, base is the bottleneck

The full engine is implemented and self-certifying:
- `SerendipitousProduct.build` (construct+verify) — `TestSerendipitousProduct` 4✓.
- `BorrowBlockRecognizer` (axis-aligned *confined* recognizer) — finds blocks via
  `Verifier.isExactNonCubic` on the extracted sub-scheme; on `naive ⟨2,3,4⟩` it
  rediscovers a verified `⟨4,12,8⟩=312 < 336` (zero FMM import).
- `GeneralBorrowRecognizer` (non-confined: solves `Σ_{ℓ∈S} tℓ = T_block` by
  least squares over the flattened tensor space; columns of a valid base are
  generically independent ⇒ unique 0/1 subset). Validated: finds the 4 `⟨1,1,2⟩`
  blocks of `naive ⟨2,2,2⟩`.

**Exact negative on our rank-20 bases.** Both `alphatensor_Z-2x3x4_m20` and
`alphatensor_F2-2x3x4_m20` contain **zero** borrowable matmul sub-blocks of ANY
shape (full scan a1×b1×c1). Their 20 products are fully entangled — no proper
subset equals an axis-aligned matmul subtensor. So **FMM's serendipitous
`⟨4,8,12⟩=272` is unreachable from our bases**: it requires FMM's specific
`⟨2,3,4⟩=20` basis whose products isolate `⟨1,1,2⟩` slices. The recognizer is
complete and correct; the bottleneck is now **base availability**, a separate
(harder) base-construction problem:
- (a) import FMM's `⟨2,3,4⟩=20` atom (one base, not the result) → recognizer
  rediscovers 272 from it;
- (b) search/synthesise a rank-20 `⟨2,3,4⟩` whose product set carries 4
  borrowable `⟨1,1,2⟩` blocks (ALS/SAT with block/sparsity constraints);
- (c) wire the engine into `BlockSplitSearch` so it opportunistically fires on
  any (target, base) where the catalog base DOES have borrowable blocks.

## 4.6 Boundary finding (2026-06-05) — the borrow is NOT column deletion

Fetched FMM's own `⟨2,3,4⟩=20` Maple tensor (`2x3x4_tensor.mpl`, attributed to
**Hopcroft-Kerr 1971**) and parsed it (`isExact=true`, so the parse is correct).
The general recognizer finds **zero** borrowable sub-blocks of ANY shape in it —
same as AT-Z/AT-F2.

This refutes the "delete a 0/1 subset" model of the serendipitous borrow. The
FMM identity `(⟨2,3,4⟩−8)⊗⟨2,4,2⟩ + 4⟨2,4,4⟩` forces (cancel `⊗T_B`)
`P_S = ⊕⁴ T_⟨1,1,2⟩`; but no subset of HK's 20 products sums to even one
`⟨1,1,2⟩`. So FMM's "`−8`" is a genuine **partial / border-rank** construction
(a degenerate ε-limit tensor in Schönhage/Bini's sense), NOT a sub-scheme of the
exact 20-product algorithm. Our subset-deletion engine (confined OR general)
cannot reach it.

**Consequence for #159.** The engine is correct and complete for the
*subset-deletion borrow* class (validated end-to-end on naive bases). Rediscovering
FMM's published serendipitous results requires modelling **partial matrix
multiplication / border rank** (Bini 1979, Schönhage 1981) — degenerate tensors
with an ε-parameter and a completion step — which is a substantially deeper
undertaking than column deletion. Tracked as the next layer, not closed here.
Files fetched to `target/fmm-maple/` (uncommitted).

## 5. Build order

1. **Construct+verify layer** (§3) + regression test (`S=∅` ≡ Kronecker).
2. **Reconstruct 4×8×12 = 272** end-to-end — needs the explicit `(A, S, B,
   corrections)` ground truth. Either (a) run the §2 recognizer on a
   `⟨2,3,4⟩=20` base to *discover* `S`, or (b) one targeted fetch of the
   `4x8x12` FMM Maple file for the published decomposition (a single page, not
   the full scan that was declined). Validating instance for the whole engine.
3. **Axis-aligned recognizer** (§2) + unit tests on synthetic `⊕ T_⟨a,b,c⟩`.
4. **Wire into `BlockSplitSearch.findBestStrategy`** as a candidate strategy
   (alongside Kron / Concat / recombination / `KnownTauIdentities`), gated by
   the saving criterion; emit via the §4 lineage.
5. **REFERENCES #195 tags** (already started): DIS09 = *sparseness-aware
   recursive padding*; this technique = *partial matrix multiplication
   (Schönhage borrow-and-correct)*; Schönhage 1981 + BCS97 §14–16 as sources.

## 6. Combined buds and the decomposition family (2026-09-30)

Sections 1–5 are the borrow-and-correct design. What the engine actually runs
(`SerendipitousBudProduct`, since #159) is the bud form: a base's rank-one terms
are grouped into **buds**, each bud an embedded small matmul tensor, and the
product with an inner `⟨n₂,m₂,p₂⟩` realises each bud by ONE enlarged inner
scheme. Until 2026-09-30 only single-type buds were fused.

**A bud is an embedded `⟨a,b,c⟩`.** Terms indexed `(i,j,k) ∈ [a]×[b]×[c]` whose
`U` depends (up to scale) only on `(i,j)`, `V` only on `(j,k)`, `W` only on
`(i,k)`, sum to `Σ Û_ij ⊗ V̂_jk ⊗ Ŵ_ik` — the image of `⟨a,b,c⟩` under three
linear maps. Against the inner it fuses into one `⟨a·n₂, b·m₂, c·p₂⟩`:

    U_q = Σ_{i,j} Û_ij ⊗ S3.U_q[block (i,j)]   (likewise V over (j,k), W over (i,k))

and S3's own matmul identity leaves `⟨n₂,m₂,p₂⟩` on the matched blocks, zero on
the others. So `abc · R(n₂,m₂,p₂)` becomes `R(an₂, bm₂, cp₂)`.

| Bud | Shared structure | Fuses into |
| --- | --- | --- |
| `⟨1,1,k⟩` (U-bud) | one U-class | `⟨n₂, m₂, k·p₂⟩` |
| `⟨k,1,1⟩` (V-bud) | one V-class | `⟨k·n₂, m₂, p₂⟩` |
| `⟨1,k,1⟩` (W-bud) | one W-class | `⟨n₂, k·m₂, p₂⟩` |
| `⟨1,b,c⟩` | grid: `b` U-classes × `c` W-classes | `⟨n₂, b·m₂, c·p₂⟩` |
| `⟨a,1,c⟩` | grid: `a` U-classes × `c` V-classes | `⟨a·n₂, m₂, c·p₂⟩` |
| `⟨a,b,1⟩` | grid: `a` W-classes × `b` V-classes | `⟨a·n₂, b·m₂, p₂⟩` |

The last three are the **combined buds** (Perminov §2.6.4; `GridBud`). No scale
condition: a grid term is `(α·Û) ⊗ V ⊗ (γ·Ŵ)` and the free factor absorbs `αγ`.
A three-axis bud (`a,b,c ≥ 2`) would need `c_ijk = α_ij β_jk γ_ik` and is not
searched. Canonical instance: `⟨3,3,3⟩:23` with structure
`⟨1,2,2⟩ + 2⟨2,1,1⟩ + 15⟨1,1,1⟩`, against `⟨6,3,3⟩:40` —
`15·40 + 2·80 + ⟨6,6,6⟩:153 = 913` for `⟨9,9,18⟩`; single-type buds give 920.

**Which buds — the search is a bound.** Choosing disjoint buds to minimise
`Σ R(fused)` is a weighted set packing (terms sit in a U-class, a V-class and a
W-class at once). The engine does not solve it; it prices a fixed **structural
family** (`candidateDecompositions`) and keeps the cheapest:

- grid strategies: `NONE`; `ALL` (largest first); `UW` / `UV` / `VW` (one type);
  `CLOSED`, `KEEP_U/V/W` (a grid may not split a class of the named factor);
  `CORE` (each grid cut to its least-entangled 2×2);
- for the terms left over: the six type orderings, each as the class-at-a-time
  greedy and as a fewest-options-first greedy (Karp–Sipser lifted to classes —
  a term whose only partner would be swallowed by a larger class claims it first).

Each mechanism is there because a published recipe needs it
(`TestSerendipitousGridBud.the_structural_family_prices_perminovs_recipes`):
`⟨16,15,27⟩` 3748 → 3744 and `⟨6,15,27⟩` 1481 → 1475 (fewest-options-first),
`⟨9,28,30⟩` 4252 → 4244 (`KEEP_U`), `⟨4,25,26⟩` 1659 → 1657 (`CORE`).

The family depends on the base alone, not on any rank. That is deliberate: the
lineage stores only `SerendipitousProduct(base, n₂, m₂, p₂)`, so a replay has to
re-derive the decomposition. Search prices the family with `findRank`; replay
prices the same family with what it can build and builds the cheapest — so a
better inner scheme can lower a replayed rank, never raise it. A cost-aware
optimiser would do better on some base, and would need the chosen decomposition
recorded in the lineage node to stay replayable; that is the open follow-up.

Tier: **bound** (cheapest of a structural family of greedy decompositions), not
optimal over bud partitions, and the fused ranks are themselves catalog bounds.

## 7. Representative search — the base's class structure is the variable (2026-10-13)

Everything above takes the base *as held* and optimises the partition. The
2026-10-13 worst-case pass showed where that stops: FMM's three "serendipitous"
rows that are still above us (⟨16,20,28⟩, ⟨20,24,25⟩, ⟨8,27,30⟩) are recipes on
representatives of ⟨4,5,7⟩:104, ⟨5,12,5⟩:204, ⟨4,9,10⟩:250 that were never
published — the artifacts are placeholders, and FMM's own base artifacts carry
the same class structure as Perminov's files (eighteen pairs, six A-side pairs),
which price to exactly our ranks. The rank is not the problem; the
representative is.

`ProbeSerendipWalkGen` (docs.explore) walks the flip graph of the base at fixed
rank with the family's own product cost as the objective (so every grid
candidate counts) and a per-axis σ-potential as tie-break, and when the built
product is exact and strictly below the catalog it persists the base under
`bud-bases/` as a *reaction base* (`discovery:false`, attribution to the walk);
`MaterialiseSerendipitousWins --shapes=…` then pins the stub on it. One walk on
⟨4,5,7⟩ (8 rng × 200k steps, ~15 min) gave a representative with two ⟨2,1,2⟩
grids where every held representative has at most one, and five records from
that single base: ⟨16,20,28⟩ 4967 → 4960, ⟨8,15,21⟩ 1552 → 1548,
⟨8,25,28⟩ 3306 → 3302, ⟨12,21,30⟩ 4153 → 4146, ⟨16,21,30⟩ 5576 → 5572. The
⟨5,5,12⟩ and ⟨4,9,10⟩ walks did not leave their plateaus (details and the
per-row audit in `references/fmm-artifact-audit.md`, re-audit 2026-10-13).

Tier: **bound** — an anytime walk; what it reports is a representative and the
family's price for it, nothing about the best representative.

## Recorded bud grouping in the lineage (2027-01-01)

Until now a `SerendipitousProduct` node stored only its base and second shape (plus, since 2026-12-25,
`innerPins`), and every replay re-derived the grouping: it priced every member of
`SerendipitousBudProduct.candidateDecompositions` and built the cheapest. So a stub depended on that family
and on its greedy tie-breaks. A new grid strategy, or a fix to the ordering like the one that recovered
⟨8,9,9⟩=430, could change which grouping a stored lineage builds, and therefore its matrices.

The node now carries the grouping its build used, under the key `grouping`, in build order (the order of
the product's columns, so of its content hash, follows it):

```json
"grouping": {
  "trivial": [2, 5],
  "buds": [
    ["U", 0, 1],
    ["V", 3, 4]
  ],
  "grids": [
    ["2x1x2", 6, 7, 8, 9]
  ]
}
```

- `trivial`: terms realised as plain `⟨n₂,m₂,p₂⟩` copies.
- `buds`: single-type buds, each `[type, terms…]` (terms sharing their `U`/`V`/`W` factor up to scale).
- `grids`: combined buds, each `["AxBxC", terms…]` for `⟨a,b,c⟩` (exactly one of `a,b,c` is 1), terms
  row-major over `(i,j,k)`.
- `"fused": false` marks the fallback that fuses nothing (no candidate was buildable). Empty lists are omitted.

When present, the replay builds exactly that grouping (`SerendipitousBudProduct.productFromGrouping`), after
checking that it is a bud decomposition of the base (`validate`: a partition of the terms, each bud inside
one class, each grid a grid over its two factors' classes). When absent, the replay searches as before.
`MatrixJsonFormatter.canonicalOrder` puts `grouping` after the operands and before `innerPins`.

Producers record it at birth (`LineageReplayer.freezeSerendipitousInners`); `docs.migrate.RecordBudGroupings`
backfills existing stubs, writing only when the stub's replay reproduces its stamped hash and the recorded
lineage replays to the same content hash.

The manifest's `buds` / `bud_score` are a different thing: the greedy bud summary of a scheme's *own*
matrices (as a potential base), read from its coefficients, not from its lineage.
