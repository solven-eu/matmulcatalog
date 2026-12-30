# Census of shared (mergeable) products — 2026-12-30

Products a scheme could save **without any new construction**: dead products, products sharing two
factor directions (pair merge; `(u,v)` = kin), and one-factor groups whose slice is rank-deficient
(slice reduction). Exact (rationals over ℚ; mod 2 for an F₂-only scheme). Tool:
`SharedProductCensus` (analysis only), driver `StampProvenMetrics` (one decode per scheme, the same
pass that backfilled the write-time metrics). Design: `references/SHARED_PRODUCTS_LINEAGE.md`.

Data: `research/shared-products-census-2026-12-30.tsv` (one row per decoded scheme; columns: dead,
pairs per two-factor key, slice saving and count per axis, `mergeable`, best axis, bud profile,
`hash_ok` — the decoded content is the stamped hash for every row).

`mergeable` = dead + the best single axis's slice saving: realisable by one merge layer, a **bound**
(the iterated greedy `SharedFactorMerge.compress` can save more; it saved exactly the census count on
all 7 schemes checked below).

Repro:

```bash
MAVEN_OPTS="-Xmx8g -XX:+HeapDumpOnOutOfMemoryError -XX:HeapDumpPath=target/oom-dumps/" \
  mvn -q -ntp exec:java -Dexec.mainClass=eu.solven.matmul.docs.migrate.StampProvenMetrics \
  -Dexec.args="--threads=4 --sample-large=300 --census=research/shared-products-census.tsv"
```

(22 min on 4 threads with a warm pin cache; dry-run unless `--execute`.)

## Scope

| kind | decoded | with mergeable > 0 | products saved |
| --- | --: | --: | --: |
| upstream pins | 7,815 (all) | 75 | 362 |
| explicit files | 1,212 (all) | 0 | 0 |
| derived stubs ≤ 16 | 1,122 (all, replayed) | 20 | 416 |
| derived stubs > 16 | 300 (fixed-seed sample of 8,457) | 29 | 330 |
| **total** | **10,449** | **124** | **1,108** |

Saved products by mechanism (over the 124): 239 dead, slice savings U 574 / V 426 / W 266; among
them 177 kin pairs `(u,v)`, 35 `(u,w)`, 12 `(v,w)`.

- **Published explicit schemes: none.** As expected — an author merges what is mergeable.
- **Pins:** concentrated in one source — Zortex 2026 (61 of 493 pins, 330 products; U-slice
  savings with no two-factor pair at all, i.e. 3+-term rank-deficient slices), then Orly 2026
  (12 pins, 29), Perminov ZT (2 pins, 3).
- **DIS09 formula stubs** (`dis09_Q`, 7 of 13): dead products and kin pairs from zero padding —
  real, but these schemes sit far above the catalog best (e.g. ⟨15,15,15⟩ 2318 − 108 vs best 1977).
- **Large derived stubs:** ~10 % of the sample (29/300) — extrapolated ~800 of the 8,457 large stubs
  carry free products. The largest: `17x19x31-r6096` (67, a U-slice; 6029 vs best 5583).

## Candidate records

`rank − mergeable` below the catalog best for the shape and field. Checked by applying
`SharedFactorMerge.compressWithStats` (branch `product-merges`, run read-only from a scratch build) and
`Verifier.isExactNonCubic` on the result; fields proven by `ProvenFields` on the merged matrices.

| scheme | field | rank → merged | catalog best | FMM / Perminov / upstream digests | merged fields | status |
| --- | --- | --- | --: | --- | --- | --- |
| `known/section30/20x23x30-r7626-zortex_2026-4d927f2` (pin) | all | 7626 → **7608** | 7626 | FMM 7638, Zortex 7626 | F2,F3,Z,Q,R,C; **still ternary (ZT)** | **record** (−18), exact |
| `known/section32/14x30x32-r7298-orly_2026-fc37130` (pin) | Q | 7298 → **7296** | 7298 | FMM 7476, Orly 7298 | F3,Q,R,C (Z lost) | **record** (−2), exact |
| `known/section22/13x19x22-r3201-orly_2026-fc9f0ac` (pin) | Q | 3201 → **3200** | 3201 | FMM 3287, Orly 3201 | Q,R,C | **record** (−1), exact |
| `derived/section25/21x23x25-r6494-derived-dcfd560` | Q | 6494 → **6493** | 6494 | FMM 6618 | Q,R,C | **record** (−1), exact |
| `derived/section13/5x7x13-r324-derived_dce-09ef78a` | Q | 324 → **322** | 324 | FMM 325, Perminov Z 325 | F3,Q,R,C | **record** (−2), exact |
| `derived/section15/2x12x15-r271-derived-09989b9` | Z | 271 → 267 | 270 (Q) | Perminov **Q 259**, Z 267 | F2,F3,Z,Q,R,C | below our held catalog only; ties Perminov's Z 267 |
| `derived/section16/2x11x16-r261-derived-6e4ddd8` | Q | 261 → 260 | 261 | Perminov **Q 254**, Z 259 | F2,F3,Q,R,C | below our held catalog only |
| `derived/section25/13x25x25-r4889-derived-1d81bf3` | F₂ | 4889 → 4887 | 4889 (F₂) | — | — | census only (mod 2): **not verified** (the merge op is characteristic 0) |

Side finding: the catalog holds ⟨2,12,15⟩ at 270 and ⟨2,11,16⟩ at 261 over ℚ while Perminov's
`status.json` lists 259 and 254 — a sync gap to look at (not investigated here).

**For the `product-merges` agent:** the five verified records register as
`MergeShared(…)` over the pin / stub (pins stay pins: the lineage atom is the `Upstream(…)` ref, no
coefficient is copied). The ⟨20,23,30⟩ one is the headline: a −18 record, valid over every field,
ternary, from a scheme we already pin. `discovery`: the merge is ours; the base is Zortex's /
Orly's / ours as named. Not registered here (this branch builds no op).

## Not computed

- 8,157 large derived stubs (replay cost): extend with `--sample-large`, or run the census inside the
  materialiser (the write-time funnel now stamps `mergeable_products` on every new stub).
- F₃-only schemes (no characteristic-3 census).
- Multi-layer merging (the census is one layer), and any coincidence reachable only after a flip
  or a de Groote transform — the SZ kin-row case, which by `AnalyzeFmmKinRows` has no manifest kin.
