# Catalog vs FMM-Lille digest — rank gaps

Pure data diff of `references/catalogs/fmm-lille-catalog.json` (FMM published NC ranks) vs our on-disk best (`FieldAwareLookup("R").findRank`). Non-trivial formats only.

- formats compared (we have a scheme): 5426
- **FMM strictly better than us: 30** (import/derive targets)
- we tie or beat FMM: 5396
- FMM has it, we have NOTHING: 0
- SKIPPED synthesized/unverified FMM bounds (empty page / HK-formula): 0

### split of the 30 FMM-better gaps by FMM provenance
- with a published REFERENCE (real import/cite targets): **13**
- NO reference = FMM-derived composition (re-derivable by us): **17**

## (A) FMM-better WITH a reference — published results to import (sorted by gap)

| shape | FMM | ours | gap | reference |
| --- | ---: | ---: | ---: | --- |
| ⟨8,11,17⟩ | 961 | 976 | 15 | Sidebottom:2026aa |
| ⟨6,14,17⟩ | 914 | 926 | 12 | Sidebottom:2026aa |
| ⟨8,12,17⟩ | 1024 | 1035 | 11 | Sidebottom:2026aa |
| ⟨6,11,17⟩ | 717 | 727 | 10 | Sidebottom:2026aa |
| ⟨6,13,17⟩ | 850 | 860 | 10 | Sidebottom:2026aa |
| ⟨7,14,17⟩ | 1094 | 1102 | 8 | Sidebottom:2026aa |
| ⟨6,16,17⟩ | 1041 | 1048 | 7 | Sidebottom:2026aa |
| ⟨6,10,17⟩ | 653 | 658 | 5 | Sidebottom:2026aa |
| ⟨7,10,17⟩ | 788 | 792 | 4 | Sidebottom:2026aa |
| ⟨4,14,17⟩ | 642 | 645 | 3 | Sidebottom:2026aa |
| ⟨8,10,17⟩ | 880 | 882 | 2 | Sidebottom:2026aa |
| ⟨6,15,17⟩ | 979 | 980 | 1 | Sidebottom:2026aa |
| ⟨13,14,15⟩ | 1643 | 1644 | 1 | Sidebottom:2026aa |

## (B) FMM-better with NO reference — FMM-derived, re-derivable by us (sorted by gap)

| shape | FMM | ours | gap |
| --- | ---: | ---: | ---: |
| ⟨16,20,28⟩ | 4936 | 4960 | 24 |
| ⟨22,30,30⟩ | 10534 | 10555 | 21 |
| ⟨16,20,29⟩ | 5256 | 5272 | 16 |
| ⟨21,28,32⟩ | 10134 | 10143 | 9 |
| ⟨20,24,25⟩ | 6466 | 6474 | 8 |
| ⟨8,27,30⟩ | 3744 | 3750 | 6 |
| ⟨7,9,25⟩ | 1020 | 1022 | 2 |
| ⟨11,16,32⟩ | 3371 | 3373 | 2 |
| ⟨11,18,22⟩ | 2642 | 2644 | 2 |
| ⟨7,7,17⟩ | 572 | 573 | 1 |
| ⟨7,8,17⟩ | 635 | 636 | 1 |
| ⟨7,9,19⟩ | 779 | 780 | 1 |
| ⟨9,19,25⟩ | 2541 | 2542 | 1 |
| ⟨11,11,17⟩ | 1313 | 1314 | 1 |
| ⟨11,13,13⟩ | 1204 | 1205 | 1 |
| ⟨13,14,19⟩ | 2141 | 2142 | 1 |
| ⟨13,14,29⟩ | 3181 | 3182 | 1 |

## FMM lists a shape we have no scheme for (first 200 by size)

| shape | FMM |
| --- | ---: |
