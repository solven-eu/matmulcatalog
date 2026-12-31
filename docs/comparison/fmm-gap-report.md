# Catalog vs FMM-Lille digest — rank gaps

Pure data diff of `references/catalogs/fmm-lille-catalog.json` (FMM published NC ranks) vs our on-disk best (`FieldAwareLookup("R").findRank`). Non-trivial formats only.

- formats compared (we have a scheme): 5426
- **FMM strictly better than us: 13** (import/derive targets)
- we tie or beat FMM: 5413
- FMM has it, we have NOTHING: 0
- SKIPPED synthesized/unverified FMM bounds (empty page / HK-formula): 0

### split of the 13 FMM-better gaps by FMM provenance
- with a published REFERENCE (real import/cite targets): **2**
- NO reference = FMM-derived composition (re-derivable by us): **11**

## (A) FMM-better WITH a reference — published results to import (sorted by gap)

| shape | FMM | ours | gap | reference |
| --- | ---: | ---: | ---: | --- |
| ⟨2,13,13⟩ | 245 | 254 | 9 | Orly:2026aa |
| ⟨13,14,15⟩ | 1643 | 1644 | 1 | Sidebottom:2026aa |

## (B) FMM-better with NO reference — FMM-derived, re-derivable by us (sorted by gap)

| shape | FMM | ours | gap |
| --- | ---: | ---: | ---: |
| ⟨31,31,32⟩ | 14116 | 14180 | 64 |
| ⟨31,32,32⟩ | 14148 | 14180 | 32 |
| ⟨16,20,28⟩ | 4936 | 4960 | 24 |
| ⟨20,24,25⟩ | 6466 | 6474 | 8 |
| ⟨8,27,30⟩ | 3744 | 3750 | 6 |
| ⟨8,22,23⟩ | 2432 | 2436 | 4 |
| ⟨4,28,30⟩ | 2077 | 2079 | 2 |
| ⟨4,18,21⟩ | 974 | 975 | 1 |
| ⟨7,7,17⟩ | 572 | 573 | 1 |
| ⟨7,8,17⟩ | 635 | 636 | 1 |
| ⟨29,32,32⟩ | 14116 | 14117 | 1 |

## FMM lists a shape we have no scheme for (first 200 by size)

| shape | FMM |
| --- | ---: |
