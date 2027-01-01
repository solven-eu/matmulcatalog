# Catalog vs FMM-Lille digest — rank gaps

Pure data diff of `references/catalogs/fmm-lille-catalog.json` (FMM published NC ranks) vs our on-disk best (`FieldAwareLookup("R").findRank`). Non-trivial formats only.

- formats compared (we have a scheme): 5426
- **FMM strictly better than us: 6** (import/derive targets)
- we tie or beat FMM: 5420
- FMM has it, we have NOTHING: 0
- SKIPPED synthesized/unverified FMM bounds (empty page / HK-formula): 0

### split of the 6 FMM-better gaps by FMM provenance
- with a published REFERENCE (real import/cite targets): **0**
- NO reference = FMM-derived composition (re-derivable by us): **6**

## (A) FMM-better WITH a reference — published results to import (sorted by gap)

| shape | FMM | ours | gap | reference |
| --- | ---: | ---: | ---: | --- |

## (B) FMM-better with NO reference — FMM-derived, re-derivable by us (sorted by gap)

| shape | FMM | ours | gap |
| --- | ---: | ---: | ---: |
| ⟨31,31,32⟩ | 14116 | 14180 | 64 |
| ⟨31,32,32⟩ | 14148 | 14176 | 28 |
| ⟨16,20,28⟩ | 4936 | 4960 | 24 |
| ⟨20,24,25⟩ | 6466 | 6474 | 8 |
| ⟨8,27,30⟩ | 3744 | 3750 | 6 |
| ⟨4,18,21⟩ | 974 | 975 | 1 |

## FMM lists a shape we have no scheme for (first 200 by size)

| shape | FMM |
| --- | ---: |
