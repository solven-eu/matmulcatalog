# Explicit files whose lineage replays to other content (2026-12-25)

Catalog: schemes `master` 74fabefe (the #100 freeze, schemes#15), code `freeze-moving-leaves`.
Tool: `docs.verify.ReplayExplicitLineages` (read-only). For every **explicit** scheme file (matrices
AND a lineage, bilinear, not complex) it replays the lineage with today's `LineageReplayer`, orients
the result to the file's declared shape and compares content hash and rank with the stored matrices.

```bash
MAVEN_OPTS="-Xmx12g -XX:+HeapDumpOnOutOfMemoryError -XX:HeapDumpPath=target/oom-dumps/" \
  mvn -q -ntp exec:java -Dexec.mainClass=eu.solven.matmul.docs.verify.ReplayExplicitLineages \
  -Dexec.args="--out=target/explicit-replay.tsv"
```

(~40 s on 12 cores. The 14 Rosowski-2019 Thm 2 files are commutative / non-bilinear and are skipped.)

## Counts (1 274 explicit files with a lineage)

| class | count | meaning |
|---|---|---|
| SAME | 1 017 | replays to the file's own matrices (content hash equal) |
| SAME_RANK | 147 | other content, same rank |
| BETTER | 100 | replays **below** the stored rank, but not below the catalog-best of any field the replay is valid over |
| BETTER, record | 1 (+1 refuted) | below the catalog-best of a field: F₃⟨13,13,16⟩ (see below) |
| WORSE | 2 | replays **above** the stored rank |
| FAILS | 6 | does not replay |

So 251 files (147 + 102 + 2) hold matrices that no longer match their lineage. That is close to the 247
of the earlier simulation (147 same rank, 98 better, 2 worse); the #100 freeze's 226 `NOT_REPRODUCIBLE`
are a subset (the freeze only replays files that had something to freeze).

**Nothing in the catalog is wrong because of this.** The stored matrices are what the lookup serves
and what `VerifyAllSchemes` checks; the lineage of an explicit file is provenance. What drifted is the
provenance: it no longer describes these matrices.

## Why they drift

Per row, the moving parts the lineage still holds (the `cause` column of the TSV):

| moving part | rows (of 251 non-SAME, non-FAILS) |
|---|---|
| a legacy filename stem (`2x6x8-r75-perminov_Z-b661843`) that resolves to the shape's catalog-best, and the best is now another file | 185 |
| a `Recombination` node: its sub-blocks resolve to the catalog-best of the day, its recorded `leaves` are ignored (`LineageReplayer.applyRecomb`) | 168 (104 of them with a moved stem too) |
| an unpinned `SerendipitousProduct` (its inner blocks resolve to the best of the day; #100 pins them only when the replay matches the file) | 3 |
| a pin on a stub whose own lineage moved | 1 |
| of which neither a stem nor a Recombination: the SerendipitousProduct alone | 2 (⟨14,14,14⟩ 1744 → 1732, ⟨14,15,14⟩ same rank) |

The stems moved mostly because of the Orly 2026 ⟨2,m,n⟩ import (schemes#11/#12): 24 rows stand on
`2x6x8-r75-perminov_Z` (now `2x6x8-r74-orly_2026`), 15 on `2x7x7-r76-perminov_Z` (now r75 Orly),
7 on `2x8x8-r100-hk71` (now r96 Orly), 6 on `2x9x10-r140-hk71` (now r134 Orly), … The #100 freeze could
not pin those stems: it accepts a frozen lineage for an explicit file only if it replays to the file's
own matrices, and the stem already resolved to a better scheme.

The two WORSE rows have the same cause in the other direction: their Recombination base is the legacy
ref `ext[2x4x4-r26-hk71-8cad2d9.json] / <…>=26 :: CANONICAL`, which now resolves to
`2x4x4-r26-alphatensor_Z-8e5986a`: same rank, different matrices, so different sub-block shapes after
the base's U/V/W, and the recombination prices 18–20 products more.

| shape | file | stored r | replay r |
|---|---|---|---|
| ⟨11,14,16⟩ | `derived/section16/11x14x16-r1548-derived-a776e9b.json` | 1 548 | 1 566 |
| ⟨8,15,16⟩ | `derived/section16/8x15x16-r1198-derived-f738d77.json` | 1 198 | 1 218 |

FAILS (6): four `winograd-1971-7mult` refs (a leaf name nothing resolves any more: `known/section2/
2x2x2-r7-winograd_1971-511df05`, `winograd_1971-2x2x2_m7_a24`, `solven_winograd_cousin_axflip1-2x2x2_m7_a24`,
`curated/section2/2x2x2-r7-solven_winograd_cousin_axflip1-cb16ec6`), and two dangling pins
(`8x8x8-r329-derived-6ef78c1` → `2x2x2@89207d8`, `16x16x16-r2209-derived-d9d28d8` → `4x4x4@258e5b7`; the
replayer refuses a shape-best substitution and says to run `RepinDanglingLineageRefs`).

## Records

The record test compares the replay rank with the catalog-best of each field the **replayed** scheme is
exactly valid over (`NarrowFields.verifyFields`: Z-exact ⇒ every field; else Q exactness, then F₂ / F₃
reduction checked one by one). The catalog-best per field is the lowest `m` among the non-commutative
files whose `fields[]` names that field.

1. **F₃⟨13,13,16⟩: 1 704 → 1 703 (new record).** `13x13x16-r1709-derived-c95de64` (explicit) is
   `R[2x2x2; 7,6 | 7,6 | 8,8]`; today its sub-blocks resolve to `7x7x8-r274-orly_2026_r01_r10`
   (Upstream pin, Q, F₃-valid), `6x7x8-r238-perminov_ZT` and `6x6x8-r203-derived` (2x2x2 ⊗ 3x3x4), and
   the build has rank 1 703, exact over Q and reducing mod 3 (valid over F₃, Q, R, C; not Z, not F₂). The
   previous F₃ best was `13x13x16-r1704-perminov_Q` (F₃-valid). The Q/R best stays 1 693
   (`orly_2026-3c4ae8b`, checked with `ProbeFieldsOf`: exactly valid over Q, R, C only). Registered as
   `derived/section16/13x13x16-r1703-derived-c1a2e15.json` (stub, lineage born frozen: the Recombination's
   `leaves` are the three exact pins above, one per oriented sub-block shape, so a leaf-honouring
   replay rebuilds it bit-for-bit; checked with the freeze-recombination-leaves replayer too).
   Tool: `docs.migrate.MaterialiseExplicitLineageRecords`. Tier: **bound** (a construction; no
   F₃ lower bound near it).
2. F₃⟨2,11,16⟩: 274 → 263 looked like a record against the F₃ best 264 (`perminov_Z`), but
   `2x11x16-r261-derived-6e4ddd8` (stamped `[Q,R,C]`) is exactly valid over F₂ and F₃ too
   (`docs.explore.ProbeFieldsOf`). Not a record. Side finding: at dims > 10 `NarrowFields` widens F₂/F₃
   mechanically from the base tag and never verifies, so Q schemes with odd denominators can sit
   without their F₂/F₃ tags. A per-field best computed from `fields[]` is then an over-estimate for
   F₂/F₃ (false record candidates, never missed ones).

No other BETTER row beats a catalog-best: the replays rebuild what the catalog already holds through
other derivations (e.g. ⟨2,8,10⟩ 126 → 125 against a best of 120).

## Not done (deliberately)

- No explicit file was changed or deleted. Two repairs are possible, both outside this PR:
  re-pointing a drifted lineage to what produced its matrices (the leaves as of the file's write; not
  recoverable from the catalog alone for stems that resolve to the best of the day), or replacing the
  lineage-carrying explicit file by a stub of the better replay (the catalog already has a better
  scheme at each of the 100 BETTER shapes).
- Freezing the Recombination sub-blocks catalog-wide is the freeze-recombination-leaves branch.

# Stubs that replay off their recorded rank

`RestampStubRanks --direction=all` (dry run, whole catalog: 16 575 stubs, ~55 min) finds **75**
drifted stubs, not the 13 the #100 freeze reported (the freeze only replays stubs that still had a
moving leaf; the other 62 were `ALREADY_FROZEN` by its leaf test, yet a `Recombination` in them or in a
pinned ancestor stub still resolves its sub-blocks to the catalog-best of the day). 74 replay **below**
their recorded `m` (loose), 1 above (over-claim: `26x28x32-r12219-derived-3cb87d7`).

I replayed each once more with the
leaf-honouring `applyRecomb` of the freeze-recombination-leaves branch (its uncommitted working tree,
applied to a scratch copy of this branch; that branch is not touched):

| under the leaf-honouring replay | stubs | what it means |
|---|---|---|
| replays to its recorded `m` | 21 (7 of them to the stamped hash too) | the drift is only the legacy sub-block resolution; the stub is honest once leaves are honoured |
| replays above its recorded `m` (+1 … +414) | 49 | their recorded leaves are older / worse than what the stamp was taken from; today's legacy replay is the only state at or below `m` |
| replays below its recorded `m`, same rank as the legacy replay | 5 | both replayers agree on the lower rank |

For the 70 first rows the two replayers give different ranks, so a `Recombination` on the stub's
replay path (its own or a pinned ancestor stub's) is what moved.

So I restamped only the 54 whose lower rank does not depend on which replayer runs
(`--direction=loose --files=<54>`, two options added to `RestampStubRanks`), and left alone:

- the 21 that return to their recorded `m` under leaf-honouring: restamping them to today's legacy
  rank would turn them into over-claims the day leaves are honoured, unless the freeze pins the legacy
  state first. They are honest-loose under today's replayer.
- `26x28x32-r12219-derived-3cb87d7` (over-claim under today's replayer, 12219 → 12222).

**Warning for freeze-recombination-leaves:** the 49 "above" stubs (now restamped) are over-claims under
the leaf-honouring replay unless that branch's `FreezeLineageLeaves` pins the *legacy* resolution
(`replayRecordingLegacy` → `leavesOf`) of every Recombination they descend through before the replay
switches. Run `VerifySchemes --check=rank` on them after that freeze.

## `26x28x32-r12219-derived-3cb87d7` (recorded 12219, replays 12222)

`Project(27x28x32@8b72e32, drop n-row 22)`. The parent `27x28x32-r12342-derived-8b72e32` is a stub:
`ConcatCols(R[2x4x4ᵀ; 7,7,7,6 | 7,7,7,7 | 2,2], Project(27x28x29@1457a76))`. Replayed today, the parent
has the same rank 12342 but other matrices (`7e6e540`, not its stamped `8b72e32`); the right block
`27x28x29@1457a76` is stable. The Recombination's sub-blocks are ⟨7,7,2⟩ / ⟨6,7,2⟩ (and their
orientations); its recorded leaves are `OrientAs(7,7,2, mpn, 2x7x7@0328f2c)` and
`OrientAs(6,7,2, mpn, 2x6x7@498433d)`, but today's replay ignores the leaves and resolves each block to
the shape's catalog-best: same ranks, other matrices or another orientation of a shape with two equal
axes. The projection of the parent then removes 3 fewer products (123 → 120).

With the leaf-honouring replay, the parent replays to its stamped `8b72e32` and the stub to its stamped
`3cb87d7` at 12219: the recorded leaves are exactly "what made 12219". No file change can express that
under today's replayer (it ignores the leaves), so the repair is the freeze-recombination-leaves branch.
Its freeze must keep these leaves (they already describe the blocks) rather than re-pin the legacy state,
or it would lock in 12222. Not restamped here.

## The restamp (54 stubs) and the records it exposes

`RestampStubRanks --direction=loose --files=target/restamp-selected.txt --execute`: 54 stubs rewritten
at their replayed rank (same lineage, fields capped at the lineage floor, provenance keys carried), 0
duplicates, 0 failed; 61 pins on the old hashes re-pointed; 54 stale files deleted.

22 shapes get a better Q (and R, C) rank than any file held before. Each is a **bound** (a
construction; the replay of a lineage already in the catalog), not an optimum. (The restamp also made
⟨3,22,24⟩ 1158 look like an F₂ record over the Z/F₂ best 1159: it is not. `RestampStubRanks` keeps the
old claim capped at the lineage floor, the restamped stub kept `F2`, but its replay has even
denominators; it is exactly valid over F₃, Q, R, C only and the F₃/Q best is 1133. `VerifySchemes
--check=rank` flagged it. Its `fields[]` were set to the exactly verified `[F3, Q, R, C]`
(`NarrowFields --verify-listed --exact`, a mode added for this), and all 54 restamped stubs were checked
for coefficient representability (`NarrowFields --verify-listed`, exact for a Q-exact scheme): no other
over-claim. `RestampStubRanks` now narrows the carried claim to the replayed coefficients
(`SchemeIO.narrowFieldsToCoefficients`; guard `TestRestampStubRanks`).)

| shape | field | before → after | stub |
|---|---|---|---|
| ⟨12,28,29⟩ | Q (R, C) | 5437 → 5426 | `12x28x29-r5426-derived-2c70a44.json` |
| ⟨20,22,26⟩ | Q (R, C) | 6186 → 6172 | `20x22x26-r6172-derived-4ec481e.json` |
| ⟨20,23,28⟩ | Q (R, C) | 7053 → 7027 | `20x23x28-r7027-derived-6327827.json` |
| ⟨21,22,24⟩ | Q (R, C) | 5784 → 5777 | `21x22x24-r5777-derived-8b7a5ee.json` |
| ⟨21,22,25⟩ | Q (R, C) | 6108 → 6095 | `21x22x25-r6095-derived-59c21d5.json` |
| ⟨21,22,26⟩ | Q (R, C) | 6234 → 6219 | `21x22x26-r6219-derived-6039b65.json` |
| ⟨21,23,26⟩ | Q (R, C) | 6785 → 6771 | `21x23x26-r6771-derived-aa3b83e.json` |
| ⟨21,23,27⟩ | Q (R, C) | 7123 → 7109 | `21x23x27-r7109-derived-745d30c.json` |
| ⟨21,23,28⟩ | Q (R, C) | 7109 → 7081 | `21x23x28-r7081-derived-03e6284.json` |
| ⟨21,23,29⟩ | Q (R, C) | 7669 → 7655 | `21x23x29-r7655-derived-11f06d6.json` |
| ⟨21,23,30⟩ | Q (R, C) | 7877 → 7863 | `21x23x30-r7863-derived-26d0b0e.json` |
| ⟨21,23,31⟩ | Q (R, C) | 8050 → 8036 | `21x23x31-r8036-derived-a4f94cb.json` |
| ⟨21,24,26⟩ | Q (R, C) | 7072 → 7065 | `21x24x26-r7065-derived-d52c340.json` |
| ⟨21,24,28⟩ | Q (R, C) | 7584 → 7577 | `21x24x28-r7577-derived-520a2f6.json` |
| ⟨21,25,26⟩ | Q (R, C) | 7462 → 7449 | `21x25x26-r7449-derived-e197b64.json` |
| ⟨21,26,26⟩ | Q (R, C) | 7656 → 7641 | `21x26x26-r7641-derived-48d7f76.json` |
| ⟨22,28,29⟩ | Q (R, C) | 9637 → 9593 | `22x28x29-r9593-derived-88328e4.json` |
| ⟨22,29,31⟩ | Q (R, C) | 10610 → 10608 | `22x29x31-r10608-derived-98a4446.json` |
| ⟨23,23,26⟩ | Q (R, C) | 7108 → 7050 | `23x23x26-r7050-derived-ccfadd3.json` |
| ⟨23,23,28⟩ | Q (R, C) | 7662 → 7624 | `23x23x28-r7624-derived-e236926.json` |
| ⟨23,29,30⟩ | Q (R, C) | 10707 → 10661 | `23x29x30-r10661-derived-80a2325.json` |
| ⟨26,31,32⟩ | Q (R, C) | 13170 → 13156 | `26x31x32-r13156-derived-67a36a1.json` |

**Caveat (load-bearing).** All 22 Q records are among the 49 stubs that replay *above* their old
recorded `m` under the leaf-honouring replay (e.g. ⟨23,23,26⟩ 7 574 there, 7 050 today). Their content
is today's legacy resolution of a `Recombination` (theirs or a pinned ancestor's). They are records
under the replayer that ships today, and they stay records only if freeze-recombination-leaves pins
that legacy resolution before it starts honouring leaves. Until then they are moving records:
`VerifySchemes --check=rank` on these shapes is the check to run after any catalog change.

## Full lists

Generated from `target/explicit-replay.tsv` (columns: class, file, shape, stored r, replay r, stored
hash7, replay hash7, stored fields, replay fields + per-field best for BETTER rows, moving parts).

### BETTER below a stamped field best (2: ⟨13,13,16⟩ is the F₃ record; ⟨2,11,16⟩ is refuted, see Records)

Causes: 1× Recombination sub-blocks, 1× moved leaf

| shape | file | stored r | replay r | stored → replay hash | fields (stored) | best per field (replay-valid fields) | moving part(s) |
|---|---|---|---|---|---|---|---|
| 2x11x16 | `2x11x16-r274-derived-cad1471.json` | 274 | 263 | cad1471 → 196d1b7 | F2,F3,Z,Q,R,C | F3,Q,R,C; best F3=264,Q=261,R=261 | `2x4x11-r70-perminov_ZT-0ae9c5e` → `2x4x11-r70-mizar107_2026-a786a03`; `2x11x12-r204-hk71-0a11433` → `2x11x12-r193-orly_2026-08cb5e7` |
| 13x13x16 | `13x13x16-r1709-derived-c95de64.json` | 1709 | 1703 | c95de64 → c1a2e15 | F3,Q,R,C | F3,Q,R,C; best F3=1704,Q=1693,R=1693 | Recombination |

### BETTER (100)

Causes: 59× moved leaf, 35× Recombination sub-blocks + moved leaf, 3× Recombination sub-blocks, 1× unpinned SerendipitousProduct, 1× Recombination sub-blocks + moved leaf + unpinned SerendipitousProduct, 1× moved leaf + pin on a stub

| shape | file | stored r | replay r | stored → replay hash | fields (stored) | best per field (replay-valid fields) | moving part(s) |
|---|---|---|---|---|---|---|---|
| 2x16x16 | `2x16x16-r398-derived-515d607.json` | 398 | 377 | 515d607 → d153134 | F3,Q,R,C | F3,Q,R,C; best F3=366,Q=366,R=366 | Recombination; `2x4x11-r70-perminov_ZT-0ae9c5e` → `2x4x11-r70-mizar107_2026-a786a03`; `2x12x16-r296-hk71-aba448e` → `2x12x16-r275-orly_2026-5e8c3fd` |
| 14x14x16 | `14x14x16-r1894-derived-a1602d4.json` | 1894 | 1873 | a1602d4 → e67bf71 | F3,Q,R,C | F3,Q,R,C; best F3=1873,Q=1866,R=1866 | `2x14x14-r301-hk71-c7474bb` → `2x14x14-r280-orly_2026-5b89e77`; pin-on-stub 14x14x14@94d2a222bc89d8b60b3fb0bd84f2029f3f23bac2d3fadd889502482823a456a0 |
| 2x15x16 | `2x15x16-r373-derived-68a8bfa.json` | 373 | 358 | 68a8bfa → c48aa7c | Q,R,C | Q,R,C; best Q=343,R=343 | Recombination; `2x11x15-r255-hk71-0bdb2fb` → `2x11x15-r240-orly_2026-f0b29bb` |
| 2x15x15 | `2x15x15-r351-derived-2fd354e.json` | 351 | 336 | 2fd354e → d2e271e | Q,R,C | Q,R,C; best Q=322,R=322 | Recombination; `2x4x11-r70-perminov_ZT-0ae9c5e` → `2x4x11-r70-mizar107_2026-a786a03`; `2x11x15-r255-hk71-0bdb2fb` → `2x11x15-r240-orly_2026-f0b29bb` |
| 12x13x14 | `12x13x14-r1385-derived-899ee0e.json` | 1385 | 1370 | 899ee0e → 29e1961 | Q,R,C | F3,Q,R,C; best F3=1352,Q=1352,R=1352 | `2x12x13-r241-hk71-0aeffee` → `2x12x13-r228-orly_2026-c5ca3fd`; `12x12x13-r1144-perminov_Q-751608b` → `12x12x13-r1142-orly_2026-d02c6c3` |
| 2x14x16 | `2x14x16-r348-derived-1e8d92a.json` | 348 | 336 | 1e8d92a → 4ba4afc | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=331,F3=320,Z=331,Q=320,R=320 | `2x11x14-r238-hk71-a76c4f7` → `2x11x14-r226-orly_2026-738992f` |
| 14x14x14 | `14x14x14-r1744-derived-f455981.json` | 1744 | 1732 | f455981 → 26a2e8d | F3,Q,R,C | F3,Q,R,C; best F3=1593,Q=1586,R=1586 | unpinned SP |
| 2x13x16 | `2x13x16-r323-derived-f63f076.json` | 323 | 312 | f63f076 → e92719c | F2,F3,Z,Q,R,C | F2,Q,R,C; best F2=305,Q=297,R=297 | Recombination; `2x11x13-r221-hk71-bc65a68` → `2x11x13-r210-orly_2026-ffde6d8` |
| 2x12x16 | `2x12x16-r298-derived-fa07385.json` | 298 | 287 | fa07385 → 9089d94 | F2,F3,Z,Q,R,C | F3,Q,R,C; best F3=275,Q=275,R=275 | `2x11x12-r204-hk71-0a11433` → `2x11x12-r193-orly_2026-08cb5e7` |
| 2x14x15 | `2x14x15-r327-derived-f388ab3.json` | 327 | 316 | f388ab3 → 8ad3208 | F2,F3,Z,Q,R,C | F2,Q,R,C; best F2=301,Q=301,R=301 | `2x10x14-r217-hk71-0e3de9c` → `2x10x14-r206-orly_2026-4f58d6c` |
| 2x13x15 | `2x13x15-r304-derived-78bbb86.json` | 304 | 293 | 78bbb86 → dad6502 | F3,Q,R,C | Q,R,C; best Q=279,R=279 | Recombination; `2x11x13-r221-hk71-bc65a68` → `2x11x13-r210-orly_2026-ffde6d8` |
| 11x12x14 | `11x12x14-r1172-derived-e2b8070.json` | 1172 | 1161 | e2b8070 → a80ca96 | Q,R,C | F3,Q,R,C; best F3=1138,Q=1138,R=1138 | `2x11x12-r204-hk71-0a11433` → `2x11x12-r193-orly_2026-08cb5e7` |
| 2x12x15 | `2x12x15-r280-derived-4216cb0.json` | 280 | 270 | 4216cb0 → f6d00e0 | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=270,F3=270,Z=270,Q=270,R=270 | `2x10x12-r186-hk71-8fc229b` → `2x10x12-r176-orly_2026-a0dd674` |
| 5x14x16 | `5x14x16-r768-derived-d6fe703.json` | 768 | 759 | d6fe703 → d19c882 | F3,Q,R,C | F3,Q,R,C; best F3=759,Q=759,R=759 | Recombination; `2x7x8-r88-hk71-e1caeb7` → `2x7x8-r85-orly_2026-afb2df0` |
| 2x11x15 | `2x11x15-r257-derived-9150cbf.json` | 257 | 248 | 9150cbf → 7110cb4 | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=248,F3=248,Z=248,Q=240,R=240 | `2x4x11-r70-perminov_ZT-0ae9c5e` → `2x4x11-r70-mizar107_2026-a786a03`; `2x11x11-r187-hk71-cc5a294` → `2x11x11-r178-orly_2026-ba08fa6` |
| 2x11x14 | `2x11x14-r241-derived-d5c7118.json` | 241 | 232 | d5c7118 → 6c6d8a4 | F2,F3,Z,Q,R,C | F3,Q,R,C; best F3=226,Q=226,R=226 | `2x4x11-r70-perminov_ZT-0ae9c5e` → `2x4x11-r70-mizar107_2026-a786a03`; `2x10x11-r171-hk71-e6d04d6` → `2x10x11-r162-orly_2026-645e983` |
| 2x9x16 | `2x9x16-r225-derived-f5488c9.json` | 225 | 217 | f5488c9 → dd41e70 | F2,F3,Z,Q,R,C | F2,Q,R,C; best F2=213,Q=213,R=213 | `2x7x9-r99-hk71-07c7ab4` → `2x7x9-r96-orly_2026-b12c3d7`; `2x9x9-r126-hk71-1e432f3` → `2x9x9-r121-orly_2026-f233ae8` |
| 2x12x14 | `2x12x14-r262-derived-9ad1aa0.json` | 262 | 254 | 9ad1aa0 → a59c44c | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=253,F3=253,Z=253,Q=252,R=252 | `2x9x12-r168-hk71-1e99416` → `2x9x12-r160-orly_2026-67d65e7` |
| 2x10x16 | `2x10x16-r249-derived-d688e5d.json` | 249 | 242 | d688e5d → 0435edb | F2,F3,Z,Q,R,C | F3,Q,R,C; best F3=234,Q=234,R=234 | `2x10x10-r155-hk71-177ef8b` → `2x10x10-r148-orly_2026-7054156` |
| 2x9x15 | `2x9x15-r212-derived-c6886b7.json` | 212 | 205 | c6886b7 → be781b5 | F3,Q,R,C | F3,Q,R,C; best F3=205,Q=200,R=200 | `2x9x11-r154-hk71-6bd7856` → `2x9x11-r147-orly_2026-f9dc238` |
| 2x10x15 | `2x10x15-r234-derived-3000170.json` | 234 | 227 | 3000170 → 75a40de | F3,Q,R,C | F3,Q,R,C; best F3=221,Q=220,R=220 | Recombination; `2x10x10-r155-hk71-177ef8b` → `2x10x10-r148-orly_2026-7054156` |
| 4x14x14 | `4x14x14-r532-derived-35f2e33.json` | 532 | 525 | 35f2e33 → 187f2f0 | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=525,F3=521,Z=525,Q=521,R=521 | `2x7x7-r76-perminov_Z-f028f76` → `2x7x7-r75-orly_2026-0328f2c` |
| 2x10x14 | `2x10x14-r219-derived-9924050.json` | 219 | 212 | 9924050 → 50087d4 | F3,Q,R,C | F3,Q,R,C; best F3=211,Q=206,R=206 | `2x10x10-r155-hk71-177ef8b` → `2x10x10-r148-orly_2026-7054156` |
| 2x11x13 | `2x11x13-r224-derived-be28c94.json` | 224 | 217 | be28c94 → 1e938f4 | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=210,F3=217,Z=217,Q=210,R=210 | `2x4x11-r70-perminov_ZT-0ae9c5e` → `2x4x11-r70-mizar107_2026-a786a03`; `2x9x11-r154-hk71-6bd7856` → `2x9x11-r147-orly_2026-f9dc238` |
| 8x16x2 | `8x16x2-r200-derived-7e666cb.json` | 200 | 194 | 7e666cb → 41961e2 | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=191,F3=191,Z=191,Q=191,R=191 | `2x6x8-r75-perminov_Z-b661843` → `2x6x8-r74-orly_2026-c299d3c`; `2x8x10-r125-hk71-ce1a36c` → `2x8x10-r120-orly_2026-9e287b4` |
| 2x8x16 | `2x8x16-r200-derived-bc354c2.json` | 200 | 194 | bc354c2 → 7972ab5 | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=191,F3=191,Z=191,Q=191,R=191 | `2x6x8-r75-perminov_Z-b661843` → `2x6x8-r74-orly_2026-c299d3c`; `2x8x10-r125-hk71-ce1a36c` → `2x8x10-r120-orly_2026-9e287b4` |
| 9x10x14 | `9x10x14-r808-derived-47442ac.json` | 808 | 802 | 47442ac → 35b9912 | Q,R,C | F3,Q,R,C; best F3=802,Q=802,R=802 | `2x9x10-r140-hk71-433453b` → `2x9x10-r134-orly_2026-5e2f2fa` |
| 2x9x14 | `2x9x14-r198-derived-d6e0288.json` | 198 | 192 | d6e0288 → ddc5156 | F3,Q,R,C | F3,Q,R,C; best F3=187,Q=187,R=187 | `2x9x10-r140-hk71-433453b` → `2x9x10-r134-orly_2026-5e2f2fa` |
| 14x9x10 | `14x9x10-r808-derived-bc47874.json` | 808 | 802 | bc47874 → ee5e36c | Q,R,C | F3,Q,R,C; best F3=802,Q=802,R=802 | `2x9x10-r140-hk71-433453b` → `2x9x10-r134-orly_2026-5e2f2fa` |
| 14x10x9 | `14x10x9-r808-derived-b96715b.json` | 808 | 802 | b96715b → 4ba19e8 | Q,R,C | F3,Q,R,C; best F3=802,Q=802,R=802 | `2x9x10-r140-hk71-433453b` → `2x9x10-r134-orly_2026-5e2f2fa` |
| 10x9x14 | `10x9x14-r808-derived-4f6d61f.json` | 808 | 802 | 4f6d61f → aeaf194 | Q,R,C | F3,Q,R,C; best F3=802,Q=802,R=802 | `2x9x10-r140-hk71-433453b` → `2x9x10-r134-orly_2026-5e2f2fa` |
| 2x10x13 | `2x10x13-r204-derived-9c3d95b.json` | 204 | 198 | 9c3d95b → a43984f | F3,Q,R,C | F3,Q,R,C; best F3=192,Q=192,R=192 | `2x9x10-r140-hk71-433453b` → `2x9x10-r134-orly_2026-5e2f2fa` |
| 11x12x13 | `11x12x13-r1100-derived-4ab2243.json` | 1100 | 1094 | 4ab2243 → 9dfa02d | Q,R,C | F3,Q,R,C; best F3=1058,Q=1058,R=1058 | `4x11x12-r362-perminov_Q-b4c8311` → `4x11x12-r356-orly_2026-4300cc7` |
| 8x15x2 | `8x15x2-r188-derived-e9b5592.json` | 188 | 183 | e9b5592 → c0eff52 | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=179,F3=179,Z=179,Q=179,R=179 | `2x8x10-r125-hk71-ce1a36c` → `2x8x10-r120-orly_2026-9e287b4` |
| 2x8x15 | `2x8x15-r188-derived-f692f7d.json` | 188 | 183 | f692f7d → 04963b9 | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=179,F3=179,Z=179,Q=179,R=179 | `2x8x10-r125-hk71-ce1a36c` → `2x8x10-r120-orly_2026-9e287b4` |
| 9x9x14 | `9x9x14-r726-derived-c63809b.json` | 726 | 721 | c63809b → d848c81 | F3,Q,R,C | F3,Q,R,C; best F3=720,Q=720,R=720 | Recombination; `2x9x9-r126-hk71-1e432f3` → `2x9x9-r121-orly_2026-f233ae8` |
| 8x14x2 | `8x14x2-r175-derived-825e3ee.json` | 175 | 170 | 825e3ee → 6cfcdf6 | F2,F3,Z,Q,R,C | F3,Q,R,C; best F3=167,Q=167,R=167 | `2x6x8-r75-perminov_Z-b661843` → `2x6x8-r74-orly_2026-c299d3c`; `2x8x8-r100-hk71-1fe5b7a` → `2x8x8-r96-orly_2026-fd9722e` |
| 2x8x14 | `2x8x14-r175-derived-28422b2.json` | 175 | 170 | 28422b2 → 30c1273 | F2,F3,Z,Q,R,C | F3,Q,R,C; best F3=167,Q=167,R=167 | `2x6x8-r75-perminov_Z-b661843` → `2x6x8-r74-orly_2026-c299d3c`; `2x8x8-r100-hk71-1fe5b7a` → `2x8x8-r96-orly_2026-fd9722e` |
| 2x9x13 | `2x9x13-r184-derived-9e930c5.json` | 184 | 179 | 9e930c5 → adb3a11 | F3,Q,R,C | F3,Q,R,C; best F3=174,Q=174,R=174 | `2x9x9-r126-hk71-1e432f3` → `2x9x9-r121-orly_2026-f233ae8` |
| 2x9x12 | `2x9x12-r171-derived-af04eda.json` | 171 | 166 | af04eda → 678e17c | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=160,F3=160,Z=160,Q=160,R=160 | `2x9x9-r126-hk71-1e432f3` → `2x9x9-r121-orly_2026-f233ae8` |
| 7x8x16 | `7x8x16-r603-derived-005f336.json` | 603 | 599 | 005f336 → 3608df9 | F3,Q,R,C | Q,R,C; best Q=598,R=598 | Recombination |
| 4x11x16 | `4x11x16-r489-derived-cd4c659.json` | 489 | 485 | cd4c659 → 73b6326 | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=474,F3=474,Z=474,Q=474,R=474 | Recombination; `2x6x8-r75-perminov_Z-b661843` → `2x6x8-r74-orly_2026-c299d3c` |
| 2x7x16 | `2x7x16-r175-derived-314410b.json` | 175 | 171 | 314410b → 16a7b76 | F2,F3,Z,Q,R,C | F2,Q,R,C; best F2=168,Q=168,R=168 | `2x7x7-r76-perminov_Z-f028f76` → `2x7x7-r75-orly_2026-0328f2c`; `2x7x9-r99-hk71-07c7ab4` → `2x7x9-r96-orly_2026-b12c3d7` |
| 7x15x2 | `7x15x2-r164-derived-241c54e.json` | 164 | 160 | 241c54e → 09595e5 | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=159,F3=158,Z=159,Q=158,R=158 | Recombination; `2x7x8-r88-hk71-e1caeb7` → `2x7x8-r85-orly_2026-afb2df0` |
| 2x7x15 | `2x7x15-r164-derived-b3cfed5.json` | 164 | 160 | b3cfed5 → e69838e | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=159,F3=158,Z=159,Q=158,R=158 | `2x7x7-r76-perminov_Z-f028f76` → `2x7x7-r75-orly_2026-0328f2c`; `2x7x8-r88-hk71-e1caeb7` → `2x7x8-r85-orly_2026-afb2df0` |
| 8x14x13 | `8x14x13-r944-derived-69a52fb.json` | 944 | 940 | 69a52fb → 926d595 | Q,R,C | F3,Q,R,C; best F3=929,Q=929,R=929 | `2x8x8-r100-hk71-1fe5b7a` → `2x8x8-r96-orly_2026-fd9722e` |
| 8x13x14 | `8x13x14-r944-derived-b44656a.json` | 944 | 940 | b44656a → ccdcd20 | Q,R,C | F3,Q,R,C; best F3=929,Q=929,R=929 | `2x8x8-r100-hk71-1fe5b7a` → `2x8x8-r96-orly_2026-fd9722e` |
| 4x11x14 | `4x11x14-r429-derived-43d8f32.json` | 429 | 425 | 43d8f32 → c18b769 | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=425,F3=425,Z=425,Q=425,R=425 | Recombination; `2x6x7-r66-perminov_ZT-ed57436` → `2x6x7-r65-orly_2026-cd1e859` |
| 2x14x14 | `2x14x14-r304-derived-4d7ce9b.json` | 304 | 300 | 4d7ce9b → 043d1b2 | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=280,F3=280,Z=296,Q=280,R=280 | `2x7x7-r76-perminov_Z-f028f76` → `2x7x7-r75-orly_2026-0328f2c` |
| 8x2x13 | `8x2x13-r163-derived-bbfcc08.json` | 163 | 159 | bbfcc08 → 7eff1a8 | F2,F3,Z,Q,R,C | F3,Q,R,C; best F3=159,Q=156,R=156 | `2x8x8-r100-hk71-1fe5b7a` → `2x8x8-r96-orly_2026-fd9722e` |
| 8x13x2 | `8x13x2-r163-derived-3c5e01a.json` | 163 | 159 | 3c5e01a → b74dc77 | F2,F3,Z,Q,R,C | F3,Q,R,C; best F3=159,Q=156,R=156 | `2x8x8-r100-hk71-1fe5b7a` → `2x8x8-r96-orly_2026-fd9722e` |
| 2x8x13 | `2x8x13-r163-derived-467c326.json` | 163 | 159 | 467c326 → b65a99f | F2,F3,Z,Q,R,C | F3,Q,R,C; best F3=159,Q=156,R=156 | `2x8x8-r100-hk71-1fe5b7a` → `2x8x8-r96-orly_2026-fd9722e` |
| 5x12x16 | `5x12x16-r657-derived-4fcc080.json` | 657 | 654 | 4fcc080 → 247eaef | F3,Q,R,C | F3,Q,R,C; best F3=647,Q=647,R=647 | Recombination; `2x6x8-r75-perminov_Z-b661843` → `2x6x8-r74-orly_2026-c299d3c` |
| 5x14x14 | `5x14x14-r672-derived-509033d.json` | 672 | 669 | 509033d → e63edc2 | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=669,F3=669,Z=669,Q=669,R=669 | Recombination; `2x7x7-r76-perminov_Z-f028f76` → `2x7x7-r75-orly_2026-0328f2c` |
| 5x14x12 | `5x14x12-r574-derived-2828288.json` | 574 | 571 | 2828288 → b5c0b8f | F3,Q,R,C | F3,Q,R,C; best F3=571,Q=571,R=571 | Recombination |
| 5x13x14 | `5x13x14-r628-derived-3665199.json` | 628 | 625 | 3665199 → eb58e08 | F3,Q,R,C | F3,Q,R,C; best F3=625,Q=625,R=625 | Recombination |
| 5x12x14 | `5x12x14-r574-derived-d2878f4.json` | 574 | 571 | d2878f4 → 061e06a | F3,Q,R,C | F3,Q,R,C; best F3=571,Q=571,R=571 | Recombination |
| 2x13x14 | `2x13x14-r283-derived-9f6f012.json` | 283 | 280 | 9f6f012 → 65caa11 | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=275,F3=275,Z=275,Q=262,R=262 | Recombination; `2x6x8-r75-perminov_Z-b661843` → `2x6x8-r74-orly_2026-c299d3c`; `2x7x7-r76-perminov_Z-f028f76` → `2x7x7-r75-orly_2026-0328f2c` |
| 5x13x13 | `5x13x13-r587-derived-89e5b8d.json` | 587 | 584 | 89e5b8d → fc8f867 | F3,Q,R,C | F3,Q,R,C; best F3=584,Q=584,R=584 | Recombination |
| 2x13x13 | `2x13x13-r264-derived-ea7e191.json` | 264 | 261 | ea7e191 → 73b6e24 | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=259,F3=259,Z=259,Q=254,R=254 | Recombination; `2x6x8-r75-perminov_Z-b661843` → `2x6x8-r74-orly_2026-c299d3c` |
| 2x9x11 | `2x9x11-r157-derived-d84b7b0.json` | 157 | 154 | d84b7b0 → 015a1fc | F3,Q,R,C | Q,R,C; best Q=147,R=147 | `2x7x9-r99-hk71-07c7ab4` → `2x7x9-r96-orly_2026-b12c3d7` |
| 7x7x16 | `7x7x16-r539-derived-a13f6f3.json` | 539 | 537 | a13f6f3 → bc92898 | F3,Q,R,C | Q,R,C; best Q=535,R=535 | Recombination |
| 5x11x16 | `5x11x16-r609-derived-32908c1.json` | 609 | 607 | 32908c1 → fde4795 | F3,Q,R,C | F3,Q,R,C; best F3=606,Q=606,R=606 | Recombination; `2x6x8-r75-perminov_Z-b661843` → `2x6x8-r74-orly_2026-c299d3c` |
| 5x11x15 | `5x11x15-r575-derived-9bef11a.json` | 575 | 573 | 9bef11a → e715fa4 | F3,Q,R,C | F3,Q,R,C; best F3=568,Q=568,R=568 | Recombination; `2x6x8-r75-perminov_Z-b661843` → `2x6x8-r74-orly_2026-c299d3c` |
| 7x14x2 | `7x14x2-r152-derived-a6b8e68.json` | 152 | 150 | a6b8e68 → a2d67f0 | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=149,F3=149,Z=149,Q=149,R=149 | Recombination |
| 5x11x14 | `5x11x14-r533-derived-b8026fd.json` | 533 | 531 | b8026fd → 5af163e | F3,Q,R,C | F3,Q,R,C; best F3=531,Q=531,R=531 | Recombination |
| 2x7x14 | `2x7x14-r152-derived-3bfb8fb.json` | 152 | 150 | 3bfb8fb → bff2cf3 | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=149,F3=149,Z=149,Q=149,R=149 | `2x7x7-r76-perminov_Z-f028f76` → `2x7x7-r75-orly_2026-0328f2c` |
| 2x14x7 | `2x14x7-r152-derived-5988232.json` | 152 | 150 | 5988232 → 60f017b | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=149,F3=149,Z=149,Q=149,R=149 | `2x7x7-r76-perminov_Z-f028f76` → `2x7x7-r75-orly_2026-0328f2c` |
| 7x13x2 | `7x13x2-r142-derived-4af523d.json` | 142 | 140 | 4af523d → 0c1991b | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=139,F3=139,Z=139,Q=139,R=139 | Recombination |
| 5x13x12 | `5x13x12-r536-derived-105bf70.json` | 536 | 534 | 105bf70 → 397e5f9 | F3,Q,R,C | F3,Q,R,C; best F3=534,Q=534,R=534 | Recombination |
| 5x12x13 | `5x12x13-r536-derived-d2c715d.json` | 536 | 534 | d2c715d → 9300d0d | F3,Q,R,C | F3,Q,R,C; best F3=534,Q=534,R=534 | Recombination |
| 2x7x13 | `2x7x13-r142-derived-e89099d.json` | 142 | 140 | e89099d → 9b5c4b2 | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=139,F3=139,Z=139,Q=139,R=139 | `2x6x7-r66-perminov_ZT-ed57436` → `2x6x7-r65-orly_2026-cd1e859`; `2x7x7-r76-perminov_Z-f028f76` → `2x7x7-r75-orly_2026-0328f2c` |
| 2x13x7 | `2x13x7-r142-derived-662a4d0.json` | 142 | 140 | 662a4d0 → b7328fa | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=139,F3=139,Z=139,Q=139,R=139 | `2x6x7-r66-perminov_ZT-ed57436` → `2x6x7-r65-orly_2026-cd1e859`; `2x7x7-r76-perminov_Z-f028f76` → `2x7x7-r75-orly_2026-0328f2c` |
| 13x2x7 | `13x2x7-r142-derived-23633e5.json` | 142 | 140 | 23633e5 → e543739 | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=139,F3=139,Z=139,Q=139,R=139 | Recombination |
| 12x13x5 | `12x13x5-r536-derived-0517d1a.json` | 536 | 534 | 0517d1a → 114bf56 | F3,Q,R,C | F3,Q,R,C; best F3=534,Q=534,R=534 | Recombination |
| 8x12x2 | `8x12x2-r150-derived-69963ca.json` | 150 | 148 | 69963ca → 12f08e4 | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=144,F3=144,Z=144,Q=144,R=144 | `2x6x8-r75-perminov_Z-b661843` → `2x6x8-r74-orly_2026-c299d3c` |
| 2x8x12 | `2x8x12-r150-derived-b1b0ce1.json` | 150 | 148 | b1b0ce1 → 2f08781 | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=144,F3=144,Z=144,Q=144,R=144 | `2x6x8-r75-perminov_Z-b661843` → `2x6x8-r74-orly_2026-c299d3c` |
| 2x8x6 | `2x8x6-r75-derived-82fa1c2.json` | 75 | 74 | 82fa1c2 → d426074 | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=74,F3=74,Z=74,Q=74,R=74 | Recombination |
| 7x7x15 | `7x7x15-r508-derived-a4db883.json` | 508 | 507 | a4db883 → f2e3407 | F3,Q,R,C | Q,R,C; best Q=503,R=503 | Recombination |
| 3x14x15 | `3x14x15-r469-derived-62ae474.json` | 469 | 468 | 62ae474 → 1ca9874 | F3,Q,R,C | F3,Q,R,C; best F3=468,Q=468,R=468 | `3x3x6-r40-smirnov13-d246191` → `3x3x6-r40-derived-d246191`; `3x9x14-r281-perminov_ZT-951dd66` → `3x9x14-r280-orly_2026-67023b7` |
| 6x2x14 | `6x2x14-r131-derived-245f7ec.json` | 131 | 130 | 245f7ec → 65a037c | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=129,F3=129,Z=129,Q=129,R=129 | Recombination; `2x6x8-r75-perminov_Z-b661843` → `2x6x8-r74-orly_2026-c299d3c` |
| 6x14x2 | `6x14x2-r131-derived-5522955.json` | 131 | 130 | 5522955 → b21d4f5 | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=129,F3=129,Z=129,Q=129,R=129 | `2x6x6-r56-perminov_ZT-5791b42` → `2x6x6-r56-mizopl_2026-7fdebe7`; `2x6x8-r75-perminov_Z-b661843` → `2x6x8-r74-orly_2026-c299d3c` |
| 6x14x14 | `6x14x14-r776-derived-2c81ace.json` | 776 | 775 | 2c81ace → 40f183c | F3,Q,R,C | F3,Q,R,C; best F3=768,Q=768,R=768 | Recombination; unpinned SP; `2x6x8-r75-perminov_Z-b661843` → `2x6x8-r74-orly_2026-c299d3c` |
| 2x6x14 | `2x6x14-r131-derived-9346381.json` | 131 | 130 | 9346381 → d270f56 | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=129,F3=129,Z=129,Q=129,R=129 | `2x6x6-r56-perminov_ZT-5791b42` → `2x6x6-r56-mizopl_2026-7fdebe7`; `2x6x8-r75-perminov_Z-b661843` → `2x6x8-r74-orly_2026-c299d3c` |
| 2x14x6 | `2x14x6-r131-derived-81e6c9a.json` | 131 | 130 | 81e6c9a → a2a3c64 | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=129,F3=129,Z=129,Q=129,R=129 | `2x6x6-r56-perminov_ZT-5791b42` → `2x6x6-r56-mizopl_2026-7fdebe7`; `2x6x8-r75-perminov_Z-b661843` → `2x6x8-r74-orly_2026-c299d3c` |
| 14x2x6 | `14x2x6-r131-derived-f8c8c6a.json` | 131 | 130 | f8c8c6a → c0aa62d | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=129,F3=129,Z=129,Q=129,R=129 | Recombination; `2x6x8-r75-perminov_Z-b661843` → `2x6x8-r74-orly_2026-c299d3c` |
| 6x13x2 | `6x13x2-r122-derived-2ca5f5d.json` | 122 | 121 | 2ca5f5d → 33a292a | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=120,F3=120,Z=120,Q=120,R=120 | `2x6x8-r75-perminov_Z-b661843` → `2x6x8-r74-orly_2026-c299d3c` |
| 5x11x13 | `5x11x13-r498-derived-275f8ee.json` | 498 | 497 | 275f8ee → 15a9296 | F3,Q,R,C | F3,Q,R,C; best F3=497,Q=497,R=497 | Recombination |
| 2x6x13 | `2x6x13-r122-derived-e9f5bc8.json` | 122 | 121 | e9f5bc8 → 6eb5c48 | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=120,F3=120,Z=120,Q=120,R=120 | `2x6x8-r75-perminov_Z-b661843` → `2x6x8-r74-orly_2026-c299d3c` |
| 2x13x6 | `2x13x6-r122-derived-2a45b21.json` | 122 | 121 | 2a45b21 → 3d53b7c | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=120,F3=120,Z=120,Q=120,R=120 | `2x6x8-r75-perminov_Z-b661843` → `2x6x8-r74-orly_2026-c299d3c` |
| 2x12x13 | `2x12x13-r243-derived-f0c400d.json` | 243 | 242 | f0c400d → 170e3e8 | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=236,F3=228,Z=236,Q=228,R=228 | Recombination; `2x7x7-r76-perminov_Z-f028f76` → `2x7x7-r75-orly_2026-0328f2c` |
| 13x2x6 | `13x2x6-r122-derived-e3ad829.json` | 122 | 121 | e3ad829 → 14eb39b | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=120,F3=120,Z=120,Q=120,R=120 | `2x6x8-r75-perminov_Z-b661843` → `2x6x8-r74-orly_2026-c299d3c` |
| 11x13x5 | `11x13x5-r498-derived-c18c890.json` | 498 | 497 | c18c890 → 5b7c090 | F3,Q,R,C | F3,Q,R,C; best F3=497,Q=497,R=497 | Recombination |
| 7x12x2 | `7x12x2-r131-derived-f81419f.json` | 131 | 130 | f81419f → b8355a2 | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=128,F3=128,Z=128,Q=128,R=128 | Recombination |
| 2x7x12 | `2x7x12-r131-derived-e1d3113.json` | 131 | 130 | e1d3113 → 74707e2 | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=128,F3=128,Z=128,Q=128,R=128 | `2x7x7-r76-perminov_Z-f028f76` → `2x7x7-r75-orly_2026-0328f2c` |
| 2x12x7 | `2x12x7-r131-derived-8e9fdf8.json` | 131 | 130 | 8e9fdf8 → 6bf21c2 | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=128,F3=128,Z=128,Q=128,R=128 | `2x7x7-r76-perminov_Z-f028f76` → `2x7x7-r75-orly_2026-0328f2c` |
| 12x7x2 | `12x7x2-r131-derived-2b73d60.json` | 131 | 130 | 2b73d60 → 7064762 | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=128,F3=128,Z=128,Q=128,R=128 | `2x7x7-r76-perminov_Z-f028f76` → `2x7x7-r75-orly_2026-0328f2c` |
| 2x8x11 | `2x8x11-r138-derived-399d8f8.json` | 138 | 137 | 399d8f8 → 70813b3 | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=136,F3=131,Z=136,Q=131,R=131 | `2x6x8-r75-perminov_Z-b661843` → `2x6x8-r74-orly_2026-c299d3c` |
| 2x7x11 | `2x7x11-r121-derived-d66dc6d.json` | 121 | 120 | d66dc6d → d18825e | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=120,F3=120,Z=120,Q=117,R=117 | `2x7x7-r76-perminov_Z-f028f76` → `2x7x7-r75-orly_2026-0328f2c` |
| 2x8x10 | `2x8x10-r126-derived-30f3674.json` | 126 | 125 | 30f3674 → 334aa53 | F2,F3,Z,Q,R,C | F2,F3,Z,Q,R,C; best F2=120,F3=120,Z=120,Q=120,R=120 | `2x6x8-r75-perminov_Z-b661843` → `2x6x8-r74-orly_2026-c299d3c` |

### WORSE (2)

Causes: 2× Recombination sub-blocks + moved leaf

| shape | file | stored r | replay r | stored → replay hash | fields (stored) | best per field (replay-valid fields) | moving part(s) |
|---|---|---|---|---|---|---|---|
| 11x14x16 | `11x14x16-r1548-derived-a776e9b.json` | 1548 | 1566 | a776e9b → cecbac9 | F3,Q,R,C |  | Recombination |
| 8x15x16 | `8x15x16-r1198-derived-f738d77.json` | 1198 | 1218 | f738d77 → 667ed6f | F3,Q,R,C |  | Recombination |

### SAME_RANK (147)

Causes: 66× Recombination sub-blocks + moved leaf, 60× Recombination sub-blocks, 20× moved leaf, 1× unpinned SerendipitousProduct

| shape | file | stored r | replay r | stored → replay hash | fields (stored) | best per field (replay-valid fields) | moving part(s) |
|---|---|---|---|---|---|---|---|
| 10x9x9 | `10x9x9-r534-derived-8c34f5c.json` | 534 | 534 | 8c34f5c → 9faeb6a | F3,Q,R,C |  | Recombination |
| 5x7x10 | `5x7x10-r254-derived-ba773f5.json` | 254 | 254 | ba773f5 → b4af8f3 | F2,F3,Z,Q,R,C |  | `4x5x7-r104-perminov_ZT-4a1b410` → `4x5x7-r104-flipwalk_serendip-4c05684` |
| 11x11x4 | `11x11x4-r340-derived-f7429cf.json` | 340 | 340 | f7429cf → 841adfc | F2,F3,Z,Q,R,C |  | Recombination |
| 11x11x5 | `11x11x5-r424-derived-cf07bc1.json` | 424 | 424 | cf07bc1 → 2a177b6 | F3,Q,R,C |  | Recombination |
| 11x11x6 | `11x11x6-r490-derived-a82722a.json` | 490 | 490 | a82722a → 6d450e2 | F3,Q,R,C |  | Recombination |
| 11x11x7 | `11x11x7-r577-derived-68e80ae.json` | 577 | 577 | 68e80ae → e68e7ff | F3,Q,R,C |  | Recombination |
| 11x2x6 | `11x2x6-r103-derived-fd0927f.json` | 103 | 103 | fd0927f → 0b79b8c | F2,F3,Z,Q,R,C |  | Recombination |
| 11x6x2 | `11x6x2-r103-derived-85788c3.json` | 103 | 103 | 85788c3 → 2b23bd7 | F2,F3,Z,Q,R,C |  | Recombination |
| 11x9x11 | `11x9x11-r715-derived-6407d38.json` | 715 | 715 | 6407d38 → 0a1dcc7 | F3,Q,R,C |  | Recombination |
| 2x11x11 | `2x11x11-r190-derived-e5fcc3f.json` | 190 | 190 | e5fcc3f → 5f61c9e | F3,Q,R,C |  | Recombination |
| 2x11x6 | `2x11x6-r103-derived-c949fb8.json` | 103 | 103 | c949fb8 → 00df4b8 | F2,F3,Z,Q,R,C |  | `2x6x6-r56-perminov_ZT-5791b42` → `2x6x6-r56-mizopl_2026-7fdebe7` |
| 2x6x11 | `2x6x11-r103-derived-b81f76e.json` | 103 | 103 | b81f76e → 2a1e913 | F2,F3,Z,Q,R,C |  | `2x6x6-r56-perminov_ZT-5791b42` → `2x6x6-r56-mizopl_2026-7fdebe7` |
| 4x11x11 | `4x11x11-r340-derived-a9473ad.json` | 340 | 340 | a9473ad → 300726b | F2,F3,Z,Q,R,C |  | Recombination; `2x6x6-r56-perminov_ZT-5791b42` → `2x6x6-r56-mizopl_2026-7fdebe7` |
| 5x11x10 | `5x11x10-r386-derived-27520fb.json` | 386 | 386 | 27520fb → ac845e3 | F2,F3,Z,Q,R,C |  | Recombination |
| 5x11x11 | `5x11x11-r424-derived-18685b3.json` | 424 | 424 | 18685b3 → 038e0e6 | F3,Q,R,C |  | Recombination |
| 5x11x6 | `5x11x6-r236-derived-76c045a.json` | 236 | 236 | 76c045a → 70af86f | F3,Q,R,C |  | Recombination |
| 5x6x11 | `5x6x11-r236-derived-459a12e.json` | 236 | 236 | 459a12e → 940ede3 | F3,Q,R,C |  | Recombination |
| 6x11x2 | `6x11x2-r103-derived-ba0c67b.json` | 103 | 103 | ba0c67b → 35c2ff8 | F2,F3,Z,Q,R,C |  | Recombination |
| 6x11x5 | `6x11x5-r236-derived-60a97e5.json` | 236 | 236 | 60a97e5 → 162dff4 | F3,Q,R,C |  | Recombination |
| 6x2x11 | `6x2x11-r103-derived-071b6d3.json` | 103 | 103 | 071b6d3 → 57ca197 | F2,F3,Z,Q,R,C |  | Recombination |
| 6x5x11 | `6x5x11-r236-derived-9633ea9.json` | 236 | 236 | 9633ea9 → 7cb672c | F3,Q,R,C |  | Recombination |
| 11x11x12 | `11x11x12-r922-derived-54a8a44.json` | 922 | 922 | 54a8a44 → be77dc3 | F3,Q,R,C |  | Recombination |
| 11x12x11 | `11x12x11-r922-derived-5137521.json` | 922 | 922 | 5137521 → 8921e29 | F3,Q,R,C |  | Recombination |
| 11x12x5 | `11x12x5-r454-derived-c565577.json` | 454 | 454 | c565577 → e3067e2 | F3,Q,R,C |  | Recombination |
| 11x12x7 | `11x12x7-r618-derived-a5d8b11.json` | 618 | 618 | a5d8b11 → 6186a33 | F3,Q,R,C |  | Recombination |
| 12x12x5 | `12x12x5-r488-derived-17cca13.json` | 488 | 488 | 17cca13 → 4722368 | F3,Q,R,C |  | Recombination |
| 12x12x7 | `12x12x7-r660-derived-b346409.json` | 660 | 660 | b346409 → 9a4c4a2 | F3,Q,R,C |  | Recombination |
| 12x2x6 | `12x2x6-r112-derived-4ddc639.json` | 112 | 112 | 4ddc639 → c324d2d | F2,F3,Z,Q,R,C |  | Recombination |
| 12x6x2 | `12x6x2-r112-derived-5f7f1cd.json` | 112 | 112 | 5f7f1cd → bffd1ea | F2,F3,Z,Q,R,C |  | `2x6x6-r56-perminov_ZT-5791b42` → `2x6x6-r56-mizopl_2026-7fdebe7` |
| 2x11x12 | `2x11x12-r206-derived-6071805.json` | 206 | 206 | 6071805 → 9422a8b | F2,F3,Z,Q,R,C |  | Recombination |
| 2x12x12 | `2x12x12-r224-derived-8c6274d.json` | 224 | 224 | 8c6274d → 863e589 | F2,F3,Z,Q,R,C |  | Recombination |
| 2x12x6 | `2x12x6-r112-derived-574e4b7.json` | 112 | 112 | 574e4b7 → 075de66 | F2,F3,Z,Q,R,C |  | `2x6x6-r56-perminov_ZT-5791b42` → `2x6x6-r56-mizopl_2026-7fdebe7` |
| 2x6x12 | `2x6x12-r112-derived-9c10d94.json` | 112 | 112 | 9c10d94 → e05f2c9 | F2,F3,Z,Q,R,C |  | `2x6x6-r56-perminov_ZT-5791b42` → `2x6x6-r56-mizopl_2026-7fdebe7` |
| 4x11x12 | `4x11x12-r365-derived-85e2f72.json` | 365 | 365 | 85e2f72 → 7ccb65b | F2,F3,Z,Q,R,C |  | Recombination; `2x6x6-r56-perminov_ZT-5791b42` → `2x6x6-r56-mizopl_2026-7fdebe7` |
| 5x12x11 | `5x12x11-r454-derived-930156b.json` | 454 | 454 | 930156b → fc568e8 | F3,Q,R,C |  | Recombination |
| 5x12x12 | `5x12x12-r488-derived-9d538bd.json` | 488 | 488 | 9d538bd → 2cb315e | F3,Q,R,C |  | Recombination |
| 5x12x6 | `5x12x6-r250-derived-0d698b7.json` | 250 | 250 | 0d698b7 → 7b38ffe | F3,Q,R,C |  | Recombination |
| 5x12x7 | `5x12x7-r296-derived-26218ba.json` | 296 | 296 | 26218ba → e1059b4 | F3,Q,R,C |  | Recombination |
| 6x11x12 | `6x11x12-r530-derived-4a32612.json` | 530 | 530 | 4a32612 → 92ef8d3 | F3,Q,R,C |  | Recombination |
| 6x12x2 | `6x12x2-r112-derived-059e784.json` | 112 | 112 | 059e784 → 6caab00 | F2,F3,Z,Q,R,C |  | `2x6x6-r56-perminov_ZT-5791b42` → `2x6x6-r56-mizopl_2026-7fdebe7` |
| 6x12x5 | `6x12x5-r250-derived-929d49b.json` | 250 | 250 | 929d49b → 7fd9bd9 | F3,Q,R,C |  | Recombination |
| 6x2x12 | `6x2x12-r112-derived-df68a1a.json` | 112 | 112 | df68a1a → c19d90e | F2,F3,Z,Q,R,C |  | Recombination |
| 6x5x12 | `6x5x12-r250-derived-ca31fd3.json` | 250 | 250 | ca31fd3 → 1a14113 | F3,Q,R,C |  | Recombination |
| 8x12x9 | `8x12x9-r560-derived-931b12f.json` | 560 | 560 | 931b12f → f366a00 | F3,Q,R,C |  | Recombination |
| 9x8x12 | `9x8x12-r560-derived-e4cd493.json` | 560 | 560 | e4cd493 → 7592db2 | F3,Q,R,C |  | Recombination |
| 11x13x6 | `11x13x6-r574-derived-ff99fd5.json` | 574 | 574 | ff99fd5 → 81e2c61 | F3,Q,R,C |  | Recombination |
| 11x13x7 | `11x13x7-r675-derived-fe46d57.json` | 675 | 675 | fe46d57 → c998d66 | F3,Q,R,C |  | Recombination; `4x5x7-r104-perminov_ZT-4a1b410` → `4x5x7-r104-flipwalk_serendip-4c05684` |
| 12x13x7 | `12x13x7-r724-derived-b0e6b49.json` | 724 | 724 | b0e6b49 → 9ef53d0 | F3,Q,R,C |  | Recombination |
| 4x7x13 | `4x7x13-r265-derived-efffe48.json` | 265 | 265 | efffe48 → b505521 | F2,F3,Z,Q,R,C |  | `4x5x7-r104-perminov_ZT-4a1b410` → `4x5x7-r104-flipwalk_serendip-4c05684` |
| 5x13x6 | `5x13x6-r278-derived-7611e20.json` | 278 | 278 | 7611e20 → 5262e25 | F3,Q,R,C |  | Recombination |
| 5x13x7 | `5x13x7-r325-derived-96acd9b.json` | 325 | 325 | 96acd9b → 8950bca | F3,Q,R,C |  | Recombination |
| 6x13x13 | `6x13x13-r678-derived-181ab96.json` | 678 | 678 | 181ab96 → b5363c5 | F3,Q,R,C |  | Recombination |
| 6x13x5 | `6x13x5-r278-derived-72e3871.json` | 278 | 278 | 72e3871 → d6038ff | F3,Q,R,C |  | Recombination |
| 6x13x7 | `6x13x7-r372-derived-8341295.json` | 372 | 372 | 8341295 → 5f281f6 | F3,Q,R,C |  | Recombination |
| 6x5x13 | `6x5x13-r278-derived-ee2373f.json` | 278 | 278 | ee2373f → b197d06 | F3,Q,R,C |  | Recombination |
| 7x10x13 | `7x10x13-r614-derived-2d89b23.json` | 614 | 614 | 2d89b23 → 7a25f0f | F2,F3,Z,Q,R,C |  | Recombination; `4x5x7-r104-perminov_ZT-4a1b410` → `4x5x7-r104-flipwalk_serendip-4c05684` |
| 7x11x13 | `7x11x13-r675-derived-b20f567.json` | 675 | 675 | b20f567 → 0085e21 | F3,Q,R,C |  | Recombination; `4x5x7-r104-perminov_ZT-4a1b410` → `4x5x7-r104-flipwalk_serendip-4c05684` |
| 7x13x13 | `7x13x13-r794-derived-9c88fc5.json` | 794 | 794 | 9c88fc5 → 629f2d9 | F3,Q,R,C |  | Recombination |
| 7x9x13 | `7x9x13-r562-derived-ea5e56c.json` | 562 | 562 | ea5e56c → b4394a5 | F3,Q,R,C |  | Recombination; `4x5x7-r104-perminov_ZT-4a1b410` → `4x5x7-r104-flipwalk_serendip-4c05684` |
| 8x10x13 | `8x10x13-r686-derived-a9cb09d.json` | 686 | 686 | a9cb09d → ef9c176 | F2,F3,Z,Q,R,C |  | Recombination; `4x5x7-r104-perminov_ZT-4a1b410` → `4x5x7-r104-flipwalk_serendip-4c05684` |
| 9x13x13 | `9x13x13-r981-derived-15dddb9.json` | 981 | 981 | 15dddb9 → 376bbb1 | F3,Q,R,C |  | Recombination |
| 9x13x7 | `9x13x7-r562-derived-8fc0ffd.json` | 562 | 562 | 8fc0ffd → 3740526 | F3,Q,R,C |  | Recombination; `4x5x7-r104-perminov_ZT-4a1b410` → `4x5x7-r104-flipwalk_serendip-4c05684` |
| 13x13x14 | `13x13x14-r1511-derived-6b386df.json` | 1511 | 1511 | 6b386df → 68e5a3a | F2,F3,Z,Q,R,C |  | Recombination; `4x5x7-r104-perminov_ZT-4a1b410` → `4x5x7-r104-flipwalk_serendip-4c05684` |
| 13x14x14 | `13x14x14-r1614-derived-74adea0.json` | 1614 | 1614 | 74adea0 → 86ad900 | F2,F3,Z,Q,R,C |  | Recombination; `4x5x7-r104-perminov_ZT-4a1b410` → `4x5x7-r104-flipwalk_serendip-4c05684` |
| 2x4x14 | `2x4x14-r90-derived-f036f21.json` | 90 | 90 | f036f21 → 1e1d11f | F2,F3,Z,Q,R,C |  | `2x4x11-r70-perminov_ZT-0ae9c5e` → `2x4x11-r70-mizar107_2026-a786a03` |
| 4x14x2 | `4x14x2-r90-derived-8bbb574.json` | 90 | 90 | 8bbb574 → 784ddde | F2,F3,Z,Q,R,C |  | Recombination; `2x4x11-r70-perminov_ZT-0ae9c5e` → `2x4x11-r70-mizar107_2026-a786a03` |
| 5x14x6 | `5x14x6-r297-derived-295299f.json` | 297 | 297 | 295299f → 003dcdb | F3,Q,R,C |  | Recombination |
| 6x14x5 | `6x14x5-r297-derived-5cee037.json` | 297 | 297 | 5cee037 → f4ea991 | F3,Q,R,C |  | Recombination |
| 6x14x7 | `6x14x7-r399-derived-f804ee8.json` | 399 | 399 | f804ee8 → ca9d2e2 | F3,Q,R,C |  | Recombination |
| 6x6x14 | `6x6x14-r336-derived-ee21df4.json` | 336 | 336 | ee21df4 → 88e40f8 | F3,Q,R,C |  | Recombination |
| 7x10x14 | `7x10x14-r653-derived-3434a68.json` | 653 | 653 | 3434a68 → d54b94d | F2,F3,Z,Q,R,C |  | Recombination; `4x5x7-r104-perminov_ZT-4a1b410` → `4x5x7-r104-flipwalk_serendip-4c05684` |
| 7x11x14 | `7x11x14-r721-derived-b631d1b.json` | 721 | 721 | b631d1b → 8fe094c | F3,Q,R,C |  | Recombination; `4x5x7-r104-perminov_ZT-4a1b410` → `4x5x7-r104-flipwalk_serendip-4c05684` |
| 7x14x12 | `7x14x12-r774-derived-ab7a393.json` | 774 | 774 | ab7a393 → 93bb7b7 | F3,Q,R,C |  | Recombination |
| 7x9x14 | `7x9x14-r599-derived-2845003.json` | 599 | 599 | 2845003 → 1270fb4 | F3,Q,R,C |  | Recombination; `4x5x7-r104-perminov_ZT-4a1b410` → `4x5x7-r104-flipwalk_serendip-4c05684` |
| 8x10x14 | `8x10x14-r728-derived-61d8493.json` | 728 | 728 | 61d8493 → 68bb08d | F2,F3,Z,Q,R,C |  | `4x5x7-r104-perminov_ZT-4a1b410` → `4x5x7-r104-flipwalk_serendip-4c05684` |
| 8x11x14 | `8x11x14-r804-derived-9a12cf5.json` | 804 | 804 | 9a12cf5 → f444083 | F2,F3,Z,Q,R,C |  | Recombination; `4x5x7-r104-perminov_ZT-4a1b410` → `4x5x7-r104-flipwalk_serendip-4c05684` |
| 9x13x14 | `9x13x14-r1041-derived-825f8e6.json` | 1041 | 1041 | 825f8e6 → a3fee41 | F3,Q,R,C |  | Recombination |
| 11x11x15 | `11x11x15-r1170-derived-6fca978.json` | 1170 | 1170 | 6fca978 → 2bd13f1 | F2,F3,Z,Q,R,C |  | Recombination |
| 11x14x15 | `11x14x15-r1460-derived-5fbdb6d.json` | 1460 | 1460 | 5fbdb6d → 9dd640a | F2,F3,Z,Q,R,C |  | Recombination; `4x5x7-r104-perminov_ZT-4a1b410` → `4x5x7-r104-flipwalk_serendip-4c05684` |
| 11x15x15 | `11x15x15-r1540-derived-031c026.json` | 1540 | 1540 | 031c026 → e5236e1 | F3,Q,R,C |  | Recombination |
| 13x13x15 | `13x13x15-r1605-derived-f736342.json` | 1605 | 1605 | f736342 → f9e598d | F2,F3,Z,Q,R,C |  | Recombination; `4x5x7-r104-perminov_ZT-4a1b410` → `4x5x7-r104-flipwalk_serendip-4c05684` |
| 13x14x15 | `13x14x15-r1698-derived-8f88798.json` | 1698 | 1698 | 8f88798 → 3348d32 | F2,F3,Z,Q,R,C |  | Recombination; `4x5x7-r104-perminov_ZT-4a1b410` → `4x5x7-r104-flipwalk_serendip-4c05684` |
| 14x15x14 | `14x15x14-r1799-derived-d3a1a01.json` | 1799 | 1799 | d3a1a01 → 39d5825 | F2,F3,Z,Q,R,C |  | unpinned SP |
| 15x2x4 | `15x2x4-r96-derived-94ead81.json` | 96 | 96 | 94ead81 → 6ba18e4 | F2,F3,Z,Q,R,C |  | Recombination; `2x4x11-r70-perminov_ZT-0ae9c5e` → `2x4x11-r70-mizar107_2026-a786a03` |
| 15x4x2 | `15x4x2-r96-derived-1487867.json` | 96 | 96 | 1487867 → c4221c2 | F2,F3,Z,Q,R,C |  | Recombination; `2x4x11-r70-perminov_ZT-0ae9c5e` → `2x4x11-r70-mizar107_2026-a786a03` |
| 2x15x4 | `2x15x4-r96-derived-e4ae549.json` | 96 | 96 | e4ae549 → 632927d | F2,F3,Z,Q,R,C |  | `2x4x11-r70-perminov_ZT-0ae9c5e` → `2x4x11-r70-mizar107_2026-a786a03` |
| 2x4x15 | `2x4x15-r96-derived-bae482e.json` | 96 | 96 | bae482e → b6aa1ec | F2,F3,Z,Q,R,C |  | `2x4x11-r70-perminov_ZT-0ae9c5e` → `2x4x11-r70-mizar107_2026-a786a03` |
| 4x15x2 | `4x15x2-r96-derived-36af22c.json` | 96 | 96 | 36af22c → 1b399ea | F2,F3,Z,Q,R,C |  | Recombination; `2x4x11-r70-perminov_ZT-0ae9c5e` → `2x4x11-r70-mizar107_2026-a786a03` |
| 6x15x5 | `6x15x5-r318-derived-76d5fa7.json` | 318 | 318 | 76d5fa7 → 7160de5 | F3,Q,R,C |  | Recombination |
| 7x10x15 | `7x10x15-r703-derived-3013686.json` | 703 | 703 | 3013686 → 1b7adb0 | F2,F3,Z,Q,R,C |  | Recombination; `4x5x7-r104-perminov_ZT-4a1b410` → `4x5x7-r104-flipwalk_serendip-4c05684` |
| 7x11x15 | `7x11x15-r777-derived-21bc7d9.json` | 777 | 777 | 21bc7d9 → b10e317 | F3,Q,R,C |  | Recombination; `4x5x7-r104-perminov_ZT-4a1b410` → `4x5x7-r104-flipwalk_serendip-4c05684` |
| 7x9x15 | `7x9x15-r634-derived-1e78651.json` | 634 | 634 | 1e78651 → 4f06a7f | F3,Q,R,C |  | Recombination |
| 8x10x15 | `8x10x15-r784-derived-1e24093.json` | 784 | 784 | 1e24093 → 5cac084 | F2,F3,Z,Q,R,C |  | Recombination; `4x5x7-r104-perminov_ZT-4a1b410` → `4x5x7-r104-flipwalk_serendip-4c05684` |
| 11x11x16 | `11x11x16-r1230-derived-84ae4ac.json` | 1230 | 1230 | 84ae4ac → 231c4cc | F2,F3,Z,Q,R,C |  | Recombination |
| 11x12x16 | `11x12x16-r1322-derived-d123921.json` | 1322 | 1322 | d123921 → 2c028b6 | F2,F3,Z,Q,R,C |  | Recombination |
| 11x13x16 | `11x13x16-r1460-derived-0a6c0c4.json` | 1460 | 1460 | 0a6c0c4 → b501092 | F2,F3,Z,Q,R,C |  | Recombination |
| 11x15x16 | `11x15x16-r1658-derived-89ff23c.json` | 1658 | 1658 | 89ff23c → 56fe3c5 | F2,F3,Z,Q,R,C |  | Recombination |
| 12x13x16 | `12x13x16-r1548-derived-a13f2f5.json` | 1548 | 1548 | a13f2f5 → 33f7feb | F3,Q,R,C |  | `4x12x16-r513-perminov_ZT-eb31d9a` → `4x12x16-r513-derived-1fda0a2` |
| 13x14x16 | `13x14x16-r1820-derived-dacae09.json` | 1820 | 1820 | dacae09 → 7e6f73a | F2,F3,Z,Q,R,C |  | Recombination; `4x5x7-r104-perminov_ZT-4a1b410` → `4x5x7-r104-flipwalk_serendip-4c05684` |
| 13x15x16 | `13x15x16-r1926-derived-2c6154a.json` | 1926 | 1926 | 2c6154a → 4fe5e55 | F2,F3,Z,Q,R,C |  | Recombination |
| 13x16x16 | `13x16x16-r2022-derived-de421f3.json` | 2022 | 2022 | de421f3 → d2c5878 | F3,Q,R,C |  | Recombination |
| 15x16x16 | `15x16x16-r2262-derived-9e9bd81.json` | 2262 | 2262 | 9e9bd81 → b864077 | F3,Q,R,C |  | Recombination |
| 16x15x16 | `16x15x16-r2262-derived-fb67dbc.json` | 2262 | 2262 | fb67dbc → 07c3915 | F3,Q,R,C |  | Recombination |
| 16x16x15 | `16x16x15-r2262-derived-c4e4dce.json` | 2262 | 2262 | c4e4dce → 1724e2f | F3,Q,R,C |  | Recombination |
| 16x2x4 | `16x2x4-r102-derived-c41efe9.json` | 102 | 102 | c41efe9 → 700e241 | F3,Q,R,C |  | Recombination; `2x4x11-r70-perminov_ZT-0ae9c5e` → `2x4x11-r70-mizar107_2026-a786a03` |
| 16x4x2 | `16x4x2-r102-derived-d65c273.json` | 102 | 102 | d65c273 → 3dfe5de | F3,Q,R,C |  | `2x4x11-r70-perminov_ZT-0ae9c5e` → `2x4x11-r70-mizar107_2026-a786a03` |
| 2x16x4 | `2x16x4-r102-derived-10e35e9.json` | 102 | 102 | 10e35e9 → 38a64fa | F3,Q,R,C |  | `2x4x11-r70-perminov_ZT-0ae9c5e` → `2x4x11-r70-mizar107_2026-a786a03` |
| 2x16x6 | `2x16x6-r150-derived-d8eb9d9.json` | 150 | 150 | d8eb9d9 → a89605b | F2,F3,Z,Q,R,C |  | Recombination |
| 2x4x16 | `2x4x16-r102-derived-c14ae94.json` | 102 | 102 | c14ae94 → 802c8b6 | F3,Q,R,C |  | `2x4x11-r70-perminov_ZT-0ae9c5e` → `2x4x11-r70-mizar107_2026-a786a03` |
| 2x6x16 | `2x6x16-r150-derived-a2aef44.json` | 150 | 150 | a2aef44 → 987c137 | F2,F3,Z,Q,R,C |  | `2x6x6-r56-perminov_ZT-5791b42` → `2x6x6-r56-mizopl_2026-7fdebe7` |
| 4x16x2 | `4x16x2-r102-derived-3f98bd8.json` | 102 | 102 | 3f98bd8 → 3e9f9bd | F3,Q,R,C |  | Recombination; `2x4x11-r70-perminov_ZT-0ae9c5e` → `2x4x11-r70-mizar107_2026-a786a03` |
| 4x2x16 | `4x2x16-r102-derived-594b4bd.json` | 102 | 102 | 594b4bd → 95a2524 | F3,Q,R,C |  | `2x4x11-r70-perminov_ZT-0ae9c5e` → `2x4x11-r70-mizar107_2026-a786a03` |
| 5x16x16 | `5x16x16-r868-derived-c77f58a.json` | 868 | 868 | c77f58a → 9ac0e65 | F3,Q,R,C |  | Recombination |
| 5x9x16 | `5x9x16-r497-derived-92380c4.json` | 497 | 497 | 92380c4 → 87aea0e | F3,Q,R,C |  | Recombination |
| 6x16x2 | `6x16x2-r150-derived-ecd2e6a.json` | 150 | 150 | ecd2e6a → be248ef | F2,F3,Z,Q,R,C |  | Recombination |
| 7x12x16 | `7x12x16-r880-derived-3762fd6.json` | 880 | 880 | 3762fd6 → d093a9e | F3,Q,R,C |  | Recombination |
| 7x16x16 | `7x16x16-r1148-derived-c8524ad.json` | 1148 | 1148 | c8524ad → 45da488 | F3,Q,R,C |  | Recombination |
| 8x11x16 | `8x11x16-r914-derived-e01dbeb.json` | 914 | 914 | e01dbeb → ee91e1c | F2,F3,Z,Q,R,C |  | Recombination |
| 8x13x16 | `8x13x16-r1064-derived-3b3edb7.json` | 1064 | 1064 | 3b3edb7 → d8b9cd8 | F2,F3,Z,Q,R,C |  | Recombination |
| 9x13x16 | `9x13x16-r1188-derived-44fb7b8.json` | 1188 | 1188 | 44fb7b8 → bf22be1 | F3,Q,R,C |  | Recombination |
| 3x3x2 | `3x3x2-r15-derived-bc67adf.json` | 15 | 15 | bc67adf → 47f5246 | F2,F3,Z,Q,R,C |  | Recombination |
| 2x4x3 | `2x4x3-r20-derived-97a98d0.json` | 20 | 20 | 97a98d0 → 82c9bd9 | F2,F3,Z,Q,R,C |  | Recombination |
| 3x2x4 | `3x2x4-r20-derived-5efd7e9.json` | 20 | 20 | 5efd7e9 → db4d533 | F2,F3,Z,Q,R,C |  | Recombination |
| 3x4x2 | `3x4x2-r20-derived-8a4969a.json` | 20 | 20 | 8a4969a → 7f1c05e | F2,F3,Z,Q,R,C |  | Recombination |
| 4x2x3 | `4x2x3-r20-derived-3303b7c.json` | 20 | 20 | 3303b7c → 45f629c | F2,F3,Z,Q,R,C |  | Recombination |
| 4x3x2 | `4x3x2-r20-derived-278d811.json` | 20 | 20 | 278d811 → e6c1983 | F2,F3,Z,Q,R,C |  | Recombination |
| 4x3x3 | `4x3x3-r29-derived-c2e4c26.json` | 29 | 29 | c2e4c26 → c72c051 | F2,F3,Z,Q,R,C |  | Recombination |
| 4x4x2 | `4x4x2-r26-derived-cd7d7f6.json` | 26 | 26 | cd7d7f6 → 0e6b434 | F2,F3,Z,Q,R,C |  | Recombination |
| 4x4x3 | `4x4x3-r38-derived-7844605.json` | 38 | 38 | 7844605 → 0cc5b72 | F2,F3,Z,Q,R,C |  | Recombination |
| 3x2x5 | `3x2x5-r25-derived-0f6e582.json` | 25 | 25 | 0f6e582 → f447ff8 | F2,F3,Z,Q,R,C |  | Recombination |
| 3x5x2 | `3x5x2-r25-derived-dd8b019.json` | 25 | 25 | dd8b019 → 6673408 | F2,F3,Z,Q,R,C |  | Recombination |
| 5x2x3 | `5x2x3-r25-derived-0d9037f.json` | 25 | 25 | 0d9037f → 614586a | F2,F3,Z,Q,R,C |  | Recombination |
| 5x2x5 | `5x2x5-r40-derived-40bad60.json` | 40 | 40 | 40bad60 → fc74082 | F2,F3,Z,Q,R,C |  | Recombination |
| 5x3x2 | `5x3x2-r25-derived-0887c08.json` | 25 | 25 | 0887c08 → 1cb5daa | F2,F3,Z,Q,R,C |  | Recombination |
| 5x3x3 | `5x3x3-r36-derived-1a08c99.json` | 36 | 36 | 1a08c99 → 44ddb78 | F2,F3,Z,Q,R,C |  | Recombination |
| 5x4x4 | `5x4x4-r61-derived-73f5231.json` | 61 | 61 | 73f5231 → 706db59 | F2,F3,Z,Q,R,C |  | Recombination |
| 5x5x2 | `5x5x2-r40-derived-acf7e97.json` | 40 | 40 | acf7e97 → 4a57871 | F2,F3,Z,Q,R,C |  | Recombination |
| 4x7x5 | `4x7x5-r104-derived-a4dc8d2.json` | 104 | 104 | a4dc8d2 → 3914c87 | F2,F3,Z,Q,R,C |  | Recombination |
| 6x6x7 | `6x6x7-r185-derived-ebc5ba9.json` | 185 | 185 | ebc5ba9 → 247678c | F2,F3,Z,Q,R,C |  | Recombination |
| 8x8x7 | `8x8x7-r306-derived-bf02da1.json` | 306 | 306 | bf02da1 → 48f72d5 | F3,Q,R,C |  | Recombination |
| 2x6x9 | `2x6x9-r86-derived-0e60d47.json` | 86 | 86 | 0e60d47 → edfb6ed | F2,F3,Z,Q,R,C |  | `2x6x6-r56-perminov_ZT-5791b42` → `2x6x6-r56-mizopl_2026-7fdebe7` |
| 4x3x9 | `4x3x9-r83-derived-6382b56.json` | 83 | 83 | 6382b56 → bedb5b7 | F3,Q,R,C |  | Recombination |
| 4x5x9 | `4x5x9-r136-derived-ec92508.json` | 136 | 136 | ec92508 → e8880ee | F3,Q,R,C |  | `4x5x7-r104-perminov_ZT-4a1b410` → `4x5x7-r104-flipwalk_serendip-4c05684` |
| 4x9x8 | `4x9x8-r206-derived-4553973.json` | 206 | 206 | 4553973 → 20e542b | F3,Q,R,C |  | Recombination |
| 6x9x2 | `6x9x2-r86-derived-d6f6455.json` | 86 | 86 | d6f6455 → 8f606ca | F2,F3,Z,Q,R,C |  | Recombination |
| 8x4x9 | `8x4x9-r206-derived-73e8ed9.json` | 206 | 206 | 73e8ed9 → 90b077a | F3,Q,R,C |  | Recombination |
| 9x8x8 | `9x8x8-r388-derived-80c4e4e.json` | 388 | 388 | 80c4e4e → a2b2d95 | F3,Q,R,C |  | Recombination |

### FAILS (6)

| file | error |
|---|---|
| `curated/section2/2x2x2-r7-solven_winograd_cousin_axflip1-cb16ec6.json` | java.lang.IllegalStateException: LineageReplayer: cannot resolve leaf ref 'winograd-1971-7mult' |
| `derived/section16/16x16x16-r2209-derived-d9d28d8.json` | java.lang.IllegalStateException: LineageReplayer: pinned ref '4x4x4@258e5b7' no longer resolves at ⟨4,4,4⟩ — refusing shape-best substitution (phantom replay); run RepinDanglingLineageRefs to repair t |
| `derived/section8/8x8x8-r329-derived-6ef78c1.json` | java.lang.IllegalStateException: LineageReplayer: pinned ref '2x2x2@89207d8' no longer resolves at ⟨2,2,2⟩ — refusing shape-best substitution (phantom replay); run RepinDanglingLineageRefs to repair t |
| `known/section2/2x2x2-r7-winograd_1971-511df05.json` | java.lang.IllegalStateException: LineageReplayer: cannot resolve leaf ref 'winograd-1971-7mult' |
| `known/section2/solven_winograd_cousin_axflip1-2x2x2_m7_a24.json` | java.lang.IllegalStateException: LineageReplayer: cannot resolve leaf ref 'winograd-1971-7mult' |
| `known/section2/winograd_1971-2x2x2_m7_a24.json` | java.lang.IllegalStateException: LineageReplayer: cannot resolve leaf ref 'winograd-1971-7mult' |

## Follow-up 2026-12-30: the 192 `lineage_unreproducible` files (#113) given a real construction

`StubExplicitLineages --rebuild-unreproducible` searched, for each of the 192 files, a lineage that rebuilds
its EXACT content hash (candidates as in `RestoreStubHashes`: every earlier lineage of the file in the schemes
history, the same with its legacy filename stems pinned to their own hash7, same-rank leaf substitutions single
and joint, one level down; no candidate whose provenance loops back to the file). Then the usual pipeline:
`FreezeLineageLeaves` (pins what still moved), `StubExplicitLineages` (SAME → stub, same path, same hash,
replayed back from disk), `ScanStubHashDrift` (cache off) on the result.

| outcome | count | |
|---|---|---|
| rebuilt exactly → lineage stub | **158** | HISTORY_STEMS 116 (the stem pinned to its own hash7 was the whole fix), SUBSTITUTION 42; all 158 `SAME`, 0 moving leaves, 0 unpinned serendipitous nodes |
| retired (explicit file deleted) | **33** | no candidate rebuilt them; every claimed field is held at ≤ the same rank by another scheme of the shape, no `shape@hash` pin names them; the content stays in the schemes history |
| kept explicit | **1** | `6x13x13-r678-derived-181ab96` (no rebuild found; one lineage pins it by hash) |
