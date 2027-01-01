# Coverage to max dimension 64 — phase 1: scope, pilot, costs (2027-01-01)

**Question.** Can the catalog cover every shape ⟨n,m,p⟩ with max dimension 33…64, beyond FMM-Lille's
range (it stops at 32)? Since 2026-12-22 nothing is copied, external schemes are pins only, and every
derived scheme is a lineage-only stub. Phase 1 inventories what has to move, lists the sources, measures
the costs and runs a pilot (Q, max dim 33–40). All ranks below are **upper bounds**, not optima.

## 1. Hard caps at 32

| Cap | Where | Effect above 32 | Verdict |
| --- | --- | --- | --- |
| `CatalogLimits.MAX_DIM = 32` | `FieldAwareLookup` (miss warnings only), `GenerateDerivedBounds` (cubic, non-cubic and big loops), `GenerateCitedBounds` (Hopcroft–Kerr family range), `FmmCrossCheck`, `ProjectFmmGaps`, `FmmSearchComparison`, `MaterialiseGaps` | the derived-bounds and cited-bounds files stop at 32; the FMM tools stop at FMM's own range | **Split.** Add a `CATALOG_MAX_DIM = 64` for catalog enumerations (derived bounds, gap lists) and keep 32 for the FMM-Lille tools (FMM has nothing above 32). The bounds files must not be enumerated per shape up to 64 (see §3). |
| `pantaCube(dim)` refuses `dim > MAX_CUBIC_DIM` (32) | `RecursiveMaterialiser` | no DIS09/Pan cube above 32 | **Stay.** LITA beats Pan at every n in 33–64 (table §2), and the engine offers LITA at any n ≥ 19. |
| LITA cube built before its rank is compared | `RecursiveMaterialiser.compose` | ⟨64,64,64⟩ ran out of an 8 GB heap building a LITA cube (103,367) that ⟨2,2,2⟩⊗⟨32,32,32⟩ (99,260) already beats | **Fixed in this PR** (`litaCubeCanWin`, `TestLitaCubeCanWin`). |
| `--min-dim` ignored by `--pin-large` | `ImportUpstreamSchemeRepos.planLarge` | a band run `--min-dim=33 --max-dim=64` would have pinned 169 schemes of dims 13–32 as well (another agent is pinning those) | **Fixed in this PR** (`TestImportUpstreamSchemeRepos.pin_large_honours_the_min_dim_band`). |
| `--max-dim` default 32 | `ImportUpstreamSchemeRepos`, `ImportPerminovSchemes`, `ImportMoosbauerFlips`; `sync-reference-catalogs.yml` passes `--max-dim=32` | the 3-hourly sync never pins anything above 32 | **Move to 64** in the sync once phase 2 is agreed (Paprzycki adds ~1 file a day above 32). |
| SPA | `docs/index.html` (`f-min-dim`/`f-max-dim` inputs `max="32"`), `docs/catalog.js` (`D = 32` grid, hash default `max: "32"`, `|| 32` fallbacks) | shapes above 32 are not selectable and the shape grid stops at 32 | **Move** (inputs to 64; the grid becomes two panels or a zoomable 64-grid). |
| Manifest | `GenerateCatalogManifest` shards by `max_dim` (`dNN`) | no cap: `d33…d64` appear by themselves | **Stay**, but size matters (§3). |
| `ReplaySnapshot` default `1..32`; `replay-snapshot.yml` bands 01-16 / 17-24 / 25-32 | quarterly cold replay | nothing above 32 is replayed from a cold cache | **Move**, sampled (§4). |
| `GUARD_MAX_DIM = 17` | `TestCatalogOneLevelClosure` | guards one-level closure only to 17 | **Stay** for now (see the small-fixes PR: 32 still fails on 318 shapes until the closure lands). |
| Loops `n ≤ 32` | `VerifyWaksman1970`, `GenerateHk2npConstructed`, tests on LITA/Waksman/Rosowski/Sedoglavic coverage | data- or paper-specific ranges | **Stay.** |
| Engine shape loops | `SchemeSweep --band/--shape-file` | no cap | **Stay** (the pilot ran unchanged). |

## 2. External sources above 32

Every wired repository was listed at its HEAD (29 registry entries, file names only):

| Source | Shapes above 32 | How we hold it | Field |
| --- | --- | --- | --- |
| **Paprzycki 2026** (`compxed/fmm-4x4x6`, its `matmulcatalog-index.json`) | 103 with max dim 33–64 (+6 up to 112) | **all 103 pinned in this pilot** | Q 78, Q+F3 18, Z (and F2/F3) 7 |
| **Shukla 2026** (`chandanshukla1989/fmm_decompositions`) | ⟨10,13,36⟩:2786 | **pinned in this pilot** | as stamped |
| **KGP LITA** (`khoruzhii/lita`) | none published: archives ⟨11…32⟩ only (repo state 2026-12-12) | the Java port of their June generator, atom `TA_lita(n)`, builds any n ≥ 19 exactly; the October "improve even LITA" ranks (−1 on even n) exist only ≤ 32 | Q |
| **Schwartz–Zwecher 2025** (TA-New25) | rank claims for even n 34…60 in `docs/cited-bounds.json` | cited; also buildable (`TaNew25Construction`, atom `TA_SZ`) | Q |
| **DIS09 / Pan TA** | formula at any n | `PanTrilinearAggregation.cubicBound` | Q |
| FMM-Lille digest, Sedoglavic | none (5,426 entries, max dim 32) | — | — |
| Perminov, Sidebottom, He, Witteveen, the other 24 repositories | none | — | — |

Cube ranks, Q (upper bounds):

| n | LITA (June generator) | Pan/DIS09 | Schwartz–Zwecher | one-level Kron/concat of our ≤ 32 bests |
| --- | ---: | ---: | ---: | ---: |
| 33 | **17,177** | 17,576 | — | 17,349 |
| 34 | **17,772** | 17,850 | 17,790 | 18,737 |
| 40 | **27,727** | 27,880 | 27,748 | 27,888 |
| 48 | 45,975 | 46,256 | 46,000 | **45,332** (⟨2,2,2⟩⊗⟨24,24,24⟩) |
| 60 | 86,087 | 86,620 | 86,118 | **83,118** (⟨2,2,2⟩⊗⟨30,30,30⟩) |
| 64 | 103,367 | 104,000 | 103,400 | **99,260** (⟨2,2,2⟩⊗⟨32,32,32⟩) |

LITA beats Schwartz–Zwecher by 18–33 at every even n, and Pan everywhere; from about n = 45 a Kronecker
product of a ≤ 32 cube beats all three formulas. So a **cited** Schwartz–Zwecher bound at n = 48, 50, 60
already sits above a stub we can write. Porting `lita.py`/`lita_odd.py` (the declared follow-up in
`LitaNpzCubes`) would bring the October even-n improvement above 32 too.

## 3. Costs

**Shapes** (sorted n ≤ m ≤ p, n ≥ 2): 5,456 up to 32; **38,224** with max dim 33–64 (7×); 5,204 in 33–40.
A one-level concat/Kron DP over the current per-field Q bests predicts an improvement over naive on
every one of the 38,224 (total predicted gain 796 M products), over 16 dependency levels (11,227 at
level 1).

**Stubs and repository growth.** The pilot's stubs average **3.3 KB** (concat/Kron/cube/pin lineages);
the 17–32 sections average 11–16 KB because recombination and serendipitous lineages are longer. The
schemes repository is 434 MB for 34,585 files today.

| Scope | Stubs | Size |
| --- | ---: | ---: |
| Q only, one best per shape | ~38 k | ~130 MB |
| Q, Z, F2, F3, one best per shape and field | ~150 k | ~0.5 GB |
| same, with recombination-style lineages | ~150 k | ~2 GB |

Keep **only the best stub per shape and field** above 32 (drop dominated stubs at write time, no
history), otherwise git history multiplies this.

**Manifest and SPA.** 1.24 KB per manifest row today (36 MB, 29,358 rows). Q-only above 32 adds ~47 MB;
four fields ~190 MB. The SPA loads shards lazily by band, so page weight is fine, but the
regeneration bot commits `docs/catalog/*.json` after every pointer advance: each regeneration of the
33–64 shards rewrites tens of MB into the code repository's history. Recommendation: partial
regeneration (`--max-dims`) only for the changed bands, and a slimmer row above 32 (no `buds`,
`bud_classes`, human forms).

**Replay cost, measured** (M-series laptop, 3 threads, `-Xmx8g`, JVM start + index ~40 s included):

| Operation | Wall | Peak RSS |
| --- | ---: | ---: |
| build LITA ⟨33,33,33⟩ and ⟨40,40,40⟩ (engine, both) | 117 s | 9.0 GB |
| build LITA ⟨34…39⟩ (six cubes) | 166 s | 8.9 GB |
| materialise ⟨64,64,64⟩ = ⟨2,2,2⟩⊗⟨32,32,32⟩ | 111 s | 8.1 GB |
| the same before the LITA pre-check | OOM at 8 GB | — |
| cold `VerifySchemes --check=rank` of the two dim-64 files | 11 s | — |
| concat/Kron sweep, 150 random level-1 shapes in 33–40 | 258 s (**1.7 s/shape**) | 9.1 GB |
| concat/Kron pass 1 over all 3,225 level-1 shapes of 33–40, heaviest first, stopped after 42 min | 117 written, **261 ran out of the 8 GB heap** (3 threads) | 8.7 GB |

Heap, not CPU, is the limit. The LITA cubes n ≈ 33–44 are the heaviest atoms (exact `BigFraction`
construction), and even-n LITA at 64 does not fit in 8 GB. The heavy composites (smallest dimension
≥ ~20, e.g. ⟨24,31,37⟩) ran out of 8 GB three at a time, in `Verifier.passesRandomMatmulSpotCheck` on the
candidate's factor columns: they need one worker per ~8 GB (or a memory-weighted admission, as
`ApplyMergePlanToStubs --heavy-permits` does).

**Where a shape's time goes** (60 thread samples of the three sweep workers, pass 1): upstream-pin
decode and JSON parse 28 % (the same large Orly/Paprzycki/Sidebottom pins are decoded again and
again: the pin cache, one eighth of the heap, does not hold them at this size), content hash of the
result 23 %, the spot-check verification 20 %, write-time metrics (shared-product census, proven
fields and metrics, buds) 15 %, replay of stub children 12 %, the concat/Kron composition itself 2 %.
So pricing is cheap; the cost is materialising and certifying each candidate. Phase-2 levers: a pin
cache sized for dims > 32 (or decoded pins kept as compact rational columns), hashing and verifying
only the winner (not every candidate), and skipping the write-time census above 32.

**Extrapolation.** Light shapes (smallest dimension < ~20, about two thirds of a band) run at ~1.7 s
each on 3 threads; heavy ones at ~10–20 s each on one thread per 8 GB. The 33–40 band (5,204 shapes)
is then ~1.5 h + ~6–8 h for Q alone on this machine; 33–64 (38,224 shapes, heavier on average) is
several machine-days per field without the levers above.

**CI budget** (well under 30 min per PR):
- `validate.yml` (schemes) and `test.yml` run `ReformatSchemes --check` and `VerifySchemes
  --check=lineage,coefficients` on the changed files. At seconds per dim-33…64 stub, a 5,000-stub band PR
  is hours. Above 32: **lineage** on every changed file (cheap), **coefficients/rank on a deterministic
  sample** (e.g. 100 files by hash prefix) per PR, the rest nightly in `verify-catalog.yml`, sharded.
- `ReplaySnapshot` (quarterly, cold cache): the 25–32 band is 28.8 G cells for 4,612 files (6 shards,
  ≤ 1 h each). A dim-48 scheme is ~13× the cells of a dim-28 one, so a full 33–64 snapshot is ~100× the
  25–32 band: too much. Replay **every leaf** (pins and formula atoms, which are what can disappear) and a
  rotating 1/12 sample of composites per quarter.
- `RestampStubRanks --direction=all` after a resync: run per band, the 33–64 bands on the schedule only.
- Closure tests read the manifest: keep `TestCatalogOneLevelClosure` at its guard; a 33–64 closure
  guard would be a scheduled job.

## 4. Pilot (Q, max dim 33–40)

- **Pins:** 103 Paprzycki schemes (max dim 33–64) and Shukla's ⟨10,13,36⟩:2786, pins only, gated
  exactly (`ImportUpstreamSchemeRepos --pin-large --min-dim=33 --max-dim=64`).
- **Cubes:** ⟨33…40⟩ over Q as `TA_lita(n)` stubs (17,177 … 27,727), ⟨64,64,64⟩ = 99,260 by Kronecker.
- **Concat/Kron loop to fixpoint** over every shape with max dim 33–40 (DP on the per-field bests →
  sweep level 1 → repeat). Results: see §6.
- **Machinery checks at this size:** replay, hash stamping, ProvenFields (the LITA cubes come out
  `fields = [Q,R,C]`, `fields_not = [F2,F3,Z]`; integer composites keep `Z`) and the cold rank check all
  behaved. Two silent failures found and fixed (§1: the LITA OOM, the ignored `--min-dim`). One known
  master-side issue: the 110 smrt pins (64-hex commits, schemes#42) are "lineage cycle detected" on
  master until #139 merges, so lookups skip them (they are rank ties, no record is lost).

## 5. Phase-2 recommendation

1. **Fields:** Q first (the largest gain, the FMM/Perminov scope), then Z and F2 by concat/Kron only
   (their ≤ 32 bests compose; LITA gives nothing there), F3 last.
2. **Shapes:** every shape to 64, band by band (33–40, 41–48, 49–56, 57–64), concat/Kron to fixpoint plus
   the LITA cubes n ≤ ~44. Projection, recombination and serendipitous strategies only on a curated
   subset (cubes and near-cubes), since they dominate cost and lineage size.
3. **Storage:** best stub per shape and field only; a slim manifest row above 32; partial manifest
   regeneration per band.
4. **Sources:** move the sync to `--max-dim=64` (Paprzycki publishes there daily); port `lita.py` so
   the even-n LITA improvement reaches 33–64; keep Schwartz–Zwecher cited (it is dominated).
5. **CI:** sampled verification above 32 per PR, full verification nightly and sharded, leaves-plus-sample
   replay snapshot (§3).
6. **SPA:** inputs to 64 and a second grid panel for 33–64.

## 6. Pilot results

Capped at about two hours of sweeping (the full loop would have taken ~9 h). Over Q:

| What | Files |
| --- | ---: |
| upstream pins, max dim 33–64 (Paprzycki 103, Shukla 1) | 104 |
| LITA cube stubs ⟨33…40⟩ and ⟨64,64,64⟩ = ⟨2,2,2⟩⊗⟨32,32,32⟩ | 9 |
| concat/Kron stubs (random sample of 150 level-1 shapes + 117 from pass 1) | 265 |
| dropped: dominated by a Paprzycki pin of the same shape and fields | 2 |
| **total new files** | **378** (377 shapes, avg 2.5 KB) |

- Every derived stub is the first scheme we hold for its shape (the naive product was the only bound):
  mean rank / naive 0.54, best 0.38. Lineage ops: ConcatCols 210, KronProduct 54, cube atoms 8,
  SumInner 2. All ranks are upper bounds.
- Against published claims: the LITA cubes beat Schwartz–Zwecher's cited ⟨34⟩, ⟨36⟩, ⟨38⟩, ⟨40⟩ (by
  18, 19, 20, 21); ⟨64,64,64⟩ = 99,260 is below the cited TA-New25 (103,400) and the LITA formula
  (103,367).
- Checks on all 378 files: `ReformatSchemes --check` canonical; `VerifySchemes
  --check=lineage,coefficients,rank --min-dim=33 --max-dim=64` with the replay cache off: 378 scanned,
  0 failures, 6 min (~0.9 s per file cold, 3 threads). `lineage` and `coefficients` alone are
  metadata-only for stubs, so the per-PR check stays cheap; `rank` is the replay.
- Not done: levels 2–5 of the 33–40 band, Z/F2/F3, projection/recombination, bands 41–64.

## 7. Phase 2, step A: engine and caps (2027-01-01)

**Profile of a 33–40 materialize sweep** (JFR, 40 level-1 shapes, 3 threads, `-Xmx8g`), by inclusive
share of samples: content hash 38.5 %, stub write incl. write-time metrics 18.8 % (the
shared-product census alone 14.8 %, a `Rational` gcd per coefficient), replay of the written lineage
13.7 %, JSON parse 11.2 %, pin decode 6.8 %, spot-check 4.4 %. The search itself (`findBestStrategy`)
is negligible. Only the winner of a shape is ever built, hashed and written (one strategy per shape,
chosen on ranks): the waste was the *same* winner hashed four times on its way to disk and every pool
leaf re-hashed per pool build.

**Changes.**
- `SchemeIO.contentHash` is memoised per `NonCubicBilinearAlgorithm` instance (the factors are final and
  immutable) and has an `int` fast path for small integral factors, byte-identical to the legacy hash
  (`TestContentHashMemoAndFastPath`, 400 random schemes against `legacyDoubleContentHash`).
- `Rational.ofInt` shares the 257 small integers; `SparseFactorMatrix.exactAt` uses it.
- `SharedProductCensus` groups columns of ints led by ±1 without `Rational` arithmetic
  (`TestSharedProductCensusIntegerFastPath`: same census as the general path on 100 random schemes).
- Pin stubs: the lookup keeps path → pin (`FieldAwareLookup.PIN_STUBS`) and serves the matrices from
  `UpstreamPin.buildCached`, no longer a second compacted copy in the parse cache. (Raising that cache
  to 1/4 of the heap was tried and reverted, see below.)
- Memory admission: `SchemeSweep --mode=materialize` splits shapes into a light and a heavy lane.
  Heavy = current rank (naive when absent) × (nm + mp + np) ≥ 30 M cells (`--heavy-cells`); the heavy
  lane has one thread per 8 GB of heap (`--heavy-lanes`), the light lane the other threads.
- Memory recovery. The first full 33–40 pass (10 GB, 4 threads) still ran out of memory: at 60 M cells
  in the light lanes, then, once the heap was full, on every heavy shape in a row (275 of 2,915, a few
  seconds apart). A class histogram showed 115 M `BigInteger`s (9.6 GB), the sparse factors of
  rational schemes with a large shared denominator, held by caches each sized as a share of the heap
  (parse 1/8, pins 1/4, stub replays heap/32 *dense cells*). Now: pins 1/8; the replayer's stub caches
  are weighed in retained bytes (1/8 and 1/16); and `SchemeSweep.withOomRetry` releases every
  in-memory matrix cache and retries a shape once after an `OutOfMemoryError` (`TestSchemeSweepOomRetry`).

**Measured** (same shapes, same machine, fresh replay cache per run, files written then removed):

| Sample | Before | After | Peak heap before → after |
| --- | ---: | ---: | ---: |
| 40 light level-1 shapes, 33–40 | 129 s | 87 s (**1.48×**) | 4.9 → 4.0 GB |
| 6 shapes that ran out of memory in pass 1 (run alone) | 97 s (3 parallel) | 83 s (1 heavy lane) | 5.1 → 4.1 GB |
| 6 other heavy shapes | 85 s (3 parallel) | 95 s (1 heavy lane) | 5.2 → 4.2 GB |

The written files are identical (same names, i.e. same content hashes). Run alone, the pass-1 shapes
fit in 8 GB even before; pass 1 ran out of memory after hours of accumulated caches with three heavy
shapes in flight, which the heavy lane now excludes.

**Caps.** `CatalogLimits.CATALOG_MAX_DIM = 64` (catalog enumeration: lookup miss reports, sync bands,
importer default) and `FMM_MAX_DIM = 32` (FMM-Lille tools); `MAX_DIM` stays 32 for the per-shape
bounds files. The reference sync imports at `--max-dim=64`. The SPA's max-dim filter and heatmap go to
64, the shards above 32 load on demand. Manifest rows above 32 are slim: no bud structure, no
FMM-Lille cross-reference (`GenerateCatalogManifest.slimAbove32`).

**Replay and CI.**
- `ReplaySnapshot` replays every pin and formula atom, and every derived stub up to 32; above, a
  rotating slot of 12 by calendar quarter (`--sample-composites-above`, `--rotation=K/N`), so every stub
  above 32 is rebuilt from a cold cache within three years while every leaf is rebuilt each quarter;
  four new `d33-64` shards.
- `VerifySchemes --check=rank` gets `--files=@list`, `--sample-above=D` and `--rotation=K/N`. The daily
  run replays one seventh of the derived stubs above 32 (ISO day of the week: each once a week); a pull
  request now replays its changed stubs, all of them up to 16 and a fixed tenth above.
- `VerifyAllSchemes` verifies stubs compositionally (no replay), so its per-PR cost does not grow with
  the dimension.
