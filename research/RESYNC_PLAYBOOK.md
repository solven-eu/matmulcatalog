# Resync playbook — every upstream source, one pass

The catalog tracks six upstream sources. "Resync" means: refresh what they
publish, import every scheme we lack through the exact gates, close what is still
above them with our own operators, regenerate the committed artifacts, and read the
comparison reports until nothing upstream is below us (or the residue is audited).
The 3-hourly CI job (`sync-reference-catalogs.yml`) runs steps 1, 2 and the manifest
half of 5 on its own; the daily `regenerate-catalog.yml` runs 3 and 5; the weekly scan
(`scan-upstream-sources.yml`) runs step 8, opens an `upstream-gap` issue when a strict
gap exists and uploads the **closure input** (`upstream-gaps.json` + `upstream-gaps.txt`,
see step 8) with the run's artifact. **Step 4 — the closure — runs in no CI job**: it is
CPU-heavy, writes scheme files and needs a human read of what it produced. A gap the scan
detects therefore stays open until someone runs step 4 from the gap list (issue #23,
2026-11-09: 44 FMM rows re-priced upstream by `ProjOfAlongMode`, detected on time,
closed by nothing). A manual resync (PR #11 of 2026-09-30/10-12, this one of 2026-10-13)
is the same sequence plus the closure step.

## The sources

| source | what it publishes | channel | attribution |
|---|---|---|---|
| **FMM-Lille** (`fmm.univ-lille.fr`) | the index of best ranks per format (≤ 32), per-format pages with recipes, tensor artifacts `{shape}_tensor.mpl.bz2` | digest: `SyncReferenceCatalogs --fmm`; artifacts by hand: `ImportFmmTensorArtifacts` (parser `io.MapleTensorParser`); unverified index rows: `references/fmm-artifact-audit.json` | aggregator — `GenerateCatalogManifest` resolves the per-format citation |
| **Sedoglavic `fmm_digest`** | the same index as a JSON digest (`references/sedoglavic-fmm-sota.json`) | `ScanUpstreamSources --refresh` (both layouts; a digest that reads as 0 entries warns, never "0 gaps") | — |
| **Perminov** (`dronperminov/FastMatrixMultiplication`) | `status.json` (≤ 16, per Q/Z/ZT), `schemes/results/*` (his own explicit schemes incl. the serendipitous reaction bases), `schemes/known/<sub>/` (mirrors of others), the 17–32 serendipitous band (`references/perminov-serendipitous-17-32.json`, static) | `SyncReferenceCatalogs --perminov`; `ImportPerminovSchemes` (results/ plus the `known/tensor` files that beat the catalog in their class; pins only; keyed `(shape, rank, ZT⊂Z⊂Q)` from content; warns on an unmapped `known/<sub>`; every unreadable file is a workflow warning) | `PerminovKnownAttribution` (sub-folder → author; third-party files under `results/` listed explicitly) |
| **Witteveen 2026** (`MerlijnW70/fmm-schemes`, CC BY 4.0) | explicit ZT schemes ≤ 16 | `UpstreamSchemeRepos.WITTEVEEN` → `ImportUpstreamSchemeRepos` | `Witteveen 2026`, REFERENCES [90] |
| **Cloudroom Math 2026** (`matyasstoch/cloudroom-math`, Apache-2.0) | explicit schemes, mostly 17–32 | `UpstreamSchemeRepos.CLOUDROOM` → `ImportUpstreamSchemeRepos` | `Cloudroom Math 2026`, REFERENCES [91], issue #12 |
| **mizopl / we*star 2026** (`mizopl/we-star`, MIT) | explicit ZT/Z rank schemes ≤ 16 (`zt_rank_schemes/`) and 48 addition-reduced SLPs in Perminov's `_reduced` layout (`slp_addition_reduced/`); a Perminov-format `status.json` | `UpstreamSchemeRepos.MIZOPL` → `ImportUpstreamSchemeRepos` (a program is replayed with `SlpJson` and attached to the scheme we hold with the same matrices as `min_additions` + `slp`, or written as a new scheme); `ScanUpstreamSources` reads the `status.json` on the Q / Z / ZT axes | `mizopl 2026`, REFERENCES [92], issue #20; Perminov mirrors four under `known/mizopl/` (`PerminovKnownAttribution` → SKIP_FRESH_IMPORT) |
| **Sidebottom 2026** (`gsidebottom/mat_mul`, Apache-2.0) | 1030 explicit schemes as gzipped rank-row JSON: `schemes/` (≤ 16, with PLinOpt programs), `large/` (deletions from the LITA squares + 2-reduction, 17–32), `products/` | `UpstreamSchemeRepos.SIDEBOTTOM` → `ImportUpstreamSchemeRepos` (reader `io.RankRowSchemeJson`); **explicit import capped at max dimension 16**, the rest listed in `references/catalogs/upstream-repo-ranks.json` and read by the scan | `Sidebottom 2026`, REFERENCES [93]; Perminov mirrors four under `known/gsidebottom/` (SKIP_FRESH_IMPORT) |
| **He 2026** (`heht24-cyber/fmm-oblique-records`, MIT) | 58 explicit schemes (10 ≤ 16, 48 up to 30), gzipped rank-row JSON; Perminov issue #18 | `UpstreamSchemeRepos.HE_OBLIQUE`, same cap and digest | `He 2026`, REFERENCES [94] |
| **Canli 2026** (`arhancanli/quantavane-fmm-records`) | ⟨9,10,11⟩=640 (two schemes), ⟨9,11,11⟩=708 and the intermediate 641–643, 709 as Maple tensors (`.mpl.bz2`) | `UpstreamSchemeRepos.CANLI` pins the origin's Maple files (`--pin-large`, pin only: licence unclear for the schemes); Perminov's `known/arhancanli/` stays mapped, never imported | `Canli 2026`, REFERENCES [95] |
| **Stapleton 2026** (Perminov's `known/stapleton/additions_reduced_ZT/` only) | 80 addition-reduced ternary programs (`_reduced` layout) | `UpstreamSchemeRepos.STAPLETON` (SLP channel, as mizopl's) | `Stapleton 2026`, REFERENCES [96] |
| **Shukla 2026** (`chandanshukla1989/fmm_decompositions`, no licence file — reuse with attribution per README) | three integer schemes: ⟨14,18,19⟩=2829, ⟨10,19,24⟩=2723, ⟨10,13,36⟩=2786; FMM's `Shukla:2026aa` | `UpstreamSchemeRepos.SHUKLA` (rank-row JSON under `dimensions` / `rank`) | `Shukla 2026`, REFERENCES [97] |
| **KGP LITA** (`khoruzhii/lita`, no licence file) | the cubes 13³–32³ as `.npz` archives | `ImportKhoruzhiiLita --download --execute` (archives vendored under `external/khoruzhii-lita/`, stubs on `TA_lita_npz(n=N,r=R)`) | `Khoruzhii 2026`, REFERENCES [82] |

Contributions that arrive as a GitHub issue (issues #7, #8, #12) go through
`ImportContributedSchemes --meta=references/contributions/<x>.meta.json` and get a
record under `references/contributions/`.

## The pass

```bash
# 0. environment (this repo's JDK/Maven setup); every long step: background + heap dump flags
M="mvn -q -ntp exec:java -Dexec.mainClass="

# 1. digests
$M eu.solven.matmul.docs.verify.SyncReferenceCatalogs -Dexec.args="--perminov"
$M eu.solven.matmul.docs.verify.SyncReferenceCatalogs -Dexec.args="--fmm"

# 1b. new contributors: people announce schemes in Perminov's issues/PRs, and he mirrors some under
#     schemes/known/<sub>, which nobody imports until mapped (avecvu, aviv-stack and five mirror folders
#     were found this way, 2026-12-16). Exit 1 = something to register (UpstreamSchemeRepos + REFERENCES +
#     PerminovKnownAttribution); also runs weekly in scan-upstream-sources.yml (summary only).
scripts/scan-perminov-contributors.sh

# 2. explicit schemes we lack (each importer: content-keyed idempotence, exact gate, dry-run available)
$M eu.solven.matmul.docs.migrate.ImportPerminovSchemes            # results/* + known/tensor records, as pins; warns on new known/<sub>
$M eu.solven.matmul.docs.migrate.ImportUpstreamSchemeRepos        # every registry repo
$M eu.solven.matmul.docs.migrate.ImportKhoruzhiiLita -Dexec.args="--download --execute"

# 3. where are we still above an upstream rank?
$M eu.solven.matmul.docs.verify.FmmCrossCheck                     # references/fmm-cross-check.md: WORSE / UNVERIFIED / BETTER
$M eu.solven.matmul.docs.verify.CompareReferenceCatalogs          # references/reference-comparison.md: vs min(FMM, Perminov)
#    (Perminov's 17–32 band: ProbeFindRank over the 971 formats of perminov-serendipitous-17-32.json)

# 4. close the WORSE rows with our operators (loop until no progress)
#    Input: the shape list the weekly scan uploaded (download it, or write it locally with step 8's
#    --shapes-out). Leading token NxMxP, then ours / upstream / gap / kind / sources — the kind
#    (from FMM's recipe cell) says what the row needs: closure-candidate:{projection,kron,block-sum,
#    serendipitous} → the operators below; base-candidate → import a reaction base (fmm-gap §3),
#    sweeping cannot reach it; upstream-unverified rows are not in the file.
gh run download <run_id> -n upstream-scan-<run_id> -D target/upstream-scan
cp target/upstream-scan/upstream-gaps.txt target/fmm-worse.txt
$M eu.solven.matmul.docs.explore.ProjectFmmGaps -Dexec.args="--shapes-file=target/fmm-worse.txt --passes=2"   # coordinate projection scatter
#    an FMM row that reads `ProjOfAlongMode(⟨parent⟩, mode)` is NOT a coordinate projection: it is Lemma 1 of
#    fmm.univ-lille.fr/projalongmode.html — drop one index of p / m / n by SUBSTITUTING the slice's variables,
#    which kills m / n / p products from ANY representative (the coordinate scatter above saw 0 on every axis
#    of the Kronecker stubs behind issue #23: ⟨9,18,18⟩:1600 → ⟨9,17,18⟩:1591 → ⟨9,17,17⟩:1574 upstream).
#    `catalog.SubstitutionProjection` + the `SubstProject` lineage node implement it; this driver replays it over
#    every one-larger parent on disk, in every axis order (p-then-m gives ⟨9,17,17⟩=1570, below FMM's 1574):
$M eu.solven.matmul.docs.migrate.MaterialiseSubstitutionProjections -Dexec.args="--shapes-file=target/fmm-worse.txt --execute"
#    then the concat/kron tier below, so block-sum rows (⟨9,17,k⟩ = ⟨9,17,18⟩ + ⟨9,17,k−18⟩, ⟨17,17,26⟩ = ⟨9,17,17⟩ +
#    ⟨17,17,17⟩) follow from the new parents; iterate the pair once more. Coordinate margins still add on top
#    where a factor REPRESENTATIVE carries a common rank-1 direction — rebased factors as margin bases:
$M eu.solven.matmul.docs.migrate.MaterialiseVectorProjections -Dexec.args="--shapes-file=target/fmm-worse.txt --execute"
$M eu.solven.matmul.docs.SchemeSweep -Dexec.args="--mode=materialize --field=Q --config=simple \
     --strategies=concat,kron,recomb --shape-file=target/fmm-worse.txt --threads=4"
#    `simple` is the cubic root pool (six cubic bases, no ⟨2,3,3⟩ / ⟨2,4,4⟩): its fixpoint says nothing
#    about rectangular bases. Run the rectangular tier, then the default pool (no --config =
#    defaultLarge: rectangular ≤ 5, cubic ≤ 8, PLUS every file the catalog's lineages already stand on,
#    whatever its dimension — pool = cap + proven-useful list, 2026-10-21, `TestProvenOuterBases`):
$M eu.solven.matmul.docs.SchemeSweep -Dexec.args="--mode=materialize --field=Q --config=rectangular \
     --baseShape=rectangular --strategies=recomb --shape-file=target/fmm-worse.txt --threads=4"
$M eu.solven.matmul.docs.SchemeSweep -Dexec.args="--mode=materialize --field=Q \
     --strategies=recomb --shape-file=target/fmm-worse.txt --threads=4"
#    a base newly registered in the root pool re-prices every stub standing on that shape (issue #8 put
#    two ⟨2,4,4⟩ reps in; the 360 ⟨2,4,4⟩-outer stubs were only ever optimised against one — re-sweeping
#    them gave 129 records in 20 s, 2026-10-21): list the shapes, then
#    grep -rlE '"lineage_compact": "R\[(2x4x4|4x2x4|4x4x2);' src/main/resources/catalog/schemes | xargs grep -h '"n": \[' \
#      | sed -E 's/[^0-9,]//g' | sort -u | awk -F, '{print $1"x"$2"x"$3}' > target/rerun-shapes.txt
$M eu.solven.matmul.docs.SchemeSweep -Dexec.args="--mode=materialize --field=Q --config=rectangular \
     --baseFilter=2,4,4 --strategies=recomb --maxNodes=60000000 --shape-file=target/rerun-shapes.txt --threads=12"
#    uneven recombinations leave operand cells no block reaches (Strassen's A11+A22 on 6×5 + 5×6): a leaf
#    product reading only those cells is dead, yet the sweep counts it. Every outer-base REP × orientation ×
#    allocation, each leaf relabelled / changed of basis so its rank-one factors land there, DCE'd at replay
#    (Aviv Orly's issue-#32 recipe, ⟨11,11,20⟩:1510; 2026-12-26 rebuilt 20+ of his rows this way):
$M eu.solven.matmul.docs.migrate.MaterialiseDceRecombinations -Dexec.args="--field=Q --targets=NxMxP:posted,… --bases=2x2x2,2x2x3,2x3x4 --execute"
#    kin-row reduction (2026-12-30, issue #33): the same tilings, the leaves' changes of basis chosen so that
#    products die AND instances of products of different base products read the same forms, which merge
#    (MergeShared, recorded). The plain-cheapest tiling is rarely the merge-cheapest: keep --top wide (≥ 150
#    for dims > 16). Re-plan the existing recombination stubs too (ApplyMergePlanToStubs):
$M eu.solven.matmul.docs.migrate.MaterialiseMergeRecombinations -Dexec.args="--field=Q --targets=NxMxP[:posted[:issue]],… --bases=2x2x2 --top=60 --restarts=8 --execute"
$M eu.solven.matmul.docs.migrate.ApplyMergePlanToStubs -Dexec.args="--field=Q --max-dim=16 --execute"
#    dims 17–32 (2026-12-31: 15.6k stubs): every derived stub, recombinations re-planned, the others replayed for
#    their free merges (--all-stubs); a new best over ANY field it is proven valid over is written (Z/F2/F3 too).
#    Order the list: stubs with mergeable_products > 0, then recombinations, then the rest, catalog-best first.
$M eu.solven.matmul.docs.migrate.ApplyMergePlanToStubs -Dexec.args="--field=Q --min-dim=17 --max-dim=32 --all-stubs --threads=3 --files=<list> --tsv=<out.tsv> --execute"
#    then stamp the verdicts (discovery true/false/TBD + attribution_for_rank) checked against FMM/Perminov/upstream ranks:
$M eu.solven.matmul.docs.migrate.StampDiscoveryVerdicts -Dexec.args="--tsv=<header file\tdiscovery\tattribution_for_rank\tdiscovery_note>.tsv --source=<source label> --execute"
#    free merges inside a named scheme (shared-products census hits; the child is the pin's own lineage):
$M eu.solven.matmul.docs.migrate.MergeSharedOnSchemes -Dexec.args="--files=known/sectionN/<file>.json,… --execute"
$M eu.solven.matmul.docs.migrate.MaterialiseSerendipitousWins -Dexec.args="--shapes=..."   # serendipitous products
#    an FMM "serendipitous" recipe we cannot price: the base REPRESENTATIVE is the variable —
#    walk it (persists a reaction base when it builds below the catalog), then materialise:
$M eu.solven.matmul.docs.explore.ProbeSerendipWalkGen -Dexec.args="16 20 28  4 5 7  4 4 4"
#    a row that survives: FMM artifact audit (download the artifact, read its rank → fmm-artifact-audit.json;
#    read the page recipe too — the index may be the recipe re-priced with today's ingredients)
#    stubs whose leaves are bare / legacy-stem refs replay LOWER once ingredients improved — restamp them
#    (2026-10-18: 510 loose stubs, 114 of them below the catalog-best their shape reported):
$M eu.solven.matmul.docs.migrate.RestampStubRanks -Dexec.args="--direction=all --execute"
#    fields too: a stub's fields[] is the intersection of its leaves', and a new catalog-best at a leaf's
#    shape (or a pinned leaf read as its shape's best, the bug fixed 2026-12-16: 65 stubs claimed Z/F2)
#    moves it. List the disagreements, then replay the listed shapes (coefficients decide):
$M eu.solven.matmul.docs.verify.AuditPinnedLeafFields              # prints --shape=… for the next line
$M eu.solven.matmul.docs.migrate.RestampStubFields -Dexec.args="--shape=<list> --apply"
#    then note which of our derived schemes reach a rank an outside source published (idempotent):
$M eu.solven.matmul.docs.migrate.StampReproductions -Dexec.args="--execute"

# 5. regenerate the committed artifacts (CI order)
#    --metrics-cache: pin stubs whose bytes are unchanged are not decoded again (2026-12-30: decoding the
#    ~6,000 pins without stamped additions was 97% of the run — 8 min locally, 55 min on a cold CI runner;
#    ~20 s warm). Byte-identical to a run without it (TestGenerateCatalogManifestIncremental). The workflow
#    keeps the cache in actions/cache and drops its content on Sundays (--refresh-metrics-cache).
$M eu.solven.matmul.docs.generate.GenerateCatalogManifest -Dexec.args="--metrics-cache=$HOME/.cache/matmulcatalog/manifest-metrics.json.gz"
$M eu.solven.matmul.docs.generate.GenerateCitedBounds
$M eu.solven.matmul.docs.generate.GenerateDerivedBounds
$M eu.solven.matmul.docs.verify.FmmCrossCheck
$M eu.solven.matmul.docs.verify.CompareReferenceCatalogs
$M eu.solven.matmul.docs.generate.GenerateFmmGapReport

# 6. audit automated imports (discovery TBD → verdict) once the source's own table has been read
$M eu.solven.matmul.docs.migrate.RestampContributedProvenance -Dexec.args="--meta=references/contributions/<x>.meta.json --execute"

# 7. guards, then commit everything the steps wrote (schemes, external/, digests, docs/*.json, reports)
mvn -q test -Dtest='TestSweepSpotsSota,TestFmmArtifactAudit,TestScanUpstreamSources'

# 8. the alert view (what the weekly job sees) + the closure input it hands over (step 4's shape file)
$M eu.solven.matmul.docs.explore.ScanUpstreamSources -Dexec.args="--refresh --out generated/UPSTREAM_SCAN.md \
     --gaps-out generated/upstream-gaps.json --shapes-out generated/upstream-gaps.txt"
```

"Done" = `FmmCrossCheck` WORSE 0, every UNVERIFIED row audited at its current index
value, `CompareReferenceCatalogs` worse rows ⊆ the audited ones, the Perminov band
worse 0, the scan's strict gaps 0 — and a `research/DISCOVERIES_PENDING_ANALYSIS.md`
entry with the numbers.

## Adding a source

- A GitHub repo of Perminov-style JSON files: one `UpstreamSchemeRepos` entry (path
  pattern, label, `source`, citation), a REFERENCES entry, a `docs/catalog.js`
  source → reference mapping, and — if Perminov mirrors it — a
  `PerminovKnownAttribution` case. The importer's unmapped-subtree warning is how
  such a mirror announces itself.
- A repository whose schemes are too many / too large to hold as explicit files (Sidebottom:
  1007 rational schemes of rank 2000–12000 above dimension 16, 390 MB gzipped): give the
  registry entry an `explicitMaxDim`. The importer then lists what lies above the cap in
  `references/catalogs/upstream-repo-ranks.json` (lowest rank per sorted shape, from the
  file listing) and `ScanUpstreamSources` reports every such row as a `base-candidate` — the
  schemes stay visible as gaps instead of silently absent. Holding them needs an
  archive-backed lineage atom (the `TA_lita_npz` pattern), not catalog JSON.
- Any other format: a parser in `io/` and an importer in `docs.migrate` that ends in
  `ImportContributedSchemes.gate` / `write` (the `.npz` and Maple-tensor importers are
  the templates).
- Rank claims without matrices: `GenerateCitedBounds` (`docs/cited-bounds.json`).

## What silently broke before, and the guard that now exists

| failure | guard |
|---|---|
| scan read "ours" from filenames (7 of 11k matched) → "Strict gaps: 0" for 3 months | `TestScanUpstreamSources` (content-driven, > 4000 shapes) |
| scan parsed Sedoglavic's old map layout only → 0 entries, "0 gaps" (2026-10-09 layout change) | both layouts + 0-entries warning; `sedoglavic_digest_is_read_in_both_layouts` |
| importer keyed by `(shape, rank)` from filenames → ZT records and content-distinct bases skipped | `KnownSchemeKeys` + `TestKnownSchemeKeys` |
| new `known/<sub>` mirrors invisible (Witteveen, LITA, Cloudroom) | unmapped-subtree warning + `TestImportPerminovSchemes` |
| a new upstream JSON layout fails every file, job green (Perminov's `dimension`/`rank`, 2026-12-29: 22 files, 3 days) | `::warning` annotation per file + `TestImportPerminovSchemes.the_importer_decodes_the_dimension_rank_layout` |
| `known/tensor` ternary records reachable by no channel (ZT ⟨4,8,12⟩=272, ⟨6,8,9⟩=296) | status.json-driven `tensorCandidates` + `TestImportPerminovSchemes.tensor_candidates_*` |
| audit entries never expired → rows hidden after the index moved | `index_rank` on every entry, `FmmArtifactAudit` + `TestFmmArtifactAudit` |
| exact verifier rejected denominators > 1024 → two bases "FAIL" every run | `TestExactVerifierLargeDenominators` |
| re-stamp "succeeded" without writing (`updateFields` never clobbers) | `TestRestampContributedProvenance` |
| a stub's recorded rank drifted below what its lineage replays (legacy/bare refs follow the catalog-best, serendipitous nodes re-derive, a pinned stub pins a lineage not matrices) — two false claims found 2026-10-14, nothing re-read `m` after write | `VerifySchemes --check=rank` (daily schedule), `TestVerifySchemes.rank_check_flags_a_stub_recorded_below_its_replay`; repair with `RestampStubRanks` |
| the lineage-ref audit kept its own grammar: 17 859 "UNRESOLVABLE" refs that all replayed (canonical stems, `TA_lita(n=N)`, `… :: CANONICAL` labels) and 4 "dangling" pins that were F₂ files under a C lookup | `AuditLineageRefs` delegates to `LineageReplayer.classifyLeaf` under the file's `fields[]`; `TestAuditLineageRefs` |
| the materialiser emitted canonical filename stems as UNPINNED leaves (419 distinct), so stub ranks moved with every import — 510 loose stubs on 2026-10-18, 114 hiding a record | `Lineage.atomFromFilename` pins `shape@hash7` (`TestLineageAtomFromFilename`); `RestampStubRanks --direction=all --execute` after every resync |
| the lineage JSON parser read a Recombination's `leaves` before its `base` while the writer renders base first — a shared-base back-reference became a literal `Atom("@ref?:L0")` on every read → write round trip (39 files after the 2026-10-19 restamp, 1 older) | `SchemeIO.readLineage` resolves back-references on demand; `TestLineageJsonSharedNodes` |
| the weekly scan's `fetch` wrote the download over the existing file without truncating (`BodyHandlers.ofFile(dst)` = CREATE+WRITE): a longer destination kept its old tail and the digest stopped parsing — would have crashed the job the day upstream shrinks the file | `TRUNCATE_EXISTING`; `TestScanUpstreamSources.fetch_truncates_a_longer_existing_file` |
| the replayer resolved a bare shape ref with `findFile`, which ranks commutative-only entries too (Rosowski ⟨2,2,n⟩ = 3n+1 below the NC best; unreplayable, so a warning-and-fallback hid it) | `FieldAwareLookup.findNcFile` in `resolveShape`, `classifyLeaf`, the cycle checks; `TestReplayLeafFallback.bare_shape_ref_resolves_to_the_non_commutative_best` |
| the default recombination pool capped non-cubic bases at dim 5 while committed stubs stood on dim-6/7 outer bases that only one-off `--base=` runs had offered (⟨3,4,6⟩, ⟨2,5,6⟩, ⟨3,4,7⟩, ⟨2,6,6⟩, …): the closure could not re-derive what the catalog held, so its "no improvement" fixpoint over those shapes was a statement about the pool; and the playbook's closure step ran `--config=simple`, six cubic bases | pool = cap + proven-useful list: every file the lineages name as a recombination base is admitted whatever its dimension (`ProvenOuterBases`, read from the catalog, not curated); `TestProvenOuterBases` (every outer base of every committed lineage is offered by the default pool); step 4 runs the rectangular tier and the default pool |
| the weekly scan crashed (digest download kept an old tail) while its `if: always()` steps posted the stale committed `generated/UPSTREAM_SCAN.md` from 2026-09-30 — issue #16 received "4151 strict gaps" twice (2026-10-26, 2026-11-02) for a 1-gap reality | the report file is deleted before the run and untracked; the summary and issue steps run only on `steps.scan.outcome == success` |
| the scan compared the char-0 (Q) rank only, so a ZT or Z record we lacked at a shape whose Q rank we matched was invisible — the ten mizopl ZT records of issue #20 (and Perminov's own Z ranks below ours) never alerted | Z and ZT axes per Perminov-layout source, from `fields[]` and `SchemeIO.ternaryOf` (the catalog's one ZT definition); `TestScanUpstreamSources.local_z_and_zt_axes_follow_fields_and_coefficients` |
| `ImportContributedSchemes.write` rewrote an identical existing file from its matrices ("re-stamping metadata only") — every stamped key (`min_additions`, `slp`, provenance) wiped on a re-import, the normal path of an addition-reduced program over held matrices | the existing file is kept and only missing keys are added; `TestImportContributedSchemes.write_over_an_identical_existing_file_keeps_its_addition_metadata` |
| the sync job's `[unmapped-subtree]` warning fired every 3 h from 2026-11-12 (`known/stapleton`; `known/gsidebottom` and `known/arhancanli` from 2026-11-16) and nobody read it: three sources sat un-imported until 2026-11-24, six of the nine `base-candidate` rows of issue #25 among them; and the scan had no view at all of a scheme repository beyond what the importer had already pulled | the three subtrees are mapped and each has a registry entry (`TestImportUpstreamSchemeRepos.perminov_mirrors_of_2026_11_are_mapped_and_pulled_by_a_registry_entry`); the rank digest makes every listed repository a scan source (`TestScanUpstreamSources.repo_digest_rows_are_base_candidates_where_the_repository_is_lowest`) |
| the exact gate accumulated every tensor coefficient in a `HashMap<Long, BigInteger>`: fine for sparse integer schemes, but a dense rational scheme of rank ~2000 has ~10⁹ monomials — He's ⟨14,16,16⟩:2110 was still running after 30 min (2026-11-24), and since a file that never lands is retried, the 3-hourly sync would have timed out on it every run | above 5·10⁷ monomials the same identity is decided on residues (`Verifier.modularDiscrepancy`: moduli taken until their lcm exceeds twice the coefficient bound — a proof, not a sample); `TestVerifierModularExact` (both paths agree, incl. a perturbation by the first modulus) |
| `MaterialiseSubstitutionProjections` pruned a parent as hopeless from "twice the guaranteed saving", with the saving taken as the *smaller* of the two other dimensions — but the lemma saves a specific one (p-drop: `m`), so a parent whose real saving exceeded twice that minimum was skipped without a log line: ⟨6,24,30⟩:2520 was never tried for ⟨6,24,29⟩ (2520 − 24 = 2496 = FMM), and the run reported "no parent drops below it" | `hopeless(…)` over-estimates (the larger of the two other dimensions per dropped axis); `TestSubstitutionProjectionPruning` (exhaustive over small shapes: a parent the lemma wins from is never pruned) |
| two stub writers stamped `Z` on stubs whose lineage runs through a base declaring only `Q` — `MaterialiseSubstitutionProjections` from the built (integer) coefficients, `RestampStubRanks` by keeping the old stub's fields after its bare-shape leaves had moved to newly imported Q-only bases; and one explicit Perminov file carried a bare self-shape lineage that started resolving to a new Q-only best. Nothing failed locally — the PR's `VerifySchemes --check=lineage` refused five files | both writers stamp through `VerifyLineageFieldCompat.cappedAtLineageFloor` (`TestLineageFloorCap`); repair with `RestampLineageOverclaims --overclaims-only --execute`; run `VerifySchemes --check=lineage,coefficients,slp` (30 s) before pushing a closure |
| a stored `slp` was write-only: nothing could read a program back, so a wrong schedule (or count) would have sat in the catalog unchallenged | `SlpJson` reads both layouts and `SchemeSlp.reconstructs` replays them; the importer refuses a program that does not reconstruct its matrices; `TestSlpJson` |
| a pin stub, or a derived stub standing on one, could stop building (origin deleted, a fork without the commit, a leaf frozen to another scheme) and nothing would say so: every job read the warm pin cache or a handful of stubs. A cold replay on 2026-12-22 found 99 of the 398 smallest derived stubs reaching a pin replaying to another hash than their stamp (98 of them because `FreezeLineageLeaves` froze a legacy stem such as `2x4x11-r70-perminov_ZT-0ae9c5e` to the day's best, `2x4x11@a786a03`, not to the scheme the stem named), and one F₂ over-claim (⟨6,14,28⟩:1449, a sampled catalog-best) | monthly `replay-snapshot.yml` → `docs.verify.ReplaySnapshot`: every catalog-best scheme per (format, field) rebuilt from a COLD cache, hash + rank + identity checked, `replay-snapshot` issue on failure, release with the manifest and the redistributable bundle; `TestPinReplayColdCache` (network: origin, mirror-only, wrong sha256), `TestCatalogPinsWellFormed` (offline: every pin parses, is registered and mirrored), `TestReplaySnapshot` |
| 668 Aviv Orly files stayed in `upstream-refusals.json` for *precision* after the exact storage of #73 (2026-12-22) made them pass: an accepted file never cleared its ledger entry, and the gate's spot-check still ran on `double`s — unable to tell `1/d` from `1/(d+1)` for a 100-digit `d`, and passing anything once a value left the double range (NaN residual); the rank-row / dense-row readers used it to pick the `W` orientation; and the gate's integer / ternary class tested doubles within 1e-9, so 17 rational Orly schemes (a coefficient `1 + 1/d` reads as 1.0) were first pinned as `class=Z` while `ProvenFields` said Q only | `Verifier.passesRandomMatmulSpotCheckExact` (mod a 31-bit prime, exact residues) in the gate and both readers; exact `allIntegers` / `SchemeIO.isTernary` on `SparseFactorMatrix`; an accepted file clears its path's refusals; `TestImportGateExactCoefficients` |
| Sidebottom's `oblique/` (2026-11-29: 168 stored records, FMM-Lille's ⟨13,14,15⟩:1643 among them) was outside the registry pattern (`schemes|large|products`) for a month, silently | pattern extended; the importer reports files named like a repository's schemes in a directory its pattern does not list (`[layout]` + CI warning); `TestImportUpstreamSchemeRepos.sidebottom_oblique_records_are_read_and_unlisted_directories_are_reported` |
| Index-read repositories: Paprzycki's root index selects one scheme per format; 1,200 more sat only in 18 nested per-release indexes and ~1,300 scheme files in no index (the `[layout]` check is blind when the pattern is `(?!)`), so 1,020 pins and 148 Q records went unseen (audit 2027-01-01). Cloudroom's `schemes/ties/` (5) was outside its pattern | nested `**/matmulcatalog-index.json` read and merged, no registry change per release; Paprzycki's entry keeps a real pattern for unindexed files; Cloudroom's pattern reads `ties/`; `TestSchemeRepositoryIndex.a_nested_index_adds_its_paths_and_keeps_root_entries`, `TestImportUpstreamSchemeRepos.nested_indexes_are_discovered_in_the_tree` / `paprzycki_files_outside_every_index_are_read` / `cloudroom_ties_are_read`. Re-audit with `research/discovery-audits/freshness_pins_audit.py` |
| six more `known/<sub>` mirrors (DzialoC, ganador1, hawktalktech, paradigma, smrt-fmm-schemes, taiwancapex; Perminov's commits of 2026-12-20..30) sat unmapped for up to ten days behind the same warning: 130 schemes un-pinned, 38 of them records when posted (DzialoC's ℤ⟨3,15,15⟩=498, ℤT⟨13,16,16⟩=2000, …) | mapped + one registry entry each (`TestImportUpstreamSchemeRepos.perminov_mirrors_of_2026_12_are_mapped_and_pulled_by_a_registry_entry`); run `scripts/scan-perminov-contributors.sh` at every resync (step 1b) |
| whole-catalog `RestampStubRanks --direction=all` and `VerifySchemes --check=rank` ran out of 8 GB even on one thread (2026-12-30/31): every `shape@hash` ref decoded EVERY explicit file and upstream pin at its shape to hash it (MAT: 67 % of the heap one in-flight rational pin decode under `findByHash`), and the parse cache weighed BigInteger-backed pins at 12 bytes per non-zero (27 %, twice its budget). `RestampStubRanks` also replayed every stub over ℚ, so ~700 F₂-only stubs were reported "does not replay" and never checked | `findByHash` skips a candidate whose own stamps (stored frame = ref frame, full hash) rule it out, and the stub-hash scans read memoised stamps (`FieldAwareLookup.stampOf`) instead of re-parsing every file per ref; decoded pins and LITA cubes are cached by sha256 / atom (`LineageReplayer`); `SparseFactorMatrix.estimatedBytes` weighs the caches; `RestampStubRanks` replays each stub under `VerifySchemes.lookupFor`; `VerifySchemes --min-dim/--max-dim/--stubs-only` scope a run; `TestFindByHashReadsStampsFirst`, `TestRestampStubRanks` (F₂-only stub) |
| addition-reduced files (Perminov's `_reduced` layout) were never pulled once every repository became pin-only (`explicitMaxDim = 0`, 2026-12-22): `planLarge` dropped them and only the explicit path read them, silently; and a SHA-256 object-format origin (Lane Clark's `smrt-fmm-schemes`, 64-hex commits) could not be pinned, so it was read through Perminov's mirror, where nothing was pinned either (2027-01-01: 110 of its programs at ranks we hold, each the fewest additions at its shape and rank) | `planLarge` takes the held programs (`slpHave`) and `pinAll` pins a reduced file by `pinReduced`: the program is attached **by reference** (`slp.upstream` = the pin, counts only, never the operations; `SlpJson.toPinnedJson`) to the held scheme with the same matrices, else to a new stub on the reduced file's pin; `VerifySchemes --check=slp` replays a pinned program from the pin cache; `UpstreamPin.COMMIT_ID` takes 40 or 64 hex (importer, `PinCopies`, `FixUpstreamSeenStrings`, `sync-upstream-mirrors.sh`); `TestPinReducedPrograms`, `TestUpstreamPin.a_sha256_commit_id_is_a_pin` |
