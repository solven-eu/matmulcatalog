# External scheme repositories: design and policy

*Status: in force since 2026-11 (PR #29). The SPA on-the-fly reconstruction (§6) is planned,
not implemented yet.*

The catalog increasingly depends on schemes published in **other people's repositories**:
Perminov's FastMatrixMultiplication, Witteveen, Cloudroom, mizopl, Sidebottom, He, Shukla,
Zortex. This note says what we expect from such a repository, how we reference it, what we
do when it changes or disappears, and how licences shape what we copy.

## 1. Two ways to hold a scheme

| | Explicit file | Pinned stub |
|---|---|---|
| What is committed | The factor matrices, as canonical JSON (`SchemeIO`) | ~4 KB of metadata. The lineage is one atom, `Upstream(repo=…,class=ZT\|Z\|Q\|F2,commit=<40 or 64 hex>,path=…,sha256=<64 hex>)` (`io.UpstreamPin`; `F2` = a GF(2) certificate, gated mod 2 only) |
| Where the matrices live | Here | In the origin repository at one commit, and in our fork |
| Chosen when | **No longer, for external schemes** (since 2026-12-22). Explicit files hold our own constructions and the transcribed classics only. Copies imported before that date are being converted to pins | Every scheme from an external repository, whatever its size or licence |
| Gate | Exact proof, random spot check, mod-p reduction, disk round-trip | **The same gate**, run on the pinned bytes before the stub is written |

A stub is a full catalog citizen: it has `n`, `m`, `fields`, `zt`, `source`, `additions`
when known, and a content `hash`. Replay (`LineageReplayer`) turns it back into matrices on
demand. The rank tables, the upstream scan and the closure treat it like any other scheme.
**We never copy external coefficients** (policy since 2026-12-22): every entry of
`references/catalogs/upstream-repositories.json` has `explicitMaxDim = 0` (always pinned), and
`TestUpstreamRepositoryRegistry` refuses any other value. A pin stub reads like an explicit file:
`SchemeIO.read` and the catalog lookup decode it from the cache, the origin or our mirror
(`io.UpstreamPinStubs`; `-Dmatmul.lookup.pins=fetch|cached|off`), so converting a copy never
removes a scheme from a search. Before 2026-12-22 the cap let small formats be copied (`16` =
explicit up to 16 and pinned above).

## 2. What we expect from an external repository

This is what makes a repository cheap to wire in: one registry entry in
`references/catalogs/upstream-repositories.json` (the repositories wired so far:
[WIRED_REPOSITORIES.md](WIRED_REPOSITORIES.md)), no new parser. Send it to contributors who ask "what format do you
want?".

**Must have**
- **One scheme per file, with the format and rank in the path**, for example
  `{n}x{m}x{p}_m{rank}[_{ZT|Z|Q}].json[.gz]`. The scan lists the tree and decides what is
  new from the path alone, without downloading anything. The optional class tag (ZT =
  coefficients in {−1,0,1}, Z = integers, Q = rationals) lets a ZT scheme count as new
  when we only hold a Q scheme at the same rank.
- **One of the layouts we already read:**
  - Perminov's dense layout (`n`, `m`, `u`, `v`, `w`), or its variant with `format` / `dimension`,
    `rank`, `U V W` and a declared `convention` (`trace`: W over Cᵀ; `direct`: W row-major), read by
    `io.DenseRowSchemeJson` (Lyle's repositories, 2026-12);
  - our sparse layout (`u_sparse` / `v_sparse` / `w_sparse`, README "Scheme JSON");
  - the rank-row layout (`io.RankRowSchemeJson`: one row per product). The orientation of
    `w` (row- or column-major) is **detected from the identity**, so either works;
  - FMM-Lille's Maple tensor layout (`*_tensor.mpl`, `.mpl.bz2` or `.mpl.gz`:
    `Tensor:=TriadSet([Triad([U, V, Wᵀ]), …])`, the third matrix p×n), read by
    `io.MapleTensorParser` through `UpstreamPin.decode` (Canli's Quantavane records, 2026-12);
  - GF(2) certificates as hex masks (`{n}x{m}x{p}.txt[.gz]`, one product `u v w` per line, A, B, C
    row-major), read by `io.Gf2MaskScheme` (MetaFlip, issue #70). Such schemes are valid over F₂
    only: they are pinned with `class=F2` and gated by the exact identity mod 2, never over ℚ.
- **Exact coefficients:** integers, or rationals as `"a/b"` strings. Doubles are accepted:
  we recover fractions exactly when the double determines them uniquely
  (`SymbolicVerifier.fractionOfExactDouble`). Strings remove the question.
- **A licence file** (§5).
- **Append-only history** on the default branch: no force-push, no rewritten files (§4).

**Nice to have**
- An index file, `matmulcatalog-index/1` (PUBLISHING_SCHEMES.md § "The index file",
  `io.SchemeRepositoryIndex`, the registry's `index` path). It adds the licence, published
  hashes (checked) and per-scheme provenance. A licence of `none` forces pin-only.
  Further indexes in other layouts are declared under the registry's `extraIndexes` (`path`,
  `format`, `field`): every declared index is read, and one that cannot be is a sync warning
  (`UpstreamExtraIndexes`). The only format so far is `shape-rank-field-tsv`
  (`shape rank field file sha256`), MetaFlip's GF(2) `index.tsv`.
  **Nested indexes** need no declaration (2027-01-01): every other file of the tree named like
  the root index (`construction/<release>/matmulcatalog-index.json`, outside `archive/`) is read
  and merged, root entries winning; one declaring another licence is not read and is a sync
  warning (`ImportUpstreamSchemeRepos.nestedIndexPaths`, `SchemeRepositoryIndex.withNested`).
  Paprzycki's root index selects one scheme per format; 1,200 more were listed only in 18
  per-release indexes, and about 1,300 scheme files in no index at all. An index repository
  may keep a real `pathPattern` too (Paprzycki's matches every `NxMxP_mR_(ZT|Z|Q).json[.gz]`
  outside `archive/` and `tests/`), so files no index lists are still pinned.
- A SHA-256 manifest of the decompressed files (Zortex publishes one). We compute our own,
  but a published one lets a reader check our pin against the author's statement.
- A provenance table per scheme: construction, outer scheme, block sizes, input files
  (Aviv Orly's `PROVENANCE.tsv`). It is what lets us reproduce the record with our own
  engine and see which bases win.
- Tags or releases per batch, so a citation can name a version rather than a commit.

**Not required:** a particular naming beyond shape + rank, a gzip choice (`.json` and
`.json.gz` both work), or Perminov's directory layout.

## 3. What a pin guarantees

- **A pin names a commit, never a branch.** `UpstreamPin` refuses anything but a full commit id:
  40 hex digits, or 64 in a SHA-256 object-format repository (`UpstreamPin.COMMIT_ID`, since 2027-01;
  Lane Clark's `smrt-fmm-schemes` is one). The scan lists the tree *at the commit it pins*, so a path cannot change between
  listing and download.
- **A pin names the bytes.** Replay recomputes the sha256 and refuses different bytes, from
  any source, cache included (a corrupted cache entry is dropped and fetched again).
- **Replay order:** the local cache (`~/.cache/matmulcatalog/upstream`, keyed by sha256),
  then the origin at the commit, then our fork `solven-eu/<name>` at the commit. If none
  serves the right bytes, replay fails loudly ("upstream pin unavailable from every
  source"). It never falls back to a different scheme.
- **Checked end to end every quarter.** `.github/workflows/replay-snapshot.yml`
  (`docs.verify.ReplaySnapshot`) rebuilds every catalog-best scheme per (format, field) on fresh
  runners, i.e. from an EMPTY cache: explicit files, pin stubs and every derived stub standing on a
  pin. Each must reproduce its stamped content hash, its rank and its identity over its declared
  fields. The manifest records which source served each pin (origin, mirror, cache). Failures open
  or update the `replay-snapshot` issue. `--sources=mirror` (a dispatch input) proves that the forks
  alone can serve every pin. Locally:
  `MAVEN_OPTS="-Dmatmul.upstream.cache=<empty dir> …" mvn -q -ntp exec:java -Dexec.mainClass=eu.solven.matmul.docs.verify.ReplaySnapshot -Dexec.args="--max-dim=8"`.
  The fast guards are `TestCatalogPinsWellFormed` (offline) and `TestPinReplayColdCache` (network,
  skipped offline).
- **The stub stays true when the upstream moves on.** A new version of a file upstream is
  a new pin (new commit, new sha256). It is imported only if its (format, rank, class) is
  new to us. Existing stubs keep their old pin; they are never silently re-pointed.

### Large contributions: drained over several runs

A repository can publish hundreds of large schemes (Zortex: 499 files at ⟨7..32⟩), and the
gate costs minutes per file at those sizes. Nothing tries to swallow such a backlog in one
run:

- **Time budget.** `--budget-minutes=N` stops starting new files after N minutes (the
  3-hourly sync uses 60), across all repositories. A run that stops early has lost nothing:
  every file it gated is written, and the next run starts from what is still missing.
- **Likely records first.** Candidates are sorted by `rank − catalog-best`, read from the
  filename before any download: shapes we do not cover, then the widest improvements, then
  the cheapest gates. The budget goes where the catalog gains most.
- **Refusals are remembered.** A file the gate refuses on its *content* (the gate fails, the
  content contradicts the filename, a program does not replay, the file does not decode) is
  recorded in `references/catalogs/upstream-refusals.json`, keyed by (repository, path, git
  blob sha). The blob sha comes with the tree listing, so a refused file is skipped before
  its download; a fixed file has a new blob sha and is tried again. Network and disk errors
  are never recorded. To retry a refusal, delete its entry, or run with `--retry-refused`.
  A file that later passes the gate clears every refusal of its path (`UpstreamRefusals.clear`):
  until 2026-12-31 an accepted file kept its entry, and 668 Aviv Orly files ledgered for
  *precision* (exact rational schemes with up to ~100-digit denominators, refused while
  coefficients were doubles) stayed "refused" after the exact storage of #73 made them pass.
- **The gate is exact, both legs.** The identity proof (`Verifier.isExactNonCubic`) and the
  random spot-check (`Verifier.passesRandomMatmulSpotCheckExact`: random `A, B` mod a 31-bit
  prime, every coefficient read as `num · den⁻¹`) read the exact coefficients; the rank-row and
  dense-row readers pick the `W` orientation with the same exact check. The `double`
  spot-check cannot tell `1/d` from `1/(d+1)` for a 100-digit `d`, and beyond `1e308` its
  residual is NaN and it passes anything. The pin's class (`ZT` / `Z` / `Q`) is read from the exact
  coefficients too: a `1e-9` test on doubles called `1 + 1/d` an integer (`TestImportGateExactCoefficients`).
- **A new upstream directory is reported.** A file named like a repository's schemes (the last
  segment of its pattern) but in a directory the pattern does not list is logged as `[layout]`
  with a CI warning: Sidebottom's `oblique/` (2026-11-29, 168 stored records, FMM-Lille's
  ⟨13,14,15⟩:1643 among them) went unseen for a month because the pattern named
  `schemes|large|products` only.

## 4. Long-term management: forks, history, force-pushes, deletions

**Forks are mirrors, not scan sources.** For each repository we pin, `solven-eu` holds a
GitHub fork. We keep **scanning the origin**: it is ahead, and it is the author's record.
The fork exists only to keep pinned commits reachable.

**The only write is a tag.** `scripts/sync-upstream-mirrors.sh` (3-hourly) creates
`pin-<sha12>` on the fork for every pinned commit and never touches the fork's branches.
Why a tag, and why only a tag:
- On GitHub a fork keeps only the commits its own refs reach. A commit pushed upstream
  after the fork was made lives in the shared fork-network storage. If the origin is
  deleted it may be garbage-collected unless something in our fork points to it. The tag
  is that pointer.
- Syncing branches would buy nothing, since replay fetches by commit, not by branch. It
  would also import exactly what we must not follow: an upstream force-push or a deletion
  would propagate into our copy.

**If the origin force-pushes or rewrites history:**
1. The pinned commit drops out of the origin's branches. GitHub may still serve it by sha
   for a while, then garbage-collects it. Our `pin-*` tag keeps it on the fork, and replay
   falls through to the fork transparently.
2. The reachability check reports the pin as **single copy** (`origin=0 mirror=1`), a
   warning, not an error.
3. The next scan sees the new history. Files whose (format, rank, class) we already hold
   are *not* re-pinned: the stub keeps its old pin, which stays valid and verified. A
   genuinely new scheme gets a new pin at the new commit.
4. We do **not** re-point an old stub to the rewritten commit, even when a file of the same
   name exists there: different bytes are a different scheme until the gate says
   otherwise. Re-pinning is a deliberate, reviewed step (re-run `--pin-large` after
   deleting the stub), never automatic.

**If the origin is deleted:** the same as above, with every pin of that repository on a
single copy. The fork and our tags keep serving replay. The catalog is unchanged.

**If our fork is lost too:** the check reports `::error upstream pin lost` and fails
its step. Two more copies remain:
- **Software Heritage**: every new pin triggers a save request for the origin
  (`archive.softwareheritage.org`, keyed by the same commit ids). Recovery from there is
  manual today.
- **Local caches**: any machine that replayed the stub holds the verified bytes, keyed by
  sha256.

**Adding a repository that will hold pins:** a registry entry with `explicitMaxDim` and its
`mirror`, a `solven-eu` fork, a REFERENCES entry and an SPA source mapping (`docs/catalog.js`). CI needs
the `MIRROR_TOKEN` secret (contents:write on the forks) to tag. Without it the step only
checks, so a one-off `scripts/sync-upstream-mirrors.sh` with a personal `gh` login is
needed after a manual import.

## 5. Licences

What we may do with a repository's files depends on its licence, and the two holding modes
give us room:

| Upstream licence | Explicit copy here | Pinned stub |
|---|---|---|
| CC BY 4.0, Apache-2.0, MIT (Witteveen, Aviv Orly, kjhq, mizopl, He, Sidebottom) | Yes, with attribution (`source`, `discovery_note`, REFERENCES) | Yes |
| Reuse "with attribution" stated in a README, no licence file (Shukla) | Yes, citing the README statement | Yes |
| A licence file that does not name the scheme files, contradicted by the README (Canli: README and CITATION.cff say CC BY 4.0, LICENSE names only graphs/, records.json, README.md) | **No**, until the author makes the files agree | **Yes:** `explicitMaxDim = 0` |
| **No licence at all** (Zortex) | **No:** default copyright, even when the author asked us to import | **Yes:** `explicitMaxDim = 0` |
| No licence file; the README names the terms of the sources it modified and says third-party contributions keep theirs (MetaFlip: CC BY 4.0 for Orly's and this catalog's data, MIT for Perminov's) | **No:** nothing licenses the files as a whole | **Yes:** `explicitMaxDim = 0` |

**Our preference, as told to contributors:** an explicit licence file covering the scheme
files, typically CC BY 4.0 (made for data, requires attribution, allows derivatives and
redistribution, and matches our own data licence). The reasons and the reduced service
an unlicensed repository gets are in [PUBLISHING_SCHEMES.md](../PUBLISHING_SCHEMES.md) § Licence.

**Why a stub works without a licence.** A stub copies no coefficient: it carries metadata
(format, rank, field, which we derive ourselves by verification) and a reference (repository,
commit, path, hash). Verifying a published file and citing it is what any reader does.
Matrices are rebuilt on demand from the author's own host:
- by `LineageReplayer` on our machines and in CI;
- by the reader's browser in the SPA (§6).
In neither case do we host the file.

**The fork is the grey zone.** Forking is a GitHub function the platform's terms allow for
public repositories, and replay only uses it when the origin is gone. Serving an unlicensed
author's files from our fork after they deleted their own repository is exactly the case a
licence would settle. So for every unlicensed source we **ask the author to add a licence**,
in the intake issue. Until then:
- the stub cites the origin first;
- the REFERENCES entry states "no licence file; referenced by pinned commit, not
  redistributed".

**The quarterly snapshot bundle follows the same line.** The release `replay-snapshot-YYYY-MM`
holds the replayed matrices only for schemes whose every pin resolves
(`UpstreamRepositoryRegistry.publisherOf`: a file under Perminov's `known/<sub>/` counts as its
author's) to a publisher with a licence that is not under review. A scheme resting on Canli, Shukla,
the vendored LITA archives, or Zortex (its licence was added after most pinned commits and has not
been reviewed) is listed in the manifest **by hash only**. `NOTICE.md` in the release names every
publisher whose files the bundle holds, with licence and citation. The bundle holds what rebuilds each scheme, not its expansion:
the stub's lineage, every catalog atom its replay reads, and every licensed pin it reaches, decoded
into our own JSON (`pins/<sha256>.json`: `upstream` ref, `upstream_sha256`, the content `hash`, then the
matrices, exact, sparse from dimension 9), so it rebuilds with **no network**
(`-Dmatmul.upstream.converted=bundle/pins`). Only what the catalog-best schemes need is kept: the
upstream files are not copied as published, and dominated pins are not bundled. Offline, the upstream
sha256 cannot be re-checked (the bytes are ours); each converted file's content hash, then every stub's
stamped hash after the rebuild, take its place. Plain canonical JSON, one solid `bundle-<shard>.tar.xz` per shard (xz beat
per-file gzip by ~40 % and zstd by ~4 % on this content).

(This is engineering policy, not legal advice.)

## 6. The SPA: dense matrices on the fly (planned)

Today the SPA's entry modal shows a stub's metadata and its lineage, but no matrices.
A pinned stub carries everything the browser needs to rebuild them itself:
1. Fetch `https://raw.githubusercontent.com/<repo>/<commit>/<path>`. GitHub serves it with
   `Access-Control-Allow-Origin: *`. If that fails, fetch the same path from
   `solven-eu/<name>`.
2. Gunzip with `DecompressionStream('gzip')`. A `.bz2` file (Canli's Maple tensors) has no
   native browser decoder: it needs a small JS bunzip2, or the SPA shows metadata only.
3. Check `crypto.subtle.digest('SHA-256', bytes)` against the pin's `sha256`. On a mismatch,
   show nothing.
4. Decode the layout (dense, sparse or rank rows) and render it, or offer the download.
   The stub must record the `w` orientation the importer detected; it does not today.

The bytes go from the author's host to the reader. We publish only the pointer and the
check. This also lets the SPA offer large explicit schemes without our pages or this
repository growing. To implement it, the manifest must carry the `Upstream(...)` atom, or
its parts, for pinned rows.

## 7. Where things live

- Registry: `references/catalogs/upstream-repositories.json` (single source of truth: importer
  fields, mirror fork, licence as we read it, authors, REFERENCES number), loaded by
  `eu.solven.matmul.io.UpstreamRepositoryRegistry` and `docs.migrate.UpstreamSchemeRepos`, read with
  `jq` by `scripts/sync-upstream-mirrors.sh`, rendered to [WIRED_REPOSITORIES.md](WIRED_REPOSITORIES.md)
  by `docs.generate.GenerateWiredRepositories`, checked against GitHub weekly by
  `docs.verify.VerifyUpstreamRepositories` (origin, fork network, licence, branch).
- Import: `ImportUpstreamSchemeRepos` (explicit), `--pin-large` (stubs).
- The pin: `eu.solven.matmul.io.UpstreamPin` (parse, fetch, verify, cache, decode).
- Mirrors: `scripts/sync-upstream-mirrors.sh`, run by `.github/workflows/sync-reference-catalogs.yml`.
- Ranks above the explicit cap that are not pinned yet: `references/catalogs/upstream-repo-ranks.json`,
  read by the upstream scan.
- The full resync sequence: `research/RESYNC_PLAYBOOK.md`.
