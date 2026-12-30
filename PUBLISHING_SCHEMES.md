# Publishing schemes to the catalog

This page is for **authors of schemes**: how to have your results registered in the catalog,
credited to you, and followed as you publish more. To work on this repository's code instead,
see [CONTRIBUTING.md](CONTRIBUTING.md).


The catalog collects explicit fast matrix multiplication schemes and the rank records
they establish. There are two ways to send us schemes:

| | Wire your repository (recommended) | One-off issue |
|---|---|---|
| You publish | A public Git repository of scheme files, plus an index file | Factor matrices attached to an issue (or a gist) |
| We do | Add one registry entry; the 3-hourly sync then imports every new file, now and later | Import the files once |
| Good for | Anything you will keep producing, or more than a handful of files | One or two schemes |

Either way every scheme goes through the same gate before it enters the catalog:
- an exact proof of the matrix-multiplication identity, over ℚ;
- a random numeric spot check;
- reduction mod 2 and mod 3, to decide the finite fields it holds over;
- a round-trip through our own file format.

Imported schemes are stamped `discovery: "TBD"` until a person checks the claim against
the published tables.

---

## Wiring your repository

### Step by step

1. **Publish** your schemes in a public GitHub repository. Use one of the file layouts
   below, one scheme per file, with the format and rank in the file name.
2. **Add a licence file** (§ Licence). We strongly prefer an explicit licence, typically
   **CC BY 4.0**; Apache-2.0 and MIT also work.
3. **Add an index file** at a stable path, for example `matmulcatalog-index.json` at the
   root (§ The index file). It is optional today, but it is what lets us check your
   hashes, show your licence and credit your construction precisely.
4. **Open an issue** with the template *"Wire a scheme repository"*. Give:
   - the repository URL;
   - the URL of the index file at a commit (or, without an index, the path pattern of
     your scheme files);
   - the coefficient class of your files;
   - how to cite you.
5. We add an entry to the registry
   [`references/catalogs/upstream-repositories.json`](references/catalogs/upstream-repositories.json),
   a REFERENCES entry and a fork under `solven-eu`, and run the first import. Every repository
   wired so far is listed in [references/WIRED_REPOSITORIES.md](references/WIRED_REPOSITORIES.md). From then on
   the sync picks up every new file on its own, and the weekly upstream scan reports
   the formats where your repository beats the catalog.

What happens to your files afterwards (pinning, forks, force-pushes, licences) is in
[references/EXTERNAL_SCHEME_REPOSITORIES.md](references/EXTERNAL_SCHEME_REPOSITORIES.md).
In short:
- every scheme is **referenced by commit and SHA-256**, never copied (since 2026-12-22),
  whatever its size or licence;
- the matrices are read from your repository at that commit, or from our fork of it.

### Repository rules

- **Never force-push or rewrite history on the default branch.** We pin commits; a
  rewrite makes your origin stop serving what the catalog cites, and replay falls back
  to our mirror. Add new files, or new versions under new names; don't rewrite old ones.
- **One scheme per file**, with the format and rank in the **path**: we decide what is
  new from the file listing alone, before downloading anything. Recommended:

  ```
  schemes/{n}x{m}x{p}_m{rank}_{class}.json[.gz]
  ```

  - `{n}x{m}x{p}` is the format ⟨n,m,p⟩: A is n×m, B is m×p.
  - `{class}` is one of:
    - `ZT`: every coefficient in {−1, 0, 1};
    - `Z`: integers;
    - `Q`: rationals.

    It is optional but recommended. Without it a ZT scheme at the rank of a Q scheme we
    already hold looks "already held".
  - Any directory prefix and any extra token before the class tag are fine, as long as
    one pattern matches all files. Examples that are wired today:
    `schemes/7x7x9_m314_ZT.json` (Witteveen),
    `schemes_all_438/RECORD_16x18x19_m3144_ZT.json.gz` (Zortex),
    `schemes/4x11x13_397_dyadic/4x11x13_m397_Q.json.gz` (Sidebottom).
- **Exact coefficients**: JSON integers, or rationals as strings `"a/b"`. Decimal
  doubles are tolerated: we recover the fraction only when the double determines it
  uniquely, and refuse the file otherwise.
- **gzip** (`.json.gz`) is welcome above a few hundred kB.
- Non-commutative schemes only (no `a·b = b·a`), unless you say otherwise: commutative
  schemes are catalogued separately.

### Scheme file layouts we read

Layouts 1 to 3 use the same conventions:
- `n = [n, m, p]` and `m = rank`;
- A has n×m entries `a_ij`, flattened **row-major**, `a_ij → i·m + j` (0-based);
- B has m×p entries, flattened row-major, `b_jk → j·p + k`;
- C has n×p entries, flattened **column-major**, `c_ik → k·n + i` (Perminov's
  convention).

  We also accept row-major C (`i·p + k`) in the rank-row layouts: the reader tries both
  conventions and keeps the one that computes the product. State it in the index to
  save us the guess.

Product `r` is `(Σ u[r][x]·A_x) · (Σ v[r][y]·B_y)`, and it adds `w[r][z]` times
itself to C_z.

#### Layout 1: dense rows (Perminov's layout)

`u`, `v`, `w` are lists of `rank` rows, each a full row of coefficients. Used by Perminov's
FastMatrixMultiplication, Witteveen, Cloudroom, Sidebottom (`schemes/`), Zortex.
Strassen's ⟨2,2,2⟩:7, from
[Perminov's `known/alpha_tensor/2x2x2_m7_ZT.json`](https://github.com/dronperminov/FastMatrixMultiplication/blob/master/schemes/known/alpha_tensor/2x2x2_m7_ZT.json)
(extra human-readable keys omitted):

```json
{
    "n": [2, 2, 2],
    "m": 7,
    "u": [[0, 0, 1, -1], [1, 0, 1, -1], [1, -1, 1, -1], [0, 1, 0, 0], [1, 0, 1, 0], [1, 0, 0, 0], [0, 0, 0, 1]],
    "v": [[0, 1, 0, 0], [0, 1, 1, 1], [0, 0, 1, 1], [0, 0, 1, 0], [1, 1, 1, 1], [1, 0, 0, 0], [0, 1, 0, 1]],
    "w": [[0, 0, -1, 1], [0, -1, 1, 0], [0, 0, -1, 0], [1, 0, -1, 0], [0, 1, 0, 0], [1, -1, 0, 0], [0, -1, 0, 1]]
}
```

Row 0 of `u` is `a21 − a22` (positions 2 and 3, row-major). Row 3 of `w` is `+1` at 0
(`c11`) and `−1` at 2 (`c12`: column-major, k·n + i = 1·2 + 0). Good up to roughly
dimension 16; above that prefer a sparse layout.

A variant spells the shape `format` (or `dimension`) and the rank `rank`, the factors `U V W` (or
`u v w`), and may declare `"convention": "trace"` (C column-major, as above) or `"direct"` (C
row-major, `i·p + k`); a declared convention is obeyed, and a file it does not fit is refused
(`io.DenseRowSchemeJson`, Wayde Lyle's repositories, REFERENCES [110]).

#### Layout 2: sparse rank rows

`u`/`v`/`w` (or `u_sparse`/`v_sparse`/`w_sparse`) are lists of `rank` rows, each the list
of the row's **non-zero** entries, as `[position, coefficient]` pairs or as
`{"index": position, "value": coefficient}` objects. Used by He
([`schemes_classic_le16/9x11x11_m702_dyadic.json.gz`](https://github.com/heht24-cyber/fmm-oblique-records/blob/main/schemes_classic_le16/9x11x11_m702_dyadic.json.gz)),
Sidebottom (`large/`, `products/`) and Shukla. Excerpt from He's file (first entries of
row 0, and his extra metadata kept: unknown keys are ignored):

```json
{
    "n": [9, 11, 11],
    "m": 702,
    "ring": "Z[1/2]",
    "u_sparse": [[[0, 1], [1, -1], [2, 1], [3, -1], [4, 1], …], …],
    "v_sparse": [[[11, 1], [12, 8], [16, -8], [17, 2], …], …],
    "w_sparse": [[[2, "-1/64"], [3, "-1/64"], [4, "-1/8"], …], …]
}
```

#### Layout 3: this catalog's own sparse form

A map from product index to `{"i": positions, "c": coefficients}`, the form our own
files use above dimension 16 (README, "JSON scheme format"). Used by Aviv Orly's
[`r01/orly_2026-10x22x22_m2918.json`](https://github.com/aviv-stack/matmul-explicit-schemes/blob/main/r01/orly_2026-10x22x22_m2918.json):

```json
{
    "n": [10, 22, 22],
    "m": 2918,
    "fields": ["F2", "F3", "Z", "Q", "R", "C"],
    "u_sparse": {"0": {"i": [70, 72, 73, 78, 80, 92, 95, 100, 180, 182, 183, 202, 205],
                       "c": [1, 1, -1, -1, -1, -1, 1, 1, -1, -1, 1, 1, -1]}, …},
    "v_sparse": {…},
    "w_sparse": {…}
}
```

Your own metadata keys (`ring`, `omega`, certificates, …) are welcome in any layout. We
ignore what we don't read and derive fields, ZT-ness and additions ourselves from the
coefficients.

#### Layout 4: GF(2) certificates (hex masks, valid over F₂ only)

A scheme that only computes the product **mod 2** (coefficients 0/1, read in GF(2)) is
welcome too: the catalog keeps F₂ ranks on their own axis (`fields: ["F2"]`), never mixed
with ℤ / ℚ ranks. MetaFlip publishes its 38 GF(2) certificates this way
(`tungsten-lang/metaflip-gf2`, issue #70):

- one file per scheme, named `{n}x{m}x{p}.txt` or `.txt.gz` (the name is the only place the
  format is stated; the rank is the line count);
- one product per line, three lowercase hexadecimal masks `u v w`;
- bit `i·m + j` of `u` selects A[i,j], bit `j·p + k` of `v` selects B[j,k], bit `i·p + k` of
  `w` selects C[i,k] (all **row-major**, bit 0 = top-left);
- the product of the two XORed selections is XORed into every selected C entry.

List these files in a tab-separated index (`shape rank field file sha256`, `field` =
`GF(2)`, `sha256` of the raw file) next to — or instead of — the `matmulcatalog-index/1`
file, and ask us to declare it under `extraIndexes` (format `shape-rank-field-tsv`,
`field: "F2"`) in the registry entry. Each certificate is pinned with `class=F2` and gated by
the exact identity mod 2 (`Verifier.residualNonCubicFp(alg, 2)`); we also record, in
`fields_not`, which other algebras the coefficients refute as written (mod 3, over ℤ).

### The index file

One JSON file that describes the repository and lists every scheme in it. It is what turns
"a folder of files" into a source we can cite, check and credit file by file.

```json
{
    "spec": "matmulcatalog-index/1",
    "name": "Example FMM records",
    "authors": ["Jane Doe <https://orcid.org/0000-0000-0000-0000>"],
    "licence": "CC-BY-4.0",
    "citation": "Jane Doe, Example FMM records, 2026, https://github.com/jdoe/fmm-records",
    "paper": "https://arxiv.org/abs/0000.00000",
    "layout": "dense-rows",
    "c_order": "column-major",
    "schemes": [
        {
            "path": "schemes/16x18x19_m3144_ZT.json.gz",
            "format": [16, 18, 19],
            "rank": 3144,
            "class": "ZT",
            "sha256": "<SHA-256 of the file's bytes as stored, i.e. of the .gz>",
            "json_sha256": "<SHA-256 of the decompressed JSON, optional>",
            "construction": "uneven block recombination",
            "outer_scheme": "<4,3,6>:54",
            "blocks_per_axis": [[4, 4, 4, 4], [6, 6, 6], [4, 3, 3, 3, 3, 3]],
            "built_from": ["https://github.com/dronperminov/FastMatrixMultiplication/blob/<commit>/schemes/..."],
            "claim": "new",
            "note": "free text",
            "contribution": {
                "published": "2026-12-02",
                "found": "2026-11-30",
                "by": ["Jane Doe"],
                "evidence": "https://github.com/jdoe/fmm-records/commit/<sha>"
            }
        }
    ]
}
```

**Required:** `spec`, `licence` (an [SPDX id](https://spdx.org/licenses/), or `"none"`),
`citation`, and per scheme `path`, `format`, `rank`, `class`.

**Recommended:**
- `sha256`: lets us confirm that the bytes we pin are the bytes you published. Without
  it we compute our own and pin that.
- `layout` and `c_order`, at the top level or per scheme. Layout is one of `dense-rows`,
  `sparse-rows`, `catalog-sparse`; `c_order` is `column-major` or `row-major`.
- `authors`, `paper`.

**Provenance, optional but valuable:** `construction`, `outer_scheme`, `blocks_per_axis`,
`built_from`, `claim` (`new`, `rediscovery` or `unknown`), and with `"claim": "rediscovery"`,
`rediscovers`: a list of what you rediscovered (a URL or a citation). When your scheme is
a composition of published schemes, this is what lets us rebuild it with our own engine,
credit both you and the schemes underneath, and learn which bases work.

Index files already published by wired repositories, which this spec generalises:
- Zortex's
  [`all_438_certified_manifest.json`](https://github.com/ZortexHQ/fast-matrix-multiplication-certificates/blob/main/all_438_certified_manifest.json):
  one entry per scheme with `format`, `new_rank`, `ring`, `file`, `json_sha256`. For
  example `{"format": [3, 20, 26], "new_rank": 1151, "ring": "Z", "file":
  "schemes_all_438/RECORD_3x20x26_m1151_Z.json.gz", "json_sha256": "8541c380…"}`.
- Aviv Orly's `r*/INDEX.tsv` and `r*/PROVENANCE.tsv`: per scheme, the construction,
  outer scheme, block sizes and input files.
- Perminov's
  [`schemes/status.json`](https://github.com/dronperminov/FastMatrixMultiplication/blob/master/schemes/status.json):
  per format, the best rank per class and the file holding it.

**Contribution dates, optional** (since 2026-12, an optional
addition to `matmulcatalog-index/1`: indexes without it stay valid). Per scheme, a `contribution`
object says when *you* reached this rank for this format. A new encoding of the same scheme, or a
version with fewer additions, keeps the date; a lower rank is a new scheme with its own date.
- `published` (**recommended**): when it first became public. `evidence` makes it checkable;
- `found`: when you first obtained it, if earlier. Nobody else can check it;
- at least one of the two is required. Each is `YYYY-MM-DD`, or `YYYY-MM` / `YYYY` if that is all
  you know (older work);
- `by`: who found it, if not every author of the index;
- `evidence`: a link backing the date, such as the commit, release or paper that first carried it.

Git history is easy to rewrite, so `evidence` is not a proof; it is what makes the date checkable.
We record the date as your statement (`upstream_contribution` on the catalog file). We do not compare
dates or rank contributors.

**Without a declared date, only weaker evidence, labelled as such.** The importer then stamps
`upstream_seen.no_later_than`: the committer date of the revision we read the file at. That is very
weak. It is self-declared, and the file may be much older than the revision. It is never shown as a
discovery date. For older history, rebuilding dates from git history or snapshots may be a necessary
step; it gives "no later than" bounds, never discovery dates. If you care about when a scheme was
found, declare it.

**Our own schemes are dated too.** Every scheme our engine writes gets `contribution.found`: the
day it was first written. When it reaches a rank another source had already published, it also gets
a `reproduces` note naming that source, its file and its date (declared, or the weak fallback). The
scheme is ours; the note keeps the earlier publication visible.

**What the importer does with your index** (`io.SchemeRepositoryIndex`, read when your
registry entry names it):
- Every file it lists is a candidate, even when it doesn't follow the naming pattern.
  Its format, rank and class come from the index.
- A published `sha256` / `json_sha256` must match the downloaded bytes; otherwise the
  file is refused.
- `licence`, `citation` and each scheme's provenance are stamped on the catalog file under
  `upstream_*` keys.
- `claim` is recorded but does not set `discovery`: that stays `"TBD"` until a person
  audits it.
- An unreadable index is reported, and the naming pattern alone is used meanwhile.
- A future `matmulcatalog-index/2` is refused rather than misread.

### Licence

**We strongly prefer that your repository carries an explicit licence**, and we recommend
**CC BY 4.0**.

We hold every scheme as a **reference** (repository, commit, path, SHA-256), and the
matrices are fetched from your repository when someone needs them. So we can wire a
repository without a licence, but only with a reduced service, because without one nobody
may legally redistribute your files (default copyright):
- **Backup:** if your repository ever disappears or is rewritten, the catalog falls back to
  our fork of it, and serving your files from there without a licence is legally unsettled.
- **Archive:** the quarterly offline snapshot (a release bundle that rebuilds every scheme
  without network) leaves unlicensed files out, so your schemes are listed there by hash only.
- **Copies:** we cannot keep an explicit copy, and other catalogs have no clear right to
  mirror your files either.

**Why CC BY 4.0, typically:**
- **It is made for data.** Scheme coefficients are data, not software; CC BY 4.0 is the
  usual licence for research datasets. MIT and Apache-2.0 are software licences: they work,
  but their terms speak of "the Software".
- **It requires attribution.** Every copy, mirror or derived scheme must credit you. That is
  the credit a new rank deserves, and what we do anyway (`source`, REFERENCES.md, the catalog
  page). CC0 or a public-domain dedication also works, but drops that requirement.
- **It allows everything the catalog does with a scheme:** verify it, re-encode it, build
  larger schemes from it (Kronecker products, recombinations, projections), redistribute it
  in the archive, keep it on our fork.
- **It is the licence of this catalog's own data** and of other contributors' collections
  (Aviv Orly's, for one), so combining your schemes with theirs raises no compatibility question.

Avoid **NonCommercial** or **NoDerivatives** variants (CC BY-NC, CC BY-ND): building larger
schemes from yours is a derivative, and NC makes redistribution of the whole catalog unclear.

Make the licence **cover the scheme files**: put it in a `LICENSE` file at the root (not only
in the README), and repeat it as the `licence` of your index file. If they disagree, or the
licence file names only some paths, we treat the files as unlicensed until they agree
([references/EXTERNAL_SCHEME_REPOSITORIES.md](references/EXTERNAL_SCHEME_REPOSITORIES.md) §5).

Whatever the licence, we credit you in each scheme's `source`, in
[REFERENCES.md](REFERENCES.md) and on the catalog page.

This repository itself is MIT for code and CC BY 4.0 for data ([NOTICE](NOTICE)).

---

## Pull requests with scheme files

Scheme files live in
[solven-eu/matmulcatalog_schemes](https://github.com/solven-eu/matmulcatalog_schemes), not here.
Open the PR there: its CI checks the changed files with this repository's code (canonical
formatting, field claims). This repository picks the change up when its submodule pointer
advances, at the latest with the daily regeneration.

## One-off schemes

Open an issue with:
- the factor matrices, in any layout above, attached or linked;
- the format, the rank and the field you claim;
- where the scheme comes from.

We import them with `ImportContributedSchemes`, through the same gate. Past examples:
issues [#7](https://github.com/solven-eu/matmulcatalog/issues/7) and
[#12](https://github.com/solven-eu/matmulcatalog/issues/12); records under
[references/contributions/](references/contributions/).
