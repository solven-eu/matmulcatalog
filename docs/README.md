# GitHub Pages source

This directory is the publish root for the
[strassen catalog browser](https://solven-eu.github.io/matmulcatalog/) — a
static HTML page that lets you filter the ~2,300-scheme catalog by
field, max-dimension, source, and shape.

## Files

| file | role |
|---|---|
| `index.html` | UI: filter controls + results table |
| `style.css` | basic styling, single column on mobile |
| `catalog.js` | vanilla-JS loader + filter logic |
| `catalog.json` | auto-generated manifest INDEX, **regenerate after scheme changes** |
| `catalog/dNN.json` | auto-generated manifest shards, one per `max_dim` = max(n,m,p) |

## The manifest: an index plus one shard per max_dim

`catalog.json` is small: `total`, the global lists (`corrupted_files`,
`dangling_base_files`) and one row per shard
`{max_dim, file, entries, bytes, sha256}`. Each `catalog/dNN.json` (zero-padded,
`d02` … `d32`) is `{max_dim, schemes: […]}` with exactly the entries whose format's
largest axis is `NN`. Splitting keeps regeneration diffs (and merge conflicts) local to
the shards that changed, and lets the page fetch the shards of the opening view first
(its min/max dim range, the exact shapes of a shape query, a deep-linked scheme's
shape) and the rest in the background. Java code reads it through
`eu.solven.matmul.catalog.CatalogManifest` (never a bare `readTree`: the index has no
`schemes`); Python through `paper/tools/render_tables.py`'s `_catalog_schemes()`.

## Regenerating the manifest

```bash
MAVEN_OPTS="-Xmx10g" mvn -q -ntp exec:java \
    -Dexec.mainClass=eu.solven.matmul.docs.generate.GenerateCatalogManifest
# only some shards (the others are kept; used_as_base is re-stamped on all of them):
MAVEN_OPTS="-Xmx10g" mvn -q -ntp exec:java \
    -Dexec.mainClass=eu.solven.matmul.docs.generate.GenerateCatalogManifest \
    -Dexec.args="--max-dims=20-25"
```

A full run walks every scheme under `src/main/resources/catalog/schemes/` and takes
25–50 min (stub replays, mostly in the small shards). `--max-dims` rebuilds the listed
shards exactly as a full run would; what it does NOT re-derive in the kept shards
(fields a replay takes from other shapes' files) is listed in the
`GenerateCatalogManifest` javadoc. Use it after changing schemes of those dims; run in
full after changing small shapes that larger stubs are built from, the reference
catalogs or the generator (the scheduled workflow always runs in full).

## Enabling on GitHub Pages

In the repo settings → Pages → set source to *Deploy from a branch* with
**branch=master** and **folder=/docs**. The site becomes available at
`https://solven-eu.github.io/matmulcatalog/`.

## Local preview

Just `python3 -m http.server -d docs 8000` and visit
`http://localhost:8000/`.
