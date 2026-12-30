# One store, several catalogs: metrics, admission and garbage collection

Status: **design proposal** (2026-12-30). Nothing here is implemented yet; the measurements
are from master at schemes pointer `c83a30a`.

## 1. The problem

A scheme has two kinds of value:

- **intrinsic**: what it is — rank, additions, coefficient class (ZT, Z, Q, F₂ …), per field;
- **instrumental**: what it enables — how good an ingredient it is. A base that is not
  rank-best can still produce rank records once projected, recombined or fused, because of its
  bud structure (`SerendipitousBudProduct`), its projection margin, or its shared factors
  (`references/SHARED_PRODUCTS_LINEAGE.md`).

Today the catalog is ranked by rank alone, with the other metrics as tie-breaks
(`secondaryRankScore` in `docs/catalog.js`: additions, `bud_score`, `projection_margin`, year).
The instrumental value is half-handled: `ProvenOuterBases` keeps every base a committed lineage
stands on, whatever its rank, but nothing states which schemes the catalog *should* hold. Every
search writes what it finds, so the store only grows (the F₂ closure alone added 3,490 stubs on
2026-12-27), and nothing distinguishes a scheme kept for a reason from one kept by accident.

Two readings of "the catalog" are possible:

- **per shape**: each ⟨n,m,p⟩ × field carries its optimal schemes, one per metric;
- **per metric**: one catalog per objective, each listing the best scheme per shape × field.

They are the same data seen from two sides. The design question is where schemes *live* and
which ones are *allowed to stay*.

## 2. Proposal

### 2.1 One store

The **store** is every scheme addressable by content hash: pins (upstream references), stubs
(lineages) and explicit files, in `solven-eu/matmulcatalog_schemes`. It is the only place a
scheme lives. Lineages reference it by `shape@hash` (pinned), so a reference never depends on
which catalog admitted the target. The store is not queried directly by users.

### 2.2 Several catalogs, each a registered metric

A **catalog** is a registered pair *(metric, admission rule)*, evaluated per (canonical shape,
field, commutative flag). It is an **index** over the store, not a directory: a scheme best
under two metrics appears in both indexes and is stored once.

| Catalog | Metric (lower is better) | Admission rule | Status |
|---|---|---|---|
| `rank` | rank | the minimum per shape × field (ties: all, or a tie-break) | primary; what the SPA and the quarterly archive show by default |
| `additions` | scheduled additions (`min_additions`, a bound) | the minimum per shape × field — at any rank, or restricted to the rank catalog's rank (decision D2) | the deferred additions-oriented export becomes "export this catalog" |
| `ingredient` | value as an ingredient: bud structure, projection margin, shared factors | proposed: Pareto front of (rank, −bud_score, −projection_margin), capped per shape × field | captures the "projected base that is not SOTA" case |
| `ternary` (optional) | rank among ZT schemes | the minimum per shape | ZT is a sub-class of Z, not a field; today a SPA filter |

Registration is explicit: a catalog is an entry in a registry file (say
`references/catalogs/metric-catalogs.json`) with its metric, admission rule, owner and a written
justification. **A new metric cannot creep in through a search's output**: a search writes into
the store, and its result survives only if a registered catalog admits it.

### 2.3 What may stay in the store

A scheme stays iff

1. a registered catalog admits it, **or**
2. it is referenced (transitively) by the lineage of an admitted scheme, **or**
3. it is protected: a classic or a historical record kept for provenance (CLAUDE.md: "Don't be
   selective about improvements only"), or an upstream pin (pins are references to someone
   else's publication; they cost almost nothing and carry attribution).

Everything else is **unadmitted**. Garbage collection is two-phase:

- **mark**: the manifest gets an `admitted_by: [catalogs]` field and an `unadmitted` count; the
  SPA hides unadmitted rows by default;
- **sweep**: only after a review period, delete unadmitted *derived* files (never pins, never
  protected files), in a dedicated schemes PR, with the list in the PR body. A deleted stub is
  cheap to recompute: its lineage is in git history.

Dropping a registered metric releases its schemes to the next sweep. Rule 2 means a deletion
can never break a lineage.

### 2.4 Why not physically separate catalogs

Ingredients cross metrics constantly: additions-optimal stubs are built from rank-optimal atoms,
rank records stand on bases chosen for their buds or margins. Separate repositories would either
duplicate the shared schemes (and their drift) or hold lineages that reference across
repositories — the pointer and drift problems of December 2026 (#112, #118) on a larger scale.
Indexes over one content-addressed store give the separation of concerns without that cost.

## 3. Measurements (manifest, 21,000 rows; 3,636 distinct `hash7` referenced by lineages)

Admission per row, with only `rank` and `additions` registered, best per (canonical shape, field,
commutative):

| Admitted by | Rows | Share |
|---|---:|---:|
| `rank` only | 8,954 | 42.6 % |
| `rank` and `additions` | 2,600 | 12.4 % |
| `additions` only | 3,013 | 14.3 % |
| neither, but referenced by a lineage | 598 | 2.8 % |
| **neither, not referenced** | **5,835** | **27.8 %** |

Caveats, before any sweep:

- the `additions` column is a heuristic bound and is missing on many large stubs, so the
  `additions` catalog is under-measured;
- the `ingredient` catalog is not measured here; it would re-admit part of the 5,835 (bases with
  buds or margins that no committed lineage uses yet);
- protected files (classics, historical records, pins) are not subtracted yet;
- the manifest has 21,000 rows for ~22,900 files; the measurement should be redone on the store
  itself.

So roughly a quarter of today's catalog is kept by no stated reason. That is the size of the
"infinitely growing" effect, and the first number the mark phase would publish.

## 4. Decisions for the maintainer

- **D1. Initial registry.** Proposed: `rank`, `additions`, `ingredient`; `ternary` optional.
- **D2. Additions admission.** At any rank (true additions catalog: a rank-50 scheme with fewer
  additions than every rank-49 one is admitted), or only among schemes at the rank catalog's
  rank (a tie-break catalog). The first matches the "different catalogs, each with its metric"
  reading; the second keeps it small.
- **D3. Ingredient metric.** Which signals, how to combine them (Pareto vs a weighted score), and
  the cap per shape × field. Proposed: Pareto front over (rank, bud_score, projection_margin),
  capped at 3; revisit once `mergeable_products` (shared-products census) exists.
- **D4. Sweep policy.** Mark first; sweep after one quarterly snapshot (the archive keeps what
  was deleted); never sweep pins or protected files.
- **D5. Where the registry lives.** In the code repository (it is policy, versioned with the
  admission code), with the admitted sets computed by the manifest generator.

## 5. Implementation sketch (after the decisions)

1. Registry file + `MetricCatalog` (metric, admission) in code; the manifest generator computes
   `admitted_by` per row and the unadmitted list (`docs/unadmitted.json`).
2. Guard test: every scheme referenced by an admitted lineage is in the store (already implied by
   `TestLineageDagAcyclic` / dangling-ref checks) and no admitted catalog is empty for a shape it
   covered before (no silent loss).
3. SPA: a catalog selector (rank / additions / ingredient), replacing the secondary-key-only view;
   unadmitted rows hidden by default.
4. Archive: one export per registered catalog (`rank` quarterly as today; `additions` added).
5. Sweep tool (`docs.migrate.SweepUnadmitted --execute`), run only on the maintainer's request.
