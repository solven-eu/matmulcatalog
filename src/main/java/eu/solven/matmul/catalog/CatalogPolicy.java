package eu.solven.matmul.catalog;

/**
 * Project-wide catalog policy constants.
 *
 * <h2>The two-tier catalog model (#162)</h2>
 *
 * <p>The catalog is conceptually split into three layers:</p>
 *
 * <ol>
 *   <li><strong>Atoms</strong> ({@code src/main/resources/catalog/schemes/} files
 *       whose lineage is {@code Atom(ref)} — Strassen ⟨2,2,2⟩=7, Laderman
 *       ⟨3,3,3⟩=23, AT-F2 ⟨4,4,4⟩=47, etc.). Hand-curated; the source of
 *       truth. Always carry explicit factor matrices.</li>
 *   <li><strong>Lineage stubs</strong> (same directory, JSON files
 *       carrying only {@code {format, rank, additions, lineage_compact,
 *       source, attribution_for_rank}} — NO factor matrices on disk).
 *       Reproducibility comes from {@link
 *       eu.solven.matmul.search.LineageReplayer} replaying the lineage
 *       against the atom set.</li>
 *   <li><strong>Materialised</strong> — explicit factor matrices for a
 *       lineage stub: a CACHE, never stored in the catalog (since 2026-12-25).
 *       The search lookup rebuilds them on demand up to
 *       {@link #MATERIALISE_MAX_DIM} and keeps them in memory and in
 *       {@link ReplayCache} on disk; larger ones are replayed when a
 *       consumer needs them.</li>
 * </ol>
 *
 * <h2>Why bother</h2>
 *
 * <p>Explicit factor matrices of derived schemes are reproducible from
 * their lineage, so storing them duplicates data (1.3k explicit ≤16 derived
 * files held ~230&nbsp;MB in December 2026) and lets the two copies drift.
 * Lineage stubs are tiny and fully reproducible; the replay cache pays the
 * replay once per machine.</p>
 */
public final class CatalogPolicy {

	private CatalogPolicy() {}

	/**
	 * The REPLAY-CACHE cap (since 2026-12-25; before, a storage rule): the largest maxDim
	 * (= max axis) at which the search lookup ({@link FieldAwareLookup#find} /
	 * {@code findWithSource}) serves a derived stub's matrices, replayed through the replay
	 * cache (memory, then {@link ReplayCache} on disk). Storage no longer depends on it: a
	 * scheme with a lineage is ALWAYS written as a lineage-only stub (user decision
	 * 2026-12-25 — "we should not store explicit schemes even on small matrices if there is a
	 * lineage, and any procedure may build a cache up to the relevant size it needs"). Above
	 * the cap, stubs are replayed only on demand by
	 * {@link eu.solven.matmul.search.LineageReplayer}, as before.
	 *
	 * <p>Default {@code 16}; {@code -Dmatmul.lookup.stubReplayCap} overrides the lookup's
	 * use of it ({@link FieldAwareLookup#stubReplayCap()}).</p>
	 *
	 * <p>Atoms are unconditionally materialised (they ARE the
	 * factor-matrix data the stubs reference) — this cap applies only
	 * to derived schemes, not atoms.</p>
	 *
	 * <p><strong>Canonical value lives in
	 * {@link CatalogLimits#MATERIALISE_MAX_DIM}</strong> (single home for all
	 * on-disk JSON-format constants); this is a delegating alias kept for the
	 * existing call sites and the rationale documented above.</p>
	 */
	public static final int MATERIALISE_MAX_DIM = CatalogLimits.MATERIALISE_MAX_DIM;
}
