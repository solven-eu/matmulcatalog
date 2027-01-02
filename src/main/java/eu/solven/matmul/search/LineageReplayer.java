package eu.solven.matmul.search;

import eu.solven.matmul.recombination.BlockSplitSearch;

import java.io.File;
import java.io.IOException;
import java.nio.file.Path;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Map;
import java.util.Optional;
import java.util.concurrent.ConcurrentHashMap;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.Compose;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.recombination.Recombination;
import eu.solven.matmul.catalog.SchemeIO;
import lombok.extern.slf4j.Slf4j;
import tools.jackson.databind.JsonNode;

/**
 * Walks a {@link Lineage.Node} tree and rebuilds the corresponding
 * {@link NonCubicBilinearAlgorithm} by replaying every constructor step
 * via the existing {@link Compose} / {@link Recombination} primitives.
 *
 * <p>This is the inverse of {@code RecursiveMaterialiser}: the materialiser
 * picks a strategy and emits a lineage; the replayer takes a lineage and
 * reconstructs the algorithm without re-searching. It exists primarily to
 * support stub-format scheme files (see {@code MigrateToStubs}) — large
 * derived-recursive schemes are stored as lineage-only stubs, and any
 * consumer that needs the actual tensor materialises it on demand here.</p>
 *
 * <p>Supported ops: {@link Lineage.Atom}, {@link Lineage.KronProduct},
 * {@link Lineage.KronChain}, {@link Lineage.ConcatCols},
 * {@link Lineage.ConcatRows}, {@link Lineage.SumInner}, {@link Lineage.RecombinationN},
 * {@link Lineage.Transpose}. Unsupported (rare in practice):
 * {@link Lineage.RecombinationWithPairN}, {@link Lineage.AugmentSquareDiscard} — these throw {@link UnsupportedOperationException}
 * with a clear message so callers can tally them separately.</p>
 *
 * <p>Caching: two layers, deliberately decoupled to keep memory bounded:</p>
 * <ul>
 *   <li><strong>Per-call memo</strong> ({@link IdentityHashMap} created
 *       fresh on each {@link #replay} entry): shared subtrees within
 *       <em>one</em> lineage (e.g. from {@code @ref} dedup) are computed
 *       once. The memo dies with the call, so retention is bounded by the
 *       size of the largest single tree.</li>
 *   <li><strong>Cross-call shape cache</strong> ({@link #STUB_CACHE},
 *       bounded LRU): when a leaf resolves to a stub file, the
 *       materialised algorithm is cached by canonical file path so
 *       independent callers (e.g. parallel verify across many stubs that
 *       all reference the same ⟨16,16,16⟩) hit it. Bounded so a sweep
 *       across 60+ heavy stubs doesn't accumulate gigabytes.</li>
 * </ul>
 *
 * <p>The replayer instance is otherwise stateless and thread-safe; share
 * one across all worker threads instead of {@code ThreadLocal} per
 * thread.</p>
 */
@Slf4j
public final class LineageReplayer {

	// Accept the shape ref in either marker position: a bare "AxBxC", the suffix
	// forms "AxBxC-direct"/"AxBxC-naive", OR the prefix forms
	// "naive-AxBxC"/"direct-AxBxC" emitted by RecursiveMaterialiser.trivialOneAxis.
	private static final Pattern SHAPE_REF =
			Pattern.compile("(?:(naive|direct)-)?(\\d+)x(\\d+)x(\\d+)(?:-(direct|naive))?");
	/** Loose shape extractors for the resolveLeaf fallback: {@code NxMxP} anywhere
	 *  (source-prefixed / canonical-key refs) and {@code <N,M,P>} (named refs). */
	private static final Pattern SHAPE_X = Pattern.compile("(\\d+)x(\\d+)x(\\d+)");
	private static final Pattern SHAPE_ANGLE =
			Pattern.compile("<\\s*(\\d+)\\s*,\\s*(\\d+)\\s*,\\s*(\\d+)\\s*>");

	private static int[] extractShape(String ref) {
		Matcher mx = SHAPE_X.matcher(ref);
		if (mx.find()) {
			return new int[] {
					Integer.parseInt(mx.group(1)), Integer.parseInt(mx.group(2)), Integer.parseInt(mx.group(3)) };
		}
		Matcher ma = SHAPE_ANGLE.matcher(ref);
		if (ma.find()) {
			return new int[] {
					Integer.parseInt(ma.group(1)), Integer.parseInt(ma.group(2)), Integer.parseInt(ma.group(3)) };
		}
		return null;
	}
	/** Pan/Islam trilinear-aggregation cubic ⟨n,n,n⟩ (DIS09 Appendix Lemma 4),
	 *  emitted by {@code MaterializeDIS09TA} as the lineage of the dis09 cubes. */
	private static final Pattern DIS09_LEMMA4 = Pattern.compile("DIS09Lemma4\\(n=(\\d+)\\)");
	/** KGP 2026 LITA cubic ⟨N,N,N⟩ parametric leaf — replays via LitaTaConstruction.build. */
	private static final Pattern TA_LITA = Pattern.compile("TA_lita\\(n=(\\d+)\\)");
	/** KGP 2026 LITA cubes AS PUBLISHED (khoruzhii/lita schemes/*.npz, 13 ≤ N ≤ 32; the
	 *  Aug–Sep 2026 constructions that supersede {@link #TA_LITA}'s June generator) —
	 *  a DATA-backed parametric leaf: replays by loading the archive via LitaNpzCubes.build. */
	/** {@code TA_lita_npz(n=N)} (lowest-rank archive) or {@code TA_lita_npz(n=N,r=R)} (that archive). */
	private static final Pattern TA_LITA_NPZ = Pattern.compile("TA_lita_npz\\(n=(\\d+)(?:,r=(\\d+))?\\)");
	/** Schwartz–Zwecher 2025 TA-New25 cubic ⟨N,N,N⟩ leaf — replays via TaNew25Construction.build. */
	private static final Pattern TA_SZ = Pattern.compile("TA_sz\\(n=(\\d+)\\)");

	/**
	 * Byte budget of {@link #STUB_CACHE}: an eighth of the heap (the pin, parse and cube caches share the rest),
	 * weighed by the retained bytes of the sparse factors ({@link #weighBytes}, i.e.
	 * {@link eu.solven.matmul.catalog.CompactScheme#approxBytes}): a cross-call cache of canonical path → replayed
	 * scheme, whose entries differ in size by orders of magnitude.
	 *
	 * <p>Until 2027-01-01 it weighed dense cells (a budget of heap/32 cells, i.e. 8 bytes assumed per cell), which a
	 * sparse exact rational scheme outweighs: a {@code BigInteger} per non-zero, ~80-100 bytes. Two runs hit it the same
	 * day: at dims 33..40 the replay, pin and parse caches together held ~10 GB of BigIntegers and every heavy shape of a
	 * sweep ran out of memory; and whole-catalog drivers over the dim-30+ serendipitous stubs (built on He / Sidebottom
	 * rational pins) filled 4 GB and 6 GB heaps alike after ~1,600 files ({@code RecordBudGroupings}). Guard:
	 * {@code TestStubCacheWeight}. The caches also use a single segment (see {@link #STUB_CACHE}).</p>
	 */
	static final long STUB_CACHE_BYTE_BUDGET = Math.max(64L << 20, Runtime.getRuntime().maxMemory() / 8);

	/** A cached replay's weight: its estimated retained bytes (sparse exact storage, or 8 per dense cell). */
	static int weighBytes(Path k, NonCubicBilinearAlgorithm a) {
		return (int) Math.min(Integer.MAX_VALUE, eu.solven.matmul.catalog.CompactScheme.approxBytes(a));
	}

	/** Drop every replayed stub held in memory (a sweep recovering from an OutOfMemoryError). */
	public static void releaseCaches() {
		STUB_CACHE.invalidateAll();
		LEGACY_STUB_CACHE.invalidateAll();
		CUBE_CACHE.invalidateAll();
	}

	private static final com.google.common.cache.Cache<Path, NonCubicBilinearAlgorithm> STUB_CACHE =
			com.google.common.cache.CacheBuilder.newBuilder()
					.maximumWeight(STUB_CACHE_BYTE_BUDGET)
					.weigher(LineageReplayer::weighBytes)
					// One segment: Guava splits the weight budget evenly across segments and never keeps an entry
					// heavier than its segment's share, so with one segment per core a dim-22+ replay (hundreds of
					// MB) was evicted on insert and rebuilt by every stub standing on it (as UpstreamPin.DECODED).
					.concurrencyLevel(1)
					.build();
	/** {@link #STUB_CACHE} for {@link #replayRecordingLegacy} replays. */
	private static final com.google.common.cache.Cache<Path, NonCubicBilinearAlgorithm> LEGACY_STUB_CACHE =
			com.google.common.cache.CacheBuilder.newBuilder()
					.maximumWeight(STUB_CACHE_BYTE_BUDGET / 2)
					.weigher(LineageReplayer::weighBytes)
					// One segment: Guava splits the weight budget evenly across segments and never keeps an entry
					// heavier than its segment's share, so with one segment per core a dim-22+ replay (hundreds of
					// MB) was evicted on insert and rebuilt by every stub standing on it (as UpstreamPin.DECODED).
					.concurrencyLevel(1)
					.build();

	/**
	 * Per-thread set of stub files currently being replayed on this descent, for
	 * cycle detection in {@link #replayFromFile}. A derived stub whose lineage
	 * transitively references itself (a corrupt projection/recombination chain)
	 * would otherwise recurse forever and blow the stack with an UNCATCHABLE
	 * {@link StackOverflowError}. {@code LinkedHashSet} preserves the descent order
	 * so the thrown error names the actual cycle path.
	 */
	private static final ThreadLocal<java.util.LinkedHashSet<String>> ACTIVE_REPLAYS =
			ThreadLocal.withInitial(java.util.LinkedHashSet::new);

	private final FieldAwareLookup lookup;
	private final Map<String, NonCubicBilinearAlgorithm> namedBases;

	/** The lookup this replayer resolves leaves through. */
	public FieldAwareLookup lookup() {
		return lookup;
	}

	/**
	 * Whether this thread is inside a {@link #replayFromFile} descent. A failure seen there may be
	 * the cycle guard tripping on the OUTER descent, so callers must not hold it against the inner
	 * file ({@code FieldAwareLookup} memoises only failures seen outside any descent).
	 */
	public static boolean replayInProgress() {
		return !ACTIVE_REPLAYS.get().isEmpty();
	}

	public LineageReplayer(FieldAwareLookup lookup,
			Map<String, NonCubicBilinearAlgorithm> namedBases) {
		this.lookup = lookup;
		this.namedBases = namedBases;
	}

	/** Replayers over another field, sharing {@link #namedBases} (see {@link #siblingFor}). */
	private final Map<eu.solven.matmul.algebra.Field, LineageReplayer> siblings = new ConcurrentHashMap<>();

	/** This replayer, or the one over the field {@code f}'s stub is replayed in when this one reaches it. */
	private LineageReplayer siblingFor(File f) {
		eu.solven.matmul.algebra.Field mine = lookup.field();
		if (mine != eu.solven.matmul.algebra.Field.F2 && mine != eu.solven.matmul.algebra.Field.F3
				&& mine != eu.solven.matmul.algebra.Field.Z) return this;
		eu.solven.matmul.algebra.Field target;
		try {
			JsonNode root = SchemeIO.parseJson(f);
			if (!SchemeIO.isStub(root)) return this;
			target = lookup.replayFieldFor(SchemeIO.fieldTags(root));
		} catch (Exception e) {
			return this; // unreadable: the replay below reports it
		}
		if (target == mine) return this;
		return siblings.computeIfAbsent(target, t -> new LineageReplayer(lookup.forField(t), namedBases));
	}

	/**
	 * Convenience: build a replayer with the standard named-base pool
	 * (Strassen ⟨2,2,2⟩=7, Laderman ⟨3,3,3⟩=23, …) loaded from disk.
	 */
	public static LineageReplayer withDefaultPool(FieldAwareLookup lookup) {
		Map<String, NonCubicBilinearAlgorithm> pool = new ConcurrentHashMap<>();
		for (BlockSplitSearch.NamedBase nb : BlockSplitSearch.defaultPool()) {
			pool.put(nb.label(), nb.base());
		}
		return new LineageReplayer(lookup, pool);
	}

	/**
	 * Replay a lineage tree into a fully-materialised algorithm. The
	 * call-local {@link IdentityHashMap} memo dies on return, so memory
	 * retention is bounded by the largest single tree.
	 */
	public NonCubicBilinearAlgorithm replay(Lineage.Node node) {
		return replayInternal(node, new IdentityHashMap<>());
	}

	private NonCubicBilinearAlgorithm replayInternal(Lineage.Node node,
			IdentityHashMap<Lineage.Node, NonCubicBilinearAlgorithm> memo) {
		NonCubicBilinearAlgorithm cached = memo.get(node);
		if (cached != null) return cached;
		NonCubicBilinearAlgorithm out = switch (node) {
			case Lineage.Atom l -> resolveLeaf(l.ref());
			case Lineage.KronProduct k -> Compose.kroneckerGeneral(
					replayInternal(k.outer(), memo), replayInternal(k.inner(), memo));
			case Lineage.KronChain c -> kronChain(c.factors(), memo);
			case Lineage.ConcatCols r -> concatCols(
					replayInternal(r.left(), memo), replayInternal(r.right(), memo));
			case Lineage.ConcatRows b -> concatRows(
					replayInternal(b.top(), memo), replayInternal(b.bottom(), memo));
			case Lineage.SumInner s -> concatInner(
					replayInternal(s.left(), memo), replayInternal(s.right(), memo));
			case Lineage.RecombinationN r -> applyRecomb(r, memo);
			case Lineage.Transpose t -> applyTranspose(t, memo);
			case Lineage.OrientAs o -> {
				NonCubicBilinearAlgorithm oc = replayInternal(o.child(), memo);
				// Explicit axis-map → deterministic orientByPerm (no shape search, dim-repeat-safe);
				// legacy null → orientAs inference (first shape match).
				yield o.axisMap() != null
						? oc.orientByPerm(o.axisMap())
						: oc.orientAs(o.n(), o.m(), o.p())
								.orElseThrow(() -> new IllegalStateException("LineageReplayer: OrientAs to ⟨"
										+ o.n() + "," + o.m() + "," + o.p() + "⟩ failed"));
			}
			case Lineage.AxisFlip af -> applyAxisFlip(af, memo);
			case Lineage.AxisPermute ap -> applyAxisPermute(ap, memo);
			case Lineage.Isotropy iso -> eu.solven.matmul.recombination.RecombinationDce.isotropy(
					replayInternal(iso.child(), memo), iso.p(), iso.q(), iso.r());
			case Lineage.RecombinationWithPairN r -> replayRecombinationWithPair(r, memo);
			case Lineage.AugmentSquareDiscard ignored -> throw new UnsupportedOperationException(
					"AugmentSquareDiscard replay not implemented");
			// Dead-code elimination: drop the products with an all-zero factor column (the leaf products an
			// uneven recombination embeds onto padded cells only, RecombinationDce).
			case Lineage.Dce d -> eu.solven.matmul.recombination.RecombinationDce.dropDeadProducts(
					replayInternal(d.child(), memo));
			// Shared-factor compression (exact, deterministic): SharedFactorMerge.
			case Lineage.MergeShared ms -> eu.solven.matmul.recombination.SharedFactorMerge.apply(
					replayInternal(ms.child(), memo), ms.step());
			case Lineage.DisjointSum ignored -> throw new UnsupportedOperationException(
					"DisjointSum materialisation not yet implemented (rank-prediction-only node)");
			// Reconstruct under the CHEAPEST bud ordering (min over ALL_ORDERINGS), matching
			// SerendipitousSearch.bestFor — NOT the DEFAULT_ORDER of productViaBuds, which
			// could build at a higher rank than predicted and get the win discarded.
			case Lineage.SerendipitousProduct sp -> replaySerendipitous(sp, memo);
			case Lineage.Project pr -> eu.solven.matmul.catalog.Compose.project(
					replayInternal(pr.child(), memo), pr.keepN(), pr.keepM(), pr.keepP());
			// Substitution projection (FMM ProjOfAlongMode): deterministic, so the stub replays bit-for-bit.
			case Lineage.SubstProject sp -> eu.solven.matmul.catalog.SubstitutionProjection.drop(
					replayInternal(sp.child(), memo), sp.axis(), sp.index());
			// Rectangular Pan-TA peel: re-run the deterministic constructor on the
			// replayed cube + corner (the TA cross-fusion is fixed by (n,s)).
			case Lineage.PeeledViaTa t -> eu.solven.matmul.papers.pan1978.RectangularTrilinearAggregation
					.buildPeeledViaTa(t.n(), t.s(), replayInternal(t.cube(), memo), replayInternal(t.corner(), memo));
			// Generic TA-fused recombination: replay the naïve-grid base + the NC-pinned
			// unpaired leaves, then re-run constructWithTaFusion (which deterministically
			// re-derives the fused cyclic pairs). Leaves resolved by sorted-shape key.
			case Lineage.RecombinationTaN r -> replayRecombinationTa(r, memo);
		};
		memo.put(node, out);
		return out;
	}

	/**
	 * Per-thread recorder of the inner blocks each legacy (unpinned) {@link Lineage.SerendipitousProduct}
	 * resolved during a {@link #replayRecordingInners} call: node (by identity) → oriented shape → what it
	 * resolved to and from which file. {@code null} outside such a call.
	 */
	private static final ThreadLocal<IdentityHashMap<Lineage.SerendipitousProduct, Map<String, ShapeResolution>>> INNER_RECORDER =
			new ThreadLocal<>();

	/**
	 * Replay a serendipitous product. A node carrying {@code innerPins} resolves its inner blocks from
	 * those exact pins only (a shape it did not record is unavailable; unit-axis blocks are naive), so
	 * it replays the same scheme whatever the catalog-best is today. A legacy node resolves them to the
	 * catalog-best of the day ({@link #resolveInner}), the drift {@code FreezeLineageLeaves} freezes.
	 */
	private NonCubicBilinearAlgorithm replaySerendipitous(Lineage.SerendipitousProduct sp,
			IdentityHashMap<Lineage.Node, NonCubicBilinearAlgorithm> memo) {
		NonCubicBilinearAlgorithm base = replayInternal(sp.base(), memo);
		if (sp.innerPins() != null) {
			// Resolve every pin up front: a dangling pin must THROW here — inside productViaBudsBest a
			// failing resolver would silently price/build a different decomposition instead.
			Map<String, NonCubicBilinearAlgorithm> pinned = new java.util.HashMap<>();
			for (Map.Entry<String, Lineage.Node> e : sp.innerPins().entrySet()) {
				int[] sh = extractShape(e.getKey());
				if (sh == null) throw new IllegalStateException("SerendipitousProduct: bad innerPins key '" + e.getKey() + "'");
				NonCubicBilinearAlgorithm a = replayInternal(e.getValue(), memo);
				if (a.n != sh[0] || a.m != sh[1] || a.p != sh[2]) {
					NonCubicBilinearAlgorithm in = a;
					a = a.orientAs(sh[0], sh[1], sh[2]).orElseThrow(() -> new IllegalStateException(
							"SerendipitousProduct: inner pin " + e.getKey() + " replays to ⟨" + in.n + "," + in.m + "," + in.p + "⟩"));
				}
				pinned.put(e.getKey(), a);
			}
			eu.solven.matmul.catalog.SerendipitousBudProduct.InnerResolver frozen = (n, mm, p) -> {
				if (n == 1 || mm == 1 || p == 1) return Optional.of(naiveScheme(n, mm, p));
				return Optional.ofNullable(pinned.get(n + "x" + mm + "x" + p));
			};
			return buildSerendipitous(sp, base, frozen, null);
		}
		IdentityHashMap<Lineage.SerendipitousProduct, Map<String, ShapeResolution>> recorder = INNER_RECORDER.get();
		if (recorder == null) {
			return buildSerendipitous(sp, base, this::resolveInner, null);
		}
		Map<String, ShapeResolution> seen = new java.util.HashMap<>();
		Map<String, NonCubicBilinearAlgorithm> used = new java.util.LinkedHashMap<>();
		NonCubicBilinearAlgorithm out = buildSerendipitous(sp, base, (n, mm, p) -> {
			Optional<ShapeResolution> r = resolveInnerWithSource(n, mm, p);
			r.ifPresent(x -> seen.put(n + "x" + mm + "x" + p, x));
			return r.map(ShapeResolution::alg);
		}, used);
		Map<String, ShapeResolution> rec = new java.util.TreeMap<>();
		for (String k : used.keySet()) {
			ShapeResolution r = seen.get(k);
			if (r != null && r.source() != null) rec.put(k, r); // null source = naive unit-axis block
		}
		recorder.put(sp, rec);
		return out;
	}

	/**
	 * Per-thread recorder of the bud grouping each {@link Lineage.SerendipitousProduct} built with during a
	 * {@link #replayRecordingGroupings} call (node by identity). {@code null} outside such a call.
	 */
	private static final ThreadLocal<IdentityHashMap<Lineage.SerendipitousProduct, eu.solven.matmul.catalog.SerendipitousBudProduct.Grouping>> GROUPING_RECORDER =
			new ThreadLocal<>();

	/**
	 * Build {@code sp} over {@code base}: from its recorded grouping when it has one (no search over the
	 * candidate family), else the cheapest buildable candidate. Reports the grouping used to
	 * {@link #GROUPING_RECORDER} and the inner blocks asked for to {@code used} (may be null).
	 */
	private NonCubicBilinearAlgorithm buildSerendipitous(Lineage.SerendipitousProduct sp, NonCubicBilinearAlgorithm base,
			eu.solven.matmul.catalog.SerendipitousBudProduct.InnerResolver resolver, Map<String, NonCubicBilinearAlgorithm> used) {
		IdentityHashMap<Lineage.SerendipitousProduct, eu.solven.matmul.catalog.SerendipitousBudProduct.Grouping> groupings =
				GROUPING_RECORDER.get();
		if (sp.grouping() != null) {
			eu.solven.matmul.catalog.SerendipitousBudProduct.InnerResolver r = used == null ? resolver : (n, mm, p) -> {
				Optional<NonCubicBilinearAlgorithm> found = resolver.find(n, mm, p);
				found.ifPresent(a -> used.put(n + "x" + mm + "x" + p, a));
				return found;
			};
			NonCubicBilinearAlgorithm out = eu.solven.matmul.catalog.SerendipitousBudProduct.productFromGrouping(base,
					sp.grouping(), r, sp.n2(), sp.m2(), sp.p2());
			if (groupings != null) groupings.put(sp, sp.grouping());
			return out;
		}
		return eu.solven.matmul.catalog.SerendipitousBudProduct.productViaBudsBest(base, resolver, sp.n2(), sp.m2(), sp.p2(),
				used, groupings == null ? null : g -> groupings.put(sp, g));
	}

	/**
	 * Replay {@code node} and report, for every {@link Lineage.SerendipitousProduct} it builds (nested replays of
	 * other files' lineages included; key by the node of interest), the bud grouping the build used, so a caller
	 * can record it ({@link Lineage.SerendipitousProduct#withGrouping}).
	 */
	public NonCubicBilinearAlgorithm replayRecordingGroupings(Lineage.Node node,
			IdentityHashMap<Lineage.SerendipitousProduct, eu.solven.matmul.catalog.SerendipitousBudProduct.Grouping> out) {
		IdentityHashMap<Lineage.SerendipitousProduct, eu.solven.matmul.catalog.SerendipitousBudProduct.Grouping> prev =
				GROUPING_RECORDER.get();
		GROUPING_RECORDER.set(out);
		try {
			return replay(node);
		} finally {
			if (prev == null) GROUPING_RECORDER.remove();
			else GROUPING_RECORDER.set(prev);
		}
	}

	/**
	 * Per-thread recorder of the sub-blocks each {@link Lineage.RecombinationN} resolved during a
	 * {@link #replayRecordingLegacy} call: node (by identity) → oriented sub-block shape → what it resolved
	 * to and from which file. {@code null} outside such a call, where leaves are honoured.
	 */
	private static final ThreadLocal<IdentityHashMap<Lineage.RecombinationN, RecombUse>> RECOMB_RECORDER =
			new ThreadLocal<>();

	/** What a {@link Lineage.RecombinationN} replayed the legacy way: each sub-block's resolution, and the result. */
	public record RecombUse(Map<String, ShapeResolution> blocks, NonCubicBilinearAlgorithm out) {}

	/**
	 * Replay {@code node} the LEGACY way — every {@link Lineage.RecombinationN} (here and in every stub the
	 * replay descends into) resolves its sub-blocks to the catalog-best of the day, ignoring its leaves, as
	 * every replay did before leaves were honoured — and report what each sub-block resolved to, and what
	 * each legacy {@link Lineage.SerendipitousProduct} used ({@link #replayRecordingInners}). This is the
	 * state the catalog was stamped under; {@code FreezeLineageLeaves} pins it.
	 */
	public NonCubicBilinearAlgorithm replayRecordingLegacy(Lineage.Node node,
			IdentityHashMap<Lineage.SerendipitousProduct, Map<String, ShapeResolution>> spOut,
			IdentityHashMap<Lineage.RecombinationN, RecombUse> recombOut) {
		IdentityHashMap<Lineage.RecombinationN, RecombUse> prev = RECOMB_RECORDER.get();
		RECOMB_RECORDER.set(recombOut);
		try {
			return replayRecordingInners(node, spOut);
		} finally {
			if (prev == null) RECOMB_RECORDER.remove();
			else RECOMB_RECORDER.set(prev);
		}
	}

	/**
	 * The leaves a {@link Lineage.RecombinationN} must record so that honouring them reproduces exactly what
	 * {@code used} resolved (from {@link #replayRecordingLegacy}): one exact pin ({@link ExactLeafRef}) per
	 * sub-block shape, in first-use order, skipping a shape that an earlier pin of the same sorted shape
	 * already reproduces bit-for-bit through {@code orientAs} (the replay's fallback).
	 */
	public List<Lineage.Node> leavesOf(Map<String, ShapeResolution> used) {
		List<Lineage.Node> out = new java.util.ArrayList<>();
		Map<String, NonCubicBilinearAlgorithm> firstBySorted = new java.util.HashMap<>();
		for (Map.Entry<String, ShapeResolution> e : used.entrySet()) {
			NonCubicBilinearAlgorithm a = e.getValue().alg();
			String sk = sortedKey(a.n, a.m, a.p);
			NonCubicBilinearAlgorithm first = firstBySorted.get(sk);
			if (first != null) {
				Optional<NonCubicBilinearAlgorithm> o = first.orientAs(a.n, a.m, a.p);
				if (o.isPresent() && SchemeIO.contentHash(o.get()).equals(SchemeIO.contentHash(a))) continue;
			} else {
				firstBySorted.put(sk, a);
			}
			if (e.getValue().source() == null) {
				if (a.n != 1 && a.m != 1 && a.p != 1) {
					throw new IllegalStateException("RecombinationN sub-block ⟨" + e.getKey() + "⟩ has no source file to pin");
				}
				out.add(new Lineage.Atom("naive-" + a.n + "x" + a.m + "x" + a.p));
			} else {
				out.add(ExactLeafRef.of(e.getValue().source(), a, this));
			}
		}
		return out;
	}

	/**
	 * Replay {@code node} and report, for every legacy {@link Lineage.SerendipitousProduct} in it, the inner
	 * blocks its build used (oriented shape → scheme and source file), so a caller can pin them
	 * ({@link #pinsOf}). Nested replays of other files' lineages record into {@code out} too; key by the
	 * node of interest.
	 */
	public NonCubicBilinearAlgorithm replayRecordingInners(Lineage.Node node,
			IdentityHashMap<Lineage.SerendipitousProduct, Map<String, ShapeResolution>> out) {
		IdentityHashMap<Lineage.SerendipitousProduct, Map<String, ShapeResolution>> prev = INNER_RECORDER.get();
		INNER_RECORDER.set(out);
		try {
			return replay(node);
		} finally {
			if (prev == null) INNER_RECORDER.remove();
			else INNER_RECORDER.set(prev);
		}
	}

	/** The exact pin of each recorded inner block ({@link ExactLeafRef}: native {@code shape@hash}, transposed). */
	public java.util.SortedMap<String, Lineage.Node> pinsOf(Map<String, ShapeResolution> used) {
		java.util.SortedMap<String, Lineage.Node> pins = new java.util.TreeMap<>();
		for (Map.Entry<String, ShapeResolution> e : used.entrySet()) {
			pins.put(e.getKey(), ExactLeafRef.of(e.getValue().source(), e.getValue().alg(), this));
		}
		return pins;
	}

	/**
	 * {@code sp} with its inner blocks frozen to what they resolve to today — for a producer, so a new
	 * {@code SerendipitousProduct} is born frozen, with the bud grouping its build used recorded too.
	 * Nodes already carrying both are returned as is. The returned
	 * node replays to the same scheme as {@code sp} does today (checked: content hash), or this throws.
	 */
	public Lineage.SerendipitousProduct freezeSerendipitousInners(Lineage.SerendipitousProduct sp) {
		if (sp.innerPins() != null && sp.grouping() != null) return sp;
		IdentityHashMap<Lineage.SerendipitousProduct, Map<String, ShapeResolution>> rec = new IdentityHashMap<>();
		IdentityHashMap<Lineage.SerendipitousProduct, eu.solven.matmul.catalog.SerendipitousBudProduct.Grouping> groupings =
				new IdentityHashMap<>();
		NonCubicBilinearAlgorithm before;
		IdentityHashMap<Lineage.SerendipitousProduct, eu.solven.matmul.catalog.SerendipitousBudProduct.Grouping> prevG =
				GROUPING_RECORDER.get();
		GROUPING_RECORDER.set(groupings);
		try {
			before = sp.innerPins() == null ? replayRecordingInners(sp, rec) : replay(sp);
		} finally {
			if (prevG == null) GROUPING_RECORDER.remove();
			else GROUPING_RECORDER.set(prevG);
		}
		// Born with its grouping recorded too: the build then no longer depends on the candidate family.
		Lineage.SerendipitousProduct frozen = (sp.innerPins() != null ? sp
				: sp.withInnerPins(pinsOf(rec.getOrDefault(sp, Map.of())))).withGrouping(groupings.get(sp));
		NonCubicBilinearAlgorithm after = replay(frozen);
		if (!SchemeIO.contentHash(before).equals(SchemeIO.contentHash(after))) {
			throw new IllegalStateException("SerendipitousProduct: freezing the inner blocks / grouping changed the replay ("
					+ SchemeIO.contentHash(before).substring(0, 7) + " → " + SchemeIO.contentHash(after).substring(0, 7) + ")");
		}
		return frozen;
	}

	/** Replay a {@link Lineage.RecombinationTaN}: rebuild via {@link
	 *  eu.solven.matmul.recombination.Recombination#constructWithTaFusion} on the replayed
	 *  naïve-grid base, resolving each unpaired leaf from the stored NC-pinned nodes by
	 *  sorted-shape key (re-oriented), and re-deriving the fused pairs deterministically. */
	private NonCubicBilinearAlgorithm replayRecombinationTa(Lineage.RecombinationTaN r,
			IdentityHashMap<Lineage.Node, NonCubicBilinearAlgorithm> memo) {
		NonCubicBilinearAlgorithm baseAlg = replayInternal(r.base(), memo);
		Map<String, NonCubicBilinearAlgorithm> leafByShape = new java.util.HashMap<>();
		for (Lineage.Node lf : r.leaves()) {
			NonCubicBilinearAlgorithm la = replayInternal(lf, memo);
			int[] s = { la.n, la.m, la.p };
			java.util.Arrays.sort(s);
			leafByShape.put(s[0] + "x" + s[1] + "x" + s[2], la);
		}
		eu.solven.matmul.recombination.Recombination.SubResolver resolveSub = (sz) -> {
			int[] k = { sz[0], sz[1], sz[2] };
			java.util.Arrays.sort(k);
			NonCubicBilinearAlgorithm la = leafByShape.get(k[0] + "x" + k[1] + "x" + k[2]);
			if (la == null) {
				return null;
			}
			return la.orientAs(sz[0], sz[1], sz[2]).orElse(la);
		};
		eu.solven.matmul.recombination.Recombination.SotaResolver sota = (a, b, c) -> lookup.findRank(a, b, c);
		return eu.solven.matmul.recombination.Recombination.constructWithTaFusion(
				baseAlg, resolveSub, sota, r.allocA(), r.allocB(), r.allocC()).alg();
	}

	/** Replay of a leaf-paired recombination (fmm-gap 2026-07-09): re-run
	 *  {@code constructWithPairing} on the replayed base + the recorded pairing;
	 *  solo leaves resolve by sorted-shape key from the recorded (deduped) leaf
	 *  nodes, exactly as they were built. Pair slots are formula-deterministic
	 *  ({@code PanPairProduct.build}) so build ≡ replay. */
	private NonCubicBilinearAlgorithm replayRecombinationWithPair(Lineage.RecombinationWithPairN r,
			IdentityHashMap<Lineage.Node, NonCubicBilinearAlgorithm> memo) {
		if (r.allocA() == null || r.allocB() == null || r.allocC() == null) {
			throw new IllegalStateException("RecombinationWithPairN without allocs is not replayable"
					+ " (legacy alloc-less node — re-derive the scheme)");
		}
		NonCubicBilinearAlgorithm baseAlg = replayInternal(r.base(), memo);
		Map<String, NonCubicBilinearAlgorithm> leafByShape = new java.util.HashMap<>();
		for (Lineage.Node lf : r.leaves()) {
			NonCubicBilinearAlgorithm la = replayInternal(lf, memo);
			int[] s = { la.n, la.m, la.p };
			java.util.Arrays.sort(s);
			leafByShape.put(s[0] + "x" + s[1] + "x" + s[2], la);
		}
		eu.solven.matmul.recombination.Recombination.AlgorithmLookup soloLookup = (a, b, c) -> {
			int[] k = { a, b, c };
			java.util.Arrays.sort(k);
			NonCubicBilinearAlgorithm la = leafByShape.get(k[0] + "x" + k[1] + "x" + k[2]);
			if (la == null) return java.util.Optional.empty();
			return la.orientAs(a, b, c);
		};
		return eu.solven.matmul.recombination.RecombinationWithPair.constructWithPairing(
				baseAlg, soloLookup, r.allocA(), r.allocB(), r.allocC(),
				new eu.solven.matmul.recombination.RecombinationWithPair.Pairing(r.pairs(), r.solo()));
	}

	private NonCubicBilinearAlgorithm kronChain(List<Lineage.Node> factors,
			IdentityHashMap<Lineage.Node, NonCubicBilinearAlgorithm> memo) {
		NonCubicBilinearAlgorithm acc = replayInternal(factors.get(0), memo);
		for (int i = 1; i < factors.size(); i++) {
			acc = Compose.kroneckerGeneral(acc, replayInternal(factors.get(i), memo));
		}
		return acc;
	}

	// ── Robust concat replay ───────────────────────────────────────────────
	// Legacy stub lineages (written by an older RecursiveMaterialiser that named
	// direct leaves from the SORTED shape — canon()) encode concat operands in a
	// PERMUTED axis frame: e.g. ConcatCols(2x12x15, 12x15x15) for a ⟨12,15,17⟩
	// result, where the left operand is really ⟨12,15,2⟩ written rotated. The
	// recorded op (Cols/Rows/Inner) is likewise frame-relative and unreliable.
	//
	// Both Compose.concat* and orientAs are correctness-PRESERVING (axis
	// permutation of a matmul scheme is a matmul scheme of the permuted shape),
	// so re-orienting operands to satisfy a concat precondition can only ever
	// yield a valid matmul — never a silently-wrong one. We therefore: try the
	// exact composition first (correct-frame, current files); on a precondition
	// failure, search orientations of both operands for one that concatenates,
	// inferring the axis from the unique differing dimension. The final result is
	// oriented to the file's declared shape and verified by the caller, so a
	// wrong frame surfaces as an honest error, not corruption.

	private NonCubicBilinearAlgorithm concatCols(NonCubicBilinearAlgorithm a, NonCubicBilinearAlgorithm b) {
		try { return Compose.concatRight(a, b); } catch (IllegalArgumentException e) { /* permuted frame */ }
		return robustConcat(a, b, Axis.P);
	}

	private NonCubicBilinearAlgorithm concatRows(NonCubicBilinearAlgorithm a, NonCubicBilinearAlgorithm b) {
		try { return Compose.concatBelow(a, b); } catch (IllegalArgumentException e) { /* permuted frame */ }
		return robustConcat(a, b, Axis.N);
	}

	private NonCubicBilinearAlgorithm concatInner(NonCubicBilinearAlgorithm a, NonCubicBilinearAlgorithm b) {
		try { return Compose.concatInner(a, b); } catch (IllegalArgumentException e) { /* permuted frame */ }
		return robustConcat(a, b, Axis.M);
	}

	/** Which axis a concat adds along: P = ConcatCols, N = ConcatRows, M = SumInner. */
	private enum Axis { N, M, P }

	/**
	 * Orient {@code a} and {@code b} so they share the two non-{@code add} axes
	 * (concatenating along {@code add}), then compose. Tries every orientation
	 * pair; picks the first that satisfies the precondition. Throws if no
	 * orientation pair works (genuinely incompatible operands).
	 */
	private NonCubicBilinearAlgorithm robustConcat(NonCubicBilinearAlgorithm a,
			NonCubicBilinearAlgorithm b, Axis add) {
		for (NonCubicBilinearAlgorithm oa : orientations(a)) {
			for (NonCubicBilinearAlgorithm ob : orientations(b)) {
				switch (add) {
					case P -> { if (oa.n == ob.n && oa.m == ob.m) return Compose.concatRight(oa, ob); }
					case N -> { if (oa.m == ob.m && oa.p == ob.p) return Compose.concatBelow(oa, ob); }
					case M -> { if (oa.n == ob.n && oa.p == ob.p) return Compose.concatInner(oa, ob); }
				}
			}
		}
		throw new IllegalArgumentException("robustConcat(" + add + "): no compatible orientation for ⟨"
				+ a.n + "," + a.m + "," + a.p + "⟩ and ⟨" + b.n + "," + b.m + "," + b.p + "⟩");
	}

	/** All distinct axis-orientations of {@code a} (≤6), as concrete algorithms. */
	private static List<NonCubicBilinearAlgorithm> orientations(NonCubicBilinearAlgorithm a) {
		int[][] perms = { {a.n, a.m, a.p}, {a.n, a.p, a.m}, {a.m, a.n, a.p},
				{a.m, a.p, a.n}, {a.p, a.n, a.m}, {a.p, a.m, a.n} };
		java.util.LinkedHashMap<String, NonCubicBilinearAlgorithm> byShape = new java.util.LinkedHashMap<>();
		for (int[] s : perms) {
			String key = s[0] + "x" + s[1] + "x" + s[2];
			if (byShape.containsKey(key)) continue;
			a.orientAs(s[0], s[1], s[2]).ifPresent(o -> byShape.put(key, o));
		}
		return new java.util.ArrayList<>(byShape.values());
	}

	/**
	 * How a leaf ref resolves. This is THE leaf grammar: {@link #resolveLeaf} dispatches
	 * on it and the catalog audits ({@code AuditLineageRefs}) read it, so the two can
	 * never disagree about what is resolvable (before 2026-10-18 the audit kept its own
	 * regexes and reported 17 859 "UNRESOLVABLE" refs — canonical filename stems,
	 * {@code TA_lita(n=N)}, {@code Strassen<2,2,2>=7 :: CANONICAL} — that all replayed).
	 */
	public enum LeafClass {
		/** {@code shape@hash} matching a materialised file's content hash: exact content. */
		PINNED,
		/** {@code shape@hash} matching a stub's stamped hash: that stub's lineage is replayed. */
		PINNED_STUB,
		/** {@code shape@hash} matching nothing — the replay THROWS (no phantom replay). */
		DANGLING_PIN,
		/** A named pool base ({@code Strassen<2,2,2>=7}, …), built in code. */
		NAMED,
		/** A parametric constructor ({@code DIS09Lemma4(n=N)}, {@code TA_lita_npz(n=N,r=R)}, …). */
		PARAMETRIC,
		/** An elementary block ({@code naive-NxMxP}, {@code NxMxP-direct}, any width-1 axis), built in code. */
		NAIVE,
		/** A bare {@code NxMxP}: the catalog-best at that shape TODAY — moves with the catalog. */
		SHAPE_BEST,
		/** Any other ref a shape can be pulled out of (legacy filename stems, {@code <N,M,P>}
		 *  labels): resolved like {@link #SHAPE_BEST}, i.e. it moves with the catalog. */
		LEGACY_SHAPE_BEST,
		/** Nothing resolves (no shape in the ref, or no catalog entry at the shape). */
		UNRESOLVABLE;

		/** Does the replayer produce a scheme for such a ref? */
		public boolean resolves() {
			return this != DANGLING_PIN && this != UNRESOLVABLE;
		}

		/** Exact content regardless of what the catalog holds at the shape today. */
		public boolean precise() {
			return this == PINNED || this == PINNED_STUB || this == NAMED || this == PARAMETRIC || this == NAIVE;
		}
	}

	/**
	 * A classified leaf: its class, the shape it names ({@code null} for NAMED / PARAMETRIC /
	 * shapeless UNRESOLVABLE), the stub file for {@link LeafClass#PINNED_STUB}, and the
	 * resolved entry for {@link LeafClass#PINNED}.
	 */
	public record LeafResolution(LeafClass cls, int[] shape, Path stubFile, FieldAwareLookup.WithSource pinned) {}

	/**
	 * The stub file a replay of leaf {@code ref} descends into (an edge of the lineage DAG), or
	 * empty when the leaf is built in code or read from matrices. Classification only: nothing
	 * is replayed. The leaf grammar is {@link #classifyLeaf}'s; shape-best leaves follow
	 * {@link #shapeTarget}.
	 */
	public Optional<Path> stubDescent(String ref) {
		LeafResolution leaf = classifyLeaf(ref);
		return switch (leaf.cls()) {
			case PINNED_STUB -> Optional.of(leaf.stubFile());
			case SHAPE_BEST, LEGACY_SHAPE_BEST -> shapeTarget(leaf.shape()[0], leaf.shape()[1], leaf.shape()[2])
					.descendInto();
			default -> Optional.empty();
		};
	}

	/**
	 * The file a leaf {@code ref} READS, whatever its kind: the pinned file ({@code PINNED}, matrices
	 * or not), the pinned stub ({@code PINNED_STUB}), or the file a moving leaf resolves to today
	 * ({@code SHAPE_BEST} / {@code LEGACY_SHAPE_BEST}: {@link #shapeTarget}, the decision behind
	 * {@link #resolveShapeWithSource}); empty for a leaf built in code (named, parametric, naive) or
	 * unresolvable. Unlike {@link #stubDescent}, a file with matrices is a target too: this is the
	 * PROVENANCE edge, which a consumer replaying lineages instead of matrices follows.
	 */
	public Optional<Path> leafFile(String ref) {
		return leafFile(ref, null);
	}

	/**
	 * {@link #leafFile(String)} for a ref carried by {@code referrer}'s lineage: never {@code referrer}
	 * itself (a ref cannot mean the file that contains it), and, for a hash ref, the SOURCE holder of
	 * the content (lineage-free, or an upstream pin stub even when it is not decoded) over a derived
	 * file that merely holds the same content. The replay reads the same content either way; the
	 * provenance must end at the source, else a derived re-orientation of a pinned scheme, the only
	 * explicit holder of its hash once the copy became a pin stub, points at itself (2026-12-26,
	 * ⟨4,8,7⟩ {@code derived-39ff712}).
	 */
	public Optional<Path> leafFile(String ref, Path referrer) {
		LeafResolution leaf = classifyLeaf(ref, referrer);
		return switch (leaf.cls()) {
			case PINNED -> {
				Path p = leaf.pinned().path();
				if (p != null && !lookup.isSource(p)) {
					Optional<Path> pin = pinStubHolding(leaf.shape(), ref.substring(ref.indexOf('@') + 1), referrer);
					if (pin.isPresent()) yield pin;
				}
				yield Optional.ofNullable(p);
			}
			case PINNED_STUB -> Optional.of(leaf.stubFile());
			case SHAPE_BEST, LEGACY_SHAPE_BEST -> {
				ShapeTarget t = shapeTarget(leaf.shape()[0], leaf.shape()[1], leaf.shape()[2]);
				yield t.descendIntoBest() ? t.best()
						: t.materialised().map(FieldAwareLookup.WithSource::path).or(t::best);
			}
			default -> Optional.empty();
		};
	}

	/**
	 * Classify a leaf ref WITHOUT replaying anything heavier than a hash lookup. The
	 * single source of truth for what {@link #resolveLeaf} will do with the ref.
	 */
	public LeafResolution classifyLeaf(String ref) {
		return classifyLeaf(ref, null);
	}

	/**
	 * The upstream pin stub at ⟨sh⟩ whose stamped hash is {@code hash} (exact first, then prefix), other
	 * than {@code exclude}: the source of that content, decoded or not.
	 */
	private Optional<Path> pinStubHolding(int[] sh, String hash, Path exclude) {
		Path ex = exclude == null ? null : exclude.toAbsolutePath().normalize();
		Path prefix = null;
		for (Path cand : lookup.findFiles(sh[0], sh[1], sh[2])) {
			if (ex != null && cand.toAbsolutePath().normalize().equals(ex)) continue;
			// Memoised stamps: each candidate is parsed once per run, not once per ref (2026-12-31).
			FieldAwareLookup.Stamp st = FieldAwareLookup.stampOf(cand);
			String stamped = st.hash();
			if (stamped == null || !stamped.startsWith(hash) || !st.pin()) continue;
			if (stamped.equals(hash)) return Optional.of(cand);
			if (prefix == null) prefix = cand;
		}
		return Optional.ofNullable(prefix);
	}

	/**
	 * {@link #classifyLeaf(String)} for a ref carried by {@code referrer}'s lineage: a hash ref never
	 * resolves to {@code referrer} (see {@link FieldAwareLookup#findByHash(int, int, int, String, Path)}).
	 * {@code null} = no referrer (a replay of a lineage that is in no file).
	 */
	public LeafResolution classifyLeaf(String ref, Path referrer) {
		Path ex = referrer == null ? null : referrer.toAbsolutePath().normalize();
		// Hash-ref: "{n}x{m}x{p}@{contentHash}" — the EXACT scheme by content hash
		// (precise; avoids the shape-ref picking a bud-poor sibling of the same
		// shape/rank/adds). A hash that no longer resolves is DANGLING → the replay
		// throws, never a silent shape-best substitution.
		int at = ref.indexOf('@');
		if (at > 0) {
			String shapePart = ref.substring(0, at);
			String hash = ref.substring(at + 1);
			Matcher hm = SHAPE_REF.matcher(shapePart);
			if (hm.matches()) {
				int[] sh = { Integer.parseInt(hm.group(2)), Integer.parseInt(hm.group(3)), Integer.parseInt(hm.group(4)) };
				Optional<FieldAwareLookup.WithSource> byHash = lookup.findByHash(sh[0], sh[1], sh[2], hash, ex);
				if (byHash.isPresent()) {
					return new LeafResolution(LeafClass.PINNED, sh, null, byHash.get());
				}
				// findByHash only hashes materialised candidates — a ref pinned to a
				// STUB's hash never matched it (audit 2026-06-10 blind spot). Check the
				// stubs' stamped "hash" field. An upstream pin stub first: it is the source.
				Optional<Path> pinStub = pinStubHolding(sh, hash, ex);
				if (pinStub.isPresent()) return new LeafResolution(LeafClass.PINNED_STUB, sh, pinStub.get(), null);
				for (Path cand : lookup.findFiles(sh[0], sh[1], sh[2])) {
					if (ex != null && cand.toAbsolutePath().normalize().equals(ex)) continue;
					FieldAwareLookup.Stamp st = FieldAwareLookup.stampOf(cand);
					if (st.hash() != null && st.hash().startsWith(hash) && st.lineageStub()) {
						return new LeafResolution(LeafClass.PINNED_STUB, sh, cand, null);
					}
				}
				return new LeafResolution(LeafClass.DANGLING_PIN, sh, null, null);
			}
		}

		// Named base (Strassen<…>=…, Laderman<…>=…, etc.)
		if (namedBases.containsKey(ref)) return new LeafResolution(LeafClass.NAMED, null, null, null);

		// Parametric constructor ref, e.g. "DIS09Lemma4(n=26)": rebuilt via the
		// formula-driven constructor it was materialised from, so a stub whose lineage
		// is just this ref replays faithfully.
		if (isParametricRef(ref)) return new LeafResolution(LeafClass.PARAMETRIC, null, null, null);

		// Shape ref: "AxBxC", "AxBxC-direct/-naive", or prefix "naive-/direct-AxBxC".
		Matcher m = SHAPE_REF.matcher(ref);
		if (m.matches()) {
			int[] sh = { Integer.parseInt(m.group(2)), Integer.parseInt(m.group(3)), Integer.parseInt(m.group(4)) };
			boolean naive = m.group(1) != null || m.group(5) != null; // "naive"/"direct" marker
			// A naive/trivial leaf — or any width-1 axis — is the elementary n·m·p-product
			// scheme, built directly (it has no catalog file).
			// NOTE (2026-06-15): a "-direct" leaf (best-at-shape, unpinned) is a CITED
			// BOUND, NOT a buildable explicit scheme — building an explicit scheme over it
			// is invalid (the exact scheme matters for downstream DCE/projection; "take the
			// best is bad"). The principled fix is a separate change (fail on "-direct" in
			// the build path; resolve best-bound only in a cited-bound path) — see the
			// VerifyScheme DAG design. Left as-is here pending that decision.
			if (naive || hasUnitAxis(sh)) return new LeafResolution(LeafClass.NAIVE, sh, null, null);
			return new LeafResolution(lookup.findNcFile(sh[0], sh[1], sh[2]).isPresent() ? LeafClass.SHAPE_BEST
					: LeafClass.UNRESOLVABLE, sh, null, null);
		}
		// Robust fallback: pull a shape out of a source-prefixed / canonical-key / named
		// ref (e.g. "alphatensor_Z-2x3x3_m15_a58", "perminov_Z-2x5x15_…",
		// "Strassen<2,2,2>=7", a pre-2026-10-18 canonical stem "9x11x15-r960-derived-55c1918")
		// and resolve it by shape. This loses the exact scheme (resolves the catalog-best
		// at that shape — fine for projection parents and rank-only leaves, and the reason
		// stub ranks drift). Only unresolvable if no shape is recoverable at all.
		int[] sh = extractShape(ref);
		if (sh == null) return new LeafResolution(LeafClass.UNRESOLVABLE, null, null, null);
		if (hasUnitAxis(sh)) return new LeafResolution(LeafClass.NAIVE, sh, null, null);
		return new LeafResolution(lookup.findNcFile(sh[0], sh[1], sh[2]).isPresent() ? LeafClass.LEGACY_SHAPE_BEST
				: LeafClass.UNRESOLVABLE, sh, null, null);
	}

	private static boolean hasUnitAxis(int[] sh) {
		return sh[0] == 1 || sh[1] == 1 || sh[2] == 1;
	}

	private NonCubicBilinearAlgorithm resolveLeaf(String ref) {
		LeafResolution leaf = classifyLeaf(ref);
		int[] sh = leaf.shape();
		return switch (leaf.cls()) {
			case PINNED -> leaf.pinned().alg();
			case PINNED_STUB -> cachedStub(leaf.stubFile());
			// Hash gone → THROW. A pin records exact content; substituting the shape-best
			// sibling replays DIFFERENT content under the same lineage — the phantom-replay
			// mechanism behind task #91's ⟨17,22,29⟩ 6129→6138. (Historically this fell
			// back with a WARN; see references/PURGE_REFCOUNT_POLICY.md.)
			// RepinDanglingLineageRefs is the repair pass for such pins.
			case DANGLING_PIN -> throw new IllegalStateException("LineageReplayer: pinned ref '" + ref
					+ "' no longer resolves at ⟨" + sh[0] + "," + sh[1] + "," + sh[2]
					+ "⟩ — refusing shape-best substitution (phantom replay); "
					+ "run RepinDanglingLineageRefs to repair the pin");
			case NAMED -> namedBases.get(ref);
			case PARAMETRIC -> resolveParametric(ref);
			case NAIVE -> naiveScheme(sh[0], sh[1], sh[2]);
			case SHAPE_BEST, LEGACY_SHAPE_BEST -> resolveShape(sh[0], sh[1], sh[2]);
			case UNRESOLVABLE -> throw new IllegalStateException(sh == null
					? "LineageReplayer: cannot resolve leaf ref '" + ref + "'"
					: "LineageReplayer: no catalog entry for ⟨" + sh[0] + "," + sh[1] + "," + sh[2] + "⟩ (ref '" + ref
							+ "')");
		};
	}

	/**
	 * The elementary "naive" bilinear scheme for {@code ⟨n,m,p⟩}: one product per
	 * (i,j,l) triple, rank {@code n·m·p}. Mirrors
	 * {@code RecursiveMaterialiser.trivialOneAxis} so a {@code naive-NxMxP} leaf
	 * replays identically to how it was emitted.
	 */
	private static NonCubicBilinearAlgorithm naiveScheme(int n, int mm, int p) {
		// Delegate to the single sparse factory so construct and replay agree exactly
		// and neither allocates a dense double[][] for width-1 / trivial blocks.
		return NonCubicBilinearAlgorithm.naive(n, mm, p);
	}

	/**
	 * Reconstruct a parametric constructor leaf ref by invoking the formula it
	 * was materialised from. Returns {@code null} when {@code ref} is not a
	 * recognised parametric form (the caller then tries the shape-ref path).
	 *
	 * <p>Currently handles {@code DIS09Lemma4(n=N)} → {@link
	 * PanTrilinearAggregation#build(int)}, {@code TA_lita(n=N)} → {@link
	 * eu.solven.matmul.papers.khoruzhii2026.LitaTaConstruction#build(int)}, and
	 * {@code TA_sz(n=N)} → {@link
	 * eu.solven.matmul.papers.schwartzzwecher2025.TaNew25Construction#build(int)}
	 * (all non-commutative cubic ⟨N,N,N⟩). Add further families here as their stubs
	 * appear (e.g. RosowskiTheorem2(…), commutative).</p>
	 */
	/**
	 * Is {@code ref} a parametric-constructor leaf this replayer can rebuild
	 * deterministically ({@code TA_lita(n=N)}, {@code DIS09Lemma4(n=N)})? Such refs are
	 * self-contained — no catalog resolution involved — so downstream classifiers
	 * (e.g. {@code ComputeExplicitable}) treat them as precise, like {@code @naive}.
	 * Keep in sync with {@link #resolveParametric}.
	 */
	public static boolean isParametricRef(String ref) {
		return DIS09_LEMMA4.matcher(ref).matches() || TA_LITA.matcher(ref).matches()
				|| TA_LITA_NPZ.matcher(ref).matches() || TA_SZ.matcher(ref).matches()
				|| eu.solven.matmul.io.UpstreamPin.isRef(ref);
	}

	private NonCubicBilinearAlgorithm resolveParametric(String ref) {
		Matcher d = DIS09_LEMMA4.matcher(ref);
		if (d.matches()) {
			int nn = Integer.parseInt(d.group(1));
			return cachedCube(ref, () -> eu.solven.matmul.papers.dis2009.PanTrilinearAggregation.build(nn));
		}
		Matcher lita = TA_LITA.matcher(ref);
		if (lita.matches()) {
			// Deterministic formula, rebuilt per replay before: 8% of a 49..56 Q materialize sweep (JFR, 2027-01-02).
			int nn = Integer.parseInt(lita.group(1));
			return cachedCube(ref, () -> eu.solven.matmul.papers.khoruzhii2026.LitaTaConstruction.build(nn));
		}
		Matcher litaNpz = TA_LITA_NPZ.matcher(ref);
		if (litaNpz.matches()) {
			NonCubicBilinearAlgorithm hit = CUBE_CACHE.getIfPresent(ref);
			if (hit != null) return hit;
			NonCubicBilinearAlgorithm built = eu.solven.matmul.papers.khoruzhii2026.LitaNpzCubes.build(
					Integer.parseInt(litaNpz.group(1)), litaNpz.group(2) == null ? -1 : Integer.parseInt(litaNpz.group(2)));
			CUBE_CACHE.put(ref, built);
			return built;
		}
		Matcher sz = TA_SZ.matcher(ref);
		if (sz.matches()) {
			int nn = Integer.parseInt(sz.group(1));
			return cachedCube(ref, () -> eu.solven.matmul.papers.schwartzzwecher2025.TaNew25Construction.build(nn));
		}
		// A scheme held in an external repository, pinned by commit + sha256 (too large to
		// commit here); fetched on demand from the origin or our solven-eu mirror fork.
		java.util.Optional<eu.solven.matmul.io.UpstreamPin> pin = eu.solven.matmul.io.UpstreamPin.parse(ref);
		if (pin.isPresent()) {
			try {
				// Cached by sha256: shared with the lookup's pin-stub decode.
				return pin.get().buildCached();
			} catch (java.io.IOException e) {
				throw new IllegalStateException(e.getMessage(), e);
			}
		}
		return null;
	}

	/**
	 * LITA {@code .npz} cubes by their atom (a committed archive), bounded by an eighth of the heap in estimated
	 * retained bytes (decoded {@code Upstream(…)} pins are cached likewise by {@code UpstreamPin.buildCached}). Without
	 * it every stub standing on a cube decoded it again: a whole-catalog rank check replays thousands of stubs
	 * over the same few large leaves (2026-12-31).
	 */
	/**
	 * A parametric cube (a deterministic formula of its ref) from {@link #CUBE_CACHE}, built on a miss. Algorithms
	 * are immutable, so every replay may share the instance.
	 */
	private static NonCubicBilinearAlgorithm cachedCube(String ref,
			java.util.function.Supplier<NonCubicBilinearAlgorithm> build) {
		NonCubicBilinearAlgorithm hit = CUBE_CACHE.getIfPresent(ref);
		if (hit != null) return hit;
		NonCubicBilinearAlgorithm built = build.get();
		if (built != null) CUBE_CACHE.put(ref, built);
		return built;
	}

	private static final com.google.common.cache.Cache<String, NonCubicBilinearAlgorithm> CUBE_CACHE =
			com.google.common.cache.CacheBuilder.newBuilder()
					.concurrencyLevel(1) // one segment: the whole budget for a few large entries
					.maximumWeight(Math.max(64L << 20, Runtime.getRuntime().maxMemory() / 8))
					.weigher((String k, NonCubicBilinearAlgorithm a) -> (int) Math.min(Integer.MAX_VALUE,
							eu.solven.matmul.catalog.CompactScheme.approxBytes(a)))
					.build();

	/**
	 * Resolve a shape to an algorithm: first via the disk lookup, falling
	 * back to recursive stub-replay if the catalog file is a stub. Throws
	 * if neither path yields an algorithm.
	 *
	 * <p>Cross-call cache: stub replays are cached in {@link #STUB_CACHE}
	 * by canonical file path so a parallel sweep over many shapes that
	 * all reference the same ⟨16,16,16⟩ leaf doesn't re-materialise it
	 * per call. The cache is a bounded LRU.</p>
	 */
	/**
	 * Stub-capable {@link eu.solven.matmul.catalog.SerendipitousBudProduct.InnerResolver}
	 * for replaying {@code SerendipitousProduct} nodes: an enlarged fusion target that
	 * exists only as a lineage stub (e.g. ⟨4,4,20⟩=230 ConcatCols) resolves via
	 * {@link #resolveShape} where the default findWithSource resolver would fail —
	 * without this, a serendipitous stub built through a stub inner could never replay.
	 */
	private java.util.Optional<NonCubicBilinearAlgorithm> resolveInner(int n, int mm, int p) {
		return resolveInnerWithSource(n, mm, p).map(ShapeResolution::alg);
	}

	/** {@link #resolveInner} and the file the block came from ({@code null} for a naive unit-axis block). */
	private java.util.Optional<ShapeResolution> resolveInnerWithSource(int n, int mm, int p) {
		try {
			if (n == 1 || mm == 1 || p == 1) {
				return java.util.Optional.of(new ShapeResolution(naiveScheme(n, mm, p), null));
			}
			ShapeResolution r = resolveShapeWithSource(n, mm, p);
			return r.alg().orientAs(n, mm, p).map(a -> new ShapeResolution(a, r.source()));
		} catch (RuntimeException e) {
			return java.util.Optional.empty();
		}
	}

	private NonCubicBilinearAlgorithm resolveShape(int n, int mm, int p) {
		return resolveShapeWithSource(n, mm, p).alg();
	}

	/** A moving leaf's resolution today: the scheme, oriented to the asked shape, and the file it came from. */
	public record ShapeResolution(NonCubicBilinearAlgorithm alg, Path source) {}

	/**
	 * What a {@code SHAPE_BEST} / {@code LEGACY_SHAPE_BEST} leaf at ⟨n,m,p⟩ resolves to today, and from
	 * which file — the single implementation behind {@link #resolveShape}, so a caller that freezes the
	 * leaf into a pin ({@code FreezeLineageLeaves}) pins exactly what the replay uses.
	 */
	/**
	 * Where a shape-best leaf at ⟨n,mm,p⟩ goes, decided WITHOUT replaying anything: the best
	 * materialised entry ({@code materialised}) and, when the replay must descend into a stub
	 * file instead, that stub ({@code descendInto}). The single decision behind
	 * {@link #resolveShapeWithSource} and {@link LineageGraph}, so the acyclicity check walks
	 * exactly the edges a replay follows.
	 */
	public record ShapeTarget(Optional<FieldAwareLookup.WithSource> materialised, Optional<Path> best,
			boolean descendIntoBest) {
		/** The stub file the replay descends into, if any. */
		public Optional<Path> descendInto() {
			return descendIntoBest ? best : Optional.empty();
		}
	}

	public ShapeTarget shapeTarget(int n, int mm, int p) {
		// Files with matrices ON DISK only (explicit / pin stubs): whether the replay descends into a
		// stub is a property of the catalog, not of what the lookup's replay cache holds today — the
		// lineage DAG (LineageGraph) walks exactly these edges.
		Optional<FieldAwareLookup.WithSource> hit = lookup.findExplicitWithSource(n, mm, p);
		// NON-COMMUTATIVE entries only: findFile ranks commutative schemes too, and at
		// ⟨2,2,n⟩ it handed Rosowski's commutative 3n+1 file to resolveStubFile — unreplayable
		// (non-bilinear), so the fallback below rescued it with a warning; a commutative
		// bilinear file below the NC best would have been replayed into an NC lineage.
		Optional<Path> bestPath = lookup.findNcFile(n, mm, p);
		// findWithSource returns the best MATERIALISED (non-stub) entry; findNcFile
		// returns the best file of ANY kind (rank-ascending, stubs included). When
		// the global best is a stub whose rank beats every materialised sibling —
		// e.g. a dis09 DIS09Lemma4(n) cube, now stored lineage-only — replaying it is
		// correct; returning the worse full file is the bug #68 used to hit. A path
		// inequality means findFile's best is one findWithSource skipped, i.e. a stub.
		boolean betterStubExists = bestPath.isPresent()
				&& (hit.isEmpty() || !bestPath.get().equals(hit.get().path()));
		return new ShapeTarget(hit, bestPath, betterStubExists);
	}

	public ShapeResolution resolveShapeWithSource(int n, int mm, int p) {
		ShapeTarget target = shapeTarget(n, mm, p);
		Optional<FieldAwareLookup.WithSource> hit = target.materialised();
		Optional<Path> bestPath = target.best();
		boolean betterStubExists = target.descendIntoBest();
		if (betterStubExists) {
			try {
				return new ShapeResolution(resolveStubFile(bestPath.get(), n, mm, p), bestPath.get());
			} catch (RuntimeException e) {
				// Visible on purpose (WARN, not DEBUG): this fallback silently replays a WORSE
				// scheme than the catalog-best — a replay cycle through same-content twins
				// did exactly that on 2026-10-18 (⟨28,28,28⟩ 9846 → 10550) and only the rank
				// check noticed.
				log.warn("resolveShape ⟨{},{},{}⟩: best stub {} not replayable ({}); "
						+ "falling back to best materialised", n, mm, p,
						bestPath.get().getFileName(), e.toString());
				// fall through to the materialised hit below
			}
		}
		if (hit.isPresent()) return new ShapeResolution(hit.get().alg(), hit.get().path());
		// No materialised entry at all — the only candidate(s) are stub(s). Replay
		// the best (parseCached returns null on stubs, so findWithSource was empty).
		if (bestPath.isEmpty()) {
			throw new IllegalStateException("LineageReplayer: no catalog entry for ⟨"
					+ n + "," + mm + "," + p + "⟩");
		}
		return new ShapeResolution(resolveStubFile(bestPath.get(), n, mm, p), bestPath.get());
	}

	/**
	 * Replay (or STUB_CACHE-hit) a lineage-only file and orient it to the requested
	 * ⟨n,mm,p⟩ (the stub's natural shape is some canonical ordering of the axes).
	 */
	private NonCubicBilinearAlgorithm resolveStubFile(Path path, int n, int mm, int p) {
		NonCubicBilinearAlgorithm alg = cachedStub(path);
		if (alg.n == n && alg.m == mm && alg.p == p) return alg;
		return alg.orientAs(n, mm, p).orElseThrow(() -> new IllegalStateException(
				"LineageReplayer: cannot orient ⟨" + alg.n + "," + alg.m + "," + alg.p
				+ "⟩ as ⟨" + n + "," + mm + "," + p + "⟩"));
	}

	/**
	 * {@link #replayStub} through the cross-call {@link #STUB_CACHE} (by path) — for a shape-best leaf and for a
	 * pinned stub alike: the pins written by {@code FreezeLineageLeaves} name stubs above the lookup's replay-cache
	 * cap, and replaying one per reference (a recombination has one leaf per sub-block) re-built it every time.
	 */
	private NonCubicBilinearAlgorithm cachedStub(Path path) {
		// Legacy-recording replays (RecombinationN leaves ignored) cache apart: the two modes can replay
		// the same stub to different matrices until its leaves are frozen.
		com.google.common.cache.Cache<Path, NonCubicBilinearAlgorithm> cache =
				RECOMB_RECORDER.get() == null ? STUB_CACHE : LEGACY_STUB_CACHE;
		NonCubicBilinearAlgorithm cached = cache.getIfPresent(path);
		if (cached != null) return cached;
		NonCubicBilinearAlgorithm alg = replayStub(path);
		cache.put(path, alg);
		return alg;
	}

	/**
	 * A stub's matrices for a replay that descends into it: the lookup's replay cache first (a
	 * derived stub under {@link FieldAwareLookup#stubReplayCap()}, verified against its stamped hash,
	 * memory then disk), else a replay of its lineage as before.
	 */
	private NonCubicBilinearAlgorithm replayStub(Path path) {
		Optional<NonCubicBilinearAlgorithm> cached = lookup.readScheme(path);
		return cached.isPresent() ? cached.get() : replayFromFile(path.toFile());
	}

	/**
	 * Read a stub file and replay its lineage. Useful for the recursive
	 * descent through nested stubs (a stub may reference another stub's
	 * shape via a Leaf node).
	 */
	public NonCubicBilinearAlgorithm replayFromFile(File f) {
		// A prime-field replayer descending into a char-0 stub that carries F_p replays it over Q, the
		// field its leaves were resolved in (FieldAwareLookup.replayFieldFor). Before the cycle guard:
		// the sibling replayer registers this file itself.
		LineageReplayer sibling = siblingFor(f);
		if (sibling != this) return sibling.replayFromFile(f);
		// Cycle guard: re-entering a file already on this thread's replay descent
		// means the lineage references itself transitively — it would recurse forever
		// (resolveLeaf → resolveShape → replayFromFile → …) and throw an UNCATCHABLE
		// StackOverflowError that escapes every catch(Exception). Detect it here and
		// throw a catchable IllegalStateException naming the cycle path, so callers
		// (e.g. the projection per-parent catch) skip the corrupt stub and carry on.
		// Path-scoped (added on enter, removed in finally) so legitimate reuse of a
		// shared leaf across sibling branches is NOT flagged as a cycle.
		String key = f.getAbsolutePath();
		java.util.LinkedHashSet<String> active = ACTIVE_REPLAYS.get();
		if (!active.add(key)) {
			throw new IllegalStateException("LineageReplayer: lineage cycle detected: "
					+ active.stream().map(s -> new File(s).getName())
							.collect(java.util.stream.Collectors.joining(" → "))
					+ " → " + f.getName() + " (a derived stub transitively references itself)");
		}
		try {
			JsonNode root = SchemeIO.parseJson(f);
			if (!SchemeIO.isStub(root)) {
				// Not a stub: read directly as bilinear.
				return SchemeIO.readBilinear(f);
			}
			Lineage.Node ln = SchemeIO.readLineage(root)
					.orElseThrow(() -> new IllegalStateException(
							"stub " + f.getName() + " missing lineage"));
			NonCubicBilinearAlgorithm alg = replay(ln);
			// Safety net for robust (permuted-frame) replay: orient to the file's
			// DECLARED shape. A correct-frame replay already matches and this is a
			// no-op; a robust-frame replay lands on a permutation of the declared
			// shape, which orientAs corrects. If the result is NOT even a permutation
			// of the declared shape, the lineage was genuinely unrecoverable — throw
			// rather than hand back a scheme for the wrong shape.
			int[] want = declaredShape(root);
			if (want != null && (alg.n != want[0] || alg.m != want[1] || alg.p != want[2])) {
				alg = alg.orientAs(want[0], want[1], want[2]).orElseThrow(() ->
						new IllegalStateException("LineageReplayer: " + f.getName() + " replayed to ⟨"
								+ rshape(ln) + "⟩ incompatible with declared ⟨"
								+ want[0] + "," + want[1] + "," + want[2] + "⟩"));
			}
			return alg;
		} catch (IOException e) {
			throw new RuntimeException("LineageReplayer: failed to read " + f, e);
		} finally {
			active.remove(key);
		}
	}

	/** The {@code "n":[n,m,p]} shape declared in the file header, or null. */
	private static int[] declaredShape(JsonNode root) {
		JsonNode n = root.get("n");
		if (n != null && n.isArray() && n.size() == 3) {
			return new int[] { n.get(0).asInt(), n.get(1).asInt(), n.get(2).asInt() };
		}
		return null;
	}

	/** Shape of an already-built node, for error messages (cheap: re-reads memo-free). */
	private String rshape(Lineage.Node ln) {
		try { NonCubicBilinearAlgorithm a = replay(ln); return a.n + "," + a.m + "," + a.p; }
		catch (RuntimeException e) { return "?"; }
	}

	/**
	 * Replay a {@link Lineage.RecombinationN}: the base tiled over the allocation grid, each sub-block
	 * (one per base product, shape fixed by base + allocations) filled by a scheme.
	 *
	 * <p><b>Which scheme fills a sub-block — the rule.</b> The node's {@code leaves} are honoured when they
	 * <em>describe the blocks</em>: every leaf replays, and every non-empty sub-block shape is covered by a
	 * leaf of the same exact shape or, failing that, of the same sorted shape (re-oriented with
	 * {@code orientAs}, first such leaf in document order — the producer records one leaf per sorted shape,
	 * {@code RecursiveMaterialiser.RecursiveLookup}). Then the replay is a function of the lineage alone:
	 * a better scheme landing at a sub-block shape does not change it. Otherwise (no leaves, a sub-block
	 * shape no leaf covers, a leaf that no longer replays) the node is <em>legacy</em> and every sub-block
	 * resolves to the catalog-best of the day ({@link #resolveShape}) — the behaviour before leaves were
	 * honoured, and the drift {@code FreezeLineageLeaves} freezes by rewriting the leaves to exact pins of
	 * what this resolution uses. A leaf holding a dangling pin throws (never a silent shape-best
	 * substitution, as for any pin).</p>
	 *
	 * <p>Inside {@link #replayRecordingLegacy} every node replays the legacy way and records what each
	 * sub-block resolved to — the state the catalog was stamped under, which the freeze pins.</p>
	 */
	private NonCubicBilinearAlgorithm applyRecomb(Lineage.RecombinationN r,
			IdentityHashMap<Lineage.Node, NonCubicBilinearAlgorithm> memo) {
		NonCubicBilinearAlgorithm base = replayInternal(r.base(), memo);
		// The allocation arrays carry the base's axis ORIENTATION (allocA over the base's
		// n-axis, etc.). If the base node replayed to a different axis order than the
		// alloc was recorded for (a task #91-style orientation drift in an older stub —
		// e.g. a ⟨2,2,3⟩ base whose ref now resolves oriented as ⟨2,3,2⟩), re-orient the
		// base to the alloc dims when they are a permutation of the base's. Without this,
		// constructWithAllocation throws "allocation length must equal base dim" and the
		// (otherwise valid) parent/projection is wrongly discarded.
		int la = r.allocA().length, lb = r.allocB().length, lc = r.allocC().length;
		if (base.n != la || base.m != lb || base.p != lc) {
			Optional<NonCubicBilinearAlgorithm> oriented = base.orientAs(la, lb, lc);
			if (oriented.isPresent()) {
				base = oriented.get();
			}
		}
		IdentityHashMap<Lineage.RecombinationN, RecombUse> recorder = RECOMB_RECORDER.get();
		if (recorder == null) {
			Optional<Recombination.AlgorithmLookup> fromLeaves = leafLookup(r, base, memo);
			if (fromLeaves.isPresent()) {
				return Recombination.constructWithAllocation(base, fromLeaves.get(), r.allocA(), r.allocB(),
						r.allocC());
			}
			Recombination.AlgorithmLookup recombLookup = (n, mm, p) -> {
				try { return Optional.of(resolveShape(n, mm, p)); }
				catch (Exception e) { return Optional.empty(); }
			};
			return Recombination.constructWithAllocation(base, recombLookup,
					r.allocA(), r.allocB(), r.allocC());
		}
		Map<String, ShapeResolution> used = new java.util.LinkedHashMap<>();
		Recombination.AlgorithmLookup recording = (n, mm, p) -> {
			try {
				ShapeResolution s = resolveShapeWithSource(n, mm, p);
				used.putIfAbsent(n + "x" + mm + "x" + p, s);
				return Optional.of(s.alg());
			} catch (Exception e) {
				if (n == 1 || mm == 1 || p == 1) {
					// What constructWithAllocation builds for an unresolved width-1 block; recorded with no
					// source, so leavesOf names it as a naive leaf.
					ShapeResolution s = new ShapeResolution(naiveScheme(n, mm, p), null);
					used.putIfAbsent(n + "x" + mm + "x" + p, s);
					return Optional.of(s.alg());
				}
				return Optional.empty();
			}
		};
		NonCubicBilinearAlgorithm out = Recombination.constructWithAllocation(base, recording, r.allocA(),
				r.allocB(), r.allocC());
		recorder.put(r, new RecombUse(used, out));
		return out;
	}

	/**
	 * The sub-block resolver of a node whose leaves describe its blocks (see {@link #applyRecomb}), or empty
	 * for a legacy node.
	 */
	private Optional<Recombination.AlgorithmLookup> leafLookup(Lineage.RecombinationN r, NonCubicBilinearAlgorithm base,
			IdentityHashMap<Lineage.Node, NonCubicBilinearAlgorithm> memo) {
		if (r.leaves() == null || r.leaves().isEmpty()) return Optional.empty();
		List<NonCubicBilinearAlgorithm> algs = new java.util.ArrayList<>();
		for (Lineage.Node lf : r.leaves()) {
			if (hasDanglingPin(lf)) {
				replayInternal(lf, memo); // throws the dangling-pin error
			}
			try {
				algs.add(replayInternal(lf, memo));
			} catch (RuntimeException | StackOverflowError e) {
				log.debug("RecombinationN leaf {} does not replay ({}): legacy shape resolution", lf, e.toString());
				return Optional.empty();
			}
		}
		Map<String, NonCubicBilinearAlgorithm> exact = new java.util.HashMap<>();
		Map<String, NonCubicBilinearAlgorithm> sorted = new java.util.HashMap<>();
		for (NonCubicBilinearAlgorithm a : algs) {
			exact.putIfAbsent(a.n + "x" + a.m + "x" + a.p, a);
			sorted.putIfAbsent(sortedKey(a.n, a.m, a.p), a);
		}
		Map<String, NonCubicBilinearAlgorithm> resolved = new java.util.HashMap<>();
		int[][] sizes = Recombination.recombineWithAllocation(base, (a, b, c) -> 0, r.allocA(), r.allocB(),
				r.allocC()).smallMatrixSizes;
		for (int[] sz : sizes) {
			if (sz[0] == 0 || sz[1] == 0 || sz[2] == 0) continue;
			String key = sz[0] + "x" + sz[1] + "x" + sz[2];
			if (resolved.containsKey(key)) continue;
			NonCubicBilinearAlgorithm a = exact.get(key);
			if (a == null) {
				NonCubicBilinearAlgorithm s = sorted.get(sortedKey(sz[0], sz[1], sz[2]));
				a = s == null ? null : s.orientAs(sz[0], sz[1], sz[2]).orElse(null);
			}
			if (a == null) {
				log.debug("RecombinationN leaves do not cover sub-block ⟨{}⟩: legacy shape resolution", key);
				return Optional.empty();
			}
			resolved.put(key, a);
		}
		return Optional.of((n, mm, p) -> Optional.ofNullable(resolved.get(n + "x" + mm + "x" + p)));
	}

	private static String sortedKey(int n, int mm, int p) {
		int[] s = { n, mm, p };
		java.util.Arrays.sort(s);
		return s[0] + "x" + s[1] + "x" + s[2];
	}

	/** Does any Atom under {@code node} hold a pin that no longer resolves? */
	private boolean hasDanglingPin(Lineage.Node node) {
		if (node instanceof Lineage.Atom at) return classifyLeaf(at.ref()).cls() == LeafClass.DANGLING_PIN;
		for (Lineage.Node c : Lineage.childrenOf(node)) {
			if (hasDanglingPin(c)) return true;
		}
		return false;
	}

	private NonCubicBilinearAlgorithm applyTranspose(Lineage.Transpose t,
			IdentityHashMap<Lineage.Node, NonCubicBilinearAlgorithm> memo) {
		NonCubicBilinearAlgorithm child = replayInternal(t.child(), memo);
		// Perm is "SRC->XYZ" where SRC is NMP (current) or ABC (legacy); each output
		// letter names a source axis (A/N = child.n, B/M = child.m, C/P = child.p).
		String perm = t.perm();
		int arrow = perm.indexOf("->");
		if (arrow < 0 || perm.length() - arrow - 2 < 3) {
			return child;  // unparseable legacy perm — let the final orient-to-shape compensate
		}
		// Bit-exact axis-relabel: compose transpose()/cyclicShift() for the EXACT
		// permutation rather than orientAs-by-shape, which is AMBIGUOUS when the base
		// has two equal-sized axes (⟨3,4,4⟩→⟨4,4,3⟩ has two valid orientations giving
		// different U/V/W). The shape-based orientAs picked the wrong one → the recorded
		// recombination base differed from the scored base → predict/build divergence
		// (project_recomb_base_orientation_not_pinned).
		NonCubicBilinearAlgorithm exact = eu.solven.matmul.SymmetryTransforms.permuteAxes(child, perm);
		if (exact != null) {
			return exact;
		}
		// Legacy emitters sometimes wrote a non-bijective perm (e.g. "ABC->ACA")
		// when the source had repeated dims; permuteAxes returns null there. Fall back
		// to the shape-based orient (its previous behaviour) — robust concat + the final
		// orient-to-declared-shape in replayFromFile recover the correct framing.
		Map<Character, Integer> src = Map.of(
				'N', child.n, 'M', child.m, 'P', child.p,
				'A', child.n, 'B', child.m, 'C', child.p);
		String tgt = perm.substring(arrow + 2);
		Integer newN = src.get(tgt.charAt(0)), newM = src.get(tgt.charAt(1)), newP = src.get(tgt.charAt(2));
		if (newN == null || newM == null || newP == null) {
			return child;  // unknown axis letters — compensate downstream
		}
		return child.orientAs(newN, newM, newP).orElse(child);
	}

	/**
	 * Replay an {@link Lineage.AxisFlip} node: reconstruct the variant
	 * from the child by applying the specified axis-reverse mask. The
	 * variant is one of the 8 elements of
	 * {@link eu.solven.matmul.SymmetryTransforms#axisFlipOrbit};
	 * indexing matches that method's mask iteration ({@code bit 0 =
	 * swapA, bit 1 = swapB, bit 2 = swapC}).
	 */
	private NonCubicBilinearAlgorithm applyAxisFlip(Lineage.AxisFlip af,
			IdentityHashMap<Lineage.Node, NonCubicBilinearAlgorithm> memo) {
		NonCubicBilinearAlgorithm child = replayInternal(af.child(), memo);
		List<NonCubicBilinearAlgorithm> orbit =
				eu.solven.matmul.SymmetryTransforms.axisFlipOrbit(child);
		int idx = af.mask();
		if (idx < 0 || idx >= orbit.size()) {
			throw new IllegalStateException("LineageReplayer: axis-flip mask "
					+ idx + " out of orbit range [0," + orbit.size() + ")");
		}
		return orbit.get(idx);
	}

	/**
	 * Replay an {@link Lineage.AxisPermute} node: apply per-axis
	 * permutations to the child's factor matrices via the same logic
	 * used internally by
	 * {@link eu.solven.matmul.SymmetryTransforms#permutationOrbit}.
	 */
	private NonCubicBilinearAlgorithm applyAxisPermute(Lineage.AxisPermute ap,
			IdentityHashMap<Lineage.Node, NonCubicBilinearAlgorithm> memo) {
		NonCubicBilinearAlgorithm child = replayInternal(ap.child(), memo);
		// Exact sparse relabelling (new index = perm[old] on each axis). Was a dense double
		// round-trip, which rationalised every coefficient back from a double.
		return eu.solven.matmul.recombination.RecombinationDce.permute(child, ap.permA(), ap.permB(), ap.permC());
	}
}
