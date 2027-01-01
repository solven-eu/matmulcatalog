package eu.solven.matmul.docs.migrate;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.IdentityHashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Optional;
import java.util.concurrent.ConcurrentHashMap;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.stream.Collectors;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.MatrixJsonFormatter;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.search.ExactLeafRef;
import eu.solven.matmul.search.LineageReplayer;
import tools.jackson.databind.JsonNode;
import tools.jackson.databind.json.JsonMapper;
import tools.jackson.databind.node.ArrayNode;
import tools.jackson.databind.node.ObjectNode;

/**
 * Freeze the <em>moving</em> parts of every lineage (stubs and explicit files) into exact pins, without
 * changing what any file replays to.
 *
 * <p>A bare shape leaf ({@code 21x22x23}) or a legacy filename stem resolves to the catalog-best at
 * that shape TODAY ({@link LineageReplayer.LeafClass#SHAPE_BEST} / {@code LEGACY_SHAPE_BEST}). When
 * the best moves, the stub replays different matrices: its recorded rank goes stale in either
 * direction, its fields can stop holding, and every stub pinned on it inherits the drift because a
 * pin on a stub pins a lineage, not matrices. (⟨16,25,27⟩ 6048 → 6062 on 2026-12-20: its pinned
 * parent ⟨16,26,27⟩ was itself a stub over moving leaves.) Freezing each such leaf into the native
 * {@code shape@hash} of the file it resolves to now, plus the exact-perm transpose
 * ({@link ExactLeafRef}), stops that.</p>
 *
 * <p>The second moving part: a {@code SerendipitousProduct} node resolves its inner blocks (the second
 * factor and every enlarged fusion target) to the catalog-best of the day, and they are named nowhere in
 * the lineage. The freeze records the blocks the replay used as {@code innerPins} (oriented shape →
 * exact pin), which the replayer then uses instead of the catalog-best.</p>
 *
 * <p>The third: a {@code Recombination} node replays its recorded {@code leaves} only when they describe its
 * sub-blocks ({@code LineageReplayer.applyRecomb}); before that rule every recombination resolved its blocks to
 * the catalog-best of the day and its leaves were never built (515 stubs held an unpinned
 * {@code SerendipitousProduct} there). Every file is replayed the LEGACY way
 * ({@link LineageReplayer#replayRecordingLegacy}, the semantics it was stamped under); a recombination whose
 * leaves are not all exact refs, or whose leaf-honouring replay differs from that legacy build, gets its leaves
 * rewritten to the exact pins of the blocks the legacy build used ({@link LineageReplayer#leavesOf}). The
 * same hash guard accepts the rewrite. A file pinned on another file that is not frozen yet can fail the guard
 * on one pass and pass on the next: re-run until the {@code FROZEN} count is zero.</p>
 *
 * <p>Explicit files (matrices AND a lineage) are frozen too: their lineage is provenance, and a moving
 * leaf there can resolve, today, to a stub derived from the file itself (⟨3,3,7⟩ derived-00460b6:
 * ConcatCols over the stem {@code 3x3x6-r40-smirnov13-d246191}, whose catalog-best is the stub
 * {@code Project(3x3x7@00460b6)}). The matrices are never touched; the frozen lineage is accepted only
 * if it replays to the file's OWN matrices (content hash) and its provenance does not lead back to the
 * file ({@link Outcome#LOOP}). A pin is the native {@code shape@hash}, which the replayer resolves to a
 * materialised file before a stub with the same hash, so the loop above pins the explicit Smirnov
 * import, not the derived twin.</p>
 *
 * <p>Safety: per file, the whole lineage is replayed before and after; a stub is written only if the
 * two content hashes are equal, an explicit file only if the frozen replay equals its matrices. Run right after
 * {@code RestampStubRanks --direction=all --execute}, so every recorded rank equals its replay and
 * the freeze locks in verified state; a stub that replays ABOVE its recorded {@code m} is skipped and
 * reported ({@link Outcome#RANK_DRIFT}), one that replays below it is frozen as it replays today
 * ({@link Outcome#FROZEN_LOOSE}), and one that replays at its recorded {@code m} but to other matrices than its
 * stamped {@code hash} is skipped and reported ({@link Outcome#HASH_DRIFT}): the before/after guard alone froze
 * 1,112 such stubs at the wrong content (found 2026-12-26).</p>
 *
 * <pre>mvn -q -ntp exec:java -Dexec.mainClass=eu.solven.matmul.docs.migrate.FreezeLineageLeaves
 *     [-Dexec.args="--execute --limit=N --sample=N --shape=NxMxP --files=list.txt"]</pre>
 */
public final class FreezeLineageLeaves {
	private static final org.slf4j.Logger LOG = org.slf4j.LoggerFactory.getLogger(FreezeLineageLeaves.class);
	private static final JsonMapper MAPPER = JsonMapper.builder().build();

	private FreezeLineageLeaves() {}

	/** Recombination nodes seen, by (leaves exact-pinned?, leaf-honouring replay = legacy build?). */
	static final Map<String, AtomicInteger> RECOMB_STATS = new ConcurrentHashMap<>();

	/** Outcome per file. */
	public enum Outcome {
		NO_LINEAGE, ALREADY_FROZEN, FROZEN,
		/**
		 * Stub frozen while its replay is BELOW its recorded {@code m} (honest but loose: the catalog moved under
		 * its moving parts since it was stamped). What it replays today is locked in; {@code m} stays an upper
		 * bound until {@code RestampStubRanks --direction=all} tightens it. Not freezing it is worse: its
		 * recombinations would then honour stale leaves, which can replay ABOVE {@code m} (a false claim — 19
		 * stubs on 2026-12-25).
		 */
		FROZEN_LOOSE,
		/** Stub whose replay is ABOVE its recorded {@code m} (a false claim): never locked in. */
		RANK_DRIFT,
		/**
		 * Stub whose replay is at its recorded {@code m} but is not the content its {@code hash} names: never locked
		 * in (the freeze would make the wrong matrices permanent under the old stamp).
		 */
		HASH_DRIFT, CONTENT_CHANGED, UNRESOLVED_LEAF, FAILED,
		/** Explicit file: the frozen lineage does not replay to the file's own matrices (left as is). */
		NOT_REPRODUCIBLE,
		/** The frozen lineage leads back to the file itself: circular provenance (left as is). */
		LOOP
	}

	public static void main(String[] args) throws Exception {
		boolean execute = List.of(args).contains("--execute");
		int limit = Integer.MAX_VALUE;
		String shape = null;
		int sample = 0;
		Path root = Path.of("src/main/resources/catalog/schemes");
		Path report = null, changedList = null, fileList = null;
		for (String a : args) {
			if (a.startsWith("--report=")) report = Path.of(a.substring(9));
			if (a.startsWith("--changed-list=")) changedList = Path.of(a.substring(15));
			if (a.startsWith("--limit=")) limit = Integer.parseInt(a.substring(8));
			if (a.startsWith("--shape=")) shape = a.substring(8);
			if (a.startsWith("--schemes-root=")) root = Path.of(a.substring(15));
			if (a.startsWith("--sample=")) sample = Integer.parseInt(a.substring(9));
			// --files=<list>: only these files (one path per line), e.g. a re-pass over the previous pass's misses.
			if (a.startsWith("--files=")) fileList = Path.of(a.substring(8));
		}
		FieldAwareLookup lookup = new FieldAwareLookup("Q");
		LineageReplayer replayer = LineageReplayer.withDefaultPool(lookup);
		List<Path> files;
		if (fileList != null) {
			files = Files.readAllLines(fileList).stream().map(String::strip).filter(l -> !l.isEmpty()).map(Path::of)
					.sorted().collect(Collectors.toList());
		} else try (var s = Files.walk(root)) {
			String sh = shape;
			files = s.filter(p -> p.toString().endsWith(".json"))
					.filter(p -> sh == null || p.getFileName().toString().startsWith(sh + "-"))
					.sorted().collect(Collectors.toList());
		}
		// --sample=N: a seeded random N stubs-or-not (sorted order starts with small explicit files).
		if (sample > 0) java.util.Collections.shuffle(files, new java.util.Random(42));
		files = files.subList(0, Math.min(files.size(), Math.min(limit, sample > 0 ? sample : Integer.MAX_VALUE)));
		LOG.info("FreezeLineageLeaves: {} files under {} ({})", files.size(), root, execute ? "EXECUTE" : "dry run");
		Path reportF = report, changedF = changedList;
		Map<String, AtomicInteger> counts = new ConcurrentHashMap<>();
		List<String> changed = java.util.Collections.synchronizedList(new ArrayList<>());
		AtomicInteger spFrozen = new AtomicInteger(), recombFrozen = new AtomicInteger(), frozenFiles = new AtomicInteger(), loopsBroken = new AtomicInteger();
		List<String> problems = java.util.Collections.synchronizedList(new ArrayList<>());
		AtomicInteger done = new AtomicInteger(), leavesFrozen = new AtomicInteger();
		long t0 = System.nanoTime();
		int total = files.size();
		files.parallelStream().forEach(f -> {
			String o;
			try {
				Result r = freezeUnderOwnLookup(f, lookup, replayer, execute);
				o = (r.explicit() ? "explicit:" : "stub:") + r.outcome();
				leavesFrozen.addAndGet(r.leaves());
				spFrozen.addAndGet(r.serendipitous());
				recombFrozen.addAndGet(r.recombinations());
				loopsBroken.addAndGet(r.loopsBroken());
				if (r.loopsBroken() > 0) problems.add("LOOP-BROKEN " + f + ": " + r.loopsBroken() + " leaf(s) re-pointed at a source twin");
				if (r.outcome() == Outcome.FROZEN || r.outcome() == Outcome.FROZEN_LOOSE) {
					frozenFiles.incrementAndGet();
					changed.add(f.toString());
				}
				if (r.detail() != null) problems.add(o + " " + f + ": " + r.detail());
			} catch (Exception | StackOverflowError e) {
				o = "FAILED";
				problems.add("FAILED " + f + ": " + e);
			}
			counts.computeIfAbsent(o, k -> new AtomicInteger()).incrementAndGet();
			int d = done.incrementAndGet();
			if (d % 500 == 0) {
				long ms = (System.nanoTime() - t0) / 1_000_000;
				LOG.info("[progress] {}/{} files, {} frozen ({} leaves, {} serendipitous, {} recombination nodes), {} ms,"
						+ " ~{} s remaining", d, total, frozenFiles, leavesFrozen, spFrozen, recombFrozen, ms,
						(long) ((double) ms / d * (total - d) / 1000));
			}
		});
		LOG.info("=== FreezeLineageLeaves done ({}): {} | {} leaves + {} serendipitous + {} recombination nodes frozen,"
				+ " {} looping leaves re-pointed ===", execute ? "written" : "dry run", new java.util.TreeMap<>(counts),
				leavesFrozen, spFrozen, recombFrozen, loopsBroken);
		LOG.info("recombination nodes replayed (leaves pinned|moving + leaf replay reproduces|differs from the legacy"
				+ " build): {}", new java.util.TreeMap<>(RECOMB_STATS));
		problems.stream().sorted().limit(200).forEach(p -> LOG.warn("  {}", p));
		if (problems.size() > 200) LOG.warn("  … and {} more", problems.size() - 200);
		if (reportF != null) {
			Files.write(reportF, problems.stream().sorted().toList());
			LOG.info("problems → {}", reportF);
		}
		if (changedF != null) {
			Files.write(changedF, changed.stream().sorted().toList());
			LOG.info("{} {} files → {}", changed.size(), execute ? "rewritten" : "freezable", changedF);
		}
	}

	/** One file's outcome and how many leaf refs it froze. */
	public record Result(Outcome outcome, int leaves, int serendipitous, int recombinations, int loopsBroken,
			boolean explicit, String detail) {
		Result(Outcome outcome, int leaves, String detail) {
			this(outcome, leaves, 0, 0, 0, false, detail);
		}

		Result asExplicit(boolean e) {
			return new Result(outcome, leaves, serendipitous, recombinations, loopsBroken, e, detail);
		}
	}

	/**
	 * Freeze one file's moving leaves and unpinned serendipitous inner blocks (writes only when
	 * {@code execute} and the guard holds). Stub: the frozen lineage must replay bit-identically to the
	 * current one. Explicit file (matrices + lineage): the frozen lineage must replay to the file's OWN
	 * matrices (content hash) and must not lead back to the file; the matrices are never touched.
	 */
	/**
	 * {@link #freeze} under the lookup of the file's own {@code fields[]} ({@code VerifySchemes.lookupFor}): an
	 * F2-only stub's leaves are F2 files the Q lookup does not index, so replayed over Q it gave other content
	 * than its stamp (HASH_DRIFT) and was never frozen (2026-12-31). {@code dflt} / {@code dfltReplayer} (Q) serve
	 * every other file.
	 */
	public static Result freezeUnderOwnLookup(Path f, FieldAwareLookup dflt, LineageReplayer dfltReplayer,
			boolean execute) throws Exception {
		FieldAwareLookup own = eu.solven.matmul.docs.VerifySchemes.lookupFor(SchemeIO.parseJson(f.toFile()), dflt);
		return own == dflt ? freeze(f, dflt, dfltReplayer, execute)
				: freeze(f, own, eu.solven.matmul.docs.VerifySchemes.replayerFor(own), execute);
	}

	public static Result freeze(Path f, FieldAwareLookup lookup, LineageReplayer replayer, boolean execute)
			throws Exception {
		String existing = Files.readString(f);
		ObjectNode root = (ObjectNode) MAPPER.readTree(existing);
		JsonNode lineageJson = root.get("lineage");
		boolean explicit = !SchemeIO.isStub(root);
		if (lineageJson == null || lineageJson.isNull()) return new Result(Outcome.NO_LINEAGE, 0, null).asExplicit(explicit);
		return freeze(f, root, lineageJson, explicit, lookup, replayer, execute).asExplicit(explicit);
	}

	private static Result freeze(Path f, ObjectNode root, JsonNode lineageJson, boolean explicit,
			FieldAwareLookup lookup, LineageReplayer replayer, boolean execute) throws Exception {
		SchemeIO.IndexedLineage parsed = SchemeIO.parseLineageIndexed(lineageJson);

		// The moving refs of this lineage, each mapped to the exact pin of what it resolves to now.
		Map<String, JsonNode> frozen = new LinkedHashMap<>();
		List<String> refs = new ArrayList<>();
		collectAtomRefs(lineageJson, refs);
		for (String ref : refs) {
			if (frozen.containsKey(ref)) continue;
			LineageReplayer.LeafResolution leaf = replayer.classifyLeaf(ref);
			if (leaf.cls() != LineageReplayer.LeafClass.SHAPE_BEST && leaf.cls() != LineageReplayer.LeafClass.LEGACY_SHAPE_BEST) {
				continue;
			}
			int[] sh = leaf.shape();
			LineageReplayer.ShapeResolution now;
			Lineage.Node exact;
			try {
				now = replayer.resolveShapeWithSource(sh[0], sh[1], sh[2]);
				exact = ExactLeafRef.of(now.source(), now.alg(), replayer);
			} catch (RuntimeException e) {
				return new Result(Outcome.UNRESOLVED_LEAF, 0, ref + " → " + e.getMessage());
			}
			frozen.put(ref, MAPPER.readTree(Lineage.toJson(exact)));
		}
		// The serendipitous products whose inner blocks still follow the catalog-best.
		List<JsonNode> movingSp = new ArrayList<>();
		collectUnpinnedSerendipitous(lineageJson, movingSp);
		// The recombinations: their replay honours their leaves only when the leaves describe the blocks
		// (LineageReplayer.applyRecomb); each is checked below against the legacy resolution.
		List<JsonNode> recombs = new ArrayList<>();
		collectRecombinations(lineageJson, recombs);
		// Nothing moving: done, unless its (pinned) provenance loops back to the file — then repair below.
		if (frozen.isEmpty() && movingSp.isEmpty() && recombs.isEmpty() && loopBackTo(f, lineageJson, replayer).isEmpty()) {
			return new Result(Outcome.ALREADY_FROZEN, 0, null);
		}

		IdentityHashMap<Lineage.SerendipitousProduct, Map<String, LineageReplayer.ShapeResolution>> rec =
				new IdentityHashMap<>();
		IdentityHashMap<Lineage.RecombinationN, LineageReplayer.RecombUse> recombRec = new IdentityHashMap<>();
		NonCubicBilinearAlgorithm before;
		boolean keepRecordedLeaves = false;
		try {
			// The LEGACY replay (recombination leaves ignored): the semantics every file was stamped under.
			before = replayer.replayRecordingLegacy(parsed.root(), rec, recombRec);
		} catch (RuntimeException e) {
			// A lineage that only replays through its recorded recombination leaves: a MergeShared layer above a
			// recombination names products of the leaf-built blocks, so the legacy (best-of-the-day) blocks
			// throw ("drops product k, which is not zero"). Honour the recorded leaves when they rebuild what
			// the file records (⟨7,11,29⟩:1431, ⟨5,11,31⟩:1136 of the 2026-12-31 closure).
			NonCubicBilinearAlgorithm leafNow = recombs.isEmpty() ? null : replayRecordedLeaves(parsed.root(), replayer,
					rec, explicit ? SchemeIO.contentHash(SchemeIO.read(root)) : SchemeIO.readHash(root));
			if (leafNow == null) {
				// The current lineage does not replay: nothing verified to lock in.
				return new Result(explicit ? Outcome.NOT_REPRODUCIBLE : Outcome.FAILED, 0,
						"current lineage does not replay: " + e);
			}
			before = leafNow;
			keepRecordedLeaves = true;
		}
		String target;
		String loose = null, stampNote = null;
		if (explicit) {
			target = SchemeIO.contentHash(SchemeIO.read(root));
		} else {
			// The stamped hash is the ground truth of a stub. When its RECORDED recombination leaves rebuild it and
			// the legacy replay (best-of-the-day blocks) does not, the leaves are right as they are: honour them
			// (the ⟨27,28,32⟩ parent of ⟨26,28,32⟩=12219, whose ⟨7,7,2⟩/⟨6,7,2⟩ leaves reproduce its stamp).
			String stamped = SchemeIO.readHash(root);
			boolean stampDrift = stamped != null && !stamped.isBlank() && !SchemeIO.contentHash(before).startsWith(stamped);
			if (stampDrift && !recombs.isEmpty()) {
				NonCubicBilinearAlgorithm leafNow = replayRecordedLeaves(parsed.root(), replayer, rec, stamped);
				if (leafNow != null) {
					before = leafNow;
					keepRecordedLeaves = true;
				}
				if (!keepRecordedLeaves) stampNote = "neither the legacy replay nor the recorded leaves rebuild the stamped hash "
						+ stamped.substring(0, Math.min(7, stamped.length()));
			}
			int recorded = root.path("m").asInt(-1);
			// Same rank, other matrices: freezing would lock the drifted content in under the stamp that names
			// another (1,112 stubs on 2026-12-26, frozen by the #100/#109 passes at what they replayed that day).
			// Restore the stamp first (RestoreStubHashes), or restamp the hash (RestampStubRanks --hash-drift).
			if (stampDrift && !keepRecordedLeaves && before.r == recorded) {
				return new Result(Outcome.HASH_DRIFT, 0, "replays " + SchemeIO.contentHash(before).substring(0, 7)
						+ " at the recorded m=" + recorded + ", stamped hash " + stamped.substring(0, Math.min(7, stamped.length()))
						+ " (run RestoreStubHashes, then RestampStubRanks --hash-drift)");
			}
			if (before.r > recorded) {
				return new Result(Outcome.RANK_DRIFT, 0, "recorded m=" + recorded + " replays r=" + before.r
						+ " (run RestampStubRanks first)");
			}
			if (before.r < recorded) {
				loose = "loose: recorded m=" + recorded + " replays r=" + before.r + " (RestampStubRanks --direction=all)";
			}
			target = SchemeIO.contentHash(before);
		}
		IdentityHashMap<JsonNode, JsonNode> pinsBySp = new IdentityHashMap<>();
		int inert = 0;
		for (JsonNode spJson : movingSp) {
			Lineage.Node node = parsed.index().get(spJson);
			Map<String, LineageReplayer.ShapeResolution> used =
					node instanceof Lineage.SerendipitousProduct sp ? rec.get(sp) : null;
			if (used == null) {
				// Not replayed the legacy way: a SerendipitousProduct among a Recombination's leaves. The
				// recombination's leaves are rewritten below (exact pins of its blocks), which drops it.
				inert++;
				continue;
			}
			ObjectNode pins = MAPPER.createObjectNode();
			try {
				for (Map.Entry<String, Lineage.Node> e : replayer.pinsOf(used).entrySet()) {
					pins.set(e.getKey(), MAPPER.readTree(Lineage.toJson(e.getValue())));
				}
			} catch (RuntimeException e) {
				return new Result(Outcome.UNRESOLVED_LEAF, 0, "serendipitous inner block → " + e.getMessage());
			}
			pinsBySp.put(spJson, pins);
		}

		// Recombinations whose recorded leaves do not reproduce what the legacy replay built (or still hold
		// a moving part): their leaves become exact pins of the blocks the legacy replay used.
		IdentityHashMap<JsonNode, JsonNode> leavesByRecomb = new IdentityHashMap<>();
		int recombInert = 0;
		for (JsonNode rJson : recombs) {
			Lineage.Node node = parsed.index().get(rJson);
			LineageReplayer.RecombUse use = node instanceof Lineage.RecombinationN rn ? recombRec.get(rn) : null;
			if (use == null) {
				// Not replayed (nested in another recombination's leaves, which are rewritten or reproduce).
				recombInert++;
				continue;
			}
			boolean pinned = leavesArePinned(rJson, replayer);
			boolean same = reproduces((Lineage.RecombinationN) node, use, replayer);
			RECOMB_STATS.computeIfAbsent((pinned ? "pinned" : "moving") + (same ? "+reproduces" : "+differs"),
					k -> new AtomicInteger()).incrementAndGet();
			if (pinned && same || keepRecordedLeaves) continue;
			ArrayNode leaves = MAPPER.createArrayNode();
			try {
				for (Lineage.Node lf : replayer.leavesOf(use.blocks())) leaves.add(MAPPER.readTree(Lineage.toJson(lf)));
			} catch (RuntimeException e) {
				return new Result(Outcome.UNRESOLVED_LEAF, 0, "recombination sub-block → " + e.getMessage());
			}
			leavesByRecomb.put(rJson, leaves);
		}
		String inertNote = inert == 0 ? null
				: inert + " SerendipitousProduct node(s) among Recombination leaves (dropped when those are pinned)";
		if (keepRecordedLeaves) inertNote = join("recorded recombination leaves rebuild the stamped hash: kept", inertNote);
		if (stampNote != null) inertNote = join(stampNote, inertNote);
		if (frozen.isEmpty() && pinsBySp.isEmpty() && leavesByRecomb.isEmpty()
				&& loopBackTo(f, lineageJson, replayer).isEmpty()) {
			return new Result(Outcome.ALREADY_FROZEN, 0, inertNote);
		}
		JsonNode trialLineage = restoreDroppedDefs(lineageJson, replace(lineageJson, frozen, pinsBySp, leavesByRecomb));
		// Provenance loop (the file is, transitively, built from itself — e.g. a pin that resolves to a
		// derived same-content twin whose lineage projects this file): re-point each looping leaf at a
		// same-content twin that is a SOURCE (an import), the non-circular provenance. None → LOOP.
		Map<String, JsonNode> repairs = new LinkedHashMap<>();
		if (loopBackTo(f, trialLineage, replayer).isPresent()) {
			List<String> trefs = new ArrayList<>();
			collectAtomRefs(trialLineage, trefs);
			for (String r : new java.util.LinkedHashSet<>(trefs)) {
				if (loopBackTo(f, atomJson(r), replayer).isEmpty()) continue;
				Optional<String> alt = nonCircularTwin(f, r, lookup, replayer);
				if (alt.isEmpty()) {
					return new Result(Outcome.LOOP, 0, loopBackTo(f, trialLineage, replayer).orElse("?")
							+ " — no same-content source twin for " + r);
				}
				repairs.put(r, atomJson(alt.get()));
			}
			trialLineage = replace(trialLineage, repairs, new IdentityHashMap<>(), new IdentityHashMap<>());
		}
		ObjectNode trial = root.deepCopy();
		trial.set("lineage", trialLineage);
		Lineage.Node newLin = SchemeIO.readLineage(trial).orElseThrow();
		NonCubicBilinearAlgorithm after;
		try {
			after = replayer.replay(newLin);
		} catch (RuntimeException e) {
			return new Result(Outcome.CONTENT_CHANGED, 0, "frozen lineage does not replay: " + e);
		}
		if (explicit) after = orientToDeclared(after, root);
		String ha = SchemeIO.contentHash(after);
		if (!target.equals(ha)) {
			if (explicit) {
				String hb = SchemeIO.contentHash(orientToDeclared(before, root));
				return new Result(Outcome.NOT_REPRODUCIBLE, 0, "frozen replay " + ha.substring(0, 7) + " (r " + after.r
						+ ") ≠ own matrices " + target.substring(0, 7) + "; current replay "
						+ (hb.equals(target) ? "matches" : "also differs (" + hb.substring(0, 7) + ")"));
			}
			return new Result(Outcome.CONTENT_CHANGED, 0, "replay content " + target.substring(0, 7) + " → "
					+ ha.substring(0, 7) + " (r " + before.r + " → " + after.r + "); not written");
		}
		{
			// Never write (re-pin) a provenance loop, for stubs as for explicit files.
			Optional<String> loop = loopBackTo(f, trial.get("lineage"), replayer);
			if (loop.isPresent()) return new Result(Outcome.LOOP, 0, loop.get());
		}
		if (trial.has("lineage_str")) trial.put("lineage_str", Lineage.prettyString(newLin));
		if (trial.has("lineage_compact")) trial.put("lineage_compact", Lineage.prettyCompact(newLin));
		// The frozen replay IS the recorded content (hash checked above): stamp what it proves.
		eu.solven.matmul.catalog.ProvenFields.apply(trial, after, f.getFileName().toString());
		if (execute) {
			// Atomic: a parallel run replays other files that pin this one while it is being rewritten.
			Path tmp = f.resolveSibling(f.getFileName() + ".freeze-tmp");
			Files.writeString(tmp, MatrixJsonFormatter.format(trial));
			Files.move(tmp, f, java.nio.file.StandardCopyOption.REPLACE_EXISTING,
					java.nio.file.StandardCopyOption.ATOMIC_MOVE);
		}
		return new Result(loose == null ? Outcome.FROZEN : Outcome.FROZEN_LOOSE, frozen.size(), pinsBySp.size(),
				leavesByRecomb.size(), repairs.size(), explicit,
				loose == null ? inertNote : inertNote == null ? loose : loose + "; " + inertNote);
	}

	private static String join(String a, String b) {
		return b == null ? a : a + "; " + b;
	}

	private static JsonNode atomJson(String ref) {
		ObjectNode a = MAPPER.createObjectNode();
		a.put("op", "Atom");
		a.put("ref", ref);
		return a;
	}

	/**
	 * A ref to the same content as leaf {@code ref} (same native shape and content hash) whose provenance
	 * does not lead back to {@code self}: a materialised twin with no lineage (an import, pinned by its
	 * full content hash, which {@link FieldAwareLookup#findByHash} resolves to a lineage-free twin), or a
	 * stub twin whose lineage is a single self-contained leaf (an upstream pin {@code Upstream(…)}, a
	 * parametric constructor), whose ref is used directly.
	 */
	static Optional<String> nonCircularTwin(Path self, String ref, FieldAwareLookup lookup, LineageReplayer replayer) {
		Path x = leafFile(ref, replayer);
		if (x == null) return Optional.empty();
		NonCubicBilinearAlgorithm xa = replayer.replayFromFile(x.toFile());
		String hx = SchemeIO.contentHash(xa);
		for (Path t : lookup.findFiles(xa.n, xa.m, xa.p)) {
			if (t.toAbsolutePath().normalize().equals(x.toAbsolutePath().normalize())) continue;
			try {
				JsonNode tr = SchemeIO.parseJson(t.toFile());
				JsonNode tl = tr.get("lineage");
				String candidate;
				if (!SchemeIO.isStub(tr) && (tl == null || tl.isNull())) {
					NonCubicBilinearAlgorithm ta = SchemeIO.read(tr);
					if (!SchemeIO.contentHash(ta).equals(hx)) continue;
					candidate = ta.n + "x" + ta.m + "x" + ta.p + "@" + hx;
				} else if (SchemeIO.isStub(tr) && tl != null && "Atom".equals(tl.path("op").asString(""))
						&& replayer.classifyLeaf(tl.path("ref").asString("")).cls().precise()
						&& replayer.classifyLeaf(tl.path("ref").asString("")).cls() != LineageReplayer.LeafClass.PINNED
						&& replayer.classifyLeaf(tl.path("ref").asString("")).cls() != LineageReplayer.LeafClass.PINNED_STUB) {
					candidate = tl.get("ref").asString();
				} else {
					continue;
				}
				NonCubicBilinearAlgorithm ca = replayer.replay(new Lineage.Atom(candidate));
				if (!SchemeIO.contentHash(ca).equals(hx)) continue;
				if (loopBackTo(self, atomJson(candidate), replayer).isPresent()) continue;
				return Optional.of(candidate);
			} catch (Exception e) {
				// unreadable / unreplayable twin: try the next
			}
		}
		return Optional.empty();
	}

	/** Orient {@code a} to the file's declared {@code n} when it replayed to a permutation of it (as {@code replayFromFile} does). */
	private static NonCubicBilinearAlgorithm orientToDeclared(NonCubicBilinearAlgorithm a, JsonNode root) {
		JsonNode n = root.get("n");
		if (n == null || !n.isArray() || n.size() != 3) return a;
		int dn = n.get(0).asInt(), dm = n.get(1).asInt(), dp = n.get(2).asInt();
		if (a.n == dn && a.m == dm && a.p == dp) return a;
		return a.orientAs(dn, dm, dp).orElse(a);
	}

	/**
	 * Does the provenance of {@code lineage} (the lineage of file {@code self}) lead back to {@code self}?
	 * Walks every leaf: a leaf resolving to {@code self} is a loop; a leaf resolving to another file (stub
	 * or explicit) is followed into that file's lineage; a moving leaf is followed to the file it resolves
	 * to today. The replay of an explicit file's lineage never descends into the file itself (explicit
	 * pins are sinks), so such a loop replays, but it states that the file was built from itself.
	 *
	 * @return the loop path, or empty
	 */
	static Optional<String> loopBackTo(Path self, JsonNode lineage, LineageReplayer replayer) {
		Path me = self.toAbsolutePath().normalize();
		java.util.Set<Path> visited = new java.util.HashSet<>();
		java.util.ArrayDeque<Map.Entry<Path, JsonNode>> todo = new java.util.ArrayDeque<>();
		Map<Path, Path> parent = new java.util.HashMap<>();
		todo.add(Map.entry(me, lineage));
		visited.add(me);
		while (!todo.isEmpty()) {
			Map.Entry<Path, JsonNode> cur = todo.poll();
			List<String> refs = new ArrayList<>();
			collectAtomRefs(cur.getValue(), refs);
			for (String ref : new java.util.LinkedHashSet<>(refs)) {
				Path next = leafFile(ref, replayer);
				if (next == null) continue;
				next = next.toAbsolutePath().normalize();
				if (next.equals(me)) {
					List<String> path = new ArrayList<>();
					for (Path p = cur.getKey(); p != null; p = parent.get(p)) path.add(0, p.getFileName().toString());
					return Optional.of(String.join(" → ", path) + " → " + me.getFileName() + " (via " + ref + ")");
				}
				if (!visited.add(next)) continue;
				parent.put(next, cur.getKey());
				try {
					JsonNode r = SchemeIO.parseJson(next.toFile());
					JsonNode l = r.get("lineage");
					if (l != null && !l.isNull()) todo.add(Map.entry(next, l));
				} catch (Exception e) {
					// unreadable: no further provenance
				}
			}
		}
		return Optional.empty();
	}

	/** The catalog file a leaf ref resolves to (no replay), or null when it is built in code / unresolvable. */
	private static Path leafFile(String ref, LineageReplayer replayer) {
		LineageReplayer.LeafResolution leaf = replayer.classifyLeaf(ref);
		return switch (leaf.cls()) {
			case PINNED -> leaf.pinned().path();
			case PINNED_STUB -> leaf.stubFile();
			case SHAPE_BEST, LEGACY_SHAPE_BEST -> {
				LineageReplayer.ShapeTarget t = replayer.shapeTarget(leaf.shape()[0], leaf.shape()[1], leaf.shape()[2]);
				yield t.descendInto().orElseGet(() -> t.materialised().map(FieldAwareLookup.WithSource::path).orElse(null));
			}
			default -> null;
		};
	}

	/**
	 * {@code rewritten} with every shared-node definition ({@code "id": "L<i>"}) that a rewrite dropped (it sat
	 * in recombination leaves that were replaced by pins) but that is still referenced ({@code {"op":"@ref"}})
	 * put back in place of the first such reference. Without it the reference replays as the unresolvable
	 * {@code @ref?:L<i>}. Mutates and returns {@code rewritten} (a fresh copy from {@link #replace}).
	 */
	static JsonNode restoreDroppedDefs(JsonNode original, JsonNode rewritten) {
		Map<String, JsonNode> oldDefs = new LinkedHashMap<>();
		collectDefs(original, oldDefs);
		Map<String, JsonNode> newDefs = new LinkedHashMap<>();
		collectDefs(rewritten, newDefs);
		if (newDefs.keySet().containsAll(oldDefs.keySet())) return rewritten;
		return restoreRefs(rewritten, oldDefs, new java.util.HashSet<>(newDefs.keySet()));
	}

	private static JsonNode restoreRefs(JsonNode node, Map<String, JsonNode> oldDefs, java.util.Set<String> defined) {
		if (node.isObject()) {
			if ("@ref".equals(node.path("op").asString("")) && !defined.contains(node.path("id").asString(""))) {
				JsonNode def = oldDefs.get(node.path("id").asString(""));
				if (def == null) return node;
				defined.add(node.path("id").asString(""));
				return restoreRefs(def.deepCopy(), oldDefs, defined);
			}
			ObjectNode o = (ObjectNode) node;
			for (String k : new ArrayList<>(o.propertyNames())) o.set(k, restoreRefs(o.get(k), oldDefs, defined));
			return o;
		}
		if (node.isArray()) {
			ArrayNode a = (ArrayNode) node;
			for (int i = 0; i < a.size(); i++) a.set(i, restoreRefs(a.get(i), oldDefs, defined));
			return a;
		}
		return node;
	}

	private static void collectDefs(JsonNode node, Map<String, JsonNode> out) {
		if (node == null) return;
		if (node.isObject()) {
			String id = node.path("id").asString("");
			if (!id.isEmpty() && !"@ref".equals(node.path("op").asString(""))) out.putIfAbsent(id, node);
			for (var e : node.properties()) collectDefs(e.getValue(), out);
		} else if (node.isArray()) {
			for (JsonNode c : node) collectDefs(c, out);
		}
	}

	/** Every Recombination definition (op {@code Recombination}/legacy {@code RecombinationN}, not an {@code @ref}), in document order. */
	/**
	 * Replays {@code root} through its RECORDED recombination leaves; returns it only when it rebuilds
	 * {@code expectedHash} (a prefix is enough), recording into {@code rec} the serendipitous products it built
	 * (those inside recombination leaves too, which the legacy replay never builds) so their inner blocks are
	 * pinned. {@code null} when the leaves do not replay or rebuild something else.
	 */
	static NonCubicBilinearAlgorithm replayRecordedLeaves(Lineage.Node root, LineageReplayer replayer,
			IdentityHashMap<Lineage.SerendipitousProduct, Map<String, LineageReplayer.ShapeResolution>> rec,
			String expectedHash) {
		if (expectedHash == null || expectedHash.isBlank()) return null;
		try {
			IdentityHashMap<Lineage.SerendipitousProduct, Map<String, LineageReplayer.ShapeResolution>> recLeaf =
					new IdentityHashMap<>();
			NonCubicBilinearAlgorithm leafNow = replayer.replayRecordingInners(root, recLeaf);
			if (!SchemeIO.contentHash(leafNow).startsWith(expectedHash)) return null;
			rec.putAll(recLeaf);
			return leafNow;
		} catch (RuntimeException e) {
			return null;
		}
	}

	static void collectRecombinations(JsonNode node, List<JsonNode> out) {
		if (node == null) return;
		if (node.isObject()) {
			String op = node.path("op").asString("");
			if ("Recombination".equals(op) || "RecombinationN".equals(op)) out.add(node);
			for (var e : node.properties()) collectRecombinations(e.getValue(), out);
		} else if (node.isArray()) {
			for (JsonNode c : node) collectRecombinations(c, out);
		}
	}

	/**
	 * Is every leaf of recombination {@code rJson} an exact, self-contained ref — a pinned / naive / named /
	 * parametric Atom, possibly under Transpose / OrientAs? A leaf holding anything else (a moving atom, a
	 * SerendipitousProduct, a nested construction) is rewritten to the exact pin of the block it fills.
	 */
	static boolean leavesArePinned(JsonNode rJson, LineageReplayer replayer) {
		JsonNode leaves = rJson.get("leaves");
		if (leaves == null || !leaves.isArray() || leaves.isEmpty()) return false;
		for (JsonNode lf : leaves) {
			JsonNode cur = lf;
			while (cur != null && ("Transpose".equals(cur.path("op").asString("")) || "OrientAs".equals(cur.path("op").asString("")))) {
				cur = cur.get("child");
			}
			if (cur == null || !"Atom".equals(cur.path("op").asString("")) || !cur.has("ref")) return false;
			LineageReplayer.LeafClass c = replayer.classifyLeaf(cur.get("ref").asString()).cls();
			if (!c.precise()) return false;
		}
		return true;
	}

	/** Does the leaf-honouring replay of {@code node} build what its legacy replay built ({@code use})? */
	private static boolean reproduces(Lineage.RecombinationN node, LineageReplayer.RecombUse use, LineageReplayer replayer) {
		try {
			return SchemeIO.contentHash(replayer.replay(node)).equals(SchemeIO.contentHash(use.out()));
		} catch (RuntimeException e) {
			return false;
		}
	}

	/** Every SerendipitousProduct definition (not an {@code @ref}) without {@code innerPins}, in document order. */
	static void collectUnpinnedSerendipitous(JsonNode node, List<JsonNode> out) {
		if (node == null) return;
		if (node.isObject()) {
			if ("SerendipitousProduct".equals(node.path("op").asString("")) && !node.has("innerPins")) out.add(node);
			for (var e : node.properties()) collectUnpinnedSerendipitous(e.getValue(), out);
		} else if (node.isArray()) {
			for (JsonNode c : node) collectUnpinnedSerendipitous(c, out);
		}
	}

	/** Every {@code {"op":"Atom","ref":…}} ref in a lineage JSON tree, in document order. */
	static void collectAtomRefs(JsonNode node, List<String> out) {
		if (node == null) return;
		if (node.isObject()) {
			if ("Atom".equals(node.path("op").asString("")) && node.has("ref")) {
				out.add(node.get("ref").asString());
				return;
			}
			for (var e : node.properties()) collectAtomRefs(e.getValue(), out);
		} else if (node.isArray()) {
			for (JsonNode c : node) collectAtomRefs(c, out);
		}
	}

	/**
	 * A copy of {@code node} with every Atom whose ref is a key of {@code frozen} replaced by its pin, and
	 * {@code innerPins} appended to each SerendipitousProduct object that is a key of {@code pinsBySp}.
	 */
	static JsonNode replace(JsonNode node, Map<String, JsonNode> frozen, IdentityHashMap<JsonNode, JsonNode> pinsBySp,
			IdentityHashMap<JsonNode, JsonNode> leavesByRecomb) {
		if (node == null) return null;
		if (node.isObject()) {
			if ("Atom".equals(node.path("op").asString("")) && frozen.containsKey(node.path("ref").asString(""))) {
				return frozen.get(node.get("ref").asString()).deepCopy();
			}
			ObjectNode copy = MAPPER.createObjectNode();
			JsonNode newLeaves = leavesByRecomb.get(node);
			for (var e : node.properties()) {
				copy.set(e.getKey(), newLeaves != null && "leaves".equals(e.getKey()) ? newLeaves.deepCopy()
						: replace(e.getValue(), frozen, pinsBySp, leavesByRecomb));
			}
			if (newLeaves != null && !node.has("leaves")) copy.set("leaves", newLeaves.deepCopy());
			JsonNode pins = pinsBySp.get(node);
			if (pins != null) copy.set("innerPins", pins.deepCopy());
			return copy;
		}
		if (node.isArray()) {
			ArrayNode copy = MAPPER.createArrayNode();
			for (JsonNode c : node) copy.add(replace(c, frozen, pinsBySp, leavesByRecomb));
			return copy;
		}
		return node;
	}
}
