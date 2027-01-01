package eu.solven.matmul.docs.migrate;

import java.io.File;
import java.io.PrintWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;
import java.util.concurrent.ConcurrentHashMap;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.concurrent.Semaphore;
import java.util.stream.Stream;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.ProvenFields;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.catalog.SharedProductCensus;
import eu.solven.matmul.recombination.KinRowReduction;
import eu.solven.matmul.recombination.SharedFactorMerge;
import eu.solven.matmul.search.LineageReplayer;
import eu.solven.matmul.search.RecombMerges;
import eu.solven.matmul.verifiers.Verifier;

/**
 * Post-pass of the merge planner over the catalog's derived stubs.
 * <ul>
 * <li><b>plan</b>: a stub whose lineage is a (DCE'd / merged) {@code Recombination} with recorded leaves keeps its
 * base, allocation and leaves; {@link KinRowReduction} re-plans the leaves' changes of basis for merged + dead
 * products.</li>
 * <li><b>free</b> ({@code --all-stubs}): any other stub is replayed and its free merges taken
 * ({@link SharedProductCensus} gate, then {@link SharedFactorMerge}), child = the stub's own lineage — what
 * {@link MergeSharedOnSchemes} does for a named file.</li>
 * </ul>
 * <p>Over a prime field ({@code --field=F2|F3}) only the free mode applies, in that characteristic: each stub is
 * replayed under the lookup of its own fields (an F₂-only stub stands on F₂ atoms the ℚ lookup does not index),
 * merged mod {@code p} ({@code SharedFactorMerge.compressWithStats(a, p)}, layers recorded with {@code "mod":p}),
 * and only stubs valid over that field are taken. The rational planner is not used there: its changes of basis
 * are exact over ℚ, not mod {@code p}.</p>
 * Reports how many stubs shrink and by how much; with {@code --execute} writes the shrunk scheme as a new
 * {@code MergeShared} stub when it beats the catalog-best of its shape over <b>some</b> field it is proven valid
 * over ({@code --beat-fields}); the write goes through the {@code ProvenFields} funnel and needs {@code --field}.
 *
 * <p>Args: {@code [--field=Q] [--only=substring] [--max-dim=16] [--min-dim=1] [--sample=N] [--restarts=6]
 * [--files=list.txt] [--all-stubs] [--threads=1] [--heavy-permits=1] [--tsv=out.tsv] [--beat-fields=Z,Q,R,C,F2,F3] [--execute]}.
 * {@code --files}: catalog-relative stub paths, one per line, processed in that order (the priority order);
 * it replaces the walk, the dimension filter still applies. Every count is a <b>bound</b>.</p>
 *
 * <p>Threads: workers plan/replay independently; the field catalogs and the replay cache are concurrent; writes
 * and the per-shape "best written by this run" are serialised. A full replay heavier than {@link #HEAVY_CELLS}
 * dense cells holds a single permit, so at most one huge scheme is decoded at a time (bounded peak memory).</p>
 */
public final class ApplyMergePlanToStubs {
	private ApplyMergePlanToStubs() {}

	/** r·(nm+mp+np) above which a full replay (free mode) holds the heavy permit. */
	static final long HEAVY_CELLS = 15_000_000L;

	static final List<String> ALL_FIELDS = List.of("Z", "Q", "R", "C", "F2", "F3");

	/** One stub's outcome, also the TSV row. {@code beat}: the fields where it is a new best (written). */
	record Row(String file, int[] d, String mode, int recorded, int rank, int merges, int kills, int best,
			String beat, String note) {
		int saved() {
			return rank > 0 && recorded > rank ? recorded - rank : 0;
		}

		Row with(int newRank, String newBeat, String newNote) {
			return new Row(file, d, mode, recorded, newRank, merges, kills, best, newBeat, newNote);
		}

		String tsv() {
			return String.join("\t", file, d[0] + "x" + d[1] + "x" + d[2], mode, Integer.toString(recorded),
					Integer.toString(rank), Integer.toString(saved()), Integer.toString(merges), Integer.toString(kills),
					Integer.toString(best), beat, note);
		}
	}

	record Ctx(FieldAwareLookup lookup, LineageReplayer replayer,
			Map<String, MaterialiseDceRecombinations.FieldCatalog> cats, int restarts, boolean allStubs,
			boolean execute) {}

	/** Per shape/field, the rank written by this run so far (a second shrink of the same shape must beat it). */
	static final Map<String, Integer> WRITTEN = new ConcurrentHashMap<>();
	/** Permits for heavy replays ({@code --heavy-permits}, default 1). */
	static Semaphore HEAVY = new Semaphore(1);

	public static void main(String[] args) throws Exception {
		String field = "Q";
		int maxDim = 16, minDim = 1, sample = 0, restarts = 6, threads = 1;
		boolean execute = false, allStubs = false;
		String only = null, filesArg = null, tsv = null;
		List<String> beatFields = ALL_FIELDS;
		for (String a : args) {
			if (a.startsWith("--field=")) field = a.substring(8);
			else if (a.startsWith("--max-dim=")) maxDim = Integer.parseInt(a.substring(10));
			else if (a.startsWith("--min-dim=")) minDim = Integer.parseInt(a.substring(10));
			else if (a.startsWith("--sample=")) sample = Integer.parseInt(a.substring(9));
			else if (a.startsWith("--restarts=")) restarts = Integer.parseInt(a.substring(11));
			else if (a.startsWith("--threads=")) threads = Integer.parseInt(a.substring(10));
			else if (a.startsWith("--only=")) only = a.substring(7);
			else if (a.startsWith("--files=")) filesArg = a.substring(8);
			else if (a.startsWith("--tsv=")) tsv = a.substring(6);
			else if (a.startsWith("--heavy-permits=")) HEAVY = new Semaphore(Integer.parseInt(a.substring(16)));
			else if (a.startsWith("--beat-fields=")) beatFields = List.of(a.substring(14).split(","));
			else if (a.equals("--all-stubs")) allStubs = true;
			else if (a.equals("--execute")) execute = true;
			else throw new IllegalArgumentException("unknown arg " + a);
		}
		MaterialiseDceRecombinations.useField(field);
		FieldAwareLookup lookup = MaterialiseDceRecombinations.CAT.resolver();
		LineageReplayer replayer = LineageReplayer.withDefaultPool(lookup);
		Map<String, MaterialiseDceRecombinations.FieldCatalog> cats = new LinkedHashMap<>();
		for (String t : beatFields)
			cats.put(t, t.equals(field) ? MaterialiseDceRecombinations.CAT : new MaterialiseDceRecombinations.FieldCatalog(t));

		List<Path> candidates = new ArrayList<>();
		if (filesArg != null) {
			for (String l : Files.readAllLines(Path.of(filesArg)))
				if (!l.isBlank()) candidates.add(MaterialiseDceRecombinations.ROOT.resolve(l.trim()));
		} else {
			try (Stream<Path> s = Files.walk(MaterialiseDceRecombinations.ROOT.resolve("derived"))) {
				s.filter(p -> p.toString().endsWith(".json")).sorted().forEach(candidates::add);
			}
		}
		List<Path> files = new ArrayList<>();
		List<int[]> shapes = new ArrayList<>();
		for (Path f : candidates) {
			if (only != null && !f.getFileName().toString().contains(only)) continue;
			var root = SchemeIO.parseJson(f.toFile());
			if (!"stub".equals(root.path("scheme_type").asString(""))) continue;
			if (!allStubs && !root.path("lineage_compact").asString("").contains("R[")) continue;
			var n = root.path("n");
			int[] d = { n.get(0).asInt(), n.get(1).asInt(), n.get(2).asInt() };
			int mx = Math.max(d[0], Math.max(d[1], d[2]));
			if (mx > maxDim || mx < minDim) continue;
			files.add(f);
			shapes.add(d);
		}
		if (sample > 0 && files.size() > sample) {
			// deterministic stride sample
			List<Path> f2 = new ArrayList<>();
			List<int[]> s2 = new ArrayList<>();
			double step = (double) files.size() / sample;
			for (int i = 0; i < sample; i++) {
				f2.add(files.get((int) (i * step)));
				s2.add(shapes.get((int) (i * step)));
			}
			files = f2;
			shapes = s2;
		}
		double total = 0;
		for (int[] d : shapes) total += MaterialiseMergeRecombinations.work(d);
		System.out.printf("%d stubs (dims %d..%d, %s), %d threads, beat fields %s%n", files.size(), minDim, maxDim,
				allStubs ? "all stubs" : "recombination stubs", threads, cats.keySet());

		Ctx ctx = new Ctx(lookup, replayer, cats, restarts, allStubs, execute);
		PrintWriter out = tsv == null ? null : new PrintWriter(Files.newBufferedWriter(Path.of(tsv)));
		if (out != null) {
			out.println("file\tshape\tmode\trecorded\trank\tsaved\tmerges\tkills\tbest_" + field + "\tbeats\tnote");
			out.flush();
		}
		long t0 = System.currentTimeMillis();
		double[] doneWork = { 0 };
		int[] stats = new int[6]; // done, shrunk, saved, beats, skipped, errors
		TreeMap<Integer, Integer> histo = new TreeMap<>();
		Map<String, Integer> byMode = new TreeMap<>();
		int nFiles = files.size();
		int every = Math.max(20, nFiles / 200);
		double totalWork = total;
		ExecutorService pool = Executors.newFixedThreadPool(Math.max(1, threads));
		List<Future<?>> futures = new ArrayList<>();
		for (int i = 0; i < nFiles; i++) {
			Path f = files.get(i);
			int[] d = shapes.get(i);
			futures.add(pool.submit(() -> {
				Row row = process(ctx, f, d);
				synchronized (stats) {
					doneWork[0] += MaterialiseMergeRecombinations.work(d);
					byMode.merge(row.mode(), 1, Integer::sum);
					if (row.mode().startsWith("skip")) stats[4]++;
					if (row.mode().equals("error")) stats[5]++;
					if (row.saved() > 0) {
						stats[1]++;
						stats[2] += row.saved();
						histo.merge(row.saved(), 1, Integer::sum);
					}
					if (!row.beat().isEmpty()) stats[3]++;
					if (out != null) {
						out.println(row.tsv());
						out.flush();
					}
					int k = ++stats[0];
					if (k % every == 0 || k == nFiles) {
						long el = System.currentTimeMillis() - t0;
						System.out.printf("[progress] %d/%d stubs, %d shrunk (−%d), %d new bests, %d skipped, %d errors; "
								+ "%ds elapsed, ~%ds remaining (work-weighted)%n", k, nFiles, stats[1], stats[2], stats[3],
								stats[4], stats[5], el / 1000,
								(long) (el * (totalWork - doneWork[0]) / Math.max(doneWork[0], 1) / 1000));
					}
				}
				return null;
			}));
		}
		pool.shutdown();
		for (Future<?> fu : futures) fu.get();
		if (out != null) out.close();
		System.out.printf("DONE: %d stubs, %d shrunk, %d products saved, histogram (saved→stubs) %s, %d new bests, modes %s%n",
				nFiles, stats[1], stats[2], histo, stats[3], byMode);
	}

	/** The merge characteristic of the run's field: 2 / 3 for F₂ / F₃, else 0 (ℚ). */
	static int runMod() {
		String t = MaterialiseDceRecombinations.CAT.tag;
		return t.equals("F2") || t.equals("Z2") ? 2 : t.equals("F3") || t.equals("Z3") ? 3 : 0;
	}

	static Row process(Ctx ctx, Path f, int[] d) {
		Path root = MaterialiseDceRecombinations.ROOT;
		String name = f.startsWith(root) ? root.relativize(f).toString() : f.toString();
		int best = MaterialiseDceRecombinations.CAT.best(d[0], d[1], d[2]);
		int recorded = -1;
		try {
			var json = SchemeIO.parseJson(f.toFile());
			recorded = json.path("m").asInt();
			// a stub not valid over the run's field (an F₂-only stub stands on F₂ pins the ℚ lookup refuses):
			// the rational planner does not apply — counted apart, not an error
			if (!SchemeIO.fieldTags(json).contains(MaterialiseDceRecombinations.CAT.tag))
				return new Row(name, d, "skip-field", recorded, -1, 0, 0, best, "", SchemeIO.fieldTags(json).toString());
			Lineage.Node node = SchemeIO.readLineage(f.toFile()).orElseThrow();
			int mod = runMod();
			// the stub's own lookup: an F₂-only stub's atoms are not in the ℚ lookup (VerifySchemes.lookupFor)
			FieldAwareLookup ownLookup = mod == 0 ? ctx.lookup()
					: eu.solven.matmul.docs.VerifySchemes.lookupFor(json, ctx.lookup());
			LineageReplayer ownReplayer = mod == 0 ? ctx.replayer() : eu.solven.matmul.docs.VerifySchemes.replayerFor(ownLookup);
			var u = mod == 0 ? RecombMerges.unwrap(node, ctx.replayer()) : java.util.Optional.<RecombMerges.Unwrapped>empty();
			if (u.isPresent()) {
				KinRowReduction.Plan plan = KinRowReduction.plan(u.get().recomb(), ctx.restarts(), 1L);
				Row row = new Row(name, d, "plan", recorded, plan.rank(), plan.merges(), plan.kills(), best, "", "");
				if (plan.rank() >= recorded) return row;
				return maybeWrite(ctx, row, RecombMerges.lineage(u.get(), plan), false, ctx.lookup(), ctx.replayer());
			}
			if (!ctx.allStubs()) return new Row(name, d, "skip-unwrap", recorded, -1, 0, 0, best, "", "");
			long cells = (long) recorded * ((long) d[0] * d[1] + (long) d[1] * d[2] + (long) d[0] * d[2]);
			boolean heavy = cells > HEAVY_CELLS;
			if (heavy) HEAVY.acquire();
			try {
				NonCubicBilinearAlgorithm alg = ownReplayer.replay(node);
				String mode = mod == 0 ? "free" : "free-F" + mod;
				String note = "";
				if (mod == 0) {
					// the census counts coincidences over ℚ only: a gate for the rational pass, not the modular one
					SharedProductCensus.Result census = SharedProductCensus.of(alg);
					if (census.mergeable() == 0) return new Row(name, d, mode, recorded, alg.r, 0, 0, best, "",
							alg.r != recorded ? "replays " + alg.r : "");
					note = "census " + census.mergeable();
				}
				SharedFactorMerge.Result res = SharedFactorMerge.compressWithStats(alg, mod);
				Lineage.Node lin = Lineage.mergeShared(node, res.steps());
				Row row = new Row(name, d, mode, recorded, res.alg().r, Lineage.mergeSharedSavings(lin), 0, best, "", note);
				if (res.alg().r >= recorded) return row;
				return maybeWrite(ctx, row, lin, true, ownLookup, ownReplayer);
			} finally {
				if (heavy) HEAVY.release();
			}
		} catch (Throwable e) {
			// an OOM is reported and counted (never a silent skip): rerun the listed files alone
			System.out.printf("  %s %s: %s%n", e instanceof OutOfMemoryError ? "OOM" : "error", name, e);
			return new Row(name, d, "error", recorded, -1, 0, 0, best, "", e.getClass().getSimpleName());
		}
	}

	/**
	 * A shrink: report it; when it is below the catalog-best of a field its lineage claims, replay, verify, prove
	 * the fields and (with {@code --execute}) write the stub.
	 *
	 * <p>{@code inherited}: the lineage is {@code MergeShared(<a catalog stub's own lineage>)}. Its replay checks,
	 * exactly, that every recorded group shares its factor and preserves its slice and that every dropped product
	 * is zero ({@code SharedFactorMerge.apply}), so the merged scheme computes the tensor of the child. The full
	 * modular check is not run: on the dense projection / serendipitous stubs of dims 20–32 it took 5–10 min per
	 * candidate (2026-12-31). A free merge is not written unchecked either: before the write it must pass
	 * {@link Verifier#spotCheckFailuresOverFields} in every field it will be stamped with (exact random matmul over
	 * GF(1 000 003) for Z/Q/R/C, GF(2) / GF(3) for F2 / F3; about a second per stub). A planned recombination (new
	 * leaf changes of basis) is always verified in full.</p>
	 */
	static Row maybeWrite(Ctx ctx, Row row, Lineage.Node lin, boolean inherited, FieldAwareLookup lookup,
			LineageReplayer replayer) throws Exception {
		int[] d = row.d();
		int rank = row.rank();
		List<String> claim = lookup.fieldNamesFromLineage(lin);
		List<String> claimedBeat = new ArrayList<>();
		for (var e : ctx.cats().entrySet())
			if (claim.contains(e.getKey()) && rank < e.getValue().best(d[0], d[1], d[2])) claimedBeat.add(e.getKey());
		System.out.printf("  SHRINK %s %d → %d (%s, merges %d, kills %d; catalog best %s %d)%s%n", row.file(),
				row.recorded(), rank, row.mode(), row.merges(), row.kills(), MaterialiseDceRecombinations.CAT.tag,
				row.best(), claimedBeat.isEmpty() ? "" : " below the best over " + claimedBeat);
		if (claimedBeat.isEmpty()) return row;
		NonCubicBilinearAlgorithm alg = replayer.replay(lin);
		return verifyAndWrite(ctx, row, lin, alg, claim, claimedBeat, inherited, lookup);
	}

	/**
	 * The gate between a replayed shrink and its write: rank and shape, exactness (full check for a plan, the
	 * GF(q) spot-checks in every proven field for a free merge), proven fields, dedup against this run's writes.
	 */
	static Row verifyAndWrite(Ctx ctx, Row row, Lineage.Node lin, NonCubicBilinearAlgorithm alg, List<String> claim,
			List<String> claimedBeat, boolean inherited) throws Exception {
		return verifyAndWrite(ctx, row, lin, alg, claim, claimedBeat, inherited, ctx.lookup());
	}

	/** {@link #verifyAndWrite} writing through {@code lookup} (the stub's own field lookup for an F₂/F₃ run). */
	static Row verifyAndWrite(Ctx ctx, Row row, Lineage.Node lin, NonCubicBilinearAlgorithm alg, List<String> claim,
			List<String> claimedBeat, boolean inherited, FieldAwareLookup lookup) throws Exception {
		int[] d = row.d();
		int rank = row.rank();
		boolean exact = alg.r == rank && alg.n == d[0] && alg.m == d[1] && alg.p == d[2]
				&& (inherited || Verifier.isExactNonCubic(alg));
		if (!exact) {
			System.out.printf("    replayed r=%d (planned %d) exact=%s: NOT written%n", alg.r, rank, exact);
			return row.with(rank, "", "replay r=" + alg.r + " exact=" + exact);
		}
		List<String> proven = ProvenFields.prove(alg, claim).fields();
		if (inherited) {
			List<String> spot = Verifier.spotCheckFailuresOverFields(alg, proven);
			if (!spot.isEmpty()) {
				System.out.printf("    free merge FAILS %s: NOT written%n", spot);
				return row.with(rank, "", "spot check failed: " + String.join(", ", spot));
			}
		}
		List<String> beat = new ArrayList<>();
		for (String t : claimedBeat)
			if (proven.contains(t)) beat.add(t);
		String note = "proven " + proven + (inherited ? "; MergeShared identities over the child + GF(q) spot-checks over " + proven : "");
		if (beat.isEmpty()) {
			System.out.printf("    exact, but proven only over %s: no field beaten%n", proven);
			return row.with(rank, "", note);
		}
		String key = d[0] + "x" + d[1] + "x" + d[2];
		synchronized (WRITTEN) {
			List<String> still = new ArrayList<>();
			for (String t : beat)
				if (rank < WRITTEN.getOrDefault(key + "/" + t, Integer.MAX_VALUE)) still.add(t);
			if (still.isEmpty()) {
				System.out.printf("    exact, beats %s, but this run already wrote as good%n", beat);
				return row.with(rank, "", note + "; dup");
			}
			System.out.printf("    exact r=%d, NEW BEST over %s%n", alg.r, still);
			if (ctx.execute()) {
				File w = MaterialiseMergeRecombinations.write(lookup, alg, lin, d, Integer.MAX_VALUE, null);
				if (w == null) return row.with(rank, "", note + "; write skipped");
				note += "; wrote " + w.getName();
			}
			for (String t : still) WRITTEN.put(key + "/" + t, rank);
			return row.with(rank, String.join(",", still), note);
		}
	}
}
