package eu.solven.matmul.docs.migrate;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardCopyOption;
import java.util.ArrayList;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Optional;
import java.util.TreeMap;
import java.util.concurrent.ConcurrentHashMap;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.concurrent.atomic.AtomicLong;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.MatrixJsonFormatter;
import eu.solven.matmul.catalog.ProvenFields;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.docs.verify.ScanStubHashDrift;
import eu.solven.matmul.search.LineageReplayer;
import lombok.extern.slf4j.Slf4j;
import tools.jackson.databind.JsonNode;
import tools.jackson.databind.json.JsonMapper;
import tools.jackson.databind.node.ArrayNode;
import tools.jackson.databind.node.ObjectNode;

/**
 * Restore the RECORDED content of stubs whose lineage no longer rebuilds their stamped {@code hash}
 * ({@code ScanStubHashDrift} classes {@code SAME_RANK_OTHER_HASH} / {@code LOWER} / {@code HIGHER}).
 *
 * <p>A stub's {@code hash} is what its lineage built the day it was written. The lineage kept moving after
 * that: a legacy filename-stem leaf ({@code 2x4x11-r70-perminov_ZT-0ae9c5e}) resolved to the catalog-best of the
 * day, not to the file it names; an unpinned {@code SerendipitousProduct} re-picked its inner blocks; and the
 * freezes (#100/#109) then locked in what each of those resolved to ON THE FREEZE DAY — a faithful copy of a
 * replay that had already drifted from the stamp. The content the stamp names is usually still in the catalog
 * (the stem's own file, a same-rank sibling), so the drift is repairable without touching {@code m}, {@code hash}
 * or {@code fields}: find a lineage that rebuilds the stamp.</p>
 *
 * <p>Candidates, cheapest first, each accepted only if its replay's content hash IS the stamp:</p>
 * <ol>
 *   <li>every earlier version of the file's lineage ({@code git log --follow} in the schemes repository), and the
 *       current one;</li>
 *   <li>each of those with every legacy stem leaf ending in a hash7 pinned to that hash
 *       ({@code shape@hash7}: the file the materialiser actually read);</li>
 *   <li>a same-rank substitution: each exact leaf / {@code innerPins} block of the current lineage swapped, one at
 *       a time, for another catalog file of the same shape and rank (the best of the day the stub was written
 *       was one of today's same-rank siblings), then several swapped together while that stays under
 *       {@link #MAX_COMBOS} replays;</li>
 *   <li>one level down: a pinned stub inlined with one of its own leaves swapped the same way (an outer stub
 *       stamped from what an inner stub replayed before that inner one was restored, or before its own parent
 *       was).</li>
 * </ol>
 * <p>A candidate counts only if the NORMAL replay (recombination leaves honoured) rebuilds the stamp: a lineage
 * that rebuilds it only the legacy way (leaves ignored) was tried on 2026-12-26 and none of the 8 such hits could
 * then be frozen into a lineage that rebuilds it the normal way, so the mode was dropped.</p>
 *
 * <p>Only {@code lineage} (+ {@code lineage_str} / {@code lineage_compact}) is rewritten, atomically, canonically
 * formatted. A stub pinned on another drifted stub is repaired by repairing that one: run in passes (rescan between
 * them) until nothing more is restored. Stubs no candidate restores are listed ({@code --unrestored=}) for
 * {@code RestampStubRanks}.</p>
 *
 * <pre>
 * MAVEN_OPTS="-Xmx8g -XX:+HeapDumpOnOutOfMemoryError -XX:HeapDumpPath=target/oom-dumps/" \
 *   mvn -q -ntp exec:java -Dexec.mainClass=eu.solven.matmul.docs.migrate.RestoreStubHashes \
 *   -Dexec.args="--files=drifted.txt [--execute] [--threads=4] [--report=r.tsv] [--unrestored=u.txt]
 *                [--twins --twins-out=t.txt] [--no-substitution] [--schemes-repo=src/main/resources/catalog]"
 * </pre>
 */
@Slf4j
public final class RestoreStubHashes {
	private static final JsonMapper MAPPER = JsonMapper.builder().build();
	/** A legacy filename stem: {@code {n}x{m}x{p}-r{rank}-{note}-{hash7}}. */
	private static final Pattern STEM = Pattern.compile("^(\\d+)x(\\d+)x(\\d+)-r\\d+-.+-([0-9a-f]{7})(?:\\.json)?$");

	private RestoreStubHashes() {}

	/** How a stub was (or was not) restored. */
	public enum How {
		ALREADY, HISTORY, HISTORY_STEMS, SUBSTITUTION, DEEP_SUBSTITUTION, UNRESTORED, FAILED
	}

	public record Result(Path file, How how, int candidates, String detail) {}

	public static void main(String[] args) throws Exception {
		List<String> a = List.of(args);
		boolean execute = a.contains("--execute");
		boolean substitution = !a.contains("--no-substitution");
		// --deep-only: only the one-level-down substitutions (a re-pass over stubs the cheaper candidates already missed).
		DEEP_ONLY = a.contains("--deep-only");
		int threads = Integer.parseInt(arg(a, "--threads=", "4"));
		Path repo = Path.of(arg(a, "--schemes-repo=", "src/main/resources/catalog"));
		// --twins: before restoring a stub other lineages pin, keep what it replays today as a twin stub, so a
		// dependent stamped from the drifted content can be re-pointed at it (the same-rank substitution finds it).
		java.util.Set<String> pinned = a.contains("--twins") ? pinnedHashes(repo.resolve("schemes")) : null;
		if (pinned != null) log.info("{} distinct shape@hash pins in the catalog", pinned.size());
		List<String> twins = Collections.synchronizedList(new ArrayList<>());
		List<Path> files = new ArrayList<>();
		for (String l : Files.readAllLines(Path.of(arg(a, "--files=", null)))) {
			if (!l.isBlank()) files.add(Path.of(l.strip().split("\t")[0]));
		}
		files.removeIf(p -> !Files.exists(p));
		// Light first: a quick pass covers most of the list.
		files.sort((x, y) -> Long.compare(size(x), size(y)));
		log.info("RestoreStubHashes: {} stubs ({}, substitution={}, threads={})", files.size(),
				execute ? "EXECUTE" : "dry run", substitution, threads);
		Map<String, LineageReplayer> replayers = new ConcurrentHashMap<>();
		Map<How, AtomicInteger> counts = new ConcurrentHashMap<>();
		List<Result> results = Collections.synchronizedList(new ArrayList<>());
		AtomicInteger done = new AtomicInteger();
		AtomicLong lastLog = new AtomicLong(System.nanoTime());
		long t0 = System.nanoTime();
		long totalW = files.stream().mapToLong(RestoreStubHashes::size).sum();
		AtomicLong doneW = new AtomicLong();
		ExecutorService pool = Executors.newFixedThreadPool(threads);
		try {
			List<Future<?>> fs = new ArrayList<>();
			for (Path f : files) {
				fs.add(pool.submit(() -> {
					Result r;
					try {
						LineageReplayer rep = replayers.computeIfAbsent(ScanStubHashDrift.replayField(f),
								fld -> LineageReplayer.withDefaultPool(new FieldAwareLookup(fld)));
						r = restore(f, rep, repo, substitution, execute, pinned, twins);
					} catch (Exception | StackOverflowError | OutOfMemoryError e) {
						r = new Result(f, How.FAILED, 0, e.toString());
					}
					results.add(r);
					counts.computeIfAbsent(r.how(), k -> new AtomicInteger()).incrementAndGet();
					log.info("  {} {} ({} candidates){}", r.how(), f.getFileName(), r.candidates(),
							r.detail() == null ? "" : " — " + r.detail());
					int d = done.incrementAndGet();
					long dw = doneW.addAndGet(size(f));
					long now = System.nanoTime(), last = lastLog.get();
					if (d % 50 == 0 || (now - last > 60_000_000_000L && lastLog.compareAndSet(last, now))) {
						long ms = (now - t0) / 1_000_000L;
						log.info("[progress] {}/{} stubs, {} | {}ms, ~{}s remaining (size-weighted)", d, files.size(),
								new TreeMap<>(counts), ms, dw == 0 ? -1 : (long) (ms * (double) (totalW - dw) / dw / 1000));
					}
				}));
			}
			for (Future<?> f : fs) f.get();
		} finally {
			pool.shutdown();
		}
		log.info("=== RestoreStubHashes done ({}): {} ===", execute ? "written" : "dry run", new TreeMap<>(counts));
		String report = arg(a, "--report=", null);
		if (report != null) {
			List<String> lines = new ArrayList<>();
			results.stream().sorted((x, y) -> x.file().compareTo(y.file())).forEach(r -> lines.add(r.file() + "\t"
					+ r.how() + "\t" + r.candidates() + "\t" + (r.detail() == null ? "" : r.detail())));
			Files.write(Path.of(report), lines);
		}
		String twinList = arg(a, "--twins-out=", null);
		if (twinList != null) Files.write(Path.of(twinList), twins.stream().sorted().toList());
		log.info("{} twin stub(s) written for drifted content other lineages may stand on", twins.size());
		String unrestored = arg(a, "--unrestored=", null);
		if (unrestored != null) {
			Files.write(Path.of(unrestored), results.stream()
					.filter(r -> r.how() == How.UNRESTORED || r.how() == How.FAILED).map(r -> r.file().toString())
					.sorted().toList());
		}
	}

	private static long size(Path p) {
		try {
			return Math.max(1, Files.size(p));
		} catch (IOException e) {
			return 1;
		}
	}

	/** Find a lineage for stub {@code f} that rebuilds its stamped hash; write it when {@code execute}. */
	public static Result restore(Path f, LineageReplayer replayer, Path repo, boolean substitution, boolean execute)
			throws IOException {
		return restore(f, replayer, repo, substitution, execute, null, null);
	}

	/**
	 * {@link #restore(Path, LineageReplayer, Path, boolean, boolean)}; when {@code pinned} (the catalog's
	 * {@code shape@hash} pins) names this stub, the content it replays today is first kept as a twin stub
	 * ({@link RestampStubRanks#stage}/{@link RestampStubRanks#place}, path added to {@code twins}).
	 */
	public static Result restore(Path f, LineageReplayer replayer, Path repo, boolean substitution, boolean execute,
			java.util.Set<String> pinned, List<String> twins) throws IOException {
		String existing = Files.readString(f);
		ObjectNode root = (ObjectNode) MAPPER.readTree(existing);
		String stamp = SchemeIO.readHash(root);
		if (stamp == null || stamp.isBlank() || !SchemeIO.isStub(root)) {
			return new Result(f, How.FAILED, 0, "not a stamped stub");
		}
		JsonNode current = root.get("lineage");
		// 1. the current lineage, then every earlier one (newest first).
		List<JsonNode> history = new ArrayList<>();
		history.add(current);
		history.addAll(historicalLineages(f, repo));
		List<JsonNode> distinct = dedup(history);
		// 2. each with its legacy stems pinned to their own hash7.
		List<JsonNode> stems = new ArrayList<>();
		for (JsonNode l : distinct) {
			JsonNode withPins = pinStems(l, replayer);
			if (withPins != null) stems.add(withPins);
		}
		stems = dedup(stems);
		stems.removeIf(s -> distinct.stream().anyMatch(d -> d.equals(s)));
		int tried = 0;
		if (!DEEP_ONLY) {
			for (int i = 0; i < distinct.size(); i++) {
				tried++;
				if (rebuilds(root, distinct.get(i), stamp, replayer)) {
					if (i == 0) return new Result(f, How.ALREADY, tried, null);
					return write(f, root, distinct.get(i), execute, How.HISTORY, tried,
							"history version " + i, replayer, pinned, twins);
				}
			}
			for (JsonNode s : stems) {
				tried++;
				if (rebuilds(root, s, stamp, replayer)) {
					return write(f, root, s, execute, How.HISTORY_STEMS, tried, null,
							replayer, pinned, twins);
				}
			}
			if (!substitution) return new Result(f, How.UNRESTORED, tried, null);
		}
		if (substitution && !DEEP_ONLY) {
			// 3. same-rank substitutions of one exact leaf / inner pin at a time, on the current lineage.
			for (JsonNode s : substitutions(current, replayer, f)) {
				tried++;
				if (rebuilds(root, s, stamp, replayer)) {
					return write(f, root, s, execute, How.SUBSTITUTION, tried, null,
							replayer, pinned, twins);
				}
			}
		}
		if (substitution) {
			// 4. one level down: a pinned STUB whose own leaves moved since this stub was stamped (it was restored,
			// or its own parent was): its lineage inlined with one of ITS leaves swapped for a same-rank sibling (the
			// twin RestoreStubHashes keeps of a restored stub's drifted content is such a sibling).
			for (JsonNode s : deepSubstitutions(current, replayer, f)) {
				tried++;
				if (rebuilds(root, s, stamp, replayer)) {
					return write(f, root, s, execute, How.DEEP_SUBSTITUTION, tried, null, replayer, pinned, twins);
				}
			}
		}
		return new Result(f, How.UNRESTORED, tried, null);
	}

	private static List<JsonNode> dedup(List<JsonNode> in) {
		List<JsonNode> out = new ArrayList<>();
		for (JsonNode n : in) if (n != null && !n.isNull() && out.stream().noneMatch(o -> o.equals(n))) out.add(n);
		return out;
	}

	/** Does {@code lineage}, replayed in place of the stub's own, build exactly {@code stamp}? */
	static boolean rebuilds(ObjectNode root, JsonNode lineage, String stamp, LineageReplayer replayer) {
		NonCubicBilinearAlgorithm alg = rebuild(root, lineage, replayer);
		return alg != null && alg.r == root.path("m").asInt(-1) && SchemeIO.contentHash(alg).startsWith(stamp);
	}

	/** {@code lineage} replayed in place of the stub's own, oriented as the stub declares; null if it cannot. */
	static NonCubicBilinearAlgorithm rebuild(ObjectNode root, JsonNode lineage, LineageReplayer replayer) {
		try {
			ObjectNode trial = root.deepCopy();
			trial.set("lineage", lineage);
			Lineage.Node ln = SchemeIO.readLineage(trial).orElseThrow();
			NonCubicBilinearAlgorithm alg = replayer.replay(ln);
			JsonNode n = root.path("n");
			int dn = n.path(0).asInt(), dm = n.path(1).asInt(), dp = n.path(2).asInt();
			if (alg.n != dn || alg.m != dm || alg.p != dp) {
				Optional<NonCubicBilinearAlgorithm> o = alg.orientAs(dn, dm, dp);
				if (o.isEmpty()) return null;
				alg = o.get();
			}
			return alg;
		} catch (RuntimeException | StackOverflowError e) {
			return null;
		}
	}

	private static Result write(Path f, ObjectNode root, JsonNode lineage, boolean execute, How how, int tried,
			String detail, LineageReplayer replayer, java.util.Set<String> pinned, List<String> twins) throws IOException {
		if (execute && pinned != null && isPinned(root, pinned)) {
			// Other lineages pin this stub; some may have been stamped from what it replays TODAY. Keep that
			// content addressable before the stub goes back to its recorded one.
			Path staging = Files.createTempDirectory("restore-twin-");
			try {
				RestampStubRanks.Restamped t = RestampStubRanks.place(
						RestampStubRanks.stage(f, replayer, staging, replayer.lookup()), replayer.lookup(), false);
				if (!t.duplicate()) twins.add(t.newFile().toString());
				detail = (detail == null ? "" : detail + "; ") + "today's content kept as " + t.newFile().getFileName();
			} finally {
				try (var w = Files.walk(staging)) {
					for (Path p : w.sorted(java.util.Comparator.reverseOrder()).toList()) Files.deleteIfExists(p);
				}
			}
		}
		ObjectNode out = root.deepCopy();
		out.set("lineage", lineage);
		Lineage.Node ln = SchemeIO.readLineage(out).orElseThrow();
		if (out.has("lineage_str")) out.put("lineage_str", Lineage.prettyString(ln));
		if (out.has("lineage_compact")) out.put("lineage_compact", Lineage.prettyCompact(ln));
		// The restored content is the one the stamp names, and it is in hand: stamp the fields it proves
		// (ProvenFields). A drifted stub was skipped by every widening pass (its replay was not its hash),
		// so the claim carried over here was never checked against these coefficients
		// (24x24x28-r8434-943d627 stayed [Q,R,C], 2026-12-27).
		NonCubicBilinearAlgorithm restored = rebuild(root, lineage, replayer);
		if (restored != null) {
			ProvenFields.Stamp st = ProvenFields.apply(out, restored, f.getFileName().toString());
			List<String> before = SchemeIO.fieldTags(root);
			if (!st.fields().equals(before)) {
				detail = (detail == null ? "" : detail + "; ") + "fields " + before + " → " + st.fields();
			}
		}
		if (execute) {
			Path tmp = f.resolveSibling(f.getFileName() + ".restore-tmp");
			Files.writeString(tmp, MatrixJsonFormatter.format(out));
			Files.move(tmp, f, StandardCopyOption.REPLACE_EXISTING, StandardCopyOption.ATOMIC_MOVE);
			FieldAwareLookup.onSchemeWritten(f.toFile());
		}
		return new Result(f, how, tried, detail);
	}

	private static boolean isPinned(JsonNode root, java.util.Set<String> pinned) {
		String h = SchemeIO.readHash(root);
		JsonNode n = root.path("n");
		if (h == null || h.length() < 7) return false;
		return pinned.contains(n.path(0).asInt() + "x" + n.path(1).asInt() + "x" + n.path(2).asInt() + "@" + h.substring(0, 7));
	}

	/** Every {@code shape@hash7} pin ref in the lineages under {@code root} (7-char prefix, whatever the ref's length). */
	static java.util.Set<String> pinnedHashes(Path root) throws IOException {
		java.util.Set<String> out = ConcurrentHashMap.newKeySet();
		Pattern pin = Pattern.compile("\"ref\"\\s*:\\s*\"(\\d+x\\d+x\\d+)@([0-9a-f]{7})");
		try (var w = Files.walk(root)) {
			w.filter(p -> p.toString().endsWith(".json")).parallel().forEach(p -> {
				try {
					String txt = Files.readString(p);
					int i = txt.indexOf("\"lineage\"");
					if (i < 0) return;
					Matcher m = pin.matcher(txt);
					while (m.find()) out.add(m.group(1) + "@" + m.group(2));
				} catch (IOException e) {
					// unreadable: no pins
				}
			});
		}
		return out;
	}

	/** Every earlier {@code lineage} of {@code f} in the schemes repository's history (newest first). */
	static List<JsonNode> historicalLineages(Path f, Path repo) {
		List<JsonNode> out = new ArrayList<>();
		try {
			Path real = repo.toRealPath();
			Path rel = real.relativize(f.toRealPath());
			List<String> log = git(real, "log", "--follow", "--format=%H %n", "--name-only", "--", rel.toString());
			// Pairs: commit line, blank, path line (the path at that commit, renames followed).
			String commit = null;
			List<String[]> versions = new ArrayList<>();
			for (String l : log) {
				if (l.isBlank()) continue;
				if (l.matches("^[0-9a-f]{40} ?$")) commit = l.strip();
				else if (commit != null) {
					versions.add(new String[] { commit, l.strip() });
					commit = null;
				}
			}
			for (String[] v : versions) {
				List<String> body = git(real, "show", v[0] + ":" + v[1]);
				if (body.isEmpty()) continue;
				try {
					JsonNode r = MAPPER.readTree(String.join("\n", body));
					JsonNode l = r.get("lineage");
					if (l != null && !l.isNull()) out.add(l);
				} catch (RuntimeException e) {
					// not JSON at that commit (deleted / LFS pointer): skip
				}
			}
		} catch (IOException | InterruptedException e) {
			log.warn("  no history for {}: {}", f.getFileName(), e.toString());
		}
		return out;
	}

	private static List<String> git(Path dir, String... args) throws IOException, InterruptedException {
		List<String> cmd = new ArrayList<>();
		cmd.add("git");
		cmd.add("-C");
		cmd.add(dir.toString());
		cmd.addAll(List.of(args));
		Process p = new ProcessBuilder(cmd).redirectError(ProcessBuilder.Redirect.DISCARD).start();
		byte[] bytes = p.getInputStream().readAllBytes();
		p.waitFor();
		if (p.exitValue() != 0) return List.of();
		return List.of(new String(bytes, StandardCharsets.UTF_8).split("\n", -1));
	}

	/**
	 * {@code lineage} with every legacy stem Atom ({@code AxBxC-rR-note-hash7}) replaced by the pin
	 * {@code AxBxC@hash7} when that pin resolves; {@code null} when no stem was pinned.
	 */
	static JsonNode pinStems(JsonNode lineage, LineageReplayer replayer) {
		AtomicInteger k = new AtomicInteger();
		JsonNode out = rewriteAtoms(lineage, ref -> {
			Matcher m = STEM.matcher(ref);
			if (!m.matches()) return null;
			String pin = m.group(1) + "x" + m.group(2) + "x" + m.group(3) + "@" + m.group(4);
			if (!replayer.classifyLeaf(pin).cls().resolves()) return null;
			k.incrementAndGet();
			return pin;
		});
		return k.get() == 0 ? null : out;
	}

	/**
	 * One-at-a-time same-rank substitutions of {@code lineage}'s exact refs: every Atom {@code shape@hash} (and
	 * every {@code innerPins} block) is swapped for each other catalog file at the same native shape and rank.
	 */
	static List<JsonNode> substitutions(JsonNode lineage, LineageReplayer replayer, Path self) {
		return substitutions(lineage, replayer, self, true);
	}

	/** {@link #substitutions(JsonNode, LineageReplayer, Path)}; joint swaps only when {@code combos}. */
	static List<JsonNode> substitutions(JsonNode lineage, LineageReplayer replayer, Path self, boolean combos) {
		List<String> refs = new ArrayList<>();
		collectRefs(lineage, refs);
		Map<String, List<String>> alts = new LinkedHashMap<>();
		for (String ref : new LinkedHashSet<>(refs)) {
			LineageReplayer.LeafResolution lr = replayer.classifyLeaf(ref, self);
			int[] sh = lr.shape();
			if (sh == null) continue;
			int rank;
			String own;
			try {
				Path leafFile = switch (lr.cls()) {
					case PINNED -> lr.pinned().path();
					case PINNED_STUB -> lr.stubFile();
					case SHAPE_BEST, LEGACY_SHAPE_BEST -> replayer.resolveShapeWithSource(sh[0], sh[1], sh[2]).source();
					default -> null;
				};
				if (leafFile == null) continue;
				JsonNode lr2 = SchemeIO.parseJson(leafFile.toFile());
				rank = lr2.path("m").asInt(-1);
				own = SchemeIO.readHash(lr2);
			} catch (Exception e) {
				continue;
			}
			List<String> cands = new ArrayList<>();
			for (Path c : replayer.lookup().findFiles(sh[0], sh[1], sh[2])) {
				try {
					if (c.toAbsolutePath().normalize().equals(self.toAbsolutePath().normalize())) continue;
					JsonNode cr = SchemeIO.parseJson(c.toFile());
					JsonNode cn = cr.path("n");
					if (cn.path(0).asInt() != sh[0] || cn.path(1).asInt() != sh[1] || cn.path(2).asInt() != sh[2]) continue;
					if (cr.path("m").asInt(-2) != rank) continue;
					String h = SchemeIO.readHash(cr);
					if (h == null) h = SchemeIO.isStub(cr) ? null : SchemeIO.contentHash(SchemeIO.read(cr));
					if (h == null || h.equals(own)) continue;
					cands.add(sh[0] + "x" + sh[1] + "x" + sh[2] + "@" + h);
				} catch (Exception e) {
					// unreadable candidate: skip
				}
			}
			if (!cands.isEmpty()) alts.put(ref, cands);
		}
		List<JsonNode> out = new ArrayList<>();
		for (Map.Entry<String, List<String>> e : alts.entrySet()) {
			for (String alt : e.getValue()) {
				out.add(rewriteAtoms(lineage, ref -> ref.equals(e.getKey()) ? alt : null));
			}
		}
		// Then two or more swapped together (several leaves moved since the stamp), while the product stays small.
		List<String> keys = new ArrayList<>(alts.keySet());
		long product = 1;
		for (String k : keys) product *= alts.get(k).size() + 1;
		if (combos && keys.size() >= 2 && product <= MAX_COMBOS) {
			int[] idx = new int[keys.size()];
			while (true) {
				int i = 0;
				while (i < idx.length && ++idx[i] > alts.get(keys.get(i)).size()) idx[i++] = 0;
				if (i == idx.length) break;
				int swapped = 0;
				Map<String, String> to = new java.util.HashMap<>();
				for (int j = 0; j < idx.length; j++) {
					if (idx[j] > 0) {
						swapped++;
						to.put(keys.get(j), alts.get(keys.get(j)).get(idx[j] - 1));
					}
				}
				if (swapped >= 2) out.add(rewriteAtoms(lineage, to::get));
			}
		}
		return out;
	}

	/**
	 * For each Atom of {@code lineage} pinning a stub {@code Y}: {@code Y}'s lineage inlined in its place, with one of
	 * {@code Y}'s own leaves swapped (single swaps, {@link #substitutions}). Skipped when {@code Y}'s lineage holds shared-node ids
	 * (inlining could clash with this lineage's).
	 */
	static List<JsonNode> deepSubstitutions(JsonNode lineage, LineageReplayer replayer, Path self) {
		List<String> refs = new ArrayList<>();
		collectRefs(lineage, refs);
		List<JsonNode> out = new ArrayList<>();
		for (String ref : new LinkedHashSet<>(refs)) {
			LineageReplayer.LeafResolution lr = replayer.classifyLeaf(ref, self);
			if (lr.cls() != LineageReplayer.LeafClass.PINNED_STUB) continue;
			try {
				JsonNode y = SchemeIO.parseJson(lr.stubFile().toFile());
				JsonNode yl = y.get("lineage");
				if (yl == null || yl.toString().contains("\"id\"")) continue;
				JsonNode yn = y.path("n");
				int[] sh = lr.shape();
				// The inlined subtree must build the pinned orientation: same declared shape only.
				if (yn.path(0).asInt() != sh[0] || yn.path(1).asInt() != sh[1] || yn.path(2).asInt() != sh[2]) continue;
				// Single swaps only: each candidate replays the whole outer stub.
				for (JsonNode ys : substitutions(yl, replayer, lr.stubFile(), false)) {
					out.add(replaceAtom(lineage, ref, ys));
				}
			} catch (Exception e) {
				// unreadable pinned stub: no deep candidates
			}
		}
		return out;
	}

	/** A copy of {@code node} with every Atom whose ref is {@code ref} replaced by {@code with}. */
	static JsonNode replaceAtom(JsonNode node, String ref, JsonNode with) {
		if (node == null) return null;
		if (node.isObject()) {
			if ("Atom".equals(node.path("op").asString("")) && ref.equals(node.path("ref").asString(""))) return with.deepCopy();
			ObjectNode copy = MAPPER.createObjectNode();
			for (var e : node.properties()) copy.set(e.getKey(), replaceAtom(e.getValue(), ref, with));
			return copy;
		}
		if (node.isArray()) {
			ArrayNode copy = MAPPER.createArrayNode();
			for (JsonNode c : node) copy.add(replaceAtom(c, ref, with));
			return copy;
		}
		return node;
	}

	/** {@code --deep-only}: skip the history / stem / leaf candidates. */
	static volatile boolean DEEP_ONLY = false;

	/** Cap on the joint substitutions tried per stub (each is one replay). */
	static final long MAX_COMBOS = 64;

	private static void collectRefs(JsonNode node, List<String> out) {
		if (node == null) return;
		if (node.isObject()) {
			if ("Atom".equals(node.path("op").asString("")) && node.has("ref")) {
				out.add(node.get("ref").asString());
				return;
			}
			for (var e : node.properties()) collectRefs(e.getValue(), out);
		} else if (node.isArray()) {
			for (JsonNode c : node) collectRefs(c, out);
		}
	}

	/** A copy of {@code node} with each Atom ref mapped by {@code f} (null = keep). */
	static JsonNode rewriteAtoms(JsonNode node, java.util.function.Function<String, String> f) {
		if (node == null) return null;
		if (node.isObject()) {
			ObjectNode copy = MAPPER.createObjectNode();
			boolean atom = "Atom".equals(node.path("op").asString("")) && node.has("ref");
			for (var e : node.properties()) {
				if (atom && "ref".equals(e.getKey())) {
					String to = f.apply(e.getValue().asString());
					copy.put("ref", to == null ? e.getValue().asString() : to);
				} else {
					copy.set(e.getKey(), rewriteAtoms(e.getValue(), f));
				}
			}
			return copy;
		}
		if (node.isArray()) {
			ArrayNode copy = MAPPER.createArrayNode();
			for (JsonNode c : node) copy.add(rewriteAtoms(c, f));
			return copy;
		}
		return node;
	}

	private static String arg(List<String> a, String prefix, String dflt) {
		return a.stream().filter(s -> s.startsWith(prefix)).map(s -> s.substring(prefix.length())).findFirst().orElse(dflt);
	}
}
