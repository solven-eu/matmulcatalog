package eu.solven.matmul.docs.explore;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.Map;
import java.util.Optional;
import java.util.concurrent.ConcurrentHashMap;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.stream.Stream;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.MatrixJsonFormatter;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.recombination.BlockSplitSearch;
import eu.solven.matmul.search.LineageReplayer;
import eu.solven.matmul.search.RecombinationPoolConfig;
import eu.solven.matmul.search.RecursiveMaterialiser;
import tools.jackson.databind.JsonNode;
import tools.jackson.databind.node.ObjectNode;

/**
 * Throwaway evidence for the "stubs everywhere" decision (2026-12-25): what changes for the search
 * engine when every explicit derived file (matrices + lineage) becomes a lineage-only stub.
 *
 * <ul>
 *   <li>{@code --convert=<schemesDir>}: in a THROWAWAY COPY of the schemes tree, replace each explicit
 *       file carrying a lineage that replays to the same content hash by a stub (matrices dropped,
 *       {@code scheme_type=stub}, full {@code hash}). Never point it at the real catalog. Run with the
 *       working directory set so that {@code src/main/resources/catalog/schemes} IS that copy (the
 *       lookup's default root), so leaves resolve inside the copy.</li>
 *   <li>{@code --shapes=NxMxP,…}: the materialize-mode composition (defaultLarge pool, findRank SOTA,
 *       improve-existing, no writes) on each shape over the default root; prints one
 *       {@code RESULT shape rank hash7 fromDisk ms} line per shape — diff two runs to compare trees.</li>
 * </ul>
 */
public final class ProbeStubMigrationEquivalence {
	private ProbeStubMigrationEquivalence() {}

	public static void main(String[] args) throws Exception {
		String convert = null;
		String verify = null;
		String shapes = null;
		int threads = 4;
		String field = "Q";
		for (String a : args) {
			if (a.startsWith("--convert=")) convert = a.substring("--convert=".length());
			else if (a.startsWith("--shapes=")) shapes = a.substring("--shapes=".length());
			else if (a.startsWith("--verify-against=")) verify = a.substring("--verify-against=".length());
			else if (a.startsWith("--threads=")) threads = Integer.parseInt(a.substring("--threads=".length()));
			else if (a.startsWith("--field=")) field = a.substring("--field=".length());
		}
		if (convert != null) convert(Path.of(convert), threads);
		if (verify != null) verifyAndRevert(Path.of(verify));
		if (shapes != null) sweep(shapes, threads, field);
	}

	// ── --convert ─────────────────────────────────────────────────────────────────────────

	private static void convert(Path schemes, int threads) throws Exception {
		Path canonical = Path.of("src/main/resources/catalog/schemes").toRealPath();
		if (!schemes.toRealPath().equals(canonical)) {
			throw new IllegalArgumentException("--convert must name the lookup's default root (cwd-relative "
					+ "src/main/resources/catalog/schemes), got " + schemes);
		}
		if (schemes.toRealPath().toString().contains("matmulcatalog-repair-schemes")
				|| schemes.toRealPath().toString().endsWith("matmulcatalog/src/main/resources/catalog/schemes")) {
			throw new IllegalArgumentException("refusing to convert what looks like a real catalog: " + schemes.toRealPath());
		}
		List<Path> files;
		try (Stream<Path> w = Files.walk(schemes)) {
			files = w.filter(p -> p.toString().endsWith(".json")).sorted().toList();
		}
		List<Path> candidates = new ArrayList<>();
		for (Path p : files) {
			JsonNode root = SchemeIO.parseJson(p.toFile());
			if (SchemeIO.isStub(root) || SchemeIO.isComplex(root) || SchemeIO.isNonBilinear(root)) continue;
			if (!root.has("lineage") || !(root.has("u") || root.has("u_sparse"))) continue;
			candidates.add(p);
		}
		System.out.printf("[convert] %d explicit files with a lineage (of %d)%n", candidates.size(), files.size());

		Map<String, FieldAwareLookup> lookups = new ConcurrentHashMap<>();
		Map<String, LineageReplayer> replayers = new ConcurrentHashMap<>();
		List<Path> same = Collections.synchronizedList(new ArrayList<>());
		List<String> differ = Collections.synchronizedList(new ArrayList<>());
		List<String> failed = Collections.synchronizedList(new ArrayList<>());
		AtomicInteger done = new AtomicInteger();
		long t0 = System.nanoTime();
		long totalWork = candidates.stream().mapToLong(p -> p.toFile().length()).sum();
		java.util.concurrent.atomic.AtomicLong doneWork = new java.util.concurrent.atomic.AtomicLong();
		ExecutorService exec = Executors.newFixedThreadPool(threads);
		List<Future<?>> fs = new ArrayList<>();
		for (Path p : candidates) {
			fs.add(exec.submit(() -> {
				try {
					JsonNode root = SchemeIO.parseJson(p.toFile());
					NonCubicBilinearAlgorithm alg = SchemeIO.read(root);
					Lineage.Node lin = SchemeIO.readLineage(root).orElseThrow();
					String tag = narrowest(SchemeIO.fieldTags(root));
					LineageReplayer rep = replayers.computeIfAbsent(tag, t -> LineageReplayer
							.withDefaultPool(lookups.computeIfAbsent(t, FieldAwareLookup::new)));
					NonCubicBilinearAlgorithm back = rep.replay(lin);
					if (back.n != alg.n || back.m != alg.m || back.p != alg.p) {
						back = back.orientAs(alg.n, alg.m, alg.p).orElse(back);
					}
					if (SchemeIO.contentHash(back).equals(SchemeIO.contentHash(alg))) same.add(p);
					else differ.add(p.getFileName() + " r=" + alg.r + " replays r=" + back.r);
				} catch (Throwable e) {
					failed.add(p.getFileName() + ": " + e);
				} finally {
					int d = done.incrementAndGet();
					long w = doneWork.addAndGet(p.toFile().length());
					if (d % 50 == 0) {
						double el = (System.nanoTime() - t0) / 1e9;
						// ETA weighted by file size (a proxy for the replay work), not by file count.
						System.out.printf("[progress] %d/%d replayed (same %d, differ %d, failed %d) %.0fs elapsed,"
								+ " ~%.0fs remaining%n", d, candidates.size(), same.size(), differ.size(), failed.size(),
								el, el * (totalWork - w) / Math.max(1, w));
					}
				}
			}));
		}
		for (Future<?> f : fs) f.get();
		exec.shutdown();
		long before = 0, after = 0;
		for (Path p : same) {
			before += p.toFile().length();
			ObjectNode root = (ObjectNode) SchemeIO.parseJson(p.toFile());
			NonCubicBilinearAlgorithm alg = SchemeIO.read(root);
			for (String k : List.of("u", "v", "w", "u_sparse", "v_sparse", "w_sparse")) root.remove(k);
			root.put("hash", SchemeIO.contentHash(alg));
			root.put("scheme_type", "stub");
			MatrixJsonFormatter.write(p.toFile(), root);
			after += p.toFile().length();
		}
		System.out.printf("[convert] stubbed %d (%.1f MB → %.1f MB), replay differs %d, replay failed %d, %.0fs%n",
				same.size(), before / 1e6, after / 1e6, differ.size(), failed.size(), (System.nanoTime() - t0) / 1e9);
		differ.stream().sorted().forEach(s -> System.out.println("[differ] " + s));
		failed.stream().sorted().forEach(s -> System.out.println("[failed] " + s));
	}

	// ── --verify-against=<original schemes dir> ──────────────────────────────────────────────

	/**
	 * In the converted tree (the default root), serve every converted stub through the lookup (replay
	 * cache disabled: {@code -Dmatmul.replay.cache=}) and revert to its explicit original each stub the
	 * lookup refuses — a stub whose replay now CROSSES OTHER STUBS in a cycle (A projects B's shape,
	 * B concatenates A's: harmless while either held matrices). Repeats until no refusal. What this
	 * reverts is what the real migration must keep explicit (or break by pinning).
	 */
	private static void verifyAndRevert(Path original) throws Exception {
		Path schemes = Path.of("src/main/resources/catalog/schemes");
		for (int round = 1;; round++) {
			FieldAwareLookup.invalidateCache();
			List<Path> converted = new ArrayList<>();
			try (Stream<Path> w = Files.walk(schemes)) {
				for (Path p : w.filter(x -> x.toString().endsWith(".json")).sorted().toList()) {
					Path orig = original.resolve(schemes.relativize(p).toString());
					if (!Files.isRegularFile(orig)) continue;
					if (SchemeIO.isStub(SchemeIO.parseJson(p.toFile())) && !SchemeIO.isStub(SchemeIO.parseJson(orig.toFile()))) {
						converted.add(p);
					}
				}
			}
			List<Path> refused = new ArrayList<>();
			long t0 = System.nanoTime();
			int i = 0;
			for (Path p : converted) {
				JsonNode root = SchemeIO.parseJson(p.toFile());
				FieldAwareLookup lookup = new FieldAwareLookup(narrowest(SchemeIO.fieldTags(root)));
				Optional<NonCubicBilinearAlgorithm> got = lookup.readScheme(p);
				if (got.isEmpty()) refused.add(p);
				if (++i % 100 == 0) {
					double el = (System.nanoTime() - t0) / 1e9;
					System.out.printf("[progress] round %d: %d/%d verified, %d refused, %.0fs elapsed, ~%.0fs remaining%n",
							round, i, converted.size(), refused.size(), el, el * (converted.size() - i) / i);
				}
			}
			System.out.printf("[verify] round %d: %d converted stubs, %d refused by the lookup%n", round,
					converted.size(), refused.size());
			if (refused.isEmpty()) return;
			for (Path p : refused) {
				Files.copy(original.resolve(schemes.relativize(p).toString()), p,
						java.nio.file.StandardCopyOption.REPLACE_EXISTING);
				System.out.println("[revert] " + schemes.relativize(p));
			}
		}
	}

	private static String narrowest(List<String> tags) {
		for (String t : List.of("Z", "Q", "R", "C", "F3", "F2")) {
			if (tags.contains(t)) return t;
		}
		return "Q";
	}

	// ── --shapes ──────────────────────────────────────────────────────────────────────────

	private static void sweep(String shapeList, int threads, String field) throws Exception {
		List<int[]> shapes = new ArrayList<>();
		for (String s : shapeList.split(",")) {
			String[] t = s.trim().split("x");
			shapes.add(new int[] { Integer.parseInt(t[0]), Integer.parseInt(t[1]), Integer.parseInt(t[2]) });
		}
		// Heaviest first, as SchemeSweep does.
		shapes.sort((a, b) -> Long.compare((long) b[0] * b[1] * b[2], (long) a[0] * a[1] * a[2]));
		long t0 = System.nanoTime();
		FieldAwareLookup lookup = new FieldAwareLookup(field);
		List<BlockSplitSearch.NamedBase> pool = BlockSplitSearch.buildPool(RecombinationPoolConfig.defaultLarge(), field);
		System.out.printf("[sweep] pool %d bases, ready in %.1fs%n", pool.size(), (System.nanoTime() - t0) / 1e9);
		java.util.concurrent.ConcurrentLinkedQueue<RecursiveMaterialiser> mats = new java.util.concurrent.ConcurrentLinkedQueue<>();
		for (int i = 0; i < threads; i++) {
			mats.add(new RecursiveMaterialiser(lookup, pool, (a, b, c) -> lookup.findRank(a, b, c), null, false, false,
					true, false, false));
		}
		ExecutorService exec = Executors.newFixedThreadPool(threads);
		List<Future<?>> fs = new ArrayList<>();
		AtomicInteger done = new AtomicInteger();
		long totalVol = shapes.stream().mapToLong(s -> (long) s[0] * s[1] * s[2]).sum();
		java.util.concurrent.atomic.AtomicLong doneVol = new java.util.concurrent.atomic.AtomicLong();
		for (int[] s : shapes) {
			fs.add(exec.submit(() -> {
				RecursiveMaterialiser mat = mats.poll();
				long s0 = System.nanoTime();
				String out;
				try {
					var r = mat.materialise(s[0], s[1], s[2]);
					out = r.isEmpty() ? "none - -"
							: r.get().alg().r + " " + SchemeIO.contentHash(r.get().alg()).substring(0, 7) + " "
									+ r.get().fromDisk();
				} catch (Throwable e) {
					out = "ERROR " + e;
				} finally {
					mats.offer(mat);
				}
				long ms = (System.nanoTime() - s0) / 1_000_000L;
				int d = done.incrementAndGet();
				long v = doneVol.addAndGet((long) s[0] * s[1] * s[2]);
				double el = (System.nanoTime() - t0) / 1e9;
				System.out.printf("RESULT %dx%dx%d %s %d%n", s[0], s[1], s[2], out, ms);
				System.out.printf("[progress] %d/%d shapes, %.0fs elapsed, ~%.0fs remaining (volume-weighted)%n", d,
						shapes.size(), el, el * (totalVol - v) / Math.max(1, v));
			}));
		}
		for (Future<?> f : fs) f.get();
		exec.shutdown();
		System.out.printf("[sweep] %d shapes in %.1fs%n", shapes.size(), (System.nanoTime() - t0) / 1e9);
		try {
			FieldAwareLookup.class.getMethod("logReplayStats").invoke(null);
		} catch (ReflectiveOperationException e) {
			// pre-2026-12-25 code: no replay cache to report
		}
		System.exit(0);
	}
}
