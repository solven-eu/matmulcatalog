package eu.solven.matmul.docs.migrate;

import java.io.File;
import java.io.PrintWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.Map;
import java.util.Random;
import java.util.TreeMap;
import java.util.concurrent.ConcurrentLinkedQueue;
import java.util.concurrent.ForkJoinPool;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.stream.Stream;

import tools.jackson.databind.JsonNode;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.recombination.SharedFactorMerge;
import eu.solven.matmul.search.LineageReplayer;
import eu.solven.matmul.verifiers.Verifier;

/**
 * Free shared-factor merges ({@link SharedFactorMerge}) over the catalog-best derived stubs of one field in a
 * band of max dimension: the coverage sweeps build their stubs by concat/Kron and never priced those merges,
 * though two concatenated blocks read the same operand and their products can share a factor.
 *
 * <p>Only catalog-best stubs whose replay reproduces their stamped rank and hash are considered. Each is
 * replayed, compressed greedily (exact rationals for a characteristic-0 field, {@code GF(p)} for F2/F3), and
 * reported. With {@code --execute} a strict improvement is written as a stub
 * {@code MergeShared(<the stub's own lineage>)} through {@link MaterialiseMergeRecombinations#write} (the
 * {@code ProvenFields} funnel). The merge is exact by construction ({@link SharedFactorMerge#apply} checks
 * every group's slice identity in exact arithmetic); the replayed result is also spot-checked exactly over the
 * field ({@link Verifier#spotCheckFailuresOverFields}), the same gate {@code ApplyMergePlanToStubs} uses. The full
 * residual is not run: it takes hours above dim 40.
 *
 * <p>Args: {@code [--field=Q] [--min=33] [--max=48] [--sample=N] [--seed=1] [--threads=3] [--out=target/…tsv]
 * [--op=Project] [--execute]}. {@code --op} keeps only stubs whose top lineage op is that one. {@code --sample=N} stratifies by band (33–40 / 41–48) and top lineage op, {@code N} in total;
 * omitted = every candidate.
 */
public class MergeSharedOnCoverage {
	record Cand(Path file, int[] d, int m, String hash, String stratum) {}

	public static void main(String[] args) throws Exception {
		String field = "Q";
		int min = 33;
		int max = 48;
		int sample = -1;
		long seed = 1;
		int threads = 3;
		boolean execute = false;
		String out = "target/merge-coverage.tsv";
		String op = null;
		for (String a : args) {
			if (a.startsWith("--field=")) field = a.substring(8);
			else if (a.startsWith("--min=")) min = Integer.parseInt(a.substring(6));
			else if (a.startsWith("--max=")) max = Integer.parseInt(a.substring(6));
			else if (a.startsWith("--sample=")) sample = Integer.parseInt(a.substring(9));
			else if (a.startsWith("--seed=")) seed = Long.parseLong(a.substring(7));
			else if (a.startsWith("--threads=")) threads = Integer.parseInt(a.substring(10));
			else if (a.startsWith("--out=")) out = a.substring(6);
			else if (a.startsWith("--op=")) op = a.substring(5);
			else if (a.equals("--execute")) execute = true;
		}
		MaterialiseDceRecombinations.useField(field);
		final String tag = field;
		final int mod = tag.equals("F2") ? 2 : tag.equals("F3") ? 3 : 0;
		FieldAwareLookup lookup = MaterialiseDceRecombinations.CAT.resolver();
		LineageReplayer replayer = LineageReplayer.withDefaultPool(lookup);

		long t0 = System.currentTimeMillis();
		List<Cand> cands = candidates(tag, min, max);
		System.out.printf("[candidates] %d catalog-best %s stubs at max dim %d..%d (%d ms)%n", cands.size(), tag, min,
				max, System.currentTimeMillis() - t0);
		if (op != null) {
			final String want = "/" + op;
			cands = new ArrayList<>(cands.stream().filter(c -> c.stratum().endsWith(want)).toList());
			System.out.printf("[op] %d candidates with top lineage op %s%n", cands.size(), op);
		}
		if (sample > 0) cands = stratified(cands, sample, seed);
		// heaviest last, so the ETA is pessimistic early rather than late
		cands.sort((x, y) -> Long.compare(vol(x.d()), vol(y.d())));

		ConcurrentLinkedQueue<String> rows = new ConcurrentLinkedQueue<>();
		AtomicInteger done = new AtomicInteger();
		AtomicInteger improved = new AtomicInteger();
		AtomicInteger savedTotal = new AtomicInteger();
		long work = cands.stream().mapToLong(c -> vol(c.d())).sum();
		java.util.concurrent.atomic.AtomicLong workDone = new java.util.concurrent.atomic.AtomicLong();
		final boolean exec = execute;
		final List<Cand> all = cands;
		long start = System.currentTimeMillis();
		ForkJoinPool pool = new ForkJoinPool(threads);
		pool.submit(() -> all.parallelStream().forEach(c -> {
			String row;
			try {
				row = one(c, replayer, lookup, mod, tag, exec, improved, savedTotal);
			} catch (Throwable e) {
				row = String.join("\t", c.file().getFileName().toString(), dims(c.d()), c.stratum(),
						String.valueOf(c.m()), "", "", "", "ERROR " + e.getClass().getSimpleName() + ": " + e.getMessage());
			}
			rows.add(row);
			int k = done.incrementAndGet();
			long w = workDone.addAndGet(vol(c.d()));
			if (k % 10 == 0 || k == all.size()) {
				long el = System.currentTimeMillis() - start;
				long eta = w == 0 ? 0 : (long) ((double) el * (work - w) / w / 1000);
				System.out.printf("[progress] %d/%d processed (%d improved, %d products saved), %ds elapsed, ~%ds remaining (volume-weighted)%n",
						k, all.size(), improved.get(), savedTotal.get(), el / 1000, eta);
			}
		})).get();
		pool.shutdown();

		File o = new File(out);
		if (o.getParentFile() != null) o.getParentFile().mkdirs();
		try (PrintWriter w = new PrintWriter(o)) {
			w.println("file\tshape\tstratum\trank\tmerged\tsaved\tms\tnote");
			List<String> sorted = new ArrayList<>(rows);
			Collections.sort(sorted);
			sorted.forEach(w::println);
		}
		System.out.printf("[done] %d stubs, %d with a saving, %d products saved in total -> %s%n", all.size(),
				improved.get(), savedTotal.get(), o);
	}

	static String one(Cand c, LineageReplayer replayer, FieldAwareLookup lookup, int mod, String tag, boolean execute,
			AtomicInteger improved, AtomicInteger savedTotal) throws Exception {
		long t = System.currentTimeMillis();
		Lineage.Node child = SchemeIO.readLineage(c.file().toFile()).orElseThrow();
		NonCubicBilinearAlgorithm base = replayer.replay(child);
		String name = c.file().getFileName().toString();
		if (base.r != c.m() || !SchemeIO.contentHash(base).equals(c.hash())) {
			return row(c, name, "", "", t, "SKIP replay does not reproduce the stamped rank/hash");
		}
		SharedFactorMerge.Result res = SharedFactorMerge.compressWithStats(base, mod);
		int saved = res.stats().saved();
		String note = "";
		if (saved > 0) {
			improved.incrementAndGet();
			savedTotal.addAndGet(saved);
			if (execute) {
				Lineage.Node lin = Lineage.mergeShared(child, res.steps());
				NonCubicBilinearAlgorithm alg = replayer.replay(lin);
				List<String> fails = alg.r == res.alg().r ? Verifier.spotCheckFailuresOverFields(alg, List.of(tag))
						: List.of("replayed rank " + alg.r + " != " + res.alg().r);
				if (!fails.isEmpty()) {
					note = "REFUSED " + fails;
				} else {
					File w = MaterialiseMergeRecombinations.write(lookup, alg, lin, c.d(), Integer.MAX_VALUE, null);
					note = w == null ? "NOT WRITTEN (field gate)" : "WROTE " + w.getName();
				}
			}
		}
		return row(c, name, String.valueOf(res.alg().r), String.valueOf(saved), t, note);
	}

	static String row(Cand c, String name, String merged, String saved, long t, String note) {
		return String.join("\t", name, dims(c.d()), c.stratum(), String.valueOf(c.m()), merged, saved,
				String.valueOf(System.currentTimeMillis() - t), note);
	}

	static List<Cand> candidates(String tag, int min, int max) throws Exception {
		List<Cand> out = new ArrayList<>();
		for (int s = min; s <= max; s++) {
			Path dir = MaterialiseDceRecombinations.ROOT.resolve("derived").resolve("section" + s);
			if (!Files.isDirectory(dir)) continue;
			List<Path> files;
			try (Stream<Path> st = Files.list(dir)) {
				files = st.filter(p -> p.toString().endsWith(".json")).sorted().toList();
			}
			for (Path f : files) {
				JsonNode root = SchemeIO.parseJson(f.toFile());
				JsonNode n = root.path("n");
				if (n.size() != 3 || !root.has("lineage")) continue;
				boolean has = false;
				for (JsonNode x : root.path("fields")) if (x.asString("").equals(tag)) has = true;
				if (!has) continue;
				int[] d = { n.get(0).asInt(), n.get(1).asInt(), n.get(2).asInt() };
				int m = root.path("m").asInt();
				if (m != MaterialiseDceRecombinations.CAT.best(d[0], d[1], d[2])) continue;
				String op = root.path("lineage").path("op").asString("?");
				String band = Math.max(d[0], Math.max(d[1], d[2])) <= 40 ? "33-40" : "41-48";
				out.add(new Cand(f, d, m, root.path("hash").asString(""), band + "/" + op));
			}
		}
		return out;
	}

	static List<Cand> stratified(List<Cand> all, int n, long seed) {
		Map<String, List<Cand>> by = new TreeMap<>();
		for (Cand c : all) by.computeIfAbsent(c.stratum(), k -> new ArrayList<>()).add(c);
		Random rnd = new Random(seed);
		List<Cand> out = new ArrayList<>();
		int per = Math.max(1, n / by.size());
		by.forEach((k, v) -> {
			List<Cand> copy = new ArrayList<>(v);
			Collections.shuffle(copy, rnd);
			out.addAll(copy.subList(0, Math.min(per, copy.size())));
			System.out.printf("[stratum] %s: %d candidates, %d sampled%n", k, v.size(), Math.min(per, copy.size()));
		});
		return out;
	}

	static long vol(int[] d) {
		return (long) d[0] * d[1] * d[2];
	}

	static String dims(int[] d) {
		return d[0] + "x" + d[1] + "x" + d[2];
	}
}
