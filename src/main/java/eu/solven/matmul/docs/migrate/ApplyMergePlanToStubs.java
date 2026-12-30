package eu.solven.matmul.docs.migrate;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.stream.Stream;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.recombination.KinRowReduction;
import eu.solven.matmul.search.LineageReplayer;
import eu.solven.matmul.search.RecombMerges;
import eu.solven.matmul.verifiers.Verifier;

/**
 * Post-pass of the merge planner over the catalog's recombination stubs: each derived stub whose
 * lineage is a (DCE'd / merged) {@code Recombination} with recorded leaves keeps its base, allocation
 * and leaves; {@link KinRowReduction} re-plans the leaves' changes of basis for merged + dead products.
 * Reports how many stubs shrink and by how much; with {@code --execute} writes the shrunk scheme as a new
 * stub when it beats the catalog-best of its shape over {@code --field}.
 *
 * <p>Args: {@code [--field=Q] [--only=substring] [--max-dim=16] [--min-dim=1] [--sample=N] [--restarts=6] [--execute]}.
 * Every count is a <b>bound</b>.</p>
 */
public final class ApplyMergePlanToStubs {
	private ApplyMergePlanToStubs() {}

	public static void main(String[] args) throws Exception {
		String field = "Q";
		int maxDim = 16, minDim = 1, sample = 0, restarts = 6;
		boolean execute = false;
		String only = null;
		for (String a : args) {
			if (a.startsWith("--field=")) field = a.substring(8);
			else if (a.startsWith("--max-dim=")) maxDim = Integer.parseInt(a.substring(10));
			else if (a.startsWith("--min-dim=")) minDim = Integer.parseInt(a.substring(10));
			else if (a.startsWith("--sample=")) sample = Integer.parseInt(a.substring(9));
			else if (a.startsWith("--restarts=")) restarts = Integer.parseInt(a.substring(11));
			else if (a.startsWith("--only=")) only = a.substring(7);
			else if (a.equals("--execute")) execute = true;
		}
		MaterialiseDceRecombinations.useField(field);
		FieldAwareLookup lookup = MaterialiseDceRecombinations.CAT.resolver();
		LineageReplayer replayer = LineageReplayer.withDefaultPool(lookup);
		List<Path> files = new ArrayList<>();
		List<int[]> shapes = new ArrayList<>();
		try (Stream<Path> s = Files.walk(MaterialiseDceRecombinations.ROOT.resolve("derived"))) {
			for (Path f : (Iterable<Path>) s.filter(p -> p.toString().endsWith(".json")).sorted()::iterator) {
				if (only != null && !f.getFileName().toString().contains(only)) continue;
				var root = SchemeIO.parseJson(f.toFile());
				if (!"stub".equals(root.path("scheme_type").asString(""))) continue;
				String lc = root.path("lineage_compact").asString("");
				if (!lc.contains("R[")) continue;
				var n = root.path("n");
				int[] d = { n.get(0).asInt(), n.get(1).asInt(), n.get(2).asInt() };
				int mx = Math.max(d[0], Math.max(d[1], d[2]));
				if (mx > maxDim || mx < minDim) continue;
				files.add(f);
				shapes.add(d);
			}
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
		double total = 0, done = 0;
		for (int[] d : shapes) total += MaterialiseMergeRecombinations.work(d);
		System.out.printf("%d recombination stubs (dims %d..%d)%n", files.size(), minDim, maxDim);
		long t0 = System.currentTimeMillis();
		int shrunk = 0, savedTotal = 0, beats = 0, skipped = 0;
		java.util.TreeMap<Integer, Integer> histo = new java.util.TreeMap<>();
		for (int i = 0; i < files.size(); i++) {
			Path f = files.get(i);
			int[] d = shapes.get(i);
			done += MaterialiseMergeRecombinations.work(d);
			try {
				Lineage.Node node = SchemeIO.readLineage(f.toFile()).orElseThrow();
				var u = RecombMerges.unwrap(node, replayer);
				if (u.isEmpty()) { skipped++; continue; }
				int recorded = SchemeIO.parseJson(f.toFile()).path("m").asInt();
				KinRowReduction.Plan plan = KinRowReduction.plan(u.get().recomb(), restarts, 1L);
				int save = recorded - plan.rank();
				if (save > 0) {
					shrunk++;
					savedTotal += save;
					histo.merge(save, 1, Integer::sum);
					int best = MaterialiseDceRecombinations.CAT.best(d[0], d[1], d[2]);
					System.out.printf("  SHRINK %s %d → %d (merges %d, kills %d; catalog best %d)%n", f.getFileName(), recorded,
							plan.rank(), plan.merges(), plan.kills(), best);
					if (plan.rank() < best) {
						beats++;
						Lineage.Node lin = RecombMerges.lineage(u.get(), plan);
						NonCubicBilinearAlgorithm alg = replayer.replay(lin);
						boolean exact = alg.r == plan.rank() && Verifier.isExactNonCubic(alg);
						System.out.printf("    replayed r=%d exact=%s%n", alg.r, exact);
						if (exact && execute) MaterialiseMergeRecombinations.write(lookup, alg, lin, d, Integer.MAX_VALUE, null);
					}
				}
			} catch (RuntimeException e) {
				skipped++;
				System.out.printf("  skip %s: %s%n", f.getFileName(), e.toString());
			}
			if ((i + 1) % 20 == 0 || i + 1 == files.size()) {
				long el = System.currentTimeMillis() - t0;
				System.out.printf("[progress] %d/%d stubs, %d shrunk (−%d), %d beat the catalog, %d skipped; %ds elapsed, ~%ds remaining%n",
						i + 1, files.size(), shrunk, savedTotal, beats, skipped, el / 1000,
						(long) (el * (total - done) / Math.max(done, 1) / 1000));
			}
		}
		System.out.printf("DONE: %d stubs, %d shrunk, %d products saved, histogram (saved→stubs) %s, %d beat the catalog%n",
				files.size(), shrunk, savedTotal, histo, beats);
	}

	static String fmt(int[] d) {
		return Arrays.toString(d);
	}
}
