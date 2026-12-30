package eu.solven.matmul.docs.migrate;

import java.io.File;
import java.util.Arrays;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.recombination.SharedFactorMerge;
import eu.solven.matmul.search.LineageReplayer;
import eu.solven.matmul.verifiers.Verifier;

/**
 * Registers the free merges of named catalog schemes: replay the scheme, run {@link SharedFactorMerge}
 * (products sharing a factor direction whose slice has lower rank, plus zero products), and write a stub
 * {@code MergeShared(<the scheme's own lineage>)} when it beats the catalog best. The child is the scheme's
 * lineage node itself (an {@code Upstream} pin of a third-party file, or a derived stub's recipe), never a
 * by-shape ref, so the stub names exactly the matrices it was planned on. Every merge decision is recorded in
 * the node (no re-derivation at replay).
 *
 * <p>Use for the hits of the shared-products census ({@code research/SHARED_PRODUCTS_CENSUS.md}). For uneven
 * recombination stubs prefer {@link ApplyMergePlanToStubs}, which also changes the leaves' bases.
 *
 * <p>Args: {@code [--field=Q] --files=catalogRelativePath[,…] [--execute]} (paths relative to the schemes
 * root, e.g. {@code known/section22/13x19x22-r3201-orly_2026-fc9f0ac.json}).
 */
public class MergeSharedOnSchemes {
	public static void main(String[] args) throws Exception {
		String field = "Q";
		String[] files = new String[0];
		boolean execute = false;
		for (String a : args) {
			if (a.startsWith("--field=")) field = a.substring(8);
			else if (a.startsWith("--files=")) files = a.substring(8).split(",");
			else if (a.equals("--execute")) execute = true;
		}
		MaterialiseDceRecombinations.useField(field);
		FieldAwareLookup lookup = MaterialiseDceRecombinations.CAT.resolver();
		LineageReplayer replayer = LineageReplayer.withDefaultPool(lookup);
		for (String rel : files) {
			File f = MaterialiseDceRecombinations.ROOT.resolve(rel).toFile();
			var root = SchemeIO.parseJson(f);
			var n = root.path("n");
			int[] d = { n.get(0).asInt(), n.get(1).asInt(), n.get(2).asInt() };
			Lineage.Node child = SchemeIO.readLineage(f).orElseThrow(() -> new IllegalStateException("no lineage: " + rel));
			long t0 = System.currentTimeMillis();
			NonCubicBilinearAlgorithm base = replayer.replay(child);
			SharedFactorMerge.Result res = SharedFactorMerge.compressWithStats(base);
			Lineage.Node lin = Lineage.mergeShared(child, res.steps());
			int best = MaterialiseDceRecombinations.CAT.best(d[0], d[1], d[2]);
			System.out.printf("%s %s: %d → %d (saved %d; catalog best %d; %d ms)%n", rel, Arrays.toString(d), base.r,
					res.alg().r, Lineage.mergeSharedSavings(lin), best, System.currentTimeMillis() - t0);
			if (res.alg().r >= best) continue;
			NonCubicBilinearAlgorithm alg = replayer.replay(lin);
			boolean exact = alg.r == res.alg().r && Verifier.isExactNonCubic(alg);
			System.out.printf("   replayed r=%d exact=%s%n", alg.r, exact);
			if (exact && execute) MaterialiseMergeRecombinations.write(lookup, alg, lin, d, Integer.MAX_VALUE, null);
		}
	}
}
