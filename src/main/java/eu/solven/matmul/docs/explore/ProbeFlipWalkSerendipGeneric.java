package eu.solven.matmul.docs.explore;

import java.io.File;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.SymmetryTransforms;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.SerendipitousBudProduct;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.search.flip.FlipGraphWalk;
import eu.solven.matmul.search.flip.FlipObjective;
import eu.solven.matmul.search.flip.FlipObjectives;
import eu.solven.matmul.search.flip.FlipScheme;
import lombok.extern.slf4j.Slf4j;

/**
 * Generic form of {@link ProbeFlipWalkSerendip202425}: walk the flip graph of one base under the DIRECT
 * serendipitous-cost objective for a given inner shape, hunting a same-rank representative whose bud profile makes
 * {@code base ⊗ˢ inner} cheaper. FMM-gap reactions where FMM's recipe {@code (⟨A⟩ − k) ⊗ ⟨B⟩ + Σ enlarged} needs buds
 * on an axis our representatives lack (2027-01-01: ⟨4,18,21⟩ and ⟨8,27,30⟩ need V-buds, our ⟨2,6,7⟩:65 and
 * ⟨4,9,10⟩:250 carry U-buds only).
 *
 * <pre>
 * args: baseFile permute(e.g. ABC-&gt;ABC) n2 m2 p2 steps seeds target label [maxRankAbove [worseAccept [coefCap]]]
 * </pre>
 *
 * A representative predicting {@code ≤ target} is written to {@code target/flip-walk-<label>-cost<c>.json}; verify it,
 * then register it as a bud base and persist the product.
 */
@Slf4j
public final class ProbeFlipWalkSerendipGeneric {
	private ProbeFlipWalkSerendipGeneric() {
	}

	public static void main(String[] args) throws Exception {
		File baseFile = new File(args[0]);
		String permute = args[1];
		int n2 = Integer.parseInt(args[2]);
		int m2 = Integer.parseInt(args[3]);
		int p2 = Integer.parseInt(args[4]);
		long steps = Long.parseLong(args[5]);
		int seeds = Integer.parseInt(args[6]);
		long target = Long.parseLong(args[7]);
		String label = args[8];
		int maxRankAbove = args.length > 9 ? Integer.parseInt(args[9]) : 0;
		double worseAccept = args.length > 10 ? Double.parseDouble(args[10]) : 0.0;
		int coefCap = args.length > 11 ? Integer.parseInt(args[11]) : 1;

		FieldAwareLookup q = new FieldAwareLookup("Q");
		NonCubicBilinearAlgorithm raw = FieldAwareLookup.readSchemeFile(baseFile).orElseThrow();
		NonCubicBilinearAlgorithm alg =
				"ABC->ABC".equals(permute) ? raw : SymmetryTransforms.permuteAxes(raw, permute);
		FlipObjective obj = FlipObjectives.serendipitous(q, n2, m2, p2);
		long seedCost = SerendipitousBudProduct.serendipitousCost(alg, q, n2, m2, p2);
		log.info("{} seed ⟨{},{},{}⟩ rank={} predicted ⊗⟨{},{},{}⟩ ≤ {} (target {})",
				label,
				alg.n,
				alg.m,
				alg.p,
				alg.r,
				n2,
				m2,
				p2,
				seedCost,
				target);
		FlipScheme seed = FlipScheme.of(alg);
		FlipGraphWalk.Result best = null;
		for (long rng = 42; rng < 42 + seeds; rng++) {
			FlipGraphWalk.Config cfg = new FlipGraphWalk.Config(steps,
					rng,
					coefCap,
					worseAccept,
					Math.max(3_000, steps / 10),
					maxRankAbove,
					Math.max(10_000, steps / 10),
					0.05,
					false);
			FlipGraphWalk.Result r = FlipGraphWalk.walk(seed, obj, cfg);
			log.info("[{} rng={}] bestCost={} (seed {})", label, rng, r.bestCost(), seedCost);
			if (best == null || r.bestCost() < best.bestCost()) {
				best = r;
			}
			if (best.bestCost() <= target) {
				break;
			}
		}
		NonCubicBilinearAlgorithm walked = best.best().toAlgorithm();
		long walkedCost = SerendipitousBudProduct.serendipitousCost(walked, q, n2, m2, p2);
		log.info("{} BEST: rank={} predicted ≤ {} (seed {}), buds {}",
				label,
				walked.r,
				walkedCost,
				seedCost,
				SerendipitousBudProduct.summarise(walked));
		if (walkedCost < seedCost) {
			new File("target").mkdirs();
			File out = new File("target/flip-walk-" + label + "-cost" + walkedCost + ".json");
			SchemeIO.write(walked, out);
			log.info("candidate written to {}", out);
		}
	}
}
