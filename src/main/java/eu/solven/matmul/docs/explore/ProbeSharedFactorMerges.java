package eu.solven.matmul.docs.explore;

import java.io.File;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.recombination.SharedFactorMerge;
import eu.solven.matmul.search.LineageReplayer;
import lombok.extern.slf4j.Slf4j;

/**
 * How many products does shared-factor compression ({@link SharedFactorMerge}) save on a scheme
 * file — a stub (replayed) or an explicit file? Args: scheme files.
 *
 * <pre>mvn -q -ntp exec:java -Dexec.mainClass=eu.solven.matmul.docs.explore.ProbeSharedFactorMerges -Dexec.args="f1.json f2.json"</pre>
 */
@Slf4j
public final class ProbeSharedFactorMerges {
	private ProbeSharedFactorMerges() {}

	public static void main(String[] args) throws Exception {
		LineageReplayer replayer = LineageReplayer.withDefaultPool(new FieldAwareLookup("Q"));
		for (String f : args) {
			File file = new File(f);
			NonCubicBilinearAlgorithm a = SchemeIO.readLineage(file).isPresent() ? replayer.replayFromFile(file)
					: SchemeIO.read(file);
			long t0 = System.currentTimeMillis();
			SharedFactorMerge.Stats s = SharedFactorMerge.analyze(a);
			log.info("{} ⟨{},{},{}⟩ r={} → {} (saved {}; per axis U/V/W {} groups {}; rounds {}) {}ms", file.getName(), a.n,
					a.m, a.p, s.rankBefore(), s.rankAfter(), s.saved(), java.util.Arrays.toString(s.savedByAxis()),
					java.util.Arrays.toString(s.groupsMerged()), s.rounds(), System.currentTimeMillis() - t0);
		}
	}
}
