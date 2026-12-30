package eu.solven.matmul.docs.explore;

import java.io.File;

import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.recombination.KinRowReduction;
import eu.solven.matmul.search.LineageReplayer;
import eu.solven.matmul.search.RecombMerges;
import lombok.extern.slf4j.Slf4j;

/**
 * Re-plan the leaf changes of basis of a recombination stub for merges + kills ({@link KinRowReduction}).
 * Args: stub files.
 */
@Slf4j
public final class ProbeKinRowReduction {
	private ProbeKinRowReduction() {}

	public static void main(String[] args) throws Exception {
		LineageReplayer replayer = LineageReplayer.withDefaultPool(new FieldAwareLookup("Q"));
		int restarts = Integer.getInteger("restarts", 20);
		for (String f : args) {
			Lineage.Node node = SchemeIO.readLineage(new File(f)).orElseThrow();
			long t0 = System.currentTimeMillis();
			var rec = RecombMerges.unwrap(node, replayer);
			if (rec.isEmpty()) {
				log.info("{}: not a recombination", f);
				continue;
			}
			KinRowReduction.Plan p = KinRowReduction.plan(rec.get().recomb(), restarts, 1L);
			log.info("{}: plain {} → {} (merges {}, kills {}) {}ms", new File(f).getName(), p.plainRank(), p.rank(),
					p.merges(), p.kills(), System.currentTimeMillis() - t0);
		}
	}
}
