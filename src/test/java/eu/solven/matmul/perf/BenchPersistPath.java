package eu.solven.matmul.perf;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;

import org.junit.jupiter.api.Tag;
import org.junit.jupiter.api.Test;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.Compose;
import eu.solven.matmul.catalog.ProvenMetrics;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.catalog.SerendipitousBudProduct;
import eu.solven.matmul.verifiers.Verifier;

/**
 * Micro-benchmark of the write-time steps a materialize sweep spends most of its CPU on (JFR 2027-01-02: 69–73% in
 * persist): content hash, proven metrics, bud classes, the exact spot check, orientations, F2/F3 residuals. Input: a
 * rational Q scheme (DPS ⟨4,4,4⟩:48, denominators 2) ⊗ naive ⟨4,4,5⟩ = ⟨16,16,20⟩:3840 (the F3 residual on ⊗ ⟨2,3,3⟩ = ⟨8,12,12⟩:864), deterministic. Prints one line
 * of millisecond timings. Run with {@code -Dgroups=benchmark}.
 */
@Tag("benchmark")
class BenchPersistPath {

	@Test
	void time_the_persist_steps() throws Exception {
		NonCubicBilinearAlgorithm dps = SchemeIO.read(Files.readString(Path.of(
				"src/main/resources/catalog/schemes/known/section4/4x4x4-r48-dumas_pernet_sedoglavic_2025-929db4e.json")));
		NonCubicBilinearAlgorithm base = Compose.kroneckerGeneral(dps, NonCubicBilinearAlgorithm.naive(2, 3, 3));
		for (int round = 0; round < 4; round++) {
			long t0 = System.nanoTime();
			NonCubicBilinearAlgorithm a = Compose.kroneckerGeneral(dps, NonCubicBilinearAlgorithm.naive(4, 4, 5));
			long t1 = System.nanoTime();
			String h = SchemeIO.contentHash(a);
			long t2 = System.nanoTime();
			Object metrics = ProvenMetrics.of(a, List.of("Q"));
			long t3 = System.nanoTime();
			int[][] ids = SerendipitousBudProduct.independentClassIds(a);
			long t4 = System.nanoTime();
			boolean ok = Verifier.passesRandomMatmulSpotCheck(a);
			long t5 = System.nanoTime();
			NonCubicBilinearAlgorithm o = a.cyclicShift().transpose().cyclicShift();
			long t6 = System.nanoTime();
			int f3 = Verifier.residualNonCubicF3(base);
			long t7 = System.nanoTime();
			System.out.printf("[bench] round %d: build %d ms, hash %d ms, metrics %d ms, buds %d ms, spot %d ms, orient %d ms,"
					+ " F3 %d ms | r=%d hash=%s ok=%s f3=%d ids=%d o=%d metrics=%s%n", round, (t1 - t0) / 1_000_000,
					(t2 - t1) / 1_000_000, (t3 - t2) / 1_000_000, (t4 - t3) / 1_000_000, (t5 - t4) / 1_000_000,
					(t6 - t5) / 1_000_000, (t7 - t6) / 1_000_000, a.r, h.substring(0, 12), ok, f3, ids[0].length, o.r,
					String.valueOf(metrics).hashCode());
		}
	}
}
