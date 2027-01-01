package eu.solven.matmul.docs;

import static org.assertj.core.api.Assertions.assertThat;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.EnumSet;
import java.util.List;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.SchemeIO;

/**
 * {@code VerifySchemes --check=rank} orders the files by shared lineage leaves so the replayer's bounded caches
 * hit (2027-01-01: 17,188 stubs at dim ≥ 22 took 2 h 50 min in walk order). The order is the only thing allowed to
 * change: the grouped run must report exactly the failures of the walk-order run. Crafted here: stubs over a
 * ⟨2,2,2⟩ leaf that moves under them (Strassen → Winograd, same rank: hash drift), one that also under-records its
 * rank (false claim), one that does not touch the moved leaf (honest), and an explicit file.
 */
public class TestVerifySchemesGrouping {

	private static final Path KNOWN = Path.of("src/main/resources/catalog/schemes/known/section2");

	@Test
	void grouped_rank_check_reports_the_same_failures_as_the_walk_order(@TempDir Path dir) throws Exception {
		Path rootBefore = dir.resolve("schemes");
		Files.copy(KNOWN.resolve("2x2x2-r7-strassen-db11bcc.json"), Files
				.createDirectories(rootBefore.resolve("known/section2")).resolve("2x2x2-r7-strassen-db11bcc.json"));
		FieldAwareLookup before = new FieldAwareLookup("Q", rootBefore);

		Path stubs = Files.createDirectories(dir.resolve("stubs"));
		List<Path> files = new ArrayList<>();
		Path honestOther = stub(before, stubs, "a-other.json",
				new Lineage.KronProduct(new Lineage.Atom("naive-1x2x1"), new Lineage.Atom("naive-1x1x2")), 0);
		files.add(honestOther);
		Path explicit = stubs.resolve("b-explicit.json");
		Files.copy(KNOWN.resolve("2x2x2-r7-strassen-db11bcc.json"), explicit);
		files.add(explicit);
		Path drift1 = stub(before, stubs, "c-drift.json",
				new Lineage.KronProduct(new Lineage.Atom("2x2x2"), new Lineage.Atom("naive-1x1x2")), 0);
		files.add(drift1);
		Path unrelated = stub(before, stubs, "d-other.json",
				new Lineage.KronProduct(new Lineage.Atom("naive-2x1x1"), new Lineage.Atom("naive-1x1x2")), 0);
		files.add(unrelated);
		Path drift2 = stub(before, stubs, "e-drift.json",
				new Lineage.KronProduct(new Lineage.Atom("2x2x2"), new Lineage.Atom("naive-2x1x1")), 0);
		files.add(drift2);
		Path falseClaim = stub(before, stubs, "f-false.json",
				new Lineage.KronProduct(new Lineage.Atom("2x2x2"), new Lineage.Atom("naive-1x1x2")), -1);
		files.add(falseClaim);

		// The leaf moves: same shape and rank, other matrices (a second root: the lookup index is cached per root).
		Path rootAfter = dir.resolve("schemes-after");
		Files.copy(KNOWN.resolve("2x2x2-r7-winograd_1971-511df05.json"), Files
				.createDirectories(rootAfter.resolve("known/section2")).resolve("2x2x2-r7-winograd_1971-511df05.json"));
		FieldAwareLookup after = new FieldAwareLookup("Q", rootAfter);

		List<Path> grouped = VerifySchemes.groupBySharedLeaves(files);
		assertThat(grouped).as("a permutation").containsExactlyInAnyOrderElementsOf(files);
		assertThat(grouped.subList(0, 3)).as("the three stubs on the moved ⟨2,2,2⟩ leaf are adjacent, first")
				.containsExactlyInAnyOrder(drift1, drift2, falseClaim);
		assertThat(grouped.get(grouped.size() - 1)).as("files without a lineage come last").isEqualTo(explicit);

		EnumSet<VerifySchemes.Check> rank = EnumSet.of(VerifySchemes.Check.RANK);
		VerifySchemes.Run plain = VerifySchemes.run(files, VerifySchemes.Filter.ALL, VerifySchemes.RankSample.NONE, rank, after);
		VerifySchemes.Run groupedRun = VerifySchemes.run(grouped, VerifySchemes.Filter.ALL, VerifySchemes.RankSample.NONE, rank, after);

		assertThat(groupedRun.scanned()).isEqualTo(plain.scanned()).isEqualTo(files.size());
		assertThat(groupedRun.failures()).containsExactlyInAnyOrderElementsOf(plain.failures());
		// And the crafted case has teeth: both drifts and the false claim are reported, the rest is clean.
		assertThat(plain.failures()).filteredOn(f -> f.contains("hash drift")).hasSize(3);
		assertThat(plain.failures()).anyMatch(f -> f.startsWith("f-false.json") && f.contains("false rank claim"));
		assertThat(plain.failures()).noneMatch(f -> f.startsWith("a-other") || f.startsWith("d-other")
				|| f.startsWith("b-explicit"));
	}

	@Test
	void leaf_key_puts_the_heaviest_ref_first() {
		assertThat(VerifySchemes.refVolume("10x12x9@636c3f5")).isEqualTo(1080);
		assertThat(VerifySchemes.refVolume("naive-1x1x2")).isEqualTo(2);
		assertThat(VerifySchemes.refVolume("no-shape")).isZero();
	}

	/** A stub of {@code lineage} replayed under {@code lookup}; {@code mDelta} shifts its recorded rank. */
	private static Path stub(FieldAwareLookup lookup, Path dir, String name, Lineage.Node lineage, int mDelta)
			throws Exception {
		NonCubicBilinearAlgorithm built = VerifySchemes.replayerFor(lookup).replay(lineage);
		Path f = dir.resolve(name);
		SchemeIO.writeStub(built, f.toFile(), lineage, List.of("Z", "Q", "R", "C"));
		if (mDelta != 0) {
			Files.writeString(f, Files.readString(f).replace("\"m\": " + built.r + ",", "\"m\": " + (built.r + mDelta) + ","));
		}
		return f;
	}
}
