package eu.solven.matmul.docs.verify;

import static org.assertj.core.api.Assertions.assertThat;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Set;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.catalog.SchemeResolver;
import eu.solven.matmul.io.UpstreamPin;
import eu.solven.matmul.io.UpstreamRepositoryRegistry;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

/**
 * Offline white-box guards of the monthly replay snapshot: what it selects, how it splits the work
 * between shards, and which replayed schemes it may redistribute. The licence rule is the one that
 * must never silently loosen: a scheme resting on an unlicensed repository is listed by hash only.
 */
class TestReplaySnapshot {
	private static final String COMMIT = "0123456789abcdef0123456789abcdef01234567";
	private static final String SHA = "0".repeat(64);

	@TempDir
	Path root;

	@Test
	void selects_the_best_per_format_and_axis_once_per_file() throws Exception {
		NonCubicBilinearAlgorithm strassen = SchemeIO.read(SchemeResolver
				.byHint("src/main/resources/catalog/schemes/known/section2/strassen-2x2x2_m7_a18.json"));
		Path dir = Files.createDirectories(root.resolve("known/section2"));
		SchemeIO.write(strassen, dir.resolve("a-strassen.json").toFile());
		SchemeIO.write(NonCubicBilinearAlgorithm.naive(2, 2, 2), dir.resolve("b-naive.json").toFile());
		for (String f : List.of("a-strassen.json", "b-naive.json")) {
			SchemeIO.addFields(dir.resolve(f).toFile(), java.util.Map.of("fields", List.of("F2", "F3", "Z", "Q", "R", "C")),
					true);
		}

		List<ReplaySnapshot.Selected> sel = ReplaySnapshot.selectAll(root);

		// Strassen (7) beats the naive scheme (8) on every axis it declares; the naive file is best nowhere.
		assertThat(sel).extracting(ReplaySnapshot.Selected::rel).containsExactly("known/section2/a-strassen.json");
		assertThat(sel.get(0).rank()).isEqualTo(7);
		assertThat(sel.get(0).axes()).containsExactly("F2", "F3", "Z", "ZT", "Q", "R", "C");
	}

	@Test
	void shards_partition_the_selection() throws Exception {
		List<ReplaySnapshot.Selected> all = new ArrayList<>();
		for (int i = 0; i < 40; i++) {
			int[] d = { 2 + i % 5, 3 + i % 7, 4 + i % 3 };
			all.add(new ReplaySnapshot.Selected(root.resolve("f" + i), "f" + i, d, 10 + i, List.of("Q"), List.of("Q")));
		}
		Set<String> seen = new HashSet<>();
		int total = 0;
		for (int k = 1; k <= 4; k++) {
			List<ReplaySnapshot.Selected> mine = ReplaySnapshot.shardOf(all, k, 4);
			assertThat(mine).as("shard %d/4", k).isNotEmpty();
			mine.forEach(s -> seen.add(s.rel()));
			total += mine.size();
		}
		assertThat(total).as("no file in two shards").isEqualTo(all.size());
		assertThat(seen).hasSize(all.size());
	}

	@Test
	void unlicensed_publishers_are_never_redistributed() {
		UpstreamRepositoryRegistry.Registry reg = UpstreamRepositoryRegistry.get();
		// No licence: Canli at its origin AND mirrored under Perminov's known/arhancanli/ (MIT is
		// Perminov's licence, not the author's); Shukla.
		assertThat(ReplaySnapshot.redistributable(reg,
				new UpstreamPin("arhancanli/quantavane-fmm-records", "Q", COMMIT, "records/x.mpl.bz2", SHA))).isFalse();
		assertThat(ReplaySnapshot.redistributable(reg, new UpstreamPin("dronperminov/FastMatrixMultiplication", "Q",
				COMMIT, "schemes/known/arhancanli/x.json", SHA))).isFalse();
		assertThat(ReplaySnapshot.redistributable(reg,
				new UpstreamPin("chandanshukla1989/fmm_decompositions", "Z", COMMIT, "x.json", SHA))).isFalse();
		// A licence added after the pinned commits, not reviewed yet.
		assertThat(ReplaySnapshot.redistributable(reg, new UpstreamPin(
				"ZortexHQ/fast-matrix-multiplication-certificates", "Z", COMMIT, "x.json.gz", SHA))).isFalse();
		// An unregistered repository: licence unknown.
		assertThat(ReplaySnapshot.redistributable(reg, new UpstreamPin("someone/unknown", "Z", COMMIT, "x.json", SHA)))
				.isFalse();
		// Licensed.
		assertThat(ReplaySnapshot.redistributable(reg,
				new UpstreamPin("avivorly/matmul-explicit-schemes", "Z", COMMIT, "r12/x.json", SHA))).isTrue();
		assertThat(ReplaySnapshot.redistributable(reg, new UpstreamPin("dronperminov/FastMatrixMultiplication", "ZT",
				COMMIT, "schemes/results/ZT/x.json", SHA))).isTrue();
	}

	/** The bundle is plain JSON (the workflow xz-compresses the shard once); its recorded hash is of those bytes. */
	@Test
	void bundle_holds_plain_json_hashed_as_written() throws Exception {
		Path file = root.resolve("strassen.json");
		SchemeIO.write(NonCubicBilinearAlgorithm.naive(2, 2, 2), file.toFile());
		byte[] bytes = Files.readAllBytes(file);
		ReplaySnapshot.Selected sel = new ReplaySnapshot.Selected(file, "known/section2/naive.json",
				new int[] { 2, 2, 2 }, 8, List.of("Q"), List.of("Q"));
		Path bundleDir = root.resolve("bundle");
		tools.jackson.databind.node.ObjectNode row = tools.jackson.databind.json.JsonMapper.builder().build()
				.createObjectNode();

		String rel = ReplaySnapshot.writeBundle(sel, null, null, bundleDir, row);

		assertThat(rel).isEqualTo("known/section2/naive.json");
		assertThat(Files.readAllBytes(bundleDir.resolve(rel))).isEqualTo(bytes);
		assertThat(new String(bytes, java.nio.charset.StandardCharsets.UTF_8)).startsWith("{");
		assertThat(row.path("bundle_sha256").asString()).isEqualTo(UpstreamPin.sha256(bytes));
	}
}
