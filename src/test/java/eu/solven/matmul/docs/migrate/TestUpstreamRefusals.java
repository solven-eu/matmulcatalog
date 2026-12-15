package eu.solven.matmul.docs.migrate;

import static org.assertj.core.api.Assertions.assertThat;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import eu.solven.matmul.docs.migrate.ImportUpstreamSchemeRepos.Candidate;

/**
 * The refusal ledger and the records-first order that let a large contribution drain over
 * several budgeted runs without gating a refused file twice.
 */
public class TestUpstreamRefusals {
	private static final String REPO = "someone/fast-mm";

	@Test
	public void a_refusal_survives_a_reload_and_binds_only_that_blob(@TempDir Path dir) throws Exception {
		Path file = dir.resolve("refusals.json");
		UpstreamRefusals ledger = UpstreamRefusals.load(file);
		assertThat(ledger.size()).isZero();
		ledger.refuse(REPO, "a/RECORD_17x17x17_m3000_Q.json", "blob1", "gate: exact=false");
		ledger.save();

		UpstreamRefusals reloaded = UpstreamRefusals.load(file);
		assertThat(reloaded.isRefused(REPO, "a/RECORD_17x17x17_m3000_Q.json", "blob1")).isTrue();
		// The author fixed the file: a new blob is tried again.
		assertThat(reloaded.isRefused(REPO, "a/RECORD_17x17x17_m3000_Q.json", "blob2")).isFalse();
		// Same path in another repository is another file.
		assertThat(reloaded.isRefused("other/repo", "a/RECORD_17x17x17_m3000_Q.json", "blob1")).isFalse();
	}

	@Test
	public void an_unknown_blob_is_never_recorded_nor_refused(@TempDir Path dir) throws Exception {
		Path file = dir.resolve("refusals.json");
		UpstreamRefusals ledger = UpstreamRefusals.load(file);
		ledger.refuse(REPO, "x.json", null, "gate");
		ledger.save();
		assertThat(ledger.isRefused(REPO, "x.json", null)).isFalse();
		assertThat(Files.exists(file)).as("nothing recorded, nothing written").isFalse();
	}

	@Test
	public void run_drops_refused_candidates_unless_retrying(@TempDir Path dir) throws Exception {
		UpstreamRefusals ledger = UpstreamRefusals.load(dir.resolve("refusals.json"));
		Candidate bad = new Candidate("RECORD_18x18x18_m3500_Q.json", 18, 18, 18, 3500, "Q", false);
		Candidate good = new Candidate("RECORD_19x19x19_m4000_Q.json", 19, 19, 19, 4000, "Q", false);
		Map<String, String> blobs = Map.of(bad.path(), "b1", good.path(), "b2");
		ledger.refuse(UpstreamSchemeRepos.ZORTEX.repo(), bad.path(), "b1", "gate");

		var run = new ImportUpstreamSchemeRepos.Run(UpstreamSchemeRepos.ZORTEX, ledger, blobs, Long.MAX_VALUE, false);
		assertThat(run.dropRefused(List.of(bad, good))).containsExactly(good);
		var retry = new ImportUpstreamSchemeRepos.Run(UpstreamSchemeRepos.ZORTEX, ledger, blobs, Long.MAX_VALUE, true);
		assertThat(retry.dropRefused(List.of(bad, good))).containsExactly(bad, good);
	}

	@Test
	public void likely_records_come_first_then_cheaper_gates() {
		Candidate worse = new Candidate("w.json", 11, 18, 28, 3276, "Q", false);   // catalog 3225: +51
		Candidate record = new Candidate("r.json", 10, 25, 31, 4541, "Q", false);  // catalog 4554: -13
		Candidate uncovered = new Candidate("u.json", 30, 30, 31, 20000, "Q", false); // catalog naive 27900
		Candidate tieSmall = new Candidate("t1.json", 12, 12, 12, 1000, "Q", false);  // catalog 1000: 0
		Candidate tieLarge = new Candidate("t2.json", 13, 13, 13, 1200, "Q", false);  // catalog 1200: 0
		Map<String, Integer> best = Map.of("w.json", 3225, "r.json", 4554, "u.json", 27900, "t1.json", 1000,
				"t2.json", 1200);
		assertThat(ImportUpstreamSchemeRepos.prioritise(List.of(worse, tieLarge, record, tieSmall, uncovered),
				c -> best.get(c.path())))
				.containsExactly(uncovered, record, tieSmall, tieLarge, worse);
	}
}
