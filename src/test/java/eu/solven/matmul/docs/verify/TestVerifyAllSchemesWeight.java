package eu.solven.matmul.docs.verify;

import static org.assertj.core.api.Assertions.assertThat;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

/**
 * The verify step's ETA weights each file by {@code r·(nm+mp+np)} read from its label. Only the
 * legacy {@code _NxMxP_r} naming used to match, so after the 2026-06 rename nearly every file
 * weighed 1 and CI printed "83% by weight, ~0s remaining" two seconds into a 37-minute run: the
 * job looked hung.
 */
public class TestVerifyAllSchemesWeight {

	@Test
	public void current_filenames_are_weighted_by_shape_and_rank() {
		assertThat(VerifyAllSchemes.weightOf(Path.of("schemes/derived/section23/20x22x23-r5470-derived-86b445f.json")))
				.isEqualTo(5470L * (20 * 22 + 22 * 23 + 20 * 23));
		assertThat(VerifyAllSchemes.weightOf(Path.of("3x3x3-r23-laderman_1976-1a2b3c4.json")))
				.isEqualTo(23L * 27);
	}

	@Test
	public void legacy_filenames_still_weigh() {
		assertThat(VerifyAllSchemes.weightOf(Path.of("alphatensor-Z_2x3x3_r15_a58.json")))
				.isEqualTo(15L * (6 + 9 + 6));
	}

	@Test
	public void unlabelled_files_fall_back_to_one() {
		assertThat(VerifyAllSchemes.weightOf(Path.of("notes.json"))).isEqualTo(1L);
	}

	/** A pull request verifies only the files its list names; deleted ones are skipped. */
	@Test
	public void a_list_argument_restricts_the_files(@TempDir Path dir) throws Exception {
		Path kept = Files.writeString(dir.resolve("2x2x2-r7-strassen-0000000.json"), "{}");
		Path list = Files.writeString(dir.resolve("changed.txt"),
				kept + "\n" + dir.resolve("gone-r1.json") + "\n\nnotes.md\n");
		assertThat(VerifyAllSchemes.selectFiles(new String[] { "@" + list })).isEqualTo(List.of(kept));

		Files.writeString(list, "");
		assertThat(VerifyAllSchemes.selectFiles(new String[] { "@" + list })).isEmpty();
	}
}
