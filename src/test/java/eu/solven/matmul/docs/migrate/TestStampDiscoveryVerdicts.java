package eu.solven.matmul.docs.migrate;

import static org.assertj.core.api.Assertions.assertThat;
import static org.assertj.core.api.Assertions.assertThatThrownBy;

import java.io.File;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Map;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import eu.solven.matmul.catalog.Compositions;
import eu.solven.matmul.catalog.SchemeIO;
import tools.jackson.databind.JsonNode;

public class TestStampDiscoveryVerdicts {

	@Test
	public void a_verdict_replaces_tbd_and_keeps_the_matrices(@TempDir Path dir) throws Exception {
		Path schemes = dir.resolve("schemes");
		Files.createDirectories(schemes.resolve("known/section2"));
		File f = schemes.resolve("known/section2/s.json").toFile();
		SchemeIO.write(Compositions.loadScheme("strassen-2x2x2_m7.json"), f);
		SchemeIO.addFields(f, Map.of("source", "Orly 2026", "discovery", "TBD", "discovery_note", "auto"), true);
		String hash = SchemeIO.contentHash(SchemeIO.read(f));

		Path tsv = dir.resolve("audit.tsv");
		Files.writeString(tsv, "# audit\nfile\tdiscovery\tattribution_for_rank\tdiscovery_note\tevidence\n"
				+ "known/section2/s.json\tfalse\tStrassen 1969\tre-discovery\tFMM 7\n");
		StampDiscoveryVerdicts.main(new String[] { "--tsv=" + tsv, "--source=Orly 2026", "--schemes-root=" + schemes,
				"--execute" });

		JsonNode back = SchemeIO.parseJson(f);
		assertThat(back.path("discovery").isBoolean()).isTrue();
		assertThat(back.path("discovery").asBoolean()).isFalse();
		assertThat(back.path("attribution_for_rank").asString()).isEqualTo("Strassen 1969");
		assertThat(back.path("discovery_note").asString()).isEqualTo("re-discovery");
		assertThat(SchemeIO.contentHash(SchemeIO.read(f))).isEqualTo(hash);
	}

	@Test
	public void false_without_attribution_and_another_source_are_refused(@TempDir Path dir) throws Exception {
		Path tsv = dir.resolve("audit.tsv");
		Files.writeString(tsv, "file\tdiscovery\tattribution_for_rank\tdiscovery_note\nx.json\tfalse\t\tnote\n");
		assertThatThrownBy(() -> StampDiscoveryVerdicts.read(tsv)).hasMessageContaining("without attribution_for_rank");

		Path schemes = dir.resolve("schemes");
		Files.createDirectories(schemes);
		File f = schemes.resolve("s.json").toFile();
		SchemeIO.write(Compositions.loadScheme("strassen-2x2x2_m7.json"), f);
		SchemeIO.addFields(f, Map.of("source", "Strassen 1969"), true);
		Files.writeString(tsv, "file\tdiscovery\tattribution_for_rank\tdiscovery_note\ns.json\ttrue\t\tnote\n");
		assertThatThrownBy(() -> StampDiscoveryVerdicts.main(new String[] { "--tsv=" + tsv, "--source=Orly 2026",
				"--schemes-root=" + schemes })).hasMessageContaining("not 'Orly 2026'");
	}
}
