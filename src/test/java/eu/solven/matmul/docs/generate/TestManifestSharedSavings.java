package eu.solven.matmul.docs.generate;

import static org.assertj.core.api.Assertions.assertThat;

import java.io.File;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.stream.Stream;

import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.docs.VerifySchemes;
import eu.solven.matmul.search.LineageReplayer;
import tools.jackson.databind.JsonNode;

/**
 * The manifest's {@code shared_savings} is what the shared-factor merges of a stub's own lineage saved: the
 * rank of the scheme under its {@code MergeShared} layers minus the stub's rank. Checked against a replay of
 * both sides on small merged stubs (schemes#35/#36), so the count read from the lineage record cannot drift
 * from what the merges do. A stub without merges reports 0 (the manifest then omits the key).
 */
public class TestManifestSharedSavings {

	static File stub(String section, String prefix) throws Exception {
		try (Stream<Path> s = Files.list(Path.of("src/main/resources/catalog/schemes/derived", section))) {
			return s.filter(f -> f.getFileName().toString().startsWith(prefix)).findFirst().orElseThrow().toFile();
		}
	}

	@ParameterizedTest(name = "{1}")
	@CsvSource({ "section11, 5x7x11-r276-derived_merge-", "section13, 5x7x13-r322-derived_merge-" })
	public void shared_savings_is_the_rank_the_merges_removed(String section, String prefix) throws Exception {
		File f = stub(section, prefix);
		JsonNode root = SchemeIO.parseJson(f);
		int savings = GenerateCatalogManifest.sharedSavings(root);
		assertThat(savings).as("a merged stub saves products").isPositive();

		Lineage.Node node = SchemeIO.readLineage(root).orElseThrow();
		assertThat(savings).isEqualTo(Lineage.mergeSharedSavings(node));
		Lineage.Node unmerged = node;
		while (unmerged instanceof Lineage.MergeShared ms) unmerged = ms.child();
		assertThat(unmerged).as("the merges sit at the root of these stubs").isNotSameAs(node);

		LineageReplayer replayer = VerifySchemes.replayerFor(VerifySchemes.lookupFor(root, new FieldAwareLookup("Q")));
		NonCubicBilinearAlgorithm merged = replayer.replay(node);
		NonCubicBilinearAlgorithm before = replayer.replay(unmerged);
		assertThat(merged.r).isEqualTo(root.get("m").asInt());
		assertThat(before.r - merged.r).as("rank before the merges − rank after").isEqualTo(savings);
	}

	@ParameterizedTest(name = "{1}")
	@CsvSource({ "section11, 5x7x11-" })
	public void a_stub_without_merges_saves_nothing(String section, String prefix) throws Exception {
		try (Stream<Path> s = Files.list(Path.of("src/main/resources/catalog/schemes/derived", section))) {
			File f = s.filter(p -> p.getFileName().toString().startsWith(prefix)
					&& !p.getFileName().toString().contains("merge")).findFirst().orElseThrow().toFile();
			assertThat(GenerateCatalogManifest.sharedSavings(SchemeIO.parseJson(f))).isZero();
		}
	}
}
