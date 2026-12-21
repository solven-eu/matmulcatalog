package eu.solven.matmul.docs.generate;

import static org.assertj.core.api.Assertions.assertThat;

import java.nio.file.Files;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.io.UpstreamRepositoryRegistry;

public class TestGenerateWiredRepositories {

	/** The committed Markdown is what the registry renders to: edit the JSON, then re-run the generator. */
	@Test
	public void wired_repositories_md_is_up_to_date() throws Exception {
		String want = GenerateWiredRepositories
				.render(UpstreamRepositoryRegistry.read(UpstreamRepositoryRegistry.FILE));
		assertThat(Files.readString(GenerateWiredRepositories.OUT))
				.as("references/WIRED_REPOSITORIES.md is stale: run GenerateWiredRepositories").isEqualTo(want);
	}

	@Test
	public void every_entry_is_rendered() throws Exception {
		String md = GenerateWiredRepositories.render(UpstreamRepositoryRegistry.get());
		for (var e : UpstreamRepositoryRegistry.get().repositories()) {
			assertThat(md).contains("| `" + e.key() + "` |").contains(e.mirror());
		}
		assertThat(md).contains("https://scholar.google.com/citations?user=yOUFwGAAAAAJ");
	}
}
