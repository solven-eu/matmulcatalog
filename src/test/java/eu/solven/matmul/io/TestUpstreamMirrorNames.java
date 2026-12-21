package eu.solven.matmul.io;

import static org.assertj.core.api.Assertions.assertThat;

import java.nio.file.Files;
import java.nio.file.Path;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.docs.migrate.UpstreamSchemeRepos;

/**
 * Every registered origin must have its own mirror fork. Two origins sharing a repository name
 * ({@code avivorly/matmul-explicit-schemes} and {@code aviv-stack/matmul-explicit-schemes},
 * 2026-12-16) mapped to one {@code solven-eu} fork: the second origin's pins had no declared
 * fallback, and the mirror sync only warned.
 */
public class TestUpstreamMirrorNames {

	@Test
	public void every_registered_origin_has_a_distinct_mirror() {
		// An entry declaring sameNetworkAs (a GitHub fork of another registered origin) shares that
		// origin's mirror: one fork network, so one fork serves both. Declare it only after checking.
		var registry = UpstreamRepositoryRegistry.get();
		assertThat(UpstreamSchemeRepos.ALL.stream().map(UpstreamSchemeRepos.UpstreamSchemeRepo::repo).distinct()
				.filter(r -> registry.byRepo(r).orElseThrow().sameNetworkAs() == null).map(UpstreamPin::mirrorOf))
				.doesNotHaveDuplicates();
		for (var e : registry.repositories()) {
			assertThat(e.mirror()).as(e.key()).startsWith(registry.mirrorOrg() + "/");
			if (e.sameNetworkAs() != null) {
				assertThat(e.mirror()).as(e.key() + " shares the mirror of " + e.sameNetworkAs())
						.isEqualTo(registry.byRepo(e.sameNetworkAs()).orElseThrow().mirror());
			}
		}
	}

	@Test
	public void the_sync_script_reads_the_registry_not_a_hard_coded_list() throws Exception {
		String script = Files.readString(Path.of("scripts/sync-upstream-mirrors.sh"));
		assertThat(script).contains("references/catalogs/upstream-repositories.json").contains("jq");
		// the duplicated case statement of 2026-12-16 must not come back
		for (var e : UpstreamRepositoryRegistry.get().repositories()) {
			assertThat(script).as(e.key()).doesNotContain(e.repo() + ")");
		}
	}
}
