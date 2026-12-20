package eu.solven.matmul.io;

import static org.assertj.core.api.Assertions.assertThat;

import java.nio.file.Files;
import java.nio.file.Path;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.docs.migrate.UpstreamSchemeRepos;

/**
 * Every registered origin must have its own mirror fork. Two origins sharing a repository name
 * ({@code avivorly/matmul-explicit-schemes} and {@code aviv-stack/matmul-explicit-schemes},
 * 2026-12-16) mapped to one {@code solven-eu} fork, which belongs to a single fork network: the
 * second origin's pins had no working fallback, and the mirror sync only warned.
 */
public class TestUpstreamMirrorNames {

	/**
	 * Origins that are GitHub forks of another registered origin: one fork network, so one mirror
	 * serves both, and sharing it is correct. Add an origin here only after checking it is a fork.
	 */
	static final java.util.Set<String> SAME_NETWORK = java.util.Set.of(
			"weihaoyang/FastMatrixMultiplication"); // fork of dronperminov/FastMatrixMultiplication

	@Test
	public void every_registered_origin_has_a_distinct_mirror() {
		assertThat(UpstreamSchemeRepos.ALL.stream().map(UpstreamSchemeRepos.UpstreamSchemeRepo::repo).distinct()
				.filter(r -> !SAME_NETWORK.contains(r)).map(UpstreamPin::mirrorOf)).doesNotHaveDuplicates();
	}

	@Test
	public void the_sync_script_knows_every_override() throws Exception {
		String script = Files.readString(Path.of("scripts/sync-upstream-mirrors.sh"));
		UpstreamPin.MIRROR_OVERRIDES.forEach((origin, name) -> assertThat(script).contains(origin + ")")
				.contains("$MIRROR_ORG/" + name));
	}
}
