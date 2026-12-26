package eu.solven.matmul.catalog;

import static org.assertj.core.api.Assertions.assertThat;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.stream.Collectors;
import java.util.stream.Stream;

import org.junit.jupiter.api.Test;

import tools.jackson.core.JsonParser;
import tools.jackson.core.JsonToken;
import tools.jackson.databind.json.JsonMapper;

/**
 * Policy guard (user decision 2026-12-25): a scheme with a lineage is stored as a lineage-only stub, whatever its
 * size; explicit matrices are a cache rebuilt on demand. So no file under {@code schemes/derived/} may hold both
 * matrices and a {@code lineage}: such a file is either a stub waiting to be written
 * ({@code StubExplicitLineages --execute}, when the lineage rebuilds the matrices) or a false provenance claim
 * (when it does not: the matrices stay, the lineage becomes {@code lineage_unreproducible}).
 *
 * <p>1,269 such files existed on 2026-12-26 (1,073 converted, 192 lineages retired, 4 Perminov twins deleted).
 * Reads only the top-level keys of each file (streaming), so the scan stays fast.</p>
 */
class TestNoExplicitDerivedWithLineage {
	static final Path DERIVED = Path.of("src/main/resources/catalog/schemes/derived");

	/** Files allowed to keep matrices and a lineage, each with its reason. Keep it empty or tiny. */
	static final Map<String, String> EXCEPTIONS = Map.of();

	static final Set<String> MATRIX_KEYS = Set.of("u", "v", "w", "u_sparse", "v_sparse", "w_sparse");

	private static final JsonMapper MAPPER = JsonMapper.builder().build();

	@Test
	void no_derived_file_holds_matrices_and_a_lineage() throws IOException {
		assertThat(DERIVED).as("catalog submodule checked out (git submodule update --init)").isDirectory();
		List<String> offenders = new ArrayList<>();
		int scanned = 0;
		List<Path> files;
		try (Stream<Path> s = Files.walk(DERIVED)) {
			files = s.filter(p -> p.toString().endsWith(".json")).collect(Collectors.toList());
		}
		for (Path p : files) {
			scanned++;
			Set<String> keys = topLevelKeys(p);
			boolean matrices = keys.stream().anyMatch(MATRIX_KEYS::contains);
			if (matrices && keys.contains("lineage") && !EXCEPTIONS.containsKey(p.getFileName().toString())) {
				offenders.add(DERIVED.relativize(p).toString());
			}
		}
		assertThat(scanned).as("derived/ is not empty").isGreaterThan(1000);
		assertThat(offenders).as("derived files with matrices AND a lineage: convert them"
				+ " (docs.migrate.StubExplicitLineages)").isEmpty();
	}

	@Test
	void exceptions_still_exist() {
		// A stale exception would silently widen the guard.
		for (String name : EXCEPTIONS.keySet()) {
			try (Stream<Path> s = Files.walk(DERIVED)) {
				assertThat(s.anyMatch(p -> p.getFileName().toString().equals(name))).as(name).isTrue();
			} catch (IOException e) {
				throw new IllegalStateException(e);
			}
		}
	}

	/** The top-level keys of a JSON object file, values skipped. */
	static Set<String> topLevelKeys(Path p) throws IOException {
		Set<String> out = new HashSet<>();
		try (JsonParser jp = MAPPER.createParser(p.toFile())) {
			if (jp.nextToken() != JsonToken.START_OBJECT) return out;
			JsonToken t;
			while ((t = jp.nextToken()) == JsonToken.PROPERTY_NAME) {
				out.add(jp.currentName());
				jp.nextToken();
				jp.skipChildren();
			}
		}
		return out;
	}
}
