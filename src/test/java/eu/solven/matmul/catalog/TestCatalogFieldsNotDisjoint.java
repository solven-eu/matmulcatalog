package eu.solven.matmul.catalog;

import static org.assertj.core.api.Assertions.assertThat;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Set;
import java.util.stream.Stream;

import org.junit.jupiter.api.Test;

import tools.jackson.core.JsonParser;
import tools.jackson.core.JsonToken;
import tools.jackson.databind.json.JsonMapper;

/**
 * {@code fields[]} (valid over) and {@code fields_not[]} (proven invalid over, {@link FieldRefutation})
 * are two registries on every scheme: they must never contradict each other. Until 2026-12-25
 * {@code fields_not} was written as a complement by some producers and left stale by others, so a
 * scheme could sit in both ({@code 14x14x14-r1750-dis09_Q}: F3 claimed and excluded).
 *
 * <p>Cheap: a streaming read of each file's top-level {@code fields} / {@code fields_not}, the
 * matrices skipped unparsed.</p>
 */
public class TestCatalogFieldsNotDisjoint {

	private static final Path SCHEMES = Path.of("src/main/resources/catalog/schemes");
	private static final JsonMapper MAPPER = JsonMapper.builder().build();

	@Test
	public void no_scheme_both_claims_and_refutes_a_field() throws IOException {
		List<Path> files;
		try (Stream<Path> walk = Files.walk(SCHEMES)) {
			files = walk.filter(p -> p.toString().endsWith(".json")).toList();
		}
		assertThat(files).as("catalog submodule checked out").hasSizeGreaterThan(1000);
		List<String> both = new ArrayList<>();
		List<String> foreign = new ArrayList<>();
		for (Path f : files) {
			Set<String>[] lists = header(f);
			Set<String> overlap = new LinkedHashSet<>(lists[0]);
			overlap.retainAll(lists[1]);
			if (!overlap.isEmpty()) both.add(SCHEMES.relativize(f) + " " + overlap);
			for (String t : lists[1]) {
				if (!FieldRefutation.UNIVERSE.contains(t)) foreign.add(SCHEMES.relativize(f) + " fields_not has " + t);
			}
		}
		assertThat(both).as("fields ∩ fields_not must be empty").isEmpty();
		assertThat(foreign).as("fields_not only names F2, F3, Z, Q, R, C").isEmpty();
	}

	/** {@code [fields, fields_not]} of one file, each empty when absent. */
	@SuppressWarnings("unchecked")
	private static Set<String>[] header(Path f) throws IOException {
		Set<String> fields = new LinkedHashSet<>(), not = new LinkedHashSet<>();
		try (JsonParser p = MAPPER.createParser(f.toFile())) {
			if (p.nextToken() != JsonToken.START_OBJECT) return new Set[] { fields, not };
			while (p.nextToken() == JsonToken.PROPERTY_NAME) {
				String name = p.currentName();
				JsonToken t = p.nextToken();
				Set<String> into = "fields".equals(name) ? fields : "fields_not".equals(name) ? not : null;
				if (into != null && t == JsonToken.START_ARRAY) {
					while (p.nextToken() != JsonToken.END_ARRAY) into.add(p.getString());
				} else {
					p.skipChildren();
				}
			}
		}
		return new Set[] { fields, not };
	}
}
