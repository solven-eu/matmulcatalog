package eu.solven.matmul.catalog;

import static org.assertj.core.api.Assertions.assertThat;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.stream.Stream;

import org.junit.jupiter.api.Test;

import tools.jackson.core.JsonParser;
import tools.jackson.core.JsonToken;
import tools.jackson.databind.json.JsonMapper;

/**
 * {@code upstream_seen}, where present, is a JSON object ({@code no_later_than}, {@code commit},
 * {@code basis}). {@code SchemeIO.putValue} stringified Map values until 2026-12-26, so 4,611 pin
 * stubs carried it as the string {@code "{no_later_than=…, commit=…, basis=…}"}, where
 * {@code StampReproductions} reads {@code upstream_seen.no_later_than} and silently found nothing.
 * Repaired by {@code FixUpstreamSeenStrings}.
 *
 * <p>Cheap: a streaming read of each file's top-level keys, the matrices skipped unparsed.</p>
 */
public class TestCatalogUpstreamSeenIsObject {

	private static final Path SCHEMES = Path.of("src/main/resources/catalog/schemes");
	private static final JsonMapper MAPPER = JsonMapper.builder().build();

	@Test
	public void upstream_seen_is_an_object_with_a_date() throws IOException {
		List<Path> files;
		try (Stream<Path> walk = Files.walk(SCHEMES)) {
			files = walk.filter(p -> p.toString().endsWith(".json")).toList();
		}
		assertThat(files).as("catalog submodule checked out").hasSizeGreaterThan(1000);
		List<String> bad = new ArrayList<>();
		int seen = 0;
		for (Path f : files) {
			try (JsonParser p = MAPPER.createParser(f.toFile())) {
				if (p.nextToken() != JsonToken.START_OBJECT) continue;
				while (p.nextToken() == JsonToken.PROPERTY_NAME) {
					String name = p.currentName();
					JsonToken t = p.nextToken();
					if ("upstream_seen".equals(name)) {
						seen++;
						if (t != JsonToken.START_OBJECT) {
							bad.add(SCHEMES.relativize(f) + " (" + t + ")");
						} else if (!hasDate(p)) {
							bad.add(SCHEMES.relativize(f) + " (no no_later_than)");
						}
						continue;
					}
					p.skipChildren();
				}
			}
		}
		assertThat(seen).as("files carrying upstream_seen").isPositive();
		assertThat(bad).as("upstream_seen must be a JSON object with no_later_than").isEmpty();
	}

	/** Consumes the object the parser stands at; true when it holds a string {@code no_later_than}. */
	private static boolean hasDate(JsonParser p) {
		boolean date = false;
		while (p.nextToken() == JsonToken.PROPERTY_NAME) {
			String k = p.currentName();
			JsonToken v = p.nextToken();
			if ("no_later_than".equals(k) && v == JsonToken.VALUE_STRING) date = true;
			p.skipChildren();
		}
		return date;
	}
}
