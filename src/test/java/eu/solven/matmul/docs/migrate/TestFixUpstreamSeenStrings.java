package eu.solven.matmul.docs.migrate;

import static org.assertj.core.api.Assertions.assertThat;
import static org.assertj.core.api.Assertions.assertThatThrownBy;

import java.util.List;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.catalog.MatrixJsonFormatter;
import tools.jackson.databind.JsonNode;
import tools.jackson.databind.json.JsonMapper;
import tools.jackson.databind.node.ObjectNode;

/** {@link FixUpstreamSeenStrings}: only an unambiguous string becomes an object, in place. */
public class TestFixUpstreamSeenStrings {

	private static final JsonMapper MAPPER = JsonMapper.builder().build();
	private static final String BASIS = "committer date of the revision this file was read at: weak (self-declared, "
			+ "and the file may be older); the source declared no contribution date";
	private static final String COMMIT = "4c7404ca79fab43ea9176ea944e75ccab6023093";

	private static ObjectNode stub(String seen) {
		ObjectNode o = MAPPER.createObjectNode();
		o.put("m", 899);
		o.put("upstream_seen", seen);
		o.put("upstream_sha256", "44651392");
		return o;
	}

	@Test
	public void map_to_string_becomes_the_object_in_place() throws Exception {
		String next = FixUpstreamSeenStrings.fixed(
				stub("{no_later_than=2026-12-13, commit=" + COMMIT + ", basis=" + BASIS + "}"));
		JsonNode after = MAPPER.readTree(next);
		JsonNode seen = after.get("upstream_seen");
		assertThat(seen.isObject()).isTrue();
		assertThat(List.copyOf(seen.propertyNames())).containsExactly("no_later_than", "commit", "basis");
		assertThat(seen.get("no_later_than").asString()).isEqualTo("2026-12-13");
		assertThat(seen.get("commit").asString()).isEqualTo(COMMIT);
		assertThat(seen.get("basis").asString()).isEqualTo(BASIS);
		assertThat(List.copyOf(after.propertyNames())).containsExactly("m", "upstream_seen", "upstream_sha256");
		assertThat(next).isEqualTo(MatrixJsonFormatter.format(next));
		// Idempotent.
		assertThat(FixUpstreamSeenStrings.fixed((ObjectNode) after)).isNull();
	}

	@Test
	public void a_json_object_string_is_parsed_too() {
		JsonNode after = MAPPER.readTree(FixUpstreamSeenStrings.fixed(stub("{\"no_later_than\":\"2026-12-13\"}")));
		assertThat(after.path("upstream_seen").path("no_later_than").asString()).isEqualTo("2026-12-13");
	}

	@Test
	public void an_ambiguous_string_is_refused() {
		// An extra key, a short commit, a basis holding '=' (cannot tell where a value ends).
		for (String s : List.of("{no_later_than=2026-12-13, commit=" + COMMIT + ", basis=x, extra=y}",
				"{no_later_than=2026-12-13, commit=4c7404c, basis=x}", "2026-12-13")) {
			assertThatThrownBy(() -> FixUpstreamSeenStrings.fixed(stub(s))).as(s)
					.isInstanceOf(IllegalArgumentException.class);
		}
	}
}
