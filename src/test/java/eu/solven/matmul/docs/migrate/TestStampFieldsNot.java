package eu.solven.matmul.docs.migrate;

import static org.assertj.core.api.Assertions.assertThat;

import java.io.File;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import eu.solven.matmul.catalog.MatrixJsonFormatter;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.catalog.TestFieldRefutation;
import tools.jackson.databind.JsonNode;
import tools.jackson.databind.json.JsonMapper;
import tools.jackson.databind.node.ObjectNode;

/** {@link StampFieldsNot}: proven refutations only, only the {@code fields_not} key changes. */
public class TestStampFieldsNot {

	private static final JsonMapper MAPPER = JsonMapper.builder().build();
	private static final StampFieldsNot.Context CTX = new StampFieldsNot.Context(16, "small", false);

	/**
	 * The user-reported case (orly ⟨11,11,11⟩:863): a rational scheme with an EMPTY fields_not although
	 * its coefficients are not integers and have even denominators.
	 */
	@Test
	public void explicit_half_scaled_scheme_gets_not_Z_not_F2(@TempDir Path dir) throws Exception {
		File f = dir.resolve("s.json").toFile();
		SchemeIO.write(TestFieldRefutation.scaled(2), f);
		ObjectNode node = (ObjectNode) MAPPER.readTree(Files.readString(f.toPath()));
		node.set("fields", MAPPER.valueToTree(List.of("F3", "Q", "R", "C")));
		node.set("fields_not", MAPPER.valueToTree(List.of()));
		Files.writeString(f.toPath(), MatrixJsonFormatter.format(node));

		node = (ObjectNode) MAPPER.readTree(Files.readString(f.toPath()));
		StampFieldsNot.Outcome o = StampFieldsNot.outcome(f.toPath(), node, CTX);
		assertThat(o.source()).isEqualTo(StampFieldsNot.Source.EXPLICIT);
		assertThat(o.target()).containsExactly("F2", "Z");
		assertThat(o.overclaims()).isEmpty();

		String next = StampFieldsNot.withFieldsNot(node, o.target());
		JsonNode after = MAPPER.readTree(next);
		assertThat(after.get("fields_not").toString()).isEqualTo("[\"F2\",\"Z\"]");
		// Idempotent: the stamped file needs no further change.
		assertThat(StampFieldsNot.withFieldsNot((ObjectNode) after, o.target())).isNull();
	}

	/**
	 * A matrix-less stub above the replay cap keeps the fields_not it was born with, minus any field it
	 * claims (the 14x14x14-r1750-dis09_Q contradiction: F3 in both lists).
	 */
	@Test
	public void large_stub_without_coefficients_keeps_fields_not_minus_claims(@TempDir Path dir) throws Exception {
		String json = """
				{
				  "lineage": {"op": "Atom", "ref": "17x17x17"},
				  "n": [17, 17, 17],
				  "m": 3000,
				  "fields": ["F3", "Q", "R", "C"],
				  "fields_not": ["F2", "F3", "Z"],
				  "scheme_type": "stub"
				}
				""";
		ObjectNode node = (ObjectNode) MAPPER.readTree(json);
		StampFieldsNot.Outcome o = StampFieldsNot.outcome(dir.resolve("x.json"), node, CTX);
		assertThat(o.source()).isEqualTo(StampFieldsNot.Source.NONE_LARGE_STUB);
		assertThat(o.target()).containsExactly("F2", "Z");
		assertThat(MAPPER.readTree(StampFieldsNot.withFieldsNot(node, o.target())).get("fields_not").toString())
				.isEqualTo("[\"F2\",\"Z\"]");
	}

	/** Claiming every field leaves nothing refutable: {@code []}, inserted right after fields. */
	@Test
	public void large_stub_claiming_every_field_gets_an_empty_fields_not_after_fields(@TempDir Path dir)
			throws Exception {
		String json = """
				{
				  "lineage": {"op": "Atom", "ref": "17x17x17"},
				  "n": [17, 17, 17],
				  "m": 3000,
				  "fields": ["F2", "F3", "Z", "Q", "R", "C"],
				  "scheme_type": "stub"
				}
				""";
		ObjectNode node = (ObjectNode) MAPPER.readTree(json);
		StampFieldsNot.Outcome o = StampFieldsNot.outcome(dir.resolve("x.json"), node, CTX);
		assertThat(o.target()).isEmpty();
		String next = StampFieldsNot.withFieldsNot(node, o.target());
		assertThat(next.indexOf("\"fields_not\"")).isGreaterThan(next.indexOf("\"fields\""))
				.isLessThan(next.indexOf("\"scheme_type\""));
	}
}
