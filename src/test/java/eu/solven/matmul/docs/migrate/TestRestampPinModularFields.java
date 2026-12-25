package eu.solven.matmul.docs.migrate;

import static org.assertj.core.api.Assertions.assertThat;

import java.nio.file.Files;
import java.nio.file.Path;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.io.TestUpstreamPin;

/** The repair of Q pin stubs written before the importer kept a verified F3 (schemes#8). */
public class TestRestampPinModularFields {

	private static final String STUB = """
			{
			  "n": [2, 2, 2],
			  "m": 7,
			  "fields": ["Q", "R", "C"],
			  "scheme_type": "stub",
			  "fields_not": ["F2", "F3", "Z"]
			}
			""";

	@Test
	public void a_q_pin_stub_reducing_mod_3_is_restamped_f3(@TempDir Path dir) throws Exception {
		Path f = dir.resolve("stub.json");
		Files.writeString(f, STUB);
		String why = RestampPinModularFields.restamp(f, TestUpstreamPin.halfScaledStrassen(), true);
		assertThat(why).isEqualTo("fields [Q, R, C] → [F3, Q, R, C]");
		var root = SchemeIO.parseJson(f.toFile());
		assertThat(SchemeIO.fieldTags(root)).containsExactly("F3", "Q", "R", "C");
		assertThat(root.get("fields_not").toString()).isEqualTo("[\"F2\",\"Z\"]");
		// Idempotent: a second pass changes nothing.
		assertThat(RestampPinModularFields.restamp(f, TestUpstreamPin.halfScaledStrassen(), true)).isNull();
	}

	@Test
	public void an_f2_claim_the_bytes_do_not_support_is_dropped(@TempDir Path dir) throws Exception {
		Path f = dir.resolve("stub.json");
		Files.writeString(f, STUB.replace("\"fields\": [\"Q\"", "\"fields\": [\"F2\", \"F3\", \"Q\""));
		assertThat(RestampPinModularFields.restamp(f, TestUpstreamPin.halfScaledStrassen(), true))
				.isEqualTo("fields [F2, F3, Q, R, C] → [F3, Q, R, C]");
	}
}
