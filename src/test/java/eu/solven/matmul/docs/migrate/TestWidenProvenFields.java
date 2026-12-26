package eu.solven.matmul.docs.migrate;

import static org.assertj.core.api.Assertions.assertThat;

import java.io.File;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.MatrixJsonFormatter;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.catalog.TestFieldRefutation;
import eu.solven.matmul.verifiers.TestVerifierFpHugeDenominators;
import tools.jackson.databind.JsonNode;
import tools.jackson.databind.json.JsonMapper;
import tools.jackson.databind.node.ObjectNode;

/**
 * {@link WidenProvenFields}: a field joins {@code fields[]} only when the exact coefficients prove
 * it, never one in {@code fields_not}, and only the {@code fields} key changes.
 */
public class TestWidenProvenFields {

	private static final JsonMapper MAPPER = JsonMapper.builder().build();
	private static final StampFieldsNot.Context CTX = new StampFieldsNot.Context(16, "never", false);

	private static ObjectNode stamped(Path dir, NonCubicBilinearAlgorithm alg, List<String> fields,
			List<String> fieldsNot) throws Exception {
		File f = dir.resolve("s.json").toFile();
		SchemeIO.write(alg, f);
		ObjectNode node = (ObjectNode) MAPPER.readTree(Files.readString(f.toPath()));
		node.set("fields", MAPPER.valueToTree(fields));
		if (fieldsNot == null) node.remove("fields_not");
		else node.set("fields_not", MAPPER.valueToTree(fieldsNot));
		Files.writeString(f.toPath(), MatrixJsonFormatter.format(node));
		return (ObjectNode) MAPPER.readTree(Files.readString(f.toPath()));
	}

	/** The derived-stub case: an integer scheme stuck at [Q,R,C] is valid over Z, F2 and F3. */
	@Test
	public void integer_scheme_at_q_r_c_gains_f2_f3_z(@TempDir Path dir) throws Exception {
		ObjectNode node = stamped(dir, TestFieldRefutation.scaled(1), List.of("Q", "R", "C"), List.of());
		WidenProvenFields.Outcome o = WidenProvenFields.outcome(dir.resolve("s.json"), node, CTX, 0);
		assertThat(o.source()).isEqualTo(WidenProvenFields.Source.EXPLICIT);
		assertThat(o.added()).containsExactly("F2", "F3", "Z");

		String next = WidenProvenFields.withFields(node, o.added());
		JsonNode after = MAPPER.readTree(next);
		assertThat(SchemeIO.fieldTags(after)).containsExactly("F2", "F3", "Z", "Q", "R", "C");
		// Only the fields key changed, in place.
		assertThat(List.copyOf(after.propertyNames())).isEqualTo(List.copyOf(node.propertyNames()));
		assertThat(next).isEqualTo(MatrixJsonFormatter.format(next));
		// Idempotent: nothing left to widen.
		assertThat(WidenProvenFields.outcome(dir.resolve("s.json"), after, CTX, 0).source())
				.isEqualTo(WidenProvenFields.Source.NOTHING_TO_WIDEN);
	}

	/** 1/2 in a coefficient: F3 proven (2 is invertible mod 3), F2 and Z are not. */
	@Test
	public void half_scaled_scheme_gains_f3_only(@TempDir Path dir) throws Exception {
		ObjectNode node = stamped(dir, TestFieldRefutation.scaled(2), List.of("Q", "R", "C"), null);
		WidenProvenFields.Outcome o = WidenProvenFields.outcome(dir.resolve("s.json"), node, CTX, 0);
		assertThat(o.added()).containsExactly("F3");
	}

	/** A refuted field is never reconsidered, whatever the coefficients say. */
	@Test
	public void a_field_in_fields_not_is_never_added(@TempDir Path dir) throws Exception {
		ObjectNode node = stamped(dir, TestFieldRefutation.scaled(1), List.of("Q", "R", "C"), List.of("F3"));
		assertThat(WidenProvenFields.outcome(dir.resolve("s.json"), node, CTX, 0).added()).containsExactly("F2", "Z");
	}

	/** MetaFlip's case: a 41-digit odd denominator. F2 and F3 are proven exactly, Z is not. */
	@Test
	public void huge_odd_denominator_proves_f2(@TempDir Path dir) throws Exception {
		ObjectNode node = stamped(dir, TestVerifierFpHugeDenominators.scaledByHuge(), List.of("Q", "R", "C"), null);
		assertThat(WidenProvenFields.outcome(dir.resolve("s.json"), node, CTX, 0).added()).containsExactly("F2", "F3");
	}

	/** A broken scheme proves nothing over characteristic 0, and its residuals mod 2/3 are not zero. */
	@Test
	public void broken_scheme_gains_nothing(@TempDir Path dir) throws Exception {
		double[][][] f = TestFieldRefutation.strassen();
		f[2][0][0] = 6; // C11 gets 6·M1: wrong over Q, mod 2 and mod 3
		NonCubicBilinearAlgorithm broken = new NonCubicBilinearAlgorithm(2, 2, 2, f[0], f[1], f[2]);
		ObjectNode node = stamped(dir, broken, List.of("C"), null);
		assertThat(WidenProvenFields.outcome(dir.resolve("s.json"), node, CTX, 0).added()).isEmpty();
	}

	/** Complex / commutative schemes are out of scope. */
	@Test
	public void commutative_scheme_is_left_alone(@TempDir Path dir) throws Exception {
		ObjectNode node = stamped(dir, TestFieldRefutation.scaled(1), List.of("Q"), null);
		node.put("commutative", true);
		assertThat(WidenProvenFields.outcome(dir.resolve("s.json"), node, CTX, 0).source())
				.isEqualTo(WidenProvenFields.Source.SKIPPED_KIND);
	}

	/**
	 * The heavy-stub premise (--char0-from-claim): given the claimed char-0 validity, the denominators
	 * alone decide Z / F2 / F3 — no residual (minutes on a ⟨28..32⟩ stub).
	 */
	@Test
	public void char0_premise_reads_the_denominators_only() {
		List<String> undetermined = List.of("F2", "F3", "Z");
		assertThat(WidenProvenFields.prove(TestFieldRefutation.scaled(1), undetermined, WidenProvenFields.Source.REPLAY,
				true).added()).containsExactly("F2", "F3", "Z");
		WidenProvenFields.Outcome half = WidenProvenFields.prove(TestFieldRefutation.scaled(2), undetermined,
				WidenProvenFields.Source.REPLAY, true);
		assertThat(half.added()).containsExactly("F3");
		assertThat(half.reason()).contains("given the claimed char-0 validity");
	}

	/** The premise is for stubs only: an explicit scheme is cheap to verify and keeps the residual. */
	@Test
	public void char0_premise_never_applies_to_explicit_matrices(@TempDir Path dir) throws Exception {
		double[][][] f = TestFieldRefutation.strassen();
		f[2][0][0] = 6;
		NonCubicBilinearAlgorithm broken = new NonCubicBilinearAlgorithm(2, 2, 2, f[0], f[1], f[2]);
		ObjectNode node = stamped(dir, broken, List.of("C"), null);
		StampFieldsNot.Context ctx = new StampFieldsNot.Context(16, "never", false);
		ctx.char0FromClaim = true;
		assertThat(WidenProvenFields.outcome(dir.resolve("s.json"), node, ctx, 0).added()).isEmpty();
	}

	/** --also-fields-not: one read of the coefficients stamps both directions (½-scaled: +F3, not F2/Z). */
	@Test
	public void also_fields_not_stamps_the_refuted_fields(@TempDir Path dir) throws Exception {
		ObjectNode node = stamped(dir, TestFieldRefutation.scaled(2), List.of("Q", "R", "C"), null);
		StampFieldsNot.Context ctx = new StampFieldsNot.Context(16, "never", false);
		ctx.alsoFieldsNot = true;
		WidenProvenFields.Outcome o = WidenProvenFields.outcome(dir.resolve("s.json"), node, ctx, 0);
		assertThat(o.added()).containsExactly("F3");
		assertThat(o.fieldsNot()).containsExactly("F2", "Z");
		assertThat(o.overclaims()).isEmpty();
	}
}
