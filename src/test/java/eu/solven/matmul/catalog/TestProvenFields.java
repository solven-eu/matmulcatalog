package eu.solven.matmul.catalog;

import static org.assertj.core.api.Assertions.assertThat;

import java.io.File;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;

import org.junit.jupiter.api.BeforeAll;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import tools.jackson.databind.JsonNode;
import tools.jackson.databind.json.JsonMapper;
import tools.jackson.databind.node.ObjectNode;

/**
 * {@link ProvenFields}: the one stamp every scheme writer goes through, so a scheme is born with every
 * field its exact coefficients prove (no later widening pass). Origin: stubs rewritten by lineage-only
 * repairs ({@code RestoreStubHashes}) and explicit files written by {@code SchemeIO.write} carried the
 * old / hard-coded {@code fields} — {@code 24x24x28-r8434-943d627} stayed {@code [Q,R,C]} with integer
 * coefficients (2026-12-27).
 */
public class TestProvenFields {
	private static NonCubicBilinearAlgorithm at47;

	@BeforeAll
	static void setup() {
		at47 = new FieldAwareLookup("F2").find(4, 4, 4).orElseThrow();
	}

	@Test
	public void integer_scheme_with_no_claim_is_proven_everywhere() {
		ProvenFields.Stamp s = ProvenFields.prove(TestFieldRefutation.scaled(1), null);
		assertThat(s.fields()).containsExactly("F2", "F3", "Z", "Q", "R", "C");
		assertThat(s.fieldsNot()).isEmpty();
	}

	@Test
	public void integer_scheme_under_a_q_claim_gains_z_and_both_primes() {
		ProvenFields.Stamp s = ProvenFields.prove(TestFieldRefutation.scaled(1), List.of("Q", "R", "C"));
		assertThat(s.fields()).containsExactly("F2", "F3", "Z", "Q", "R", "C");
	}

	/** A ½: 2 is invertible mod 3, not mod 2. */
	@Test
	public void half_denominator_gives_f3_not_f2() {
		ProvenFields.Stamp s = ProvenFields.prove(TestFieldRefutation.scaled(2), null);
		assertThat(s.fields()).containsExactly("F3", "Q", "R", "C");
		assertThat(s.fieldsNot()).containsExactly("F2", "Z");
	}

	/** A ⅓: 3 ≡ 1 mod 2, so F2 holds; F3 and Z are refuted. */
	@Test
	public void third_denominator_gives_f2_not_f3() {
		ProvenFields.Stamp s = ProvenFields.prove(TestFieldRefutation.scaled(3), List.of("Q", "R", "C"));
		assertThat(s.fields()).containsExactly("F2", "Q", "R", "C");
		assertThat(s.fieldsNot()).containsExactly("F3", "Z");
	}

	/** An F₂-only scheme stays [F2]: the exact char-0 residual refutes Z, Q, R, C. */
	@Test
	public void f2_only_scheme_stays_f2_with_char0_refuted() {
		ProvenFields.Stamp s = ProvenFields.prove(at47, List.of("F2"));
		assertThat(s.fields()).containsExactly("F2");
		assertThat(s.fieldsNot()).contains("Z", "Q", "R", "C");
	}

	/** An F₂ claim on an integer char-0-exact scheme is widened by the residual (#119's rule). */
	@Test
	public void f2_claim_on_an_integer_exact_scheme_is_widened() {
		assertThat(ProvenFields.prove(TestFieldRefutation.scaled(1), List.of("F2")).fields())
				.containsExactly("F2", "F3", "Z", "Q", "R", "C");
	}

	/** A claim never exceeds the proof: a refuted claimed field is dropped (and reported). */
	@Test
	public void a_refuted_claim_is_dropped() {
		ProvenFields.Stamp s = ProvenFields.prove(TestFieldRefutation.scaled(2), List.of("Z", "Q", "R", "C"));
		assertThat(s.fields()).containsExactly("F3", "Q", "R", "C");
		assertThat(s.overclaims()).containsExactly("Z");
		assertThat(s.fieldsNot()).containsExactly("F2", "Z");
	}

	/** The explicit writer is born-stamped too (it used to write no fields at all). */
	@Test
	public void explicit_write_is_born_stamped(@TempDir File dir) throws Exception {
		File f = new File(dir, "strassen.json");
		SchemeIO.write(TestFieldRefutation.scaled(1), f);
		JsonNode root = SchemeIO.parseJson(f);
		assertThat(SchemeIO.fieldTags(root)).containsExactly("F2", "F3", "Z", "Q", "R", "C");
		assertThat(root.get("fields_not").toString()).isEqualTo("[]");

		File g = new File(dir, "half.json");
		SchemeIO.write(TestFieldRefutation.scaled(2), g, null, List.of("Q", "R", "C"));
		JsonNode h = SchemeIO.parseJson(g);
		assertThat(SchemeIO.fieldTags(h)).containsExactly("F3", "Q", "R", "C");
		assertThat(h.get("fields_not").toString()).isEqualTo("[\"F2\",\"Z\"]");
	}

	/** A writer's hard-coded {@code addFields("fields", …)} after write no longer overrides the proof. */
	@Test
	public void a_later_hard_coded_claim_does_not_override(@TempDir File dir) throws Exception {
		File f = new File(dir, "half.json");
		SchemeIO.write(TestFieldRefutation.scaled(2), f);
		SchemeIO.addFields(f, Map.of("fields", List.of("F2", "F3", "Z", "Q", "R", "C")), true);
		assertThat(SchemeIO.fieldTags(SchemeIO.parseJson(f))).containsExactly("F3", "Q", "R", "C");
	}

	/** A stub with no claim is proven from scratch (it used to be written field-less, i.e. invisible). */
	@Test
	public void stub_with_no_claim_is_proven(@TempDir File dir) throws Exception {
		File f = new File(dir, "stub.json");
		SchemeIO.writeStub(TestFieldRefutation.scaled(1), f, new Lineage.Atom("test-leaf"));
		assertThat(SchemeIO.fieldTags(SchemeIO.parseJson(f))).containsExactly("F2", "F3", "Z", "Q", "R", "C");
	}

	/** In-place stamp: fields rewritten where they stand, fields_not right after, other keys untouched. */
	@Test
	public void apply_keeps_key_order() throws Exception {
		ObjectNode root = (ObjectNode) JsonMapper.builder().build().readTree(
				"{\"lineage\":{\"op\":\"Atom\",\"ref\":\"x\"},\"n\":[2,2,2],\"m\":7,\"hash\":\"h\","
						+ "\"fields\":[\"Q\",\"R\",\"C\"],\"scheme_type\":\"stub\",\"verified\":true}");
		ProvenFields.apply(root, TestFieldRefutation.scaled(1), "t");
		List<String> keys = new ArrayList<>();
		root.properties().forEach(e -> keys.add(e.getKey()));
		assertThat(keys).containsExactly("lineage", "n", "m", "hash", "fields", "fields_not", "scheme_type", "verified");
		assertThat(SchemeIO.fieldTags(root)).containsExactly("F2", "F3", "Z", "Q", "R", "C");

		ObjectNode bare = (ObjectNode) JsonMapper.builder().build().readTree("{\"n\":[2,2,2],\"m\":7,\"hash\":\"h\",\"x\":1}");
		ProvenFields.apply(bare, TestFieldRefutation.scaled(1), "t");
		List<String> k2 = new ArrayList<>();
		bare.properties().forEach(e -> k2.add(e.getKey()));
		assertThat(k2).containsExactly("n", "m", "hash", "fields", "fields_not", "x");
	}
}
