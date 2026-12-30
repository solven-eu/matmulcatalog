package eu.solven.matmul.catalog;

import static org.assertj.core.api.Assertions.assertThat;

import java.io.File;
import java.nio.file.Files;
import java.util.List;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.algebra.Field;

/**
 * Guards the born-stamped stub fix: a matrix-less stub written by the
 * materialiser must carry {@code fields[]} (else {@link FieldAwareLookup}
 * treats it as ABSENT — the silent-invisibility bug that hid the freshly
 * materialised ⟨5,32,32⟩=3320 and several derived cube stubs). Also pins the
 * canonical field-inclusion expansion so the {@code StampFields} /
 * materialiser / lookup copies cannot drift apart again.
 */
public class TestBornStampedStub {

	/** The single canonical expander — drift here previously left ~8k integer
	 *  schemes invisible under the F2/F3 selectors. */
	@Test
	public void inclusion_field_names_are_canonical() {
		assertThat(FieldAwareLookup.inclusionFieldNames(Field.Z))
				.containsExactly("F2", "F3", "Z", "Q", "R", "C");
		assertThat(FieldAwareLookup.inclusionFieldNames(Field.Q)).containsExactly("Q", "R", "C");
		assertThat(FieldAwareLookup.inclusionFieldNames(Field.R)).containsExactly("R", "C");
		assertThat(FieldAwareLookup.inclusionFieldNames(Field.C)).containsExactly("C");
		assertThat(FieldAwareLookup.inclusionFieldNames(Field.F2)).containsExactly("F2");
		assertThat(FieldAwareLookup.inclusionFieldNames(Field.F3)).containsExactly("F3");
	}

	@Test
	public void writeStub_with_fields_emits_fields_array(@TempDir File dir) throws Exception {
		NonCubicBilinearAlgorithm one = new NonCubicBilinearAlgorithm(
				1, 1, 1, new double[][] { { 1 } }, new double[][] { { 1 } }, new double[][] { { 1 } });
		File f = new File(dir, "stub-with-fields.json");
		SchemeIO.writeStub(one, f, new Lineage.Atom("test-leaf"),
				List.of("F2", "F3", "Z", "Q", "R", "C"));
		String json = Files.readString(f.toPath());
		assertThat(json).as("stub must carry fields[] (else invisible to the lookup)")
				.contains("\"fields\"").contains("\"Z\"").contains("\"F2\"");
		// fields[] must be readable back as field tags, not dropped.
		assertThat(SchemeIO.fieldTags(SchemeIO.parseJson(f)))
				.contains("F2", "F3", "Z", "Q", "R", "C");
	}

	/**
	 * Born right: a stub written with {@code fields[]} also carries the {@code fields_not[]} its
	 * coefficients prove ({@link FieldRefutation}) — a ½-scaled Strassen refutes Z and F2, not F3.
	 */
	@Test
	public void writeStub_stamps_the_refuted_fields(@TempDir File dir) throws Exception {
		File f = new File(dir, "half-strassen.json");
		SchemeIO.writeStub(TestFieldRefutation.scaled(2), f, new Lineage.Atom("test-leaf"), List.of("F3", "Q", "R", "C"));
		var root = SchemeIO.parseJson(f);
		assertThat(root.get("fields_not").toString()).isEqualTo("[\"F2\",\"Z\"]");
	}

	/**
	 * Born with what the coefficients prove (2026-12-26): the lineage inference intersects the
	 * leaves' fields, so one leaf claiming only Q cost ~1,000 integer compositions their Z / F2 / F3
	 * ({@code WidenProvenFields} repaired them after the fact). Given the char-0 claim, integer
	 * coefficients prove Z, F2 and F3 — no residual needed.
	 */
	@Test
	public void writeStub_adds_the_fields_integer_coefficients_prove(@TempDir File dir) throws Exception {
		File f = new File(dir, "strassen-under-q-leaves.json");
		List<String> stamped = SchemeIO.writeStub(TestFieldRefutation.scaled(1), f, new Lineage.Atom("test-leaf"),
				List.of("Q", "R", "C"));
		var root = SchemeIO.parseJson(f);
		assertThat(SchemeIO.fieldTags(root)).containsExactly("F2", "F3", "Z", "Q", "R", "C");
		assertThat(stamped).isEqualTo(SchemeIO.fieldTags(root));
		assertThat(root.get("fields_not").toString()).isEqualTo("[]");
	}

	/** A ½ in a coefficient: 2 is invertible mod 3, not mod 2 — F3 is proven, F2 and Z are refuted. */
	@Test
	public void writeStub_half_scaled_gains_f3_not_f2(@TempDir File dir) throws Exception {
		File f = new File(dir, "half-strassen-under-q-leaves.json");
		SchemeIO.writeStub(TestFieldRefutation.scaled(2), f, new Lineage.Atom("test-leaf"), List.of("Q", "R", "C"));
		var root = SchemeIO.parseJson(f);
		assertThat(SchemeIO.fieldTags(root)).containsExactly("F3", "Q", "R", "C");
		assertThat(root.get("fields_not").toString()).isEqualTo("[\"F2\",\"Z\"]");
	}

	/**
	 * No char-0 claim, no premise: the coefficients alone say nothing about Q, so the writer computes
	 * the exact char-0 residual (which it ran anyway, to stamp fields_not) and widens only when it
	 * vanishes (SchemeIO.withResidualProvenChar0, 2026-12-26: an F₂ build can land on an integer
	 * scheme). Strassen claimed [F2] is exact over Q: stamped with everything its integers prove. An
	 * F₂-only scheme keeps its [F2] claim (TestF2Closure.f2_only_claim_widened_only_when_exact_over_q).
	 */
	@Test
	public void writeStub_f2_claim_widened_only_by_the_exact_residual(@TempDir File dir) throws Exception {
		File f = new File(dir, "f2-claimed-strassen.json");
		SchemeIO.writeStub(TestFieldRefutation.scaled(1), f, new Lineage.Atom("test-leaf"), List.of("F2"));
		var root = SchemeIO.parseJson(f);
		assertThat(SchemeIO.fieldTags(root)).containsExactly("F2", "F3", "Z", "Q", "R", "C");
		assertThat(root.get("fields_not").toString()).isEqualTo("[]");
	}

	/** Widening never drops a claimed field, refuted or not: over-claims are VerifySchemes' to report. */
	@Test
	public void widening_never_removes_a_claimed_field() {
		NonCubicBilinearAlgorithm half = TestFieldRefutation.scaled(2);
		assertThat(SchemeIO.withCoefficientProvenFields(half, List.of("Z", "Q", "R", "C")))
				.containsExactly("F3", "Z", "Q", "R", "C");
		assertThat(SchemeIO.withCoefficientProvenFields(half, List.of("R", "C")))
				.as("rational coefficients + an R claim prove Q (a rational identity holds over Q iff over R)")
				.containsExactly("F3", "Q", "R", "C");
	}

	/**
	 * Field-set inference must be the set-INTERSECTION of leaves' CONTENT fields[]
	 * — never a single-field collapse or a [Z] fallback. The canonical bug:
	 * ⟨5,32,32⟩'s recombination uses the rational ⟨3,8,8⟩=145 ([F3,Q,R,C]) leaf, so
	 * the composed field is [F3,Q,R,C] — NOT [F2,F3,Z,Q,R,C]. Guards against Z/F2
	 * over-claim on rational-leaf schemes.
	 */
	@Test
	public void field_set_is_leaf_intersection_no_Z_overclaim() {
		FieldAwareLookup lk = new FieldAwareLookup(Field.Q);
		// rational leaf: no Z, no F2. (Since the 2026-12-30 sync the catalog-best ⟨3,8,8⟩ is Perminov's
		// rational 144, which is not F3-valid (fields_not F3); the F3 half of the intersection below
		// therefore pins the 145 leaf by content, as the integer cases already do.)
		assertThat(lk.bestFieldsAtShape(3, 8, 8))
				.contains("Q", "R", "C").doesNotContain("Z", "F2");
		// integer HK leaf: full chain.
		assertThat(lk.bestFieldsAtShape(2, 4, 4))
				.containsExactly("F2", "F3", "Z", "Q", "R", "C");
		// composition with a rational leaf → intersection drops Z/F2.
		assertThat(lk.fieldNamesFromLineage(
				new Lineage.ConcatCols(new Lineage.Atom("2x4x4"), new Lineage.Atom("3x8x8@9edf5b3"))))
				.containsExactly("F3", "Q", "R", "C");
		// all-integer composition → full chain. The integer leaf is pinned by content: the best
		// ⟨2,8,8⟩ is a rational scheme since Aviv Orly's 96 (2026-12-16), so a bare "2x8x8" stopped
		// being an integer leaf, and this guard must test the intersection, not the catalog-best.
		assertThat(lk.fieldNamesFromLineage(
				new Lineage.ConcatCols(new Lineage.Atom("2x4x4"), new Lineage.Atom("2x8x8@38124e8"))))
				.containsExactly("F2", "F3", "Z", "Q", "R", "C");
		// The other direction (2026-12-16): a pinned RATIONAL leaf under an integer catalog-best must
		// not borrow the best's Z. Sidebottom's ⟨4,11,16⟩=477 is [F3,Q,R,C]; Aviv Orly's 474 is integer.
		assertThat(lk.fieldNamesFromLineage(
				new Lineage.ConcatCols(new Lineage.Atom("2x4x4"), new Lineage.Atom("4x11x16@a864a67"))))
				.doesNotContain("Z", "F2").contains("Q");
		// unresolvable leaf → FLOOR to the lookup field's inclusion chain (user
		// 2026-06-13: "always at least shrink into the requested field") — a Q-build
		// resolved that leaf to a Q-valid scheme, so the composition is at least
		// Q-valid. The load-bearing part of this guard is unchanged: NO over-claim —
		// never F2/F3/Z from an unresolved leaf (possible under-claim only).
		assertThat(lk.fieldNamesFromLineage(
				new Lineage.ConcatCols(new Lineage.Atom("2x4x4"), new Lineage.Atom("99x99x99"))))
				.containsExactly("Q", "R", "C");
	}

	/**
	 * No claim no longer means no fields (2026-12-27): a field-less stub is invisible to the lookup, and the
	 * matrices are in hand, so the writer proves the fields from scratch (ProvenFields).
	 */
	@Test
	public void writeStub_without_fields_is_proven_from_scratch(@TempDir File dir) throws Exception {
		NonCubicBilinearAlgorithm one = new NonCubicBilinearAlgorithm(
				1, 1, 1, new double[][] { { 1 } }, new double[][] { { 1 } }, new double[][] { { 1 } });
		File f = new File(dir, "stub-no-fields.json");
		SchemeIO.writeStub(one, f, new Lineage.Atom("test-leaf"));
		assertThat(SchemeIO.fieldTags(SchemeIO.parseJson(f))).containsExactly("F2", "F3", "Z", "Q", "R", "C");
	}
}
