package eu.solven.matmul.docs.verify;

import static org.assertj.core.api.Assertions.assertThat;

import java.io.File;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.SchemeIO;

/**
 * A stub claims what its atoms prove ({@link VerifyLineageFieldCompat#cappedAtLineageFloor}).
 *
 * <p>2026-11-25: two stub writers stamped {@code Z} on stubs whose lineage ran through a base
 * declaring only {@code Q} — {@code MaterialiseSubstitutionProjections} from the built (integer)
 * coefficients, {@code RestampStubRanks} by keeping the old stub's fields after its bare-shape
 * leaves had moved to newly imported Q-only bases. Nothing failed locally; the PR's
 * {@code VerifySchemes --check=lineage} refused four stubs. Both writers now go through the cap
 * tested here, against a two-file catalog (no real catalog needed).</p>
 */
public class TestLineageFloorCap {

	/** Naive ⟨1,1,2⟩ (rank 2); {@code half}: the two factors of product 0 are scaled by ½ and 2. */
	private static NonCubicBilinearAlgorithm naive112(boolean half) {
		double[][] u = { { half ? 0.5 : 1, 1 } };
		double[][] v = { { half ? 2 : 1, 0 }, { 0, 1 } };
		double[][] w = { { 1, 0 }, { 0, 1 } };
		return new NonCubicBilinearAlgorithm(1, 1, 2, u, v, w);
	}

	private static FieldAwareLookup catalogWith(Path root, boolean rational) throws Exception {
		Path dir = Files.createDirectories(root.resolve("known").resolve("section2"));
		NonCubicBilinearAlgorithm alg = naive112(rational);
		File f = dir.resolve(SchemeIO.canonicalName(alg, "test")).toFile();
		SchemeIO.write(alg, f);
		SchemeIO.updateFields(f, Map.of("fields", rational ? List.of("Q", "R", "C") : List.of("F2", "F3", "Z", "Q", "R", "C"),
				"source", "test"), List.of(), true);
		return new FieldAwareLookup("Q", root);
	}

	@Test
	public void z_is_dropped_when_an_atom_declares_only_q(@TempDir Path root) throws Exception {
		FieldAwareLookup lookup = catalogWith(root, true);
		Lineage.Node leaf = new Lineage.Atom("1x1x2");
		assertThat(VerifyLineageFieldCompat.cappedAtLineageFloor(List.of("F2", "F3", "Z", "Q", "R", "C"), leaf, lookup))
				.as("F2 / F3 are not a lineage fact and stay; Z is below the atoms' floor").containsExactly("F2", "F3", "Q",
						"R", "C");
		assertThat(VerifyLineageFieldCompat.cappedAtLineageFloor(List.of("Q", "R", "C"), leaf, lookup))
				.containsExactly("Q", "R", "C");
	}

	@Test
	public void an_integer_atom_leaves_the_claim_untouched(@TempDir Path root) throws Exception {
		FieldAwareLookup lookup = catalogWith(root, false);
		List<String> all = List.of("F2", "F3", "Z", "Q", "R", "C");
		assertThat(VerifyLineageFieldCompat.cappedAtLineageFloor(all, new Lineage.Atom("1x1x2"), lookup))
				.containsExactlyElementsOf(all);
	}

	/** A one-file catalog whose ⟨1,1,2⟩ has INTEGER coefficients but declares only Q (an under-claiming leaf). */
	private static FieldAwareLookup underClaimingIntegerLeaf(Path root) throws Exception {
		Path dir = Files.createDirectories(root.resolve("known").resolve("section2"));
		NonCubicBilinearAlgorithm alg = naive112(false);
		File f = dir.resolve(SchemeIO.canonicalName(alg, "test")).toFile();
		SchemeIO.write(alg, f);
		// SchemeIO.write stamps all six from the integer coefficients (ProvenFields): the under-claim this
		// fixture needs replaces them, as a pre-funnel file carries it.
		SchemeIO.updateFields(f, Map.of("fields", List.of("Q", "R", "C"), "source", "test"),
				List.of("fields", "fields_not"), true);
		return new FieldAwareLookup("Q", root);
	}

	/**
	 * 2026-12-26: 9 derived stubs (⟨16,17,30⟩:4668, ⟨3,15,30⟩:1000, …) replay to integer coefficients
	 * while a leaf declares only Q; the check refused any stub's Z below the leaves' floor, so their
	 * proven Z was held back. A Z the stub's own replay proves (replay = recorded hash, integer
	 * coefficients, Q-validity from the floor itself) must pass; a stub whose replay is NOT what it
	 * records proves nothing.
	 */
	@Test
	public void a_stub_whose_replay_is_integer_may_claim_z_below_the_floor(@TempDir Path root, @TempDir Path out)
			throws Exception {
		FieldAwareLookup lookup = underClaimingIntegerLeaf(root);
		NonCubicBilinearAlgorithm alg = naive112(false);
		Lineage.Node lineage = new Lineage.Atom("1x1x2@" + SchemeIO.contentHash(alg).substring(0, 7));
		assertThat(lookup.inferFieldFromLineage(lineage).field()).contains(eu.solven.matmul.algebra.Field.Q);

		File stub = out.resolve("1x1x2-stub.json").toFile();
		// Born with the leaves' [Q,R,C]; writeStub adds what the integer coefficients prove.
		SchemeIO.writeStub(alg, stub, lineage, List.of("Q", "R", "C"));
		var node = SchemeIO.parseJson(stub);
		assertThat(SchemeIO.fieldTags(node)).contains("Z");
		assertThat(VerifyLineageFieldCompat.check(stub.toPath(), node, lookup))
				.as("integer replay + Q floor proves Z").isEmpty();

		// The same claim on a stub whose recorded hash is not what its lineage replays to.
		String json = Files.readString(stub.toPath()).replace(SchemeIO.contentHash(alg), "0".repeat(64));
		Files.writeString(stub.toPath(), json);
		var drifted = SchemeIO.parseJson(stub);
		assertThat(VerifyLineageFieldCompat.check(stub.toPath(), drifted, lookup))
				.as("a replay that is not the recorded scheme proves nothing about it").isPresent();
	}

	/** Rational coefficients never prove Z, stub or not: the check keeps its teeth. */
	@Test
	public void a_stub_with_a_rational_replay_claiming_z_is_refused(@TempDir Path root, @TempDir Path out)
			throws Exception {
		FieldAwareLookup lookup = catalogWith(root, true);
		NonCubicBilinearAlgorithm alg = naive112(true);
		Lineage.Node lineage = new Lineage.Atom("1x1x2@" + SchemeIO.contentHash(alg).substring(0, 7));
		File stub = out.resolve("1x1x2-half-stub.json").toFile();
		SchemeIO.writeStub(alg, stub, lineage, List.of("Q", "R", "C"));
		// fabricated Z, put on after the write: the writer drops a refuted claim (ProvenFields)
		SchemeIO.updateFields(stub, Map.of("fields", List.of("Z", "Q", "R", "C")), List.of("fields", "fields_not"), true);
		var node = SchemeIO.parseJson(stub);
		assertThat(VerifyLineageFieldCompat.check(stub.toPath(), node, lookup)).isPresent();
	}
}
