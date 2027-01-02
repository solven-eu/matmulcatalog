package eu.solven.matmul.docs.verify;

import static org.assertj.core.api.Assertions.assertThat;

import java.nio.file.Path;
import java.util.Optional;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.verifiers.LineageVerifier;
import tools.jackson.databind.JsonNode;

/**
 * A finite-field-only stub is verified with a lookup that admits its finite-field-only atoms. The stub
 * verifier used a {@code Q} lookup for every stub, which does not admit an F₃-only file, so each F₃-only
 * stub pinning an F₃-only stub read "pinned ref … no longer resolves (phantom replay)" although the file
 * was on disk: schemes#55 (2027-01-02) failed the verify step with 22 BROKEN, all F₃ concats standing on
 * F₃ projections merged mod 3.
 */
public class TestVerifyAllSchemesFiniteFieldStubs {

	/** F3⟨24,27,28⟩ 9126: ConcatCols over the F₃-only 2x24x27@4a94f3a (MergeShared mod 3). */
	private static final Path F3_STUB =
			Path.of("src/main/resources/catalog/schemes/derived/section28/24x27x28-r9126-derived-fc23d92.json");

	@Test
	public void an_f3_only_stub_on_an_f3_only_atom_verifies() throws Exception {
		assertThat(F3_STUB).as("fixture stub (renamed? pick another F3-only stub on an F3-only atom)").exists();
		JsonNode root = SchemeIO.parseJson(F3_STUB.toFile());
		assertThat(SchemeIO.fieldTags(root)).containsExactly("F3");
		Optional<Lineage.Node> lineage = SchemeIO.readLineage(root);
		assertThat(lineage).isPresent();

		LineageVerifier.Result r = VerifyAllSchemes.stubVerifierFor(root).verify(lineage.get());
		assertThat(r.certified()).as(r.detail()).isTrue();
	}
}
