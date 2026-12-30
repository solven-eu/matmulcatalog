package eu.solven.matmul.catalog;

import static org.assertj.core.api.Assertions.assertThat;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.stream.Stream;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.search.LineageReplayer;
import tools.jackson.databind.JsonNode;

/**
 * No committed scheme is missing a field its own coefficients prove ({@link ProvenFields}): the
 * {@code fields} registry and the coefficients must not contradict each other in silence. Origin: stubs
 * rewritten by lineage-only repairs and explicit files written by {@code SchemeIO.write} carried old /
 * hard-coded claims; every heavy widening pass found hundreds of missing Z / F2 / F3 (2026-12-26/27).
 *
 * <p>Cheap: explicit files up to {@link #EXPLICIT_MAX_DIM} (with a characteristic-0 claim the proof is a
 * denominator scan; an F₂/F₃-only claim runs the exact residuals, kept small by
 * {@link #RESIDUAL_MAX_DIM}), and derived stubs up to {@link #STUB_MAX_DIM} replayed to their stamped
 * hash. The heavy shapes are the writers' job (they all stamp through {@code ProvenFields}) and
 * {@code WidenProvenFields --char0-from-claim}'s.</p>
 */
public class TestCatalogFieldsComplete {

	private static final Path SCHEMES = Path.of("src/main/resources/catalog/schemes");
	static final int EXPLICIT_MAX_DIM = 16;
	static final int RESIDUAL_MAX_DIM = 5;
	static final int STUB_MAX_DIM = 8;

	@Test
	public void no_scheme_misses_a_field_its_coefficients_prove() throws IOException {
		List<Path> files;
		try (Stream<Path> walk = Files.walk(SCHEMES)) {
			files = walk.filter(p -> p.toString().endsWith(".json")).sorted().toList();
		}
		assertThat(files).as("catalog submodule checked out").hasSizeGreaterThan(1000);
		LineageReplayer replayer = LineageReplayer.withDefaultPool(new FieldAwareLookup("Q"));
		List<String> missing = Collections.synchronizedList(new ArrayList<>());
		int[] checked = new int[2];
		files.parallelStream().forEach(f -> {
			try {
				JsonNode node = SchemeIO.parseJson(f.toFile());
				if (SchemeIO.isNonBilinear(node) || SchemeIO.isComplex(node)
						|| node.path("commutative").asBoolean(false) || !node.has("n")) {
					return;
				}
				JsonNode n = node.get("n");
				int maxDim = Math.max(n.path(0).asInt(), Math.max(n.path(1).asInt(), n.path(2).asInt()));
				List<String> claim = SchemeIO.fieldTags(node);
				if (claim.isEmpty()) return;
				boolean char0 = FieldRefutation.claimsChar0(claim);
				if (!char0 && maxDim > RESIDUAL_MAX_DIM) return;
				NonCubicBilinearAlgorithm alg;
				if (!SchemeIO.isStub(node)) {
					if (maxDim > EXPLICIT_MAX_DIM) return;
					alg = SchemeIO.read(node);
					synchronized (checked) {
						checked[0]++;
					}
				} else {
					if (maxDim > STUB_MAX_DIM || eu.solven.matmul.io.UpstreamPinStubs.pinOf(node).isPresent()) return;
					String hash = SchemeIO.readHash(node);
					try {
						alg = replayer.replayFromFile(f.toFile());
					} catch (RuntimeException e) {
						return; // drift / unreplayable: other guards own it
					}
					if (hash == null || !hash.equals(SchemeIO.contentHash(alg))) return;
					synchronized (checked) {
						checked[1]++;
					}
				}
				List<String> proven = new ArrayList<>(ProvenFields.prove(alg, claim).fields());
				proven.removeAll(claim);
				if (!proven.isEmpty()) missing.add(SCHEMES.relativize(f) + " " + claim + " misses " + proven);
			} catch (IOException | RuntimeException e) {
				// unreadable files are other guards' business
			}
		});
		assertThat(checked[0]).as("explicit files checked").isGreaterThan(500);
		assertThat(checked[1]).as("stubs checked").isGreaterThan(100);
		Collections.sort(missing);
		assertThat(missing).as("fields the coefficients prove but the file does not claim").isEmpty();
	}
}
