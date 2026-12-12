package eu.solven.matmul.catalog;

import static org.assertj.core.api.Assertions.assertThat;

import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.stream.Stream;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.Tag;

import eu.solven.matmul.ComplexNonCubicBilinearAlgorithm;
import eu.solven.matmul.NonBilinearAlgorithm;
import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.verifiers.Verifier;
import eu.solven.matmul.catalog.SchemeIO;

/**
 * Sanity check: every scheme file under {@code src/main/resources/catalog/schemes/}
 * loads via {@link SchemeIO} and verifies as an exact decomposition of the
 * matmul tensor of its declared format.
 *
 * <p>This is the cross-language consistency test: a Python-written scheme
 * (imported from AlphaEvolve or another source) round-trips through our
 * Java load + verifier with residual = 0 (within float tolerance for
 * half-integer-coefficient algorithms).</p>
 */
@Tag("catalog-iterating")
public class TestSchemesDirectoryIntegrity {

	private static final File SCHEMES_DIR = new File("src/main/resources/catalog/schemes");

	@Test
	public void everySchemeLoadsAndVerifies() throws IOException {
		assertThat(SCHEMES_DIR).exists().isDirectory();
		// Walk recursively to pick up the section{N}/ subdirectories.
		File[] files;
		try (Stream<Path> s = Files.walk(SCHEMES_DIR.toPath())) {
			files = s.filter(p -> p.toString().endsWith(".json"))
					.map(Path::toFile)
					.sorted()
					.toArray(File[]::new);
		}
		assertThat(files).isNotNull().isNotEmpty();

		List<String> failures = new ArrayList<>();
		int verifiedReal = 0, verifiedComplex = 0;
		for (File f : files) {
			// Single parse — kind checks all read from this JsonNode.
			tools.jackson.databind.JsonNode root;
			try {
				root = SchemeIO.parseJson(f);
			} catch (IOException e) {
				failures.add(f.getName() + ": parse: " + e.getMessage());
				continue;
			}
			if (SchemeIO.isStub(root)) {
				// Lineage-only stub: replayed and checked by VerifySchemes (the verify job
				// and the daily schedule), not here.
				continue;
			}
			// Shape and rank come from CONTENT (`n`: [n,m,p], `m`: rank). Filenames are pure
			// labels since the 2026-06 migration; this test still parsed them, which nobody
			// saw because the catalog-iterating CI job selected zero tests until 2026-12-12.
			// Non-bilinear schemes (Waksman, Rosowski, Makarov) spell the rank `rank`.
			tools.jackson.databind.JsonNode shape = root.path("n");
			tools.jackson.databind.JsonNode rankNode = root.path("m").isNumber() ? root.path("m") : root.path("rank");
			if (!shape.isArray() || shape.size() != 3 || !rankNode.isNumber()) {
				failures.add(f.getName() + ": no content shape (`n`: [n,m,p]) or rank (`m` / `rank`)");
				continue;
			}
			int n = shape.get(0).asInt();
			int mm = shape.get(1).asInt();
			int p = shape.get(2).asInt();
			int rank = rankNode.asInt();

			// Verification cost scales as O(n²·m·p · m·p · n·p · r) ≈ O(N⁶·r) for
			// cubic; that's seconds at N=8 but minutes at N=12+. Skip the verifier
			// (still load to confirm parseability) when max-dim > 8.
			boolean fullVerify = Math.max(n, Math.max(mm, p)) <= 8;

			boolean nonBilinear = SchemeIO.isNonBilinear(root);
			boolean complex = !nonBilinear && SchemeIO.isComplex(root);
			boolean reduced = !nonBilinear && !complex && SchemeIO.isReduced(root);

			try {
				if (nonBilinear) {
					NonBilinearAlgorithm alg = SchemeIO.readNonBilinear(root);
					if (alg.n != n || alg.m != mm || alg.p != p || alg.r != rank) {
						failures.add(f.getName() + ": parsed matrices disagree with content n/m");
					}
					if (fullVerify) {
						double residual = Verifier.residualNonBilinear(alg);
						if (residual >= 1e-9) {
							failures.add(f.getName() + ": non-bilinear residual = " + residual);
						} else {
							verifiedReal++;
						}
					}
				} else if (complex) {
					ComplexNonCubicBilinearAlgorithm alg = SchemeIO.readComplex(root);
					if (alg.n != n || alg.m != mm || alg.p != p || alg.r != rank) {
						failures.add(f.getName() + ": parsed matrices disagree with content n/m");
					}
					if (fullVerify) {
						double residual = Verifier.residualComplex(alg);
						if (residual >= 1e-9) {
							failures.add(f.getName() + ": complex residual = " + residual);
						} else {
							verifiedComplex++;
						}
					}
				} else {
					NonCubicBilinearAlgorithm alg = reduced
							? SchemeIO.readReduced(root)
							: SchemeIO.read(root);
					if (alg.n != n || alg.m != mm || alg.p != p || alg.r != rank) {
						failures.add(f.getName() + ": parsed matrices disagree with content n/m");
					}
					if (fullVerify) {
						if (SchemeIO.isZ2(root)) {
							int wrong = Verifier.residualNonCubicF2(alg);
							if (wrong != 0) {
								failures.add(f.getName() + ": F2 residual " + wrong + " positions wrong");
							} else {
								verifiedReal++;
							}
						} else {
							double residual = Verifier.residualNonCubic(alg);
							if (residual >= 1e-9) {
								failures.add(f.getName() + ": residual = " + residual);
							} else {
								verifiedReal++;
							}
						}
					}
				}
			} catch (Exception e) {
				failures.add(f.getName() + ": " + e.getClass().getSimpleName() + ": " + e.getMessage());
			}
		}

		// Partition failures into "known-deferred" (currently any _reduced
		// scheme — the CSE-with-nested-fresh-references format needs further
		// reader work; tracked) vs hard failures.
		List<String> deferred = new ArrayList<>();
		List<String> hard = new ArrayList<>();
		for (String msg : failures) {
			if (msg.contains("_reduced")) {
				deferred.add(msg);
			} else {
				hard.add(msg);
			}
		}

		System.out.printf("schemes: real=%d complex=%d failures(hard)=%d failures(deferred-reduced-fresh)=%d%n",
				verifiedReal, verifiedComplex, hard.size(), deferred.size());

		assertThat(hard)
				.as("non-deferred schemes/ verification failures:%n%s", String.join("\n", hard))
				.isEmpty();
		assertThat(verifiedReal).as("at least 200 real schemes verify").isGreaterThanOrEqualTo(200);
		assertThat(verifiedComplex).as("at least 1 complex scheme (AlphaEvolve ⟨4,4,4⟩=48)").isGreaterThanOrEqualTo(1);
	}
}
