package eu.solven.matmul.catalog;

import static org.assertj.core.api.Assertions.assertThat;

import java.io.File;
import java.math.BigInteger;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.Rational;
import eu.solven.matmul.algebra.Field;
import eu.solven.matmul.verifiers.Verifier;

public class TestCompactScheme {

	@Test
	public void strassen_round_trip_identical() throws Exception {
		NonCubicBilinearAlgorithm orig = SchemeIO.read(
				eu.solven.matmul.catalog.SchemeResolver.byHint("src/main/resources/catalog/schemes/known/section2/strassen-2x2x2_m7_a18.json"));
		CompactScheme cs = CompactScheme.of(orig);
		NonCubicBilinearAlgorithm round = cs.expand();
		assertThat(round.n).isEqualTo(orig.n);
		assertThat(round.r).isEqualTo(orig.r);
		double[][] origU = orig.denseU();
		double[][] origV = orig.denseV();
		double[][] origW = orig.denseW();
		double[][] roundU = round.denseU();
		double[][] roundV = round.denseV();
		double[][] roundW = round.denseW();
		// All entries equal (Strassen is ternary).
		for (int i = 0; i < origU.length; i++) {
			assertThat(roundU[i]).containsExactly(origU[i]);
		}
		for (int i = 0; i < origV.length; i++) {
			assertThat(roundV[i]).containsExactly(origV[i]);
		}
		for (int i = 0; i < origW.length; i++) {
			assertThat(roundW[i]).containsExactly(origW[i]);
		}
		assertThat(Verifier.passesRandomMatmulSpotCheck(round)).isTrue();
	}

	@Test
	public void byte_size_reports_reasonable_compression() throws Exception {
		NonCubicBilinearAlgorithm orig = SchemeIO.read(
				eu.solven.matmul.catalog.SchemeResolver.byHint("src/main/resources/catalog/schemes/known/section2/strassen-2x2x2_m7_a18.json"));
		CompactScheme cs = CompactScheme.of(orig);
		long denseBytes = (long) (orig.n * orig.m + orig.m * orig.p + orig.n * orig.p) * orig.r * 8L;
		// Compact representation should be much smaller.
		assertThat(cs.byteSize()).isLessThan(denseBytes);
	}

	@Test
	public void perminov_q_rational_round_trips_via_dict_encoding() throws Exception {
		// Find any Perminov Q-rational scheme (has values like ±1/2, ±1/4).
		java.io.File[] qFiles;
		try (var stream = java.nio.file.Files.walk(java.nio.file.Path.of("src/main/resources/catalog/schemes"))) {
			qFiles = stream.filter(p -> p.getFileName().toString().startsWith("perminov-Q_"))
					.limit(1).map(java.nio.file.Path::toFile).toArray(java.io.File[]::new);
		}
		if (qFiles.length == 0) return;  // skip if no Q schemes
		java.io.File qFile = qFiles[0];
		NonCubicBilinearAlgorithm orig = SchemeIO.read(qFile);
		CompactScheme cs = CompactScheme.of(orig);
		NonCubicBilinearAlgorithm round = cs.expand();
		double[][] origU = orig.denseU();
		double[][] origV = orig.denseV();
		double[][] origW = orig.denseW();
		double[][] roundU = round.denseU();
		double[][] roundV = round.denseV();
		double[][] roundW = round.denseW();
		// Round-trip must preserve every U/V/W entry exactly.
		for (int i = 0; i < origU.length; i++) assertThat(roundU[i]).containsExactly(origU[i]);
		for (int i = 0; i < origV.length; i++) assertThat(roundV[i]).containsExactly(origV[i]);
		for (int i = 0; i < origW.length; i++) assertThat(roundW[i]).containsExactly(origW[i]);
		assertThat(Verifier.passesRandomMatmulSpotCheck(round)).isTrue();
		// Compact form should be much smaller than dense doubles.
		long denseBytes = (long) (orig.n * orig.m + orig.m * orig.p + orig.n * orig.p) * orig.r * 8L;
		System.out.printf("Q-rational ⟨%d,%d,%d⟩=r%d  dense=%d B  compact=%d B  (%.1f%% of dense)%n",
				orig.n, orig.m, orig.p, orig.r, denseBytes, cs.byteSize(),
				100.0 * cs.byteSize() / denseBytes);
		assertThat(cs.byteSize()).isLessThan(denseBytes);
	}

	@Test
	public void laderman_round_trip_identical() throws Exception {
		NonCubicBilinearAlgorithm orig = SchemeIO.read(
				eu.solven.matmul.catalog.SchemeResolver.byHint("src/main/resources/catalog/schemes/known/section3/laderman_1976-3x3x3_m23_a98.json"));
		CompactScheme cs = CompactScheme.of(orig);
		NonCubicBilinearAlgorithm round = cs.expand();
		assertThat(round.r).isEqualTo(orig.r);
		double[][] origU = orig.denseU();
		double[][] origV = orig.denseV();
		double[][] origW = orig.denseW();
		double[][] roundU = round.denseU();
		double[][] roundV = round.denseV();
		double[][] roundW = round.denseW();
		for (int i = 0; i < origU.length; i++) assertThat(roundU[i]).containsExactly(origU[i]);
		for (int i = 0; i < origV.length; i++) assertThat(roundV[i]).containsExactly(origV[i]);
		for (int i = 0; i < origW.length; i++) assertThat(roundW[i]).containsExactly(origW[i]);
		assertThat(Verifier.passesRandomMatmulSpotCheck(round)).isTrue();
	}

	/**
	 * ⟨1,1,1⟩ rank 2 with a denominator no {@code double} round-trip recovers: c = (1/N)·a·b·(N/2) +
	 * a·b·(1/2). Exact over Q, so its content hash and the exact verifier must survive the cache.
	 */
	static NonCubicBilinearAlgorithm exactRationalScheme() {
		BigInteger big = BigInteger.valueOf(3).pow(40);
		Rational invN = new Rational(BigInteger.ONE, big);
		Rational halfN = new Rational(big, BigInteger.TWO);
		Rational half = Rational.of(1, 2);
		return NonCubicBilinearAlgorithm.fromExactDense(1, 1, 1, new Rational[][] { { invN, Rational.of(1) } },
				new Rational[][] { { Rational.of(1), Rational.of(1) } }, new Rational[][] { { halfN, half } });
	}

	/**
	 * The lookup's parse cache stores {@link CompactScheme}s; its packings went through {@code double},
	 * so an exact-rational scheme read a second time came back with other coefficients (another content
	 * hash, no longer a matmul scheme). MetaFlip's Q⟨2,22,29⟩=899 pin was decoded right once, then
	 * served corrupted to every replay, and its neighbours' projections were all discarded (2026-12-25).
	 */
	@Test
	public void exact_rational_round_trip_keeps_the_content_hash() {
		NonCubicBilinearAlgorithm orig = exactRationalScheme();
		assertThat(Verifier.isExactNonCubic(orig)).as("the fixture computes matmul exactly").isTrue();
		NonCubicBilinearAlgorithm round = CompactScheme.of(orig).expand();
		assertThat(SchemeIO.contentHash(round)).isEqualTo(SchemeIO.contentHash(orig));
		assertThat(Verifier.isExactNonCubic(round)).isTrue();
	}

	@Test
	public void lookup_serves_an_exact_rational_scheme_unchanged_from_its_parse_cache(@TempDir Path root)
			throws Exception {
		NonCubicBilinearAlgorithm orig = exactRationalScheme();
		File f = java.nio.file.Files.createDirectories(root.resolve("known/section1"))
				.resolve(SchemeIO.canonicalName(orig, "exact_fixture"))
				.toFile();
		SchemeIO.write(orig, f);
		SchemeIO.updateFields(f, Map.of("fields", List.of("Q", "R", "C")), List.of(), true);
		FieldAwareLookup.onSchemeWritten(f);
		FieldAwareLookup lookup = new FieldAwareLookup(Field.Q, root);
		String want = SchemeIO.contentHash(orig);
		NonCubicBilinearAlgorithm first = lookup.readScheme(f.toPath()).orElseThrow();
		NonCubicBilinearAlgorithm second = lookup.readScheme(f.toPath()).orElseThrow(); // the cached copy
		assertThat(SchemeIO.contentHash(first)).isEqualTo(want);
		assertThat(SchemeIO.contentHash(second)).as("read back from the parse cache").isEqualTo(want);
		assertThat(Verifier.isExactNonCubic(second)).isTrue();
	}
}
