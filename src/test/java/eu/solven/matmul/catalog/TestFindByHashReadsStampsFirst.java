package eu.solven.matmul.catalog;

import static org.assertj.core.api.Assertions.assertThat;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;

import org.junit.jupiter.api.AfterEach;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.io.UpstreamPin;

/**
 * A {@code shape@hash} ref decodes only the candidates its stamps cannot rule out. Before 2026-12-31
 * {@link FieldAwareLookup#findByHash} decoded EVERY explicit file and upstream pin at the shape to hash
 * it: at dimension ≥ 22 a shape holds tens of rational pins (GBs of transient {@code Rational} /
 * {@code BigInteger} each, then kept by a parse cache whose weigher undercounted them ~6×), and a
 * whole-catalog {@code RestampStubRanks --direction=all} or {@code VerifySchemes --check=rank} ran out of
 * an 8 GB heap even on one thread (MAT: 67 % of the heap one in-flight pin decode under findByHash,
 * 27 % the parse cache).
 *
 * <p>Three pin stubs at ⟨2,2,3⟩ with distinct contents: a ref to one of them reads that one only; a ref in
 * another frame (⟨2,3,2⟩, an oriented-form hash) still reads them all, so it still resolves.</p>
 */
class TestFindByHashReadsStampsFirst {
	private static final String COMMIT = "0123456789abcdef0123456789abcdef01234567";

	@TempDir
	Path tmp;
	@TempDir
	Path cache;

	private String pinsMode;
	private String cacheDir;

	@BeforeEach
	void saveProperties() {
		pinsMode = System.getProperty("matmul.lookup.pins");
		cacheDir = System.getProperty("matmul.upstream.cache");
		System.setProperty("matmul.upstream.cache", cache.toString());
		System.setProperty("matmul.lookup.pins", "cached");
		FieldAwareLookup.invalidateCache();
	}

	@AfterEach
	void restoreProperties() {
		restore("matmul.lookup.pins", pinsMode);
		restore("matmul.upstream.cache", cacheDir);
		FieldAwareLookup.invalidateCache();
	}

	private static void restore(String key, String value) {
		if (value == null) System.clearProperty(key);
		else System.setProperty(key, value);
	}

	private Path writePin(NonCubicBilinearAlgorithm x, String label) throws Exception {
		Path up = Files.createTempFile(tmp, "upstream", ".json");
		SchemeIO.write(x, up.toFile());
		byte[] raw = Files.readAllBytes(up);
		UpstreamPin pin = new UpstreamPin("someone/some_repo", "Q", COMMIT, "s/" + label + ".json", UpstreamPin.sha256(raw));
		Files.write(cache.resolve(pin.sha256()), raw);
		Path f = Files.createDirectories(tmp.resolve("schemes/known/section3"))
				.resolve("2x2x3-r" + x.r + "-" + label + ".json");
		SchemeIO.writeStub(x, f.toFile(), new Lineage.Atom(pin.ref()), List.of("Z", "Q", "R", "C"));
		return f;
	}

	/** Naive ⟨2,2,3⟩ with {@code extra} copies of its first product added and cancelled: distinct contents. */
	private static NonCubicBilinearAlgorithm variant(int extra) {
		NonCubicBilinearAlgorithm s = NonCubicBilinearAlgorithm.naive(2, 2, 3);
		int r = s.r + 2 * extra;
		double[][] u = new double[4][r], v = new double[6][r], w = new double[6][r];
		for (int k = 0; k < r; k++) {
			int src = k < s.r ? k : 0;
			double sign = k < s.r ? 1 : ((k - s.r) % 2 == 0 ? 1 : -1);
			for (int i = 0; i < 4; i++) u[i][k] = s.u().get(i, src);
			for (int i = 0; i < 6; i++) v[i][k] = s.v().get(i, src);
			for (int i = 0; i < 6; i++) w[i][k] = sign * s.w().get(i, src);
		}
		return new NonCubicBilinearAlgorithm(2, 2, 3, u, v, w);
	}

	@Test
	void a_ref_in_the_stored_frame_reads_only_the_candidate_whose_stamp_matches() throws Exception {
		NonCubicBilinearAlgorithm a = variant(0), b = variant(1), c = variant(2);
		Path pa = writePin(a, "a");
		writePin(b, "b");
		writePin(c, "c");
		String hb = SchemeIO.contentHash(b);
		FieldAwareLookup lookup = new FieldAwareLookup("Q", tmp.resolve("schemes"));

		long before = FieldAwareLookup.HASH_CANDIDATES_READ.get();
		var hit = lookup.findByHash(2, 2, 3, SchemeIO.contentHash(a));
		assertThat(hit.map(ws -> ws.path().toAbsolutePath().normalize())).contains(pa.toAbsolutePath().normalize());
		assertThat(FieldAwareLookup.HASH_CANDIDATES_READ.get() - before).as("pins decoded to resolve one ref")
				.isEqualTo(1);

		// A short (7-hex) ref is ruled out the same way.
		before = FieldAwareLookup.HASH_CANDIDATES_READ.get();
		assertThat(lookup.findByHash(2, 2, 3, hb.substring(0, 7))).map(ws -> SchemeIO.contentHash(ws.alg()))
				.contains(hb);
		assertThat(FieldAwareLookup.HASH_CANDIDATES_READ.get() - before).isEqualTo(1);
	}

	@Test
	void a_ref_in_another_frame_still_resolves() throws Exception {
		NonCubicBilinearAlgorithm a = variant(0), b = variant(1);
		writePin(a, "a");
		Path pb = writePin(b, "b");
		String oriented = SchemeIO.contentHash(b.orientAs(2, 3, 2).orElseThrow());
		FieldAwareLookup lookup = new FieldAwareLookup("Q", tmp.resolve("schemes"));
		assertThat(lookup.findByHash(2, 3, 2, oriented).map(ws -> ws.path().toAbsolutePath().normalize()))
				.contains(pb.toAbsolutePath().normalize());
	}

	private static eu.solven.matmul.Rational[][] grid(eu.solven.matmul.FactorMatrix f) {
		eu.solven.matmul.Rational[][] g = new eu.solven.matmul.Rational[f.rows()][f.cols()];
		for (int i = 0; i < f.rows(); i++)
			for (int k = 0; k < f.cols(); k++) g[i][k] = eu.solven.matmul.Rational.of(Math.round(f.get(i, k)));
		return g;
	}

	@Test
	void a_rational_big_layout_scheme_weighs_what_it_holds() {
		// ⅓·10^30: numerators above 31 bits force the BigInteger layout.
		NonCubicBilinearAlgorithm s = NonCubicBilinearAlgorithm.naive(2, 2, 2);
		eu.solven.matmul.Rational big = new eu.solven.matmul.Rational(java.math.BigInteger.TEN.pow(30),
				java.math.BigInteger.valueOf(3));
		// Distinct numerators: since 82e06fb equal numerators share one instance, so only distinct values
		// each cost a BigInteger (the shared case is pinned below).
		eu.solven.matmul.Rational[][] u = grid(s.u()), v = grid(s.v()), w = grid(s.w());
		int distinct = 0;
		for (int k = 0; k < s.r; k++)
			for (int i = 0; i < u.length; i++)
				if (!u[i][k].isZero()) u[i][k] = big.add(eu.solven.matmul.Rational.of(distinct++));
		NonCubicBilinearAlgorithm exact = NonCubicBilinearAlgorithm.fromExactDense(2, 2, 2, u, v, w);
		assertThat(((eu.solven.matmul.SparseFactorMatrix) exact.u()).isBig()).isTrue();
		assertThat(((eu.solven.matmul.SparseFactorMatrix) exact.u()).estimatedBytes())
				.as("a BigInteger per distinct non-zero numerator, not 4 bytes").isGreaterThan(56L * distinct);

		// Equal numerators share one instance: the estimate counts it once.
		eu.solven.matmul.Rational[][] us = grid(s.u());
		for (int k = 0; k < s.r; k++) for (int i = 0; i < us.length; i++) if (!us[i][k].isZero()) us[i][k] = big;
		NonCubicBilinearAlgorithm shared = NonCubicBilinearAlgorithm.fromExactDense(2, 2, 2, us, v, w);
		assertThat(((eu.solven.matmul.SparseFactorMatrix) shared.u()).estimatedBytes())
				.as("one shared BigInteger").isLessThan(((eu.solven.matmul.SparseFactorMatrix) exact.u()).estimatedBytes());
	}
}
