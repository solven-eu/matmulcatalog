package eu.solven.matmul.io;

import static org.assertj.core.api.Assertions.assertThat;

import java.io.ByteArrayOutputStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Map;

import org.apache.commons.compress.compressors.bzip2.BZip2CompressorOutputStream;
import org.junit.jupiter.api.AfterEach;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.search.LineageReplayer;
import eu.solven.matmul.verifiers.Verifier;

/**
 * Pins of FMM-Lille Maple tensor files ({@code *_tensor.mpl.bz2}): the only layout Canli's
 * Quantavane records are published in (2026-11). The bytes are bunzip2'ed, parsed by
 * {@link MapleTensorParser} (the third matrix of a triad is p×n, i.e. Wᵀ) and replayed as an
 * {@code Upstream(...)} leaf. Offline: the cache is seeded.
 */
public class TestUpstreamPinMaple {

	private static final String COMMIT = "0123456789abcdef0123456789abcdef01234567";

	/**
	 * Strassen ⟨2,2,2⟩:7 in FMM's Maple layout, written by hand from the textbook products
	 * (M1 = (A11+A22)(B11+B22), …; C11 = M1+M4−M5+M7, C12 = M3+M5, C21 = M2+M4,
	 * C22 = M1−M2+M3+M6). Triad i is [U (n×m, on A), V (m×p, on B), W (p×n): W[c][a] is the
	 * coefficient of Mi in C[a][c]]. M1 is scaled (2·U, ½·W) so a {@code p/q} entry is read too.
	 */
	public static String strassen(String m2w) {
		String[][] t = {
				{ "[[2,0],[0,2]]", "[[1,0],[0,1]]", "[[1/2,0],[0,1/2]]" },
				{ "[[0,0],[1,1]]", "[[1,0],[0,0]]", m2w },
				{ "[[1,0],[0,0]]", "[[0,1],[0,-1]]", "[[0,0],[1,1]]" },
				{ "[[0,0],[0,1]]", "[[-1,0],[1,0]]", "[[1,1],[0,0]]" },
				{ "[[1,1],[0,0]]", "[[0,0],[0,1]]", "[[-1,0],[1,0]]" },
				{ "[[-1,0],[1,0]]", "[[1,1],[0,0]]", "[[0,0],[0,1]]" },
				{ "[[0,1],[0,-1]]", "[[0,0],[1,1]]", "[[1,0],[0,0]]" } };
		StringBuilder sb = new StringBuilder();
		sb.append("A:=Matrix(2, 2, [[A_1_1,A_1_2],[A_2_1,A_2_2]]):\n");
		sb.append("B:=Matrix(2, 2, [[B_1_1,B_1_2],[B_2_1,B_2_2]]):\n");
		sb.append("Tensor:=TriadSet([");
		for (int i = 0; i < t.length; i++) {
			if (i > 0) sb.append(',');
			sb.append("Triad([Matrix(2, 2, ").append(t[i][0]).append("),Matrix(2, 2, ").append(t[i][1])
					.append("),Matrix(2, 2, ").append(t[i][2]).append(")])");
		}
		sb.append("]):\n");
		sb.append("map(expand,A.B-add(LinearAlgebra:-Trace(LinearAlgebra:-Transpose(op([1,i,1,1],Tensor)).A)"
				+ "*LinearAlgebra:-Trace(LinearAlgebra:-Transpose(op([1,i,1,2],Tensor)).B)"
				+ "*LinearAlgebra:-Transpose(op([1,i,1,3],Tensor)),i=1..7));\n");
		return sb.toString();
	}

	/** M2 contributes +1 to C21 and −1 to C22: W (p×n) = [[0,1],[0,-1]]. */
	public static final String M2_W = "[[0,1],[0,-1]]";

	/** The same coefficients read as n×p (not transposed): a misread orientation. */
	static final String M2_W_UNTRANSPOSED = "[[0,0],[1,-1]]";

	/**
	 * A non-cubic naive ⟨1,2,3⟩:6 (C[0][c] = Σ_b A[0][b]·B[b][c]): the dimensions of the three
	 * matrices (1×2, 2×3, 3×1) all differ, so a mix-up of n / m / p cannot read as a valid scheme.
	 */
	static String naive123() {
		StringBuilder sb = new StringBuilder("Tensor:=TriadSet([");
		boolean first = true;
		for (int b = 0; b < 2; b++) {
			for (int c = 0; c < 3; c++) {
				if (!first) sb.append(',');
				first = false;
				String u = "[[" + (b == 0 ? "1,0" : "0,1") + "]]";
				StringBuilder v = new StringBuilder("[");
				for (int bb = 0; bb < 2; bb++) {
					if (bb > 0) v.append(',');
					v.append('[');
					for (int cc = 0; cc < 3; cc++) v.append(cc > 0 ? "," : "").append(bb == b && cc == c ? 1 : 0);
					v.append(']');
				}
				v.append(']');
				StringBuilder w = new StringBuilder("[");
				for (int cc = 0; cc < 3; cc++) w.append(cc > 0 ? "," : "").append('[').append(cc == c ? 1 : 0).append(']');
				w.append(']');
				sb.append("Triad([Matrix(1, 2, ").append(u).append("),Matrix(2, 3, ").append(v)
						.append("),Matrix(3, 1, ").append(w).append(")])");
			}
		}
		return sb.append("]):\n").toString();
	}

	@TempDir
	Path cache;

	@BeforeEach
	void useTempCache() {
		System.setProperty("matmul.upstream.cache", cache.toString());
	}

	@AfterEach
	void restoreCache() {
		System.clearProperty("matmul.upstream.cache");
	}

	static byte[] bzip2(String text) throws Exception {
		ByteArrayOutputStream bos = new ByteArrayOutputStream();
		try (BZip2CompressorOutputStream bz = new BZip2CompressorOutputStream(bos)) {
			bz.write(text.getBytes(StandardCharsets.UTF_8));
		}
		return bos.toByteArray();
	}

	private UpstreamPin seeded(byte[] raw, String path) throws Exception {
		String sha = UpstreamPin.sha256(raw);
		Files.write(cache.resolve(sha), raw);
		return new UpstreamPin("someone/maple_repo", "Q", COMMIT, path, sha);
	}

	@Test
	public void maple_paths_are_recognised() {
		assertThat(UpstreamPin.isMaple("schemes/9x10x11/9x10x11_640_tensor.mpl.bz2")).isTrue();
		assertThat(UpstreamPin.isMaple("x/2x2x2_tensor.mpl")).isTrue();
		assertThat(UpstreamPin.isMaple("large/x/2x2x2_m7_Z.json.gz")).isFalse();
	}

	@Test
	public void a_hand_made_strassen_tensor_parses_exact() throws Exception {
		NonCubicBilinearAlgorithm alg = MapleTensorParser.parse(strassen(M2_W));
		assertThat(new int[] { alg.n, alg.m, alg.p, alg.r }).containsExactly(2, 2, 2, 7);
		assertThat(Verifier.exactDiscrepancyNonCubic(alg, 0)).isNull();
	}

	@Test
	public void a_w_read_without_transposition_is_refused() throws Exception {
		// Guards the orientation: the third matrix of a Maple triad is p×n. Written n×p instead,
		// the exact verifier must see a different (wrong) scheme.
		NonCubicBilinearAlgorithm alg = MapleTensorParser.parse(strassen(M2_W_UNTRANSPOSED));
		assertThat(Verifier.exactDiscrepancyNonCubic(alg, 0)).isNotNull();
	}

	@Test
	public void a_non_cubic_tensor_parses_exact() throws Exception {
		NonCubicBilinearAlgorithm alg = MapleTensorParser.parse(naive123());
		assertThat(new int[] { alg.n, alg.m, alg.p, alg.r }).containsExactly(1, 2, 3, 6);
		assertThat(Verifier.isExactNonCubic(alg)).isTrue();
	}

	@Test
	public void a_pinned_bz2_maple_tensor_replays_from_the_cache() throws Exception {
		String path = "schemes/2x2x2/2x2x2_7_tensor.mpl.bz2";
		byte[] raw = bzip2(strassen(M2_W));
		UpstreamPin pin = seeded(raw, path);

		assertThat(UpstreamPin.decompress(raw, path)).asString(StandardCharsets.UTF_8).startsWith("A:=Matrix(2, 2,");
		NonCubicBilinearAlgorithm built = pin.build();
		assertThat(built.r).isEqualTo(7);
		assertThat(Verifier.isExactNonCubic(built)).isTrue();

		// The lineage replayer's leaf resolution, as a stub on this atom is replayed.
		assertThat(LineageReplayer.isParametricRef(pin.ref())).isTrue();
		NonCubicBilinearAlgorithm replayed = new LineageReplayer(null, Map.of()).replay(new Lineage.Atom(pin.ref()));
		assertThat(new int[] { replayed.n, replayed.m, replayed.p, replayed.r }).containsExactly(2, 2, 2, 7);
		assertThat(Verifier.isExactNonCubic(replayed)).isTrue();
	}

	@Test
	public void a_pinned_non_cubic_maple_tensor_keeps_its_orientation() throws Exception {
		UpstreamPin pin = seeded(bzip2(naive123()), "schemes/1x2x3/1x2x3_6_tensor.mpl.bz2");
		NonCubicBilinearAlgorithm replayed = new LineageReplayer(null, Map.of()).replay(new Lineage.Atom(pin.ref()));
		assertThat(new int[] { replayed.n, replayed.m, replayed.p, replayed.r }).containsExactly(1, 2, 3, 6);
		assertThat(Verifier.isExactNonCubic(replayed)).isTrue();
	}
}
