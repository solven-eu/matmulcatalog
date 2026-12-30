package eu.solven.matmul.io;

import static org.assertj.core.api.Assertions.assertThat;
import static org.assertj.core.api.Assertions.assertThatThrownBy;

import java.io.IOException;
import java.nio.charset.StandardCharsets;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.verifiers.Verifier;

import tools.jackson.databind.json.JsonMapper;
import tools.jackson.databind.node.ArrayNode;
import tools.jackson.databind.node.ObjectNode;

/**
 * Wayde Lyle's dense-row layout (REFERENCES [110]): {@code format} / {@code dimension}, {@code rank},
 * dense {@code U V W} rows, and a declared {@code convention}. Of the 51 certificates of
 * {@code fmm-49-tensor-records-and-obstructions}, 48 are {@code trace} ({@code W} over {@code Cᵀ}) and 3
 * {@code direct} ({@code W} row-major over {@code C}); the four witnesses of {@code fmm-ternary-records}
 * declare nothing and are trace. A reader that mixed the two up would refuse (or, worse, mis-orient)
 * the three direct records — ⟨14,28,32⟩:6896 among them. The guard: each convention reads back to an
 * exact scheme, a file contradicting its declared convention is refused rather than silently re-oriented,
 * and Perminov's own dense layout ({@code n}, {@code m}) is never claimed. The pinned files themselves
 * are guarded by {@code TestSweepSpotsSota.retains_lyle_2026_records}.
 */
public class TestDenseRowSchemeJson {
	private static final JsonMapper MAPPER = JsonMapper.builder().build();

	/** The naive ⟨2,3,4⟩ (rank 24): u scaled by 3, v by 1/2, w by 2/3 so fractions appear. */
	private static NonCubicBilinearAlgorithm naive234() {
		int n = 2, m = 3, p = 4, r = n * m * p;
		double[][] u = new double[n * m][r], v = new double[m * p][r], w = new double[n * p][r];
		int k = 0;
		for (int i = 0; i < n; i++) {
			for (int j = 0; j < m; j++) {
				for (int l = 0; l < p; l++) {
					u[i * m + j][k] = 3;
					v[j * p + l][k] = 0.5;
					w[i * p + l][k] = 2.0 / 3.0;
					k++;
				}
			}
		}
		return new NonCubicBilinearAlgorithm(n, m, p, u, v, w);
	}

	/**
	 * Encode as Lyle does: one dense row per product. {@code traceW}: the {@code W} row is indexed
	 * {@code k·n + i}; else {@code i·p + k}. {@code convention}: the declared value, or null for none.
	 */
	private static ObjectNode encode(NonCubicBilinearAlgorithm alg, boolean ternaryRepoSpelling, boolean traceW,
			String convention) {
		ObjectNode root = MAPPER.createObjectNode();
		root.putArray(ternaryRepoSpelling ? "dimension" : "format").add(alg.n).add(alg.m).add(alg.p);
		root.put("rank", alg.r);
		if (convention != null) root.put("convention", convention);
		rows(root.putArray(ternaryRepoSpelling ? "u" : "U"), alg.denseU(), alg.r, -1, -1);
		rows(root.putArray(ternaryRepoSpelling ? "v" : "V"), alg.denseV(), alg.r, -1, -1);
		rows(root.putArray(ternaryRepoSpelling ? "w" : "W"), alg.denseW(), alg.r, traceW ? alg.n : -1, alg.p);
		return root;
	}

	private static void rows(ArrayNode out, double[][] f, int rank, int n, int p) {
		for (int k = 0; k < rank; k++) {
			ArrayNode row = out.addArray();
			Object[] dense = new Object[f.length];
			for (int pos = 0; pos < f.length; pos++) {
				int index = n < 0 ? pos : (pos % p) * n + pos / p;
				double c = f[pos][k];
				dense[index] = c == 0 ? (Object) 0 : c == Math.rint(c) ? (Object) (int) c : c == 0.5 ? "1/2" : "2/3";
			}
			for (Object o : dense) {
				if (o instanceof Integer i) row.add(i);
				else row.add((String) o);
			}
		}
	}

	@Test
	public void reads_the_trace_convention() throws IOException {
		ObjectNode root = encode(naive234(), false, true, "trace");
		assertThat(DenseRowSchemeJson.matches(root)).isTrue();
		NonCubicBilinearAlgorithm alg = DenseRowSchemeJson.read(root);
		assertThat(new int[] { alg.n, alg.m, alg.p, alg.r }).containsExactly(2, 3, 4, 24);
		assertThat(Verifier.isExactNonCubic(alg)).isTrue();
	}

	@Test
	public void reads_the_direct_convention() throws IOException {
		ObjectNode root = encode(naive234(), false, false, "direct");
		assertThat(DenseRowSchemeJson.matches(root)).isTrue();
		assertThat(Verifier.isExactNonCubic(DenseRowSchemeJson.read(root))).isTrue();
	}

	@Test
	public void reads_the_ternary_repository_spelling_without_a_convention() throws IOException {
		ObjectNode root = encode(naive234(), true, true, null);
		assertThat(DenseRowSchemeJson.matches(root)).isTrue();
		assertThat(Verifier.isExactNonCubic(DenseRowSchemeJson.read(root))).isTrue();
	}

	@Test
	public void refuses_a_file_that_contradicts_its_declared_convention() {
		// Trace-indexed W declared direct, and the reverse: never silently re-oriented.
		assertThatThrownBy(() -> DenseRowSchemeJson.read(encode(naive234(), false, true, "direct")))
				.isInstanceOf(IOException.class).hasMessageContaining("direct convention");
		assertThatThrownBy(() -> DenseRowSchemeJson.read(encode(naive234(), false, false, "trace")))
				.isInstanceOf(IOException.class).hasMessageContaining("trace convention");
		ObjectNode odd = encode(naive234(), false, true, "transposed");
		assertThatThrownBy(() -> DenseRowSchemeJson.read(odd)).isInstanceOf(IOException.class)
				.hasMessageContaining("unknown convention");
	}

	@Test
	public void does_not_claim_perminov_dense_layout() {
		ObjectNode perminov = encode(naive234(), true, true, null);
		perminov.remove("dimension");
		perminov.putArray("n").add(2).add(3).add(4);
		perminov.put("m", 24);
		assertThat(DenseRowSchemeJson.matches(perminov)).isFalse();
	}

	@Test
	public void upstream_pin_decode_routes_both_conventions_here() throws IOException {
		for (String convention : new String[] { "trace", "direct" }) {
			byte[] raw = encode(naive234(), false, "trace".equals(convention), convention).toString()
					.getBytes(StandardCharsets.UTF_8);
			NonCubicBilinearAlgorithm alg = UpstreamPin.decode(raw, "certificates/global_49/2x3x4_m24_Q.json");
			assertThat(Verifier.isExactNonCubic(alg)).as(convention).isTrue();
		}
	}
}
