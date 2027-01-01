package eu.solven.matmul.io;

import java.io.IOException;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.Rational;
import eu.solven.matmul.verifiers.Verifier;

import tools.jackson.databind.JsonNode;

/**
 * Reader for the <b>dense rank-row</b> scheme JSON of Wayde Lyle's two repositories (2026-12,
 * REFERENCES [110]): one dense row per product in each factor.
 *
 * <ul>
 *   <li>{@code waydelyle/fmm-49-tensor-records-and-obstructions}: {@code format = [n, m, p]},
 *       {@code rank}, {@code U} / {@code V} / {@code W} and a declared {@code convention}
 *       ({@code "trace"} or {@code "direct"}), gzipped or not.</li>
 *   <li>{@code waydelyle/fmm-ternary-records}: {@code dimension = [n, m, p]}, {@code rank},
 *       {@code u} / {@code v} / {@code w}, no {@code convention} key (its README states the trace
 *       convention).</li>
 * </ul>
 *
 * <p>Row {@code r} of {@code U} has {@code n·m} entries ({@code A} row-major, {@code i·m + j}), of
 * {@code V} {@code m·p} entries ({@code B} row-major, {@code j·p + k}), of {@code W} {@code n·p}
 * entries. The output index depends on the convention:</p>
 * <ul>
 *   <li><b>trace</b>: {@code W} indexes {@code Cᵀ}, position {@code k·n + i} — the identity
 *       {@code Σ_r U[r][i·m+j]·V[r][j'·p+k]·W[r][k'·n+i'] = δ(i,i')δ(j,j')δ(k,k')} (Perminov's flatten);</li>
 *   <li><b>direct</b>: {@code W} indexes {@code C} row-major, position {@code i·p + k} (C[i][k] =
 *       Σ_r W[r][i·p+k]·(U_r·A)(V_r·B)).</li>
 * </ul>
 * <p>Checked on every file of both repositories at the pinned commits (2026-12-30): the 48 trace
 * files and the 4 ternary witnesses compute the product with {@code W} read as {@code Cᵀ}, the 3
 * direct files (⟨5,7,14⟩:346, ⟨14,28,32⟩:6896, ⟨21,21,32⟩:7416) with {@code W} read row-major.</p>
 *
 * <p><b>A declared convention is obeyed, never second-guessed:</b> a file whose declared
 * orientation does not compute the matrix product is refused, so a regression in this mapping fails
 * loudly (the import gate's exact proof runs on top). Without a declaration both orientations are
 * tried, as {@link RankRowSchemeJson} does. A coefficient is a JSON integer or a string fraction
 * ({@code "-1/64"}), read exactly.</p>
 *
 * <p>Not Perminov's dense layout ({@code n}, {@code m}, {@code u}, {@code v}, {@code w}, read by
 * {@code SchemeIO.readBilinear}): this one is recognised by its {@code format} / {@code dimension} key
 * and never claims a file carrying {@code n}.</p>
 */
public final class DenseRowSchemeJson {
	private DenseRowSchemeJson() {}

	/** How {@code W} is indexed. */
	public enum Convention {
		/** {@code W} position {@code k·n + i} holds the coefficient of {@code C[i][k]} ({@code Cᵀ}). */
		TRACE,
		/** {@code W} position {@code i·p + k} holds the coefficient of {@code C[i][k]}. */
		DIRECT;

		static Convention of(JsonNode root) throws IOException {
			JsonNode c = root.get("convention");
			if (c == null || c.isNull()) return null;
			String s = c.asString();
			if ("trace".equals(s)) return TRACE;
			if ("direct".equals(s)) return DIRECT;
			throw new IOException("dense-row scheme: unknown convention '" + s + "' (expected trace or direct)");
		}
	}

	/** Whether {@code root} is this layout: a {@code format} / {@code dimension} shape, a rank and dense rows. */
	public static boolean matches(JsonNode root) {
		if (root == null || !root.isObject() || root.has("n")) return false;
		JsonNode shape = shape(root);
		if (shape == null || !shape.isArray() || shape.size() != 3) return false;
		JsonNode w = factor(root, "W");
		if (w == null || !w.isArray() || rank(root) < 0 || w.size() != rank(root)) return false;
		for (JsonNode row : w) {
			if (!row.isArray()) return false;
			if (row.isEmpty()) continue;
			JsonNode e = row.get(0);
			return e.isNumber() || e.isString();
		}
		return false;
	}

	public static NonCubicBilinearAlgorithm read(JsonNode root) throws IOException {
		JsonNode s = shape(root);
		int rank = rank(root);
		if (s == null || !s.isArray() || s.size() != 3 || rank < 0) {
			throw new IOException("dense-row scheme: expected format (or dimension) = [n, m, p] and an integer rank");
		}
		int n = s.get(0).asInt(), m = s.get(1).asInt(), p = s.get(2).asInt();
		Rational[][] u = rows(root, "U", rank, n * m);
		Rational[][] v = rows(root, "V", rank, m * p);
		Rational[][] wRaw = rows(root, "W", rank, n * p);
		Convention declared = Convention.of(root);
		String what = "dense-row scheme <" + n + "," + m + "," + p + ":" + rank + ">";
		if (declared == Convention.DIRECT) {
			NonCubicBilinearAlgorithm alg = NonCubicBilinearAlgorithm.fromExactDense(n, m, p, u, v, wRaw);
			if (Verifier.passesRandomMatmulSpotCheckExact(alg)) return alg;
			throw new IOException(what + ": declares the direct convention (W row-major over C) but does not compute"
					+ " the matrix product read that way");
		}
		NonCubicBilinearAlgorithm trace = NonCubicBilinearAlgorithm.fromExactDense(n, m, p, u, v, transposeW(wRaw, n, p));
		if (Verifier.passesRandomMatmulSpotCheckExact(trace)) return trace;
		if (declared == Convention.TRACE) {
			throw new IOException(what + ": declares the trace convention (W over Cᵀ) but does not compute the matrix"
					+ " product read that way");
		}
		NonCubicBilinearAlgorithm direct = NonCubicBilinearAlgorithm.fromExactDense(n, m, p, u, v, wRaw);
		if (Verifier.passesRandomMatmulSpotCheckExact(direct)) return direct;
		throw new IOException(what + ": computes the matrix product under neither W orientation (k*n+i, i*p+k)");
	}

	/** Our {@code W} (row {@code i·p + k}) from a {@code Cᵀ}-indexed one (row {@code k·n + i}). */
	private static Rational[][] transposeW(Rational[][] wRaw, int n, int p) {
		Rational[][] w = new Rational[n * p][];
		for (int i = 0; i < n; i++) {
			for (int k = 0; k < p; k++) {
				w[i * p + k] = wRaw[k * n + i];
			}
		}
		return w;
	}

	/** {@code format} (fmm-49-tensor-records) or {@code dimension} (fmm-ternary-records). */
	private static JsonNode shape(JsonNode root) {
		JsonNode f = root.get("format");
		return f != null ? f : root.get("dimension");
	}

	private static int rank(JsonNode root) {
		JsonNode r = root.get("rank");
		return r != null && r.isInt() ? r.asInt() : -1;
	}

	/** {@code U} / {@code V} / {@code W}, or their lower-case spelling. */
	private static JsonNode factor(JsonNode root, String upper) {
		JsonNode f = root.get(upper);
		return f != null ? f : root.get(upper.toLowerCase(java.util.Locale.ROOT));
	}

	/** {@code dim × rank} dense factor of EXACT values ({@code null} = 0) from {@code rank} dense rows. */
	private static Rational[][] rows(JsonNode root, String key, int rank, int dim) throws IOException {
		JsonNode f = factor(root, key);
		if (f == null || !f.isArray() || f.size() != rank) {
			throw new IOException("dense-row scheme: factor '" + key + "' must be a list of " + rank + " rows, got "
					+ (f == null ? "nothing" : f.isArray() ? f.size() + " rows" : f.getNodeType().toString()));
		}
		Rational[][] out = new Rational[dim][rank];
		for (int r = 0; r < rank; r++) {
			JsonNode row = f.get(r);
			if (!row.isArray() || row.size() != dim) {
				throw new IOException("dense-row scheme: " + key + " row " + r + " must hold " + dim + " entries, got "
						+ (row.isArray() ? row.size() : row.getNodeType().toString()));
			}
			for (int i = 0; i < dim; i++) {
				JsonNode c = row.get(i);
				if (c.isIntegralNumber() && c.asLong() == 0) continue;
				Rational q = RankRowSchemeJson.coefficient(c);
				if (!q.isZero()) out[i][r] = q;
			}
		}
		return out;
	}
}
