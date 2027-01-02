package eu.solven.matmul.io;

import java.io.IOException;

import eu.solven.matmul.FactorMatrix;
import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.Rational;
import eu.solven.matmul.SparseFactorMatrix;
import eu.solven.matmul.verifiers.Verifier;

import tools.jackson.databind.JsonNode;

/**
 * Reader for the <b>rank-row sparse</b> scheme JSON two 2026 repositories publish
 * (gzipped): all three factors are lists of {@code rank} rows, each row the non-zero
 * entries of one product.
 *
 * <ul>
 *   <li><b>Sidebottom</b> ({@code gsidebottom/mat_mul}): {@code u} / {@code v} / {@code w},
 *       entries {@code {"index": i, "value": c}}.</li>
 *   <li><b>He</b> ({@code heht24-cyber/fmm-oblique-records}): {@code u_sparse} /
 *       {@code v_sparse} / {@code w_sparse}, entries {@code [i, c]}.</li>
 *   <li><b>Shukla</b> ({@code chandanshukla1989/fmm_decompositions}): {@code u} / {@code v} /
 *       {@code w}, entries {@code [i, c]}; shape under {@code dimensions}, rank under
 *       {@code rank}, and a {@code scale} divisor that is 1 in every published file.</li>
 * </ul>
 *
 * <p>A coefficient is a JSON integer or a string fraction ({@code "-5/6"}). Shape is
 * {@code n}, rank is {@code m} — the same keys as Perminov's layout, but this is
 * <em>not</em> Perminov's {@code _reduced} layout (there {@code w} has one row per
 * output position, here one per product), so {@code SchemeIO.readBilinear} must not
 * be handed these files: it would index {@code w} the wrong way round.</p>
 *
 * <p><b>The output index convention is decided by the identity, not assumed.</b> Neither
 * repository states whether a {@code w} position is {@code i·p + j} (row-major over the
 * {@code n × p} product) or {@code j·n + i} (Perminov's transposed flatten). Both are
 * built and the one that computes the matrix product on random inputs is returned; a
 * file where neither does is refused. The caller's gate still runs the exact proof.</p>
 */
public final class RankRowSchemeJson {
	private RankRowSchemeJson() {}

	/** Whether {@code root} carries the rank-row layout under either spelling. */
	public static boolean matches(JsonNode root) {
		JsonNode w = factor(root, "w");
		if (w == null || !w.isArray() || rank(root) < 0 || w.size() != rank(root)) return false;
		for (JsonNode row : w) {
			if (!row.isArray()) return false;
			if (row.isEmpty()) continue;
			JsonNode e = row.get(0);
			return e.isObject() ? e.has("index") && e.has("value") : e.isArray() && e.size() == 2;
		}
		return false;
	}

	public static NonCubicBilinearAlgorithm read(JsonNode root) throws IOException {
		JsonNode nArr = shape(root);
		int rank = rank(root);
		if (nArr == null || !nArr.isArray() || nArr.size() != 3 || rank < 0) {
			throw new IOException("rank-row scheme: expected n (or dimensions) = [n, m, p] and an integer m (or rank)");
		}
		JsonNode scale = root.get("scale");
		if (scale != null && !(scale.isInt() && scale.asInt() == 1)) {
			// Shukla's layout divides the output by `scale`; every published file has 1.
			throw new IOException("rank-row scheme: scale " + scale + " is not supported (only 1)");
		}
		int n = nArr.get(0).asInt(), m = nArr.get(1).asInt(), p = nArr.get(2).asInt();
		// Columns straight from the rows (one row = one product = one column): no dense Rational[dim][rank]
		// intermediate, which for a dim-30+ pin (Sidebottom, He) cost hundreds of MB per factor and drove
		// whole-catalog replays out of heap (2027-01-01).
		return fromColumns(n, m, p, rank, columns(root, "u", rank, n * m), columns(root, "v", rank, m * p),
				columns(root, "w", rank, n * p));
	}

	/**
	 * The scheme from its three factors' columns, the output index convention decided by the identity: row-major
	 * {@code i·p + j}, else Perminov's flatten {@code j·n + i}; refused when neither computes the product.
	 */
	static NonCubicBilinearAlgorithm fromColumns(int n, int m, int p, int rank, Columns u, Columns v, Columns wRaw)
			throws IOException {
		FactorMatrix uf = u.matrix(), vf = v.matrix();
		NonCubicBilinearAlgorithm rowMajor = NonCubicBilinearAlgorithm.fromFactors(n, m, p, uf, vf, wRaw.matrix());
		if (Verifier.passesRandomMatmulSpotCheckExact(rowMajor)) return rowMajor;
		// Perminov's flatten: position j·n + i holds the coefficient of C[i][j].
		int[] toRowMajor = new int[n * p];
		for (int i = 0; i < n; i++) {
			for (int j = 0; j < p; j++) {
				toRowMajor[j * n + i] = i * p + j;
			}
		}
		NonCubicBilinearAlgorithm transposed = NonCubicBilinearAlgorithm.fromFactors(n, m, p, uf, vf,
				wRaw.remapped(toRowMajor).matrix());
		if (Verifier.passesRandomMatmulSpotCheckExact(transposed)) return transposed;
		throw new IOException("rank-row scheme <" + n + "," + m + "," + p + ":" + rank + ">: computes the matrix product"
				+ " under neither output index convention (i*p+j, j*n+i) - not a scheme we can read");
	}

	/**
	 * Streaming reader for the same layout, straight from the JSON bytes: no tree. A dim-30+ rank-row pin is a
	 * few hundred MB of JSON whose Jackson tree (an {@code ObjectNode} per {@code {index, value}} entry) took over
	 * 1 GB, so a whole-catalog replay at 2 GB ran out of heap decoding one pin (2027-01-01). Empty when the bytes
	 * are not the rank-row layout (the caller then reads the tree); the result is identical to
	 * {@link #read(JsonNode)} when they are.
	 */
	public static java.util.Optional<NonCubicBilinearAlgorithm> readStreaming(byte[] json) throws IOException {
		int[] shape = null;
		int rank = -1;
		JsonNode scale = null;
		java.util.Map<String, java.util.List<int[]>> rowIdx = new java.util.HashMap<>();
		java.util.Map<String, java.util.List<Rational[]>> rowVal = new java.util.HashMap<>();
		try (tools.jackson.core.JsonParser jp = STREAM_MAPPER.createParser(json)) {
			if (jp.nextToken() != tools.jackson.core.JsonToken.START_OBJECT) return java.util.Optional.empty();
			String name;
			while ((name = jp.nextName()) != null) {
				tools.jackson.core.JsonToken t = jp.nextToken();
				switch (name) {
					case "n", "dimensions" -> {
						if (t != tools.jackson.core.JsonToken.START_ARRAY) return java.util.Optional.empty();
						int[] sh = new int[3];
						int k = 0;
						while (jp.nextToken() != tools.jackson.core.JsonToken.END_ARRAY) {
							if (k >= 3 || !jp.currentToken().isNumeric()) return java.util.Optional.empty();
							sh[k++] = jp.getIntValue();
						}
						if (k != 3) return java.util.Optional.empty();
						if (shape == null || name.equals("n")) shape = sh;
					}
					case "m", "rank" -> {
						if (t == tools.jackson.core.JsonToken.VALUE_NUMBER_INT && (rank < 0 || name.equals("m"))) {
							rank = jp.getIntValue();
						} else {
							jp.skipChildren();
						}
					}
					case "scale" -> scale = jp.readValueAsTree();
					case "u", "v", "w", "u_sparse", "v_sparse", "w_sparse" -> {
						String key = name.substring(0, 1);
						if (rowIdx.containsKey(key)) { // both spellings: the plain one wins, as factor() does
							if (name.length() > 1) {
								jp.skipChildren();
								continue;
							}
						}
						if (t != tools.jackson.core.JsonToken.START_ARRAY) return java.util.Optional.empty();
						java.util.List<int[]> idx = new java.util.ArrayList<>();
						java.util.List<Rational[]> val = new java.util.ArrayList<>();
						while (jp.nextToken() != tools.jackson.core.JsonToken.END_ARRAY) {
							if (jp.currentToken() != tools.jackson.core.JsonToken.START_ARRAY) return java.util.Optional.empty();
							java.util.LinkedHashMap<Integer, Rational> col = new java.util.LinkedHashMap<>();
							while (jp.nextToken() != tools.jackson.core.JsonToken.END_ARRAY) {
								Integer i = null;
								Rational q = null;
								if (jp.currentToken() == tools.jackson.core.JsonToken.START_OBJECT) {
									String f;
									while ((f = jp.nextName()) != null) {
										jp.nextToken();
										if (f.equals("index")) i = jp.currentToken() == tools.jackson.core.JsonToken.VALUE_NUMBER_INT ? jp.getIntValue() : null;
										else if (f.equals("value")) q = token(jp);
										else jp.skipChildren();
									}
								} else if (jp.currentToken() == tools.jackson.core.JsonToken.START_ARRAY) {
									if (jp.nextToken() != tools.jackson.core.JsonToken.VALUE_NUMBER_INT) return java.util.Optional.empty();
									i = jp.getIntValue();
									jp.nextToken();
									q = token(jp);
									if (jp.nextToken() != tools.jackson.core.JsonToken.END_ARRAY) return java.util.Optional.empty();
								} else {
									return java.util.Optional.empty(); // a dense row of numbers: not this layout
								}
								if (i == null || q == null) return java.util.Optional.empty();
								col.merge(i, q, Rational::add);
							}
							int[] ri = new int[col.size()];
							Rational[] rv = new Rational[col.size()];
							int c = 0;
							for (var en : col.entrySet()) {
								ri[c] = en.getKey();
								rv[c++] = en.getValue();
							}
							idx.add(ri);
							val.add(rv);
						}
						rowIdx.put(key, idx);
						rowVal.put(key, val);
					}
					default -> jp.skipChildren();
				}
			}
		}
		if (shape == null || rank < 0 || !rowIdx.containsKey("u") || !rowIdx.containsKey("v") || !rowIdx.containsKey("w")
				|| rowIdx.get("w").size() != rank) {
			return java.util.Optional.empty();
		}
		if (scale != null && !(scale.isInt() && scale.asInt() == 1)) {
			throw new IOException("rank-row scheme: scale " + scale + " is not supported (only 1)");
		}
		int n = shape[0], m = shape[1], p = shape[2];
		return java.util.Optional.of(fromColumns(n, m, p, rank, streamed(rowIdx, rowVal, "u", rank, n * m),
				streamed(rowIdx, rowVal, "v", rank, m * p), streamed(rowIdx, rowVal, "w", rank, n * p)));
	}

	private static final tools.jackson.databind.json.JsonMapper STREAM_MAPPER = tools.jackson.databind.json.JsonMapper
			.builder().build();

	/** A coefficient token, read as {@link #coefficient} reads a node. */
	private static Rational token(tools.jackson.core.JsonParser jp) throws IOException {
		try {
			return switch (jp.currentToken()) {
				case VALUE_NUMBER_INT -> new Rational(jp.getBigIntegerValue(), java.math.BigInteger.ONE);
				case VALUE_NUMBER_FLOAT -> Rational.ofDouble(jp.getDoubleValue());
				case VALUE_STRING -> Rational.parse(jp.getString());
				default -> throw new IOException("rank-row scheme: unreadable coefficient token " + jp.currentToken());
			};
		} catch (NumberFormatException | ArithmeticException e) {
			throw new IOException("rank-row scheme: unreadable coefficient " + jp.getString());
		}
	}

	private static Columns streamed(java.util.Map<String, java.util.List<int[]>> idx,
			java.util.Map<String, java.util.List<Rational[]>> val, String key, int rank, int dim) throws IOException {
		java.util.List<int[]> ri = idx.get(key);
		if (ri.size() != rank) {
			throw new IOException("rank-row scheme: factor '" + key + "' must be a list of " + rank + " rows, got "
					+ ri.size() + " rows");
		}
		for (int k = 0; k < rank; k++) {
			for (int i : ri.get(k)) {
				if (i < 0 || i >= dim) {
					throw new IOException("rank-row scheme: " + key + " row " + k + ": index " + i + " outside [0, " + dim + ")");
				}
			}
		}
		return new Columns(dim, ri.toArray(new int[0][]), val.get(key).toArray(new Rational[0][]));
	}

	/** {@code n} (Perminov's key, used by Sidebottom and He) or {@code dimensions} (Shukla). */
	private static JsonNode shape(JsonNode root) {
		JsonNode n = root.get("n");
		return n != null ? n : root.get("dimensions");
	}

	/** {@code m} or, without it, {@code rank}; -1 when neither is an integer. */
	private static int rank(JsonNode root) {
		JsonNode m = root.get("m");
		if (m == null) m = root.get("rank");
		return m != null && m.isInt() ? m.asInt() : -1;
	}

	private static JsonNode factor(JsonNode root, String key) {
		JsonNode f = root.get(key);
		return f != null ? f : root.get(key + "_sparse");
	}

	/** Sparse per-column (per-product) entries of one factor, duplicates within a row already summed. */
	record Columns(int rows, int[][] colRows, Rational[][] colVals) {
		FactorMatrix matrix() {
			return SparseFactorMatrix.fromExactColumns(rows, colRows, colVals);
		}

		/** The same entries with every row index {@code i} moved to {@code to[i]}. */
		Columns remapped(int[] to) {
			int[][] r = new int[colRows.length][];
			for (int c = 0; c < colRows.length; c++) {
				r[c] = new int[colRows[c].length];
				for (int k = 0; k < colRows[c].length; k++) r[c][k] = to[colRows[c][k]];
			}
			return new Columns(rows, r, colVals);
		}
	}

	/** {@code rank} sparse columns of EXACT values over {@code dim} rows, from {@code rank} sparse JSON rows. */
	static Columns columns(JsonNode root, String key, int rank, int dim) throws IOException {
		JsonNode f = factor(root, key);
		if (f == null || !f.isArray() || f.size() != rank) {
			throw new IOException("rank-row scheme: factor '" + key + "' must be a list of " + rank + " rows, got "
					+ (f == null ? "nothing" : f.isArray() ? f.size() + " rows" : f.getNodeType().toString()));
		}
		int[][] colRows = new int[rank][];
		Rational[][] colVals = new Rational[rank][];
		for (int k = 0; k < rank; k++) {
			// Insertion-ordered so a repeated index is summed in place, as the dense reader did.
			java.util.LinkedHashMap<Integer, Rational> col = new java.util.LinkedHashMap<>();
			for (JsonNode e : f.get(k)) {
				JsonNode idx, val;
				if (e.isObject()) {
					idx = e.get("index");
					val = e.get("value");
				} else if (e.isArray() && e.size() == 2) {
					idx = e.get(0);
					val = e.get(1);
				} else {
					throw new IOException("rank-row scheme: " + key + " row " + k + ": expected {index, value} or [index,"
							+ " value], got " + e);
				}
				if (idx == null || !idx.isIntegralNumber() || val == null) {
					throw new IOException("rank-row scheme: " + key + " row " + k + ": malformed entry " + e);
				}
				int i = idx.asInt();
				if (i < 0 || i >= dim) {
					throw new IOException("rank-row scheme: " + key + " row " + k + ": index " + i + " outside [0, " + dim + ")");
				}
				col.merge(i, coefficient(val), Rational::add);
			}
			int[] ri = new int[col.size()];
			Rational[] rv = new Rational[col.size()];
			int t = 0;
			for (var en : col.entrySet()) {
				ri[t] = en.getKey();
				rv[t++] = en.getValue();
			}
			colRows[k] = ri;
			colVals[k] = rv;
		}
		return new Columns(dim, colRows, colVals);
	}

	/**
	 * A JSON number, or a string integer / fraction ({@code "-5/6"}), read EXACTLY: an integer of
	 * any size stays exact (issue #71: MetaFlip's ⟨2,22,29⟩:899 holds a 41-digit integer that a
	 * {@code double} alters), a fraction is kept as a fraction. A JSON floating-point literal is
	 * read with {@link Rational#ofDouble}'s historical semantics. Anything else is refused.
	 */
	static Rational coefficient(JsonNode v) throws IOException {
		try {
			if (v.isIntegralNumber()) return new Rational(v.bigIntegerValue(), java.math.BigInteger.ONE);
			if (v.isNumber()) return Rational.ofDouble(v.asDouble());
			if (v.isString()) return Rational.parse(v.asString());
		} catch (NumberFormatException | ArithmeticException e) {
			throw new IOException("rank-row scheme: unreadable coefficient " + v);
		}
		throw new IOException("rank-row scheme: unreadable coefficient " + v);
	}
}
