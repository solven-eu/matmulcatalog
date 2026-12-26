package eu.solven.matmul.io;

import java.io.IOException;
import java.math.BigInteger;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.List;
import java.util.Optional;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.SparseFactorMatrix;

/**
 * Reader for the <b>GF(2) hex-mask</b> certificate layout (MetaFlip's {@code coefficients/*.txt.gz},
 * issue #70): one product per line, three lowercase hexadecimal masks {@code u v w}. For a format
 * ⟨n,m,p⟩ ({@code A} n×m, {@code B} m×p, {@code C} n×p), bit {@code i·m+j} of {@code u} selects
 * {@code A[i,j]}, bit {@code j·p+k} of {@code v} selects {@code B[j,k]} and bit {@code i·p+k} of
 * {@code w} selects {@code C[i,k]}; the product of the two selected sums is added into every selected
 * output entry. Every coefficient is 0 or 1.
 *
 * <p>The file holds no header: the format comes from the file name ({@code {n}x{m}x{p}.txt[.gz]}) and
 * the rank is the line count. The output bits are row-major, the same flatten as
 * {@link NonCubicBilinearAlgorithm}'s {@code W}, so no transpose is applied — and none is guessed: the
 * import gate proves the identity mod 2 ({@code Verifier.residualNonCubicFp(alg, 2)}), so a misread
 * orientation is refused there, never stamped.</p>
 *
 * <p>Read as written, a 0/1 scheme claims nothing over ℤ: the layout is a GF(2) certificate. The
 * class of a pin on such a file is {@code F2} ({@link UpstreamPin}).</p>
 */
public final class Gf2MaskScheme {
	private Gf2MaskScheme() {}

	/** {@code …/{n}x{m}x{p}.txt} or {@code .txt.gz}: groups 1–3 the format. */
	private static final Pattern PATH = Pattern.compile("(?:^|/)(\\d+)x(\\d+)x(\\d+)\\.txt(?:\\.gz)?$");

	private static final Pattern HEX = Pattern.compile("[0-9a-f]+");

	/** Is {@code path} a hex-mask certificate this reader decodes (format named by the file)? */
	public static boolean matchesPath(String path) {
		return PATH.matcher(path).find();
	}

	/** The format {@code {n, m, p}} the file name states, if it is a hex-mask certificate path. */
	public static Optional<int[]> shapeOfPath(String path) {
		Matcher m = PATH.matcher(path);
		if (!m.find()) return Optional.empty();
		return Optional.of(new int[] { Integer.parseInt(m.group(1)), Integer.parseInt(m.group(2)),
				Integer.parseInt(m.group(3)) });
	}

	/** Decode the (decompressed) text of a certificate whose path names its format. */
	public static NonCubicBilinearAlgorithm read(byte[] text, String path) throws IOException {
		int[] s = shapeOfPath(path)
				.orElseThrow(() -> new IOException(path + ": a GF(2) mask file must be named {n}x{m}x{p}.txt[.gz]"));
		return read(text, s[0], s[1], s[2]);
	}

	/**
	 * Decode the text of a ⟨n,m,p⟩ certificate. Refused: a line that is not three lowercase hex masks,
	 * a zero mask (a product that contributes nothing is not a certificate line), a mask with a bit at
	 * or above its matrix size. Blank lines are skipped.
	 */
	public static NonCubicBilinearAlgorithm read(byte[] text, int n, int m, int p) throws IOException {
		int dimU = n * m, dimV = m * p, dimW = n * p;
		List<int[]> us = new ArrayList<>(), vs = new ArrayList<>(), ws = new ArrayList<>();
		String[] lines = new String(text, StandardCharsets.US_ASCII).split("\n");
		for (int ln = 0; ln < lines.length; ln++) {
			String line = lines[ln].strip();
			if (line.isEmpty()) continue;
			String[] t = line.split(" ");
			if (t.length != 3) {
				throw new IOException("GF(2) mask line " + (ln + 1) + ": expected three hex masks 'u v w', got '"
						+ abbreviate(line) + "'");
			}
			us.add(bits(t[0], dimU, "u", ln));
			vs.add(bits(t[1], dimV, "v", ln));
			ws.add(bits(t[2], dimW, "w", ln));
		}
		if (us.isEmpty()) throw new IOException("GF(2) mask file for <" + n + "," + m + "," + p + ">: no product");
		return NonCubicBilinearAlgorithm.fromFactors(n, m, p, ones(dimU, us), ones(dimV, vs), ones(dimW, ws));
	}

	/** The set bits of a hex mask, ascending; refused when zero or wider than {@code width} bits. */
	private static int[] bits(String hex, int width, String which, int ln) throws IOException {
		if (!HEX.matcher(hex).matches()) {
			throw new IOException("GF(2) mask line " + (ln + 1) + ": " + which + " is not a lowercase hex mask: '"
					+ abbreviate(hex) + "'");
		}
		BigInteger mask = new BigInteger(hex, 16);
		if (mask.signum() == 0) throw new IOException("GF(2) mask line " + (ln + 1) + ": " + which + " is zero");
		if (mask.bitLength() > width) {
			throw new IOException("GF(2) mask line " + (ln + 1) + ": " + which + " has bit " + (mask.bitLength() - 1)
					+ ", outside its " + width + " entries");
		}
		int[] out = new int[mask.bitCount()];
		int c = 0;
		for (int b = mask.getLowestSetBit(); b >= 0 && b < width; b = nextSetBit(mask, b + 1, width)) out[c++] = b;
		return out;
	}

	private static int nextSetBit(BigInteger mask, int from, int width) {
		for (int b = from; b < width; b++) if (mask.testBit(b)) return b;
		return -1;
	}

	/** A 0/1 factor with one column per product, the rows of each column given. */
	private static SparseFactorMatrix ones(int rows, List<int[]> cols) {
		int[][] colRows = cols.toArray(new int[0][]);
		double[][] colVals = new double[colRows.length][];
		for (int k = 0; k < colRows.length; k++) {
			colVals[k] = new double[colRows[k].length];
			java.util.Arrays.fill(colVals[k], 1.0);
		}
		return SparseFactorMatrix.fromColumns(rows, colRows, colVals);
	}

	private static String abbreviate(String s) {
		return s.length() <= 80 ? s : s.substring(0, 77) + "...";
	}
}
