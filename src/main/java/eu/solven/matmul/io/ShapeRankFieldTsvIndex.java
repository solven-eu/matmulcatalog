package eu.solven.matmul.io;

import java.io.IOException;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.Locale;
import java.util.Map;
import java.util.Optional;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

/**
 * Reader of a {@code shape rank field file sha256} tab-separated index
 * ({@link UpstreamRepositoryRegistry.IndexFormat#SHAPE_RANK_FIELD_TSV}): MetaFlip's {@code index.tsv},
 * which lists its 38 GF(2) certificates (issue #70). One row per scheme file:
 *
 * <pre>shape	rank	field	file	sha256
 * 2x22x29	899	GF(2)	coefficients/2x22x29.txt.gz	84c6…</pre>
 *
 * <p>The registry declares the class every row must state ({@code field} of the
 * {@link UpstreamRepositoryRegistry.ExtraIndex}); a row stating another one is refused with the whole
 * index, never read as some other class. {@code sha256} is of the raw (compressed) bytes and is checked
 * on download ({@link #checkBytes}).</p>
 */
public final class ShapeRankFieldTsvIndex {
	public static final String HEADER = "shape\trank\tfield\tfile\tsha256";

	private static final Pattern SHAPE = Pattern.compile("(\\d+)x(\\d+)x(\\d+)");

	/** One row. {@code cls} is the normalised class tag ({@code F2}, {@code F3}, {@code ZT}, {@code Z}, {@code Q}). */
	public record Entry(String path, int n, int m, int p, int rank, String cls, String sha256) {}

	private final Map<String, Entry> byPath;

	private ShapeRankFieldTsvIndex(Map<String, Entry> byPath) {
		this.byPath = byPath;
	}

	/** Rows by repo-relative path, in file order. */
	public Map<String, Entry> entries() {
		return byPath;
	}

	public Optional<Entry> entry(String path) {
		return Optional.ofNullable(byPath.get(path));
	}

	/**
	 * The algebra names an index may state, normalised to our tags: {@code GF(2)} / {@code F2} / {@code Z2}
	 * → {@code F2}, {@code GF(3)} / {@code F3} → {@code F3}; {@code ZT}, {@code Z}, {@code Q} as is.
	 */
	public static String normaliseField(String raw) {
		String t = raw.strip().toUpperCase(Locale.ROOT);
		return switch (t) {
			case "GF(2)", "F2", "Z2", "Z/2", "GF2" -> "F2";
			case "GF(3)", "F3", "Z3", "Z/3", "GF3" -> "F3";
			case "ZT", "Z", "Q" -> t;
			default -> throw new IllegalArgumentException("index field '" + raw + "' names no algebra we read");
		};
	}

	/**
	 * Parse the index text. Every row must state {@code expectedField} (after normalisation), name its
	 * format as {@code NxMxP}, carry a positive rank and a 64-hex sha256; any other row refuses the index.
	 */
	public static ShapeRankFieldTsvIndex parse(String text, String expectedField) {
		String[] lines = text.split("\n", -1);
		if (lines.length == 0 || !lines[0].strip().equals(HEADER)) {
			throw new IllegalArgumentException("not a shape/rank/field/file/sha256 index: header is '"
					+ (lines.length == 0 ? "" : lines[0].strip()) + "'");
		}
		Map<String, Entry> out = new LinkedHashMap<>();
		for (int i = 1; i < lines.length; i++) {
			String line = lines[i].strip();
			if (line.isEmpty()) continue;
			String[] c = line.split("\t", -1);
			if (c.length != 5) throw new IllegalArgumentException("index row " + (i + 1) + ": expected 5 columns: " + line);
			Matcher s = SHAPE.matcher(c[0]);
			if (!s.matches()) throw new IllegalArgumentException("index row " + (i + 1) + ": shape '" + c[0] + "'");
			int rank = Integer.parseInt(c[1]);
			if (rank <= 0) throw new IllegalArgumentException("index row " + (i + 1) + ": rank " + rank);
			String cls = normaliseField(c[2]);
			if (!cls.equals(expectedField)) {
				throw new IllegalArgumentException("index row " + (i + 1) + ": field " + c[2] + " (" + cls
						+ ") but the registry declares this index " + expectedField);
			}
			if (!c[4].matches("[0-9a-f]{64}")) {
				throw new IllegalArgumentException("index row " + (i + 1) + ": sha256 '" + c[4] + "'");
			}
			Entry e = new Entry(c[3], Integer.parseInt(s.group(1)), Integer.parseInt(s.group(2)),
					Integer.parseInt(s.group(3)), rank, cls, c[4]);
			if (out.put(e.path(), e) != null) {
				throw new IllegalArgumentException("index row " + (i + 1) + ": " + e.path() + " listed twice");
			}
		}
		return new ShapeRankFieldTsvIndex(Collections.unmodifiableMap(out));
	}

	/** The raw bytes must be the ones the index hashed. */
	public static void checkBytes(Entry e, byte[] raw) throws IOException {
		String got = UpstreamPin.sha256(raw);
		if (!got.equals(e.sha256())) {
			throw new IOException(e.path() + ": sha256 " + got + " differs from the index's " + e.sha256());
		}
	}
}
