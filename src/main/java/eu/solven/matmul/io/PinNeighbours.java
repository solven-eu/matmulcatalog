package eu.solven.matmul.io;

import java.io.IOException;
import java.io.UncheckedIOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Set;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import java.util.stream.Stream;

/**
 * The pinned stubs of the catalog (lineage atom {@code Upstream(...)}, see {@link UpstreamPin}) and
 * the formats just below them.
 *
 * <p>Dropping one row, column or slice of a scheme never adds a product, so a format one step
 * below a pinned ⟨n,m,p⟩:r costs at most r. Nothing applied that to the pins: the He 2026 pins
 * (2026-11-29) sat for two weeks above 24 neighbours the catalog still recorded worse, e.g.
 * ⟨16,18,19⟩=3204 under He's ⟨17,18,19⟩=3133 (projection gives 3105). The sync now projects every
 * pin onto these neighbours ({@code ProjectFmmGaps --pin-neighbours}), and
 * {@code TestPinNeighboursProjected} fails when a neighbour's catalog-best stands above its
 * pinned parent.</p>
 */
public final class PinNeighbours {
	private PinNeighbours() {}

	/** A pinned stub: its format as written in the file and its rank. */
	public record Pin(Path file, int n, int m, int p, int rank) {
		public int[] sortedShape() {
			int[] s = { n, m, p };
			Arrays.sort(s);
			return s;
		}
	}

	private static final Pattern N = Pattern.compile("\"n\"\\s*:\\s*\\[\\s*(\\d+)\\s*,\\s*(\\d+)\\s*,\\s*(\\d+)\\s*]");
	private static final Pattern M = Pattern.compile("\"m\"\\s*:\\s*(\\d+)");
	/** The lineage IS the pinned atom (a stub merely standing on a pin, e.g. its projection, is no pin). */
	private static final Pattern PIN_LINEAGE =
			Pattern.compile("\"lineage\"\\s*:\\s*\\{\\s*\"op\"\\s*:\\s*\"Atom\"\\s*,\\s*\"ref\"\\s*:\\s*\"Upstream\\(");

	/**
	 * Every characteristic-0 pinned stub under {@code schemesRoot} (a stub is small: the whole file is
	 * read). GF(2) pins ({@code class=F2}) are left out: their rank says nothing over ℚ.
	 */
	public static List<Pin> pins(Path schemesRoot) {
		return pins(schemesRoot, null);
	}

	private static final Pattern FIELDS = Pattern.compile("\"fields\"\\s*:\\s*\\[([^\\]]*)]");

	/**
	 * The pinned stubs whose neighbours a sweep over {@code primeField} ({@code "F2"} / {@code "F3"})
	 * should project: every pin whose {@code fields[]} names it — the GF(2) certificates
	 * ({@code class=F2}) and the char-0 pins whose coefficients reduce mod p. {@code null} (or a
	 * characteristic-0 tag) gives {@link #pins(Path)}: the char-0 pins, GF(2) certificates left out.
	 * An F₂ rank bounds the F₂ rank of its neighbours only, so the F₂ list is compared with the F₂
	 * catalog, never with the ℚ one.
	 */
	public static List<Pin> pins(Path schemesRoot, String primeField) {
		boolean prime = "F2".equals(primeField) || "F3".equals(primeField);
		List<Pin> out = new ArrayList<>();
		try (Stream<Path> walk = Files.walk(schemesRoot)) {
			walk.filter(f -> f.getFileName().toString().endsWith(".json")).sorted().forEach(f -> {
				try {
					// Pinned stubs are a few KB; anything large carries matrices and is no pin.
					if (Files.size(f) > 64 * 1024) return;
					String s = Files.readString(f, StandardCharsets.UTF_8);
					if (!PIN_LINEAGE.matcher(s).find()) return;
					// A GF(2) certificate (class=F2, issue #70) bounds its neighbours over F₂ only: compared
					// with the ℚ catalog it would report every char-0 neighbour as stale.
					if (prime) {
						Matcher fl = FIELDS.matcher(s);
						if (!fl.find() || !fl.group(1).contains("\"" + primeField + "\"")) return;
					} else if (s.contains(",class=F2,")) {
						return;
					}
					Matcher n = N.matcher(s);
					Matcher m = M.matcher(s);
					if (!n.find() || !m.find()) return;
					out.add(new Pin(f, Integer.parseInt(n.group(1)), Integer.parseInt(n.group(2)),
							Integer.parseInt(n.group(3)), Integer.parseInt(m.group(1))));
				} catch (IOException e) {
					throw new UncheckedIOException(e);
				}
			});
		} catch (IOException e) {
			throw new UncheckedIOException(e);
		}
		return out;
	}

	/**
	 * The sorted formats {@code 1..maxStep} steps below {@code pin} along one axis (each axis ≥ 2),
	 * excluding the pinned formats themselves.
	 */
	public static List<int[]> below(Pin pin, int maxStep) {
		List<int[]> out = new ArrayList<>();
		int[] base = { pin.n(), pin.m(), pin.p() };
		for (int axis = 0; axis < 3; axis++) {
			for (int d = 1; d <= maxStep; d++) {
				int[] s = base.clone();
				s[axis] -= d;
				if (Math.min(s[0], Math.min(s[1], s[2])) < 2) continue;
				Arrays.sort(s);
				out.add(s);
			}
		}
		return out;
	}

	/**
	 * Distinct neighbour formats of every pin, largest max-axis first (parents before children). A format
	 * that holds a pin of its own is still a target: a neighbour pin can beat it (Paprzycki's ⟨4,7,45⟩=860
	 * projects to ⟨4,7,44⟩ ≤ 860, under his own ⟨4,7,44⟩ pin at 863; skipping pinned formats left it stale
	 * while {@code TestPinNeighboursProjected} flagged it, 2027-01-02). The projection writes only wins.
	 */
	public static List<int[]> neighbourFormats(List<Pin> pins, int maxStep) {
		Set<String> seen = new LinkedHashSet<>();
		List<int[]> out = new ArrayList<>();
		for (Pin p : pins) {
			for (int[] s : below(p, maxStep)) {
				String k = key(s);
				if (!seen.add(k)) continue;
				out.add(s);
			}
		}
		out.sort(Comparator.<int[]>comparingInt(s -> -s[2]).thenComparingInt(s -> s[0]).thenComparingInt(s -> s[1]));
		return out;
	}

	private static String key(int[] s) {
		return s[0] + "x" + s[1] + "x" + s[2];
	}
}
