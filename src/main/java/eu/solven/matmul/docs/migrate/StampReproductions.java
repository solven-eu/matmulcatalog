package eu.solven.matmul.docs.migrate;

import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.stream.Stream;

import eu.solven.matmul.catalog.SchemeIO;
import tools.jackson.databind.JsonNode;

/**
 * Notes, on each of our derived schemes, the outside sources that published the same rank: the
 * {@code reproduces} key (user decision, 2026-12-16).
 *
 * <p>When our engine reaches a rank that another source already published (Zortex's ⟨16,18,19⟩=3144,
 * re-derived over the ⟨3,4,6⟩:54 base, say), the derived scheme is ours, dated by our own
 * {@code contribution.found}. It must still say that the rank was published elsewhere, by whom, in which
 * file, and with that source's date. That is the source's declared {@code upstream_contribution.found}
 * when it has one, else the weak {@code upstream_seen.no_later_than} (a commit date). This is a note,
 * not an attribution: composed schemes are not attributed (README), and nothing here compares dates.</p>
 *
 * <p>Only equal ranks count, over characteristic 0, in any orientation (a rank is invariant under
 * transposition symmetry). A lower outside rank means our stub is not the best and needs no note; a
 * higher one means we improved on it. Idempotent: the note is recomputed and replaced on each run, and
 * removed when no source matches any more.</p>
 *
 * <p>{@code mvn exec:java -Dexec.mainClass=eu.solven.matmul.docs.migrate.StampReproductions
 * [-Dexec.args="--execute"]} — dry-run by default.</p>
 */
public class StampReproductions {

	static final Path ROOT = Path.of("src/main/resources/catalog/schemes");

	/** One outside publication of a (format, rank). */
	record Published(String source, String file, String found, String noLaterThan) {

		Map<String, Object> note() {
			Map<String, Object> m = new LinkedHashMap<>();
			m.put("source", source);
			m.put("file", file);
			if (found != null) m.put("declared_found", found);
			else if (noLaterThan != null) m.put("no_later_than", noLaterThan);
			return m;
		}
	}

	public static void main(String[] args) throws IOException {
		boolean execute = Arrays.asList(args).contains("--execute");
		List<Path> files;
		try (Stream<Path> s = Files.walk(ROOT)) {
			files = s.filter(p -> p.toString().endsWith(".json")).sorted().toList();
		}
		Map<String, List<Published>> published = new HashMap<>();
		Map<Path, String> ours = new LinkedHashMap<>();
		int seen = 0;
		for (Path p : files) {
			JsonNode root;
			try {
				root = SchemeIO.parseJson(p.toFile());
			} catch (IOException | RuntimeException e) {
				continue;
			}
			if (++seen % 2000 == 0) System.out.println("[progress] " + seen + "/" + files.size() + " read");
			String key = key(root);
			if (key == null || !charZero(root)) continue;
			String source = root.path("source").asString("");
			if (isOurs(root, source)) {
				if (root.has("lineage")) ours.put(p, key);
			} else {
				published.computeIfAbsent(key, k -> new ArrayList<>())
						.add(new Published(source, ROOT.relativize(p).toString(),
								nonEmpty(root.path("upstream_contribution").path("found").asString("")),
								nonEmpty(root.path("upstream_seen").path("no_later_than").asString(""))));
			}
		}
		int noted = 0, cleared = 0, changed = 0;
		for (Map.Entry<Path, String> e : ours.entrySet()) {
			List<Published> hits = published.getOrDefault(e.getValue(), List.of());
			File f = e.getKey().toFile();
			boolean diff;
			if (hits.isEmpty()) {
				diff = SchemeIO.updateFields(f, Map.of(), List.of("reproduces"), execute);
				if (diff) cleared++;
			} else {
				diff = SchemeIO.updateFields(f, Map.of("reproduces", hits.stream().map(Published::note).toList()),
						List.of("reproduces"), execute);
				noted++;
			}
			if (diff) changed++;
		}
		System.out.println("StampReproductions: " + ours.size() + " derived schemes, " + noted
				+ " reproduce an outside publication, " + cleared + " notes cleared, " + changed + " files "
				+ (execute ? "written" : "would change (dry run; --execute to write)"));
	}

	/** Our own scheme: a derivation (lineage, no outside source), never an imported atom or a pin. */
	static boolean isOurs(JsonNode root, String source) {
		boolean outside = !source.isEmpty() && !"unknown".equals(source)
				&& !source.toLowerCase(java.util.Locale.ROOT).startsWith("derived");
		return !outside && !root.path("lineage").path("ref").asString("").startsWith("Upstream(");
	}

	static boolean charZero(JsonNode root) {
		JsonNode fields = root.path("fields");
		if (!fields.isArray() || fields.isEmpty()) return true; // legacy files without fields[]: characteristic 0
		for (JsonNode f : fields) {
			String v = f.asString();
			if (v.equals("Z") || v.equals("Q") || v.equals("R") || v.equals("C")) return true;
		}
		return false;
	}

	/** Sorted format and rank, {@code "a x b x c @ r"}, or null when the content has no shape. */
	static String key(JsonNode root) {
		JsonNode n = root.path("n");
		int rank = root.path("m").asInt(-1);
		if (!n.isArray() || n.size() != 3 || rank <= 0) return null;
		int[] f = { n.get(0).asInt(), n.get(1).asInt(), n.get(2).asInt() };
		Arrays.sort(f);
		return f[0] + "x" + f[1] + "x" + f[2] + "@" + rank;
	}

	static String nonEmpty(String s) {
		return s == null || s.isEmpty() ? null : s;
	}
}
