package eu.solven.matmul.docs.verify;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.TreeMap;
import java.util.stream.Stream;

import eu.solven.matmul.algebra.Field;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.SchemeIO;
import tools.jackson.databind.JsonNode;

/**
 * Lists the stubs whose stamped {@code fields[]} disagree with what their lineage now implies.
 *
 * <p>Written for the 2026-12-16 fix in {@code FieldAwareLookup.atomFields}: a pinned leaf
 * ({@code shape@hash}) used to contribute the fields of its shape's catalog-best, not its own. So a
 * pinned rational leaf under an integer best was stamped {@code Z} (over-claim), and the reverse
 * under-claimed. The lineage implication is a bound on the fields, not a verdict on the coefficients:
 * repair a listed shape with {@code RestampStubFields --shape=… --apply}, which replays the stub.</p>
 *
 * <p>Output: {@code OVER} (stamped a field the leaves don't support: must be repaired) and
 * {@code UNDER} (the leaves support more than stamped: visible under fewer field selectors), then the
 * {@code --shape=} list for {@code RestampStubFields}.</p>
 */
public class AuditPinnedLeafFields {

	public static void main(String[] args) throws IOException {
		FieldAwareLookup lookup = new FieldAwareLookup(Field.Q);
		List<Path> stubs;
		try (Stream<Path> s = Files.walk(Path.of("src/main/resources/catalog/schemes"))) {
			stubs = s.filter(p -> p.toString().endsWith(".json")).sorted().toList();
		}
		TreeMap<String, String> shapes = new TreeMap<>();
		int over = 0, under = 0, seen = 0;
		for (Path p : stubs) {
			JsonNode root;
			try {
				root = SchemeIO.parseJson(p.toFile());
			} catch (IOException | RuntimeException e) {
				continue;
			}
			if (!root.has("lineage") || !root.toString().contains("@")) continue;
			if (++seen % 1000 == 0) System.out.println("[progress] " + seen + " pinned-leaf stubs checked");
			List<String> stamped = SchemeIO.fieldTags(root);
			List<String> implied;
			try {
				implied = SchemeIO.readLineage(root).map(lookup::fieldNamesFromLineage).orElse(List.of());
			} catch (RuntimeException e) {
				continue;
			}
			if (implied.isEmpty() || implied.equals(stamped)) continue;
			boolean isOver = !implied.containsAll(stamped);
			if (isOver) over++;
			else under++;
			System.out.println((isOver ? "OVER  " : "UNDER ") + p + " stamped=" + stamped + " implied=" + implied);
			JsonNode n = root.get("n");
			shapes.put(n.get(0).asInt() + "x" + n.get(1).asInt() + "x" + n.get(2).asInt(), "");
		}
		System.out.println("AuditPinnedLeafFields: " + seen + " stubs with pinned leaves, " + over + " over-claim, "
				+ under + " under-claim");
		if (!shapes.isEmpty()) System.out.println("--shape=" + String.join(",", shapes.keySet()));
	}
}
