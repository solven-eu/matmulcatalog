package eu.solven.matmul.catalog;

import static org.assertj.core.api.Assertions.assertThat;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

import org.junit.jupiter.api.Test;

import tools.jackson.databind.JsonNode;
import tools.jackson.databind.json.JsonMapper;

/**
 * A derived stub carries no {@code source}: the manifest emits {@code "unknown"} and the SPA shows
 * the lineage formula instead, provided {@code isComposedLineage} (docs/catalog.js) recognises the
 * compact lineage. Otherwise the row reads "(unknown)". It did for 437 stubs (2026-12-26): the
 * Project complement form {@code ∖[…]}, {@code ⊖[…]} and {@code ^ABC->XYZ} were not in the regex,
 * among them the three Project stubs of MetaFlip's Q⟨2,22,29⟩=899 pin (⟨2,22,27⟩=893, ⟨2,22,28⟩=897,
 * ⟨2,21,29⟩=895).
 *
 * <p>The regex is read from catalog.js itself, so the test checks what the page runs.</p>
 */
public class TestSpaRendersEveryDerivedRow {

	private static final Pattern JS_FUNCTION = Pattern.compile(
			"function isComposedLineage\\(compact\\) \\{\\s*if \\(!compact\\) return false;\\s*return /(.+)/\\.test\\(compact\\);",
			Pattern.DOTALL);

	static Pattern composedLineageRegex() throws Exception {
		String js = Files.readString(Path.of("docs/catalog.js"));
		Matcher m = JS_FUNCTION.matcher(js);
		assertThat(m.find()).as("isComposedLineage not found in docs/catalog.js").isTrue();
		// JS and Java agree on this regex's syntax (classes, \b, anchors, escapes).
		return Pattern.compile(m.group(1));
	}

	private static Lineage.Node atom(String shape) {
		return new Lineage.Atom(shape + "@0123456");
	}

	/** Every single-child operator {@link Lineage#prettyCompact} renders is recognised. */
	@Test
	public void every_unary_operator_renders_as_a_composition() throws Exception {
		Pattern composed = composedLineageRegex();
		List<Lineage.Node> nodes = List.of(
				// complement form: drops 1 of 57 coordinates
				new Lineage.Project(atom("2x22x28"), new int[] { 0, 1 }, range(22), skip(28, 4)),
				// keep form: keeps 3 of 9
				new Lineage.Project(atom("3x3x3"), new int[] { 0 }, new int[] { 0 }, new int[] { 0 }),
				new Lineage.SubstProject(atom("3x3x4"), 2, 1),
				new Lineage.Transpose(atom("3x4x5"), "ABC->ACB"),
				new Lineage.AxisFlip(atom("3x3x3"), 1),
				new Lineage.AxisPermute(atom("2x2x2"), new int[] { 1, 0 }, new int[] { 0, 1 }, new int[] { 0, 1 }));
		for (Lineage.Node n : nodes) {
			String compact = Lineage.prettyCompact(n);
			assertThat(composed.matcher(compact).find()).as("SPA does not recognise %s", compact).isTrue();
		}
	}

	/** No catalog row without a source falls through to "(unknown)". */
	@Test
	public void no_sourceless_row_renders_unknown() throws Exception {
		Pattern composed = composedLineageRegex();
		JsonNode root = JsonMapper.builder().build().readTree(Path.of("docs/catalog.json").toFile());
		List<String> unknown = new ArrayList<>();
		for (JsonNode s : root.get("schemes")) {
			String src = s.path("source").asString("");
			if (!src.isBlank() && !src.equals("unknown")) continue;
			String compact = s.path("lineage_compact").asString("");
			if (!composed.matcher(compact).find()) unknown.add(s.path("file").asString() + " :: " + compact);
		}
		assertThat(unknown).as("rows the SPA renders as \"(unknown)\"").isEmpty();
	}

	private static int[] range(int n) {
		int[] out = new int[n];
		for (int i = 0; i < n; i++) out[i] = i;
		return out;
	}

	private static int[] skip(int n, int dropped) {
		int[] out = new int[n - 1];
		for (int i = 0, j = 0; i < n; i++) if (i != dropped) out[j++] = i;
		return out;
	}
}
