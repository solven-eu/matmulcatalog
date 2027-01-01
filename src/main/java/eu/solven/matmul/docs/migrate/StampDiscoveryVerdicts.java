package eu.solven.matmul.docs.migrate;

import java.io.File;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import eu.solven.matmul.catalog.SchemeIO;
import tools.jackson.databind.JsonNode;

/**
 * Stamp per-file discovery verdicts of an audit (CLAUDE.md "Distinguish discoveries from
 * re-discoveries") from a committed TSV, so the verdicts and their evidence live in one reviewable
 * table and the stamping is replayable. {@link RestampContributedProvenance} stamps one verdict per
 * source; this stamps one per file, for a source whose schemes are records at some formats and
 * re-discoveries at others (Aviv Orly's 3,500 files).
 *
 * <p>TSV columns (header line first, {@code #} lines ignored): {@code file} (relative to the schemes
 * root), {@code discovery} ({@code true} / {@code false} / {@code TBD}), {@code attribution_for_rank}
 * (empty unless {@code false}), {@code discovery_note}; further columns are evidence, not stamped.
 * A file whose {@code source} is not {@code --source} is refused (content decides, never the name).
 * The stamped keys are replaced; matrices, hash and lineage are untouched (canonical writer).</p>
 *
 * <pre>mvn -q -ntp exec:java -Dexec.mainClass=eu.solven.matmul.docs.migrate.StampDiscoveryVerdicts \
 *     -Dexec.args="--tsv=references/contributions/orly-2026-discovery-audit.tsv --source='Orly 2026' [--execute]"</pre>
 */
public final class StampDiscoveryVerdicts {
	private StampDiscoveryVerdicts() {}

	static final List<String> KEYS = List.of("discovery", "attribution_for_rank", "discovery_note");

	/** One row of the audit. */
	record Verdict(String file, Object discovery, String attribution, String note) {
		Map<String, Object> stamp() {
			Map<String, Object> m = new LinkedHashMap<>();
			m.put("discovery", discovery);
			if (attribution != null && !attribution.isBlank()) m.put("attribution_for_rank", attribution);
			if (note != null && !note.isBlank()) m.put("discovery_note", note);
			return m;
		}
	}

	static List<Verdict> read(Path tsv) throws IOException {
		List<Verdict> out = new ArrayList<>();
		List<String> lines = Files.readAllLines(tsv, StandardCharsets.UTF_8);
		boolean header = true;
		for (String line : lines) {
			if (line.isBlank() || line.startsWith("#")) continue;
			if (header) {
				header = false;
				if (!line.startsWith("file\t")) throw new IOException(tsv + ": the header must start with 'file<TAB>'");
				continue;
			}
			String[] c = line.split("\t", -1);
			if (c.length < 4) throw new IOException(tsv + ": fewer than 4 columns: " + line);
			Object d = switch (c[1]) {
				case "true" -> Boolean.TRUE;
				case "false" -> Boolean.FALSE;
				case "TBD" -> "TBD";
				default -> throw new IOException(tsv + ": discovery must be true / false / TBD: " + line);
			};
			if (Boolean.FALSE.equals(d) && c[2].isBlank()) {
				throw new IOException(tsv + ": discovery false without attribution_for_rank: " + line);
			}
			out.add(new Verdict(c[0], d, c[2], c[3]));
		}
		return out;
	}

	public static void main(String[] args) throws IOException {
		String tsv = null, source = null, root = "src/main/resources/catalog/schemes";
		boolean execute = false;
		for (String a : args) {
			if (a.startsWith("--tsv=")) tsv = a.substring(6);
			else if (a.startsWith("--source=")) source = a.substring(9);
			else if (a.startsWith("--schemes-root=")) root = a.substring(15);
			else if (a.equals("--execute")) execute = true;
		}
		if (tsv == null || source == null) {
			throw new IllegalArgumentException("usage: StampDiscoveryVerdicts --tsv=<file> --source=<label> [--execute]");
		}
		int changed = 0, same = 0;
		for (Verdict v : read(Path.of(tsv))) {
			File f = Path.of(root).resolve(v.file()).toFile();
			JsonNode node = SchemeIO.parseJson(f);
			if (!source.equals(node.path("source").asString(""))) {
				throw new IllegalStateException(v.file() + ": source is '" + node.path("source").asString("") + "', not '"
						+ source + "'");
			}
			if (SchemeIO.updateFields(f, v.stamp(), KEYS, execute)) changed++;
			else same++;
		}
		System.out.printf("%s: %d file(s) %s, %d unchanged%n", tsv, changed, execute ? "stamped" : "would change", same);
	}
}
