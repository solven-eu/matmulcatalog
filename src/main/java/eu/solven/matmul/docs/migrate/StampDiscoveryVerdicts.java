package eu.solven.matmul.docs.migrate;

import java.io.File;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import eu.solven.matmul.catalog.SchemeIO;

/**
 * Stamps the discovery verdict of freshly written schemes from a TSV the run that found them produced
 * (CLAUDE.md, "Distinguish discoveries from re-discoveries"): one row per file,
 * {@code path<TAB>discovery<TAB>attribution_for_rank<TAB>discovery_note}, path relative to the schemes root,
 * {@code discovery} one of {@code true} / {@code false} / {@code TBD}, an empty attribution is not stamped.
 * Only these keys are written, through the canonical writer ({@link SchemeIO#updateFields}); matrices, hash and
 * lineage are untouched. Dry-run unless {@code --execute}.
 *
 * <p>Args: {@code --verdicts=file.tsv [--execute]}.</p>
 */
public final class StampDiscoveryVerdicts {
	private StampDiscoveryVerdicts() {}

	static final List<String> KEYS = List.of("discovery", "attribution_for_rank", "discovery_note");

	public static void main(String[] args) throws Exception {
		String verdicts = null;
		boolean execute = false;
		for (String a : args) {
			if (a.startsWith("--verdicts=")) verdicts = a.substring(11);
			else if (a.equals("--execute")) execute = true;
			else throw new IllegalArgumentException("unknown arg " + a);
		}
		if (verdicts == null) throw new IllegalArgumentException("--verdicts is required");
		int changed = 0, rows = 0;
		for (String line : Files.readAllLines(Path.of(verdicts))) {
			if (line.isBlank() || line.startsWith("#")) continue;
			String[] c = line.split("\t", -1);
			if (c.length < 4) throw new IllegalArgumentException("expected 4 columns: " + line);
			File f = MaterialiseDceRecombinations.ROOT.resolve(c[0]).toFile();
			if (!f.isFile()) throw new IllegalArgumentException("no such scheme: " + f);
			rows++;
			if (changed(f, fields(c), execute)) changed++;
		}
		System.out.printf("%d rows, %d files %s%n", rows, changed, execute ? "stamped" : "would change (dry-run)");
	}

	static Map<String, Object> fields(String[] c) {
		Map<String, Object> m = new LinkedHashMap<>();
		m.put("discovery", switch (c[1]) {
			case "true" -> Boolean.TRUE;
			case "false" -> Boolean.FALSE;
			case "TBD" -> "TBD";
			default -> throw new IllegalArgumentException("discovery must be true/false/TBD: " + c[1]);
		});
		if (!c[2].isBlank()) m.put("attribution_for_rank", c[2]);
		if (!c[3].isBlank()) m.put("discovery_note", c[3]);
		return m;
	}

	private static boolean changed(File f, Map<String, Object> fields, boolean execute) throws Exception {
		// the provenance keys are replaced as a set: a re-run with a revised verdict must not keep a stale one
		return SchemeIO.updateFields(f, fields, KEYS, execute);
	}
}
