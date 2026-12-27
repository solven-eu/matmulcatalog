package eu.solven.matmul.docs.migrate;

import java.io.File;
import java.io.IOException;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import eu.solven.matmul.catalog.SchemeIO;
import tools.jackson.databind.JsonNode;

/**
 * Credits Aviv Orly on a derived stub that re-derives a rank he posted in a {@code solven-eu/matmulcatalog}
 * issue (#32–#47, all opened 2026-12-09, schemes in gists under CC BY 4.0).
 *
 * <p>The gists cannot be pinned (no repository, no commit), so those schemes are not in the catalog; our
 * engines rebuild most of them as lineages of catalog atoms (the constructions the issues describe:
 * uneven Strassen / ⟨2,3,4⟩:20 block recombinations, dead products removed). Such a stub is ours as a
 * construction, but the <em>rank</em> was first published by Orly: {@code discovery: false} and
 * {@code attribution_for_rank} name him and the issue. A stub <em>below</em> the posted rank is our
 * improvement on it: {@code discovery: true} and a note recording the posted rank it beats.</p>
 *
 * <p>Usage: {@code --stamp=<file>:<posted>:<issue>[:<field>][,…] [--execute]} (dry-run by default);
 * {@code field} names the field of a field-only gap. Replaces the credit keys it owns ({@link #KEYS}).</p>
 */
public final class OrlyCredit {
	private OrlyCredit() {}

	static final String DATE = "2026-12-09";

	static String issueUrl(int issue) {
		return "https://github.com/solven-eu/matmulcatalog/issues/" + issue;
	}

	/** The keys to stamp on a stub of rank {@code rank} for a row Orly posted at {@code posted}. */
	static Map<String, Object> credit(int rank, int posted, int issue) {
		return credit(rank, posted, issue, null);
	}

	/**
	 * {@code field}: the field the row was a gap over when it was only a field gap (a lower rank already held
	 * over Q, not over F₃ / Z / F₂), else null.
	 */
	static Map<String, Object> credit(int rank, int posted, int issue, String field) {
		String over = field == null ? "" : " over " + field;
		Map<String, Object> m = new LinkedHashMap<>();
		if (rank > posted) {
			throw new IllegalArgumentException("rank " + rank + " above the posted " + posted + ": nothing to credit");
		}
		if (rank == posted) {
			m.put("discovery", false);
			m.put("attribution_for_rank", "Rank" + over + " first published by Aviv Orly, " + issueUrl(issue) + " (" + DATE
					+ ", explicit scheme in a gist, CC BY 4.0). This stub re-derives it as a lineage of catalog atoms"
					+ " (no coefficient copied); the rank is his, not a discovery of this engine.");
		} else {
			m.put("discovery", true);
			m.put("discovery_note", "Below the " + posted + " Aviv Orly posted" + over + " for this format in "
					+ issueUrl(issue) + " (" + DATE + ", CC BY 4.0), the best rank we knew of" + over
					+ (field == null ? "" : " (lower ranks hold over Q only)") + "; a lineage of catalog atoms."
					+ " A bound, not an optimum.");
		}
		m.put("reproduces_issue", issueUrl(issue));
		return m;
	}

	static final List<String> KEYS = List.of("discovery", "attribution_for_rank", "discovery_note", "reproduces_issue");

	static void stamp(File f, int rank, int posted, int issue) throws IOException {
		SchemeIO.updateFields(f, credit(rank, posted, issue), List.of(), true);
	}

	public static void main(String[] args) throws IOException {
		boolean execute = List.of(args).contains("--execute");
		for (String a : args) {
			if (!a.startsWith("--stamp=")) continue;
			for (String tok : a.substring(8).split(",")) {
				String[] t = tok.trim().split(":");
				File f = new File(t[0]);
				JsonNode root = SchemeIO.parseJson(f);
				int rank = root.path("m").asInt();
				boolean diff = SchemeIO.updateFields(f, credit(rank, Integer.parseInt(t[1]), Integer.parseInt(t[2]),
						t.length > 3 ? t[3] : null), KEYS, execute);
				System.out.printf("%s %s r=%d posted=%s issue #%s%n", execute ? "STAMPED" : "(dry)", f.getName(), rank,
						t[1], t[2]);
				if (!diff) System.out.println("   (unchanged)");
			}
		}
	}
}
