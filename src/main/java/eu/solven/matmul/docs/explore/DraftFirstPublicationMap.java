package eu.solven.matmul.docs.explore;

import java.io.ByteArrayInputStream;
import java.io.File;
import java.io.IOException;
import java.io.InputStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.time.LocalDate;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.Comparator;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

import tools.jackson.databind.JsonNode;
import tools.jackson.databind.ObjectMapper;
import tools.jackson.databind.node.ArrayNode;
import tools.jackson.databind.node.ObjectNode;

/**
 * <b>DRAFT — not a published attribution.</b> Tries to rebuild who published each format's best
 * characteristic-0 rank first, from the dated evidence this repository can reach. Output goes to
 * {@code target/first-publication-draft.json}; nothing in {@code docs/} or the SPA reads it.
 *
 * <p><b>Policy (user decision, 2026-12-16).</b> Composed schemes are not attributed (README,
 * "Attribution of composed schemes"; {@code CLAUDE.md}): many are common knowledge, DIS09 and
 * FMM-Lille computed far more than they flagged as new, and so did we. This draft is kept to see how
 * far the evidence goes, and in case better evidence appears. Its first run (2026-12-16, 5 467
 * formats) left 1 088 undetermined; most "firsts" among composed ranks only reflected when each
 * catalog happened to be snapshotted (~650 formats sat in both our catalog and FMM-Lille's at our
 * 2026-06-16 root).</p>
 *
 * <p><b>Direction (user, 2026-12-16): declared dates first; weaker evidence only when labelled.</b> A
 * per-scheme {@code contribution} section in the index format ({@code matmulcatalog-index/1},
 * PUBLISHING_SCHEMES.md) carries declared dates, stamped as {@code upstream_contribution}: they come first. Without one, the
 * importer's {@code upstream_seen.no_later_than} (a committer date) and git archaeology like this
 * draft's are acceptable as "no later than" bounds, never as discovery dates. Other evidence that
 * could help:</p>
 * <ul>
 * <li>past snapshots of FMM-Lille's table (from its maintainer, or Wayback Machine captures of
 * {@code fmm.univ-lille.fr/{n}x{m}x{p}.html}): today its side is only "no later than our first
 * snapshot";</li>
 * <li>the pre-2026-06-16 history of our own catalog, in {@code solven-eu/matmulcatalog-archive}
 * (old file names; not read yet);</li>
 * <li>Perminov's per-format sub-source (his {@code status.json} has one; our snapshot drops it).</li>
 * </ul>
 *
 * <p><b>Evidence as intervals.</b> Every claim "party P published rank r for this format" becomes a
 * date interval {@code [earliest, latest]}: {@code dated} {@code [d, d]} (a commit adding the scheme
 * here after the 2026-06-16 root, or adding the file to its origin repository), {@code no-later-than}
 * {@code [−∞, d]} (a snapshot listing it, a file present at our root, a file in Perminov's mirror for
 * another author), {@code year} / {@code month} (a paper year, an arXiv identifier's month). Claims of
 * one party are intersected. A party is {@code first} only if its latest date precedes every other
 * party's earliest; otherwise {@code undetermined}, listing every party that could have been first.
 * Parties are keyed by the first word of their label (author or catalog), FMM-Lille's formula
 * descriptions by {@link #FMM}.</p>
 *
 * <p>Run from the repository root, the schemes submodule initialised:
 * {@code mvn -q exec:java -Dexec.mainClass=eu.solven.matmul.docs.explore.DraftFirstPublicationMap}.
 * Clones the wired repositories without blobs into {@code ~/.cache/matmulcatalog/upstream-git}.</p>
 */
public class DraftFirstPublicationMap {

	static final LocalDate MIN = LocalDate.of(1900, 1, 1);
	static final String OURS = "matmulcatalog";
	/** FMM-Lille's own derivations are described by their formula, not an author: they are Sedoglavic's. */
	static final String FMM = "fmm-lille";
	static final String CATALOG = "src/main/resources/catalog";
	static final Path OUT = Path.of("target/first-publication-draft.json");
	static final Path UPSTREAM_GIT = Path.of(System.getProperty("user.home"), ".cache", "matmulcatalog",
			"upstream-git");

	/** Project names → the first author FMM-Lille cites for them, so the two meet as one party. */
	static final Map<String, String> ALIASES = Map.of("alphaevolve", "novikov", "alphatensor", "fawzi", "https",
			"fawzi" /* the AlphaTensor npz URL used as a source label */);

	static final Pattern YEAR = Pattern.compile("\\b(19[5-9]\\d|20[0-4]\\d)\\b");
	static final Pattern ARXIV = Pattern.compile("arxiv\\.org/(?:abs|pdf)/(\\d{2})(\\d{2})\\.\\d{4,5}");

	/** One piece of evidence: party, rank, interval, how it is known. */
	record Claim(String party, String label, int rank, LocalDate earliest, LocalDate latest, String tier,
			String evidence) {
	}

	/** All claims of one party for one (format, rank), intersected. */
	record Party(String party, List<String> labels, LocalDate earliest, LocalDate latest, String tier,
			List<String> evidence) {
	}

	/** The verdict for one format: its best rank, who was first, or who could have been. */
	record Verdict(String format, int rank, String status, String first, List<Party> candidates, List<Party> all,
			boolean heldHere, boolean derivedHere) {
	}

	private static final ObjectMapper MAPPER = new ObjectMapper();

	public static void main(String[] args) throws IOException {
		Map<String, List<Claim>> claims = new TreeMap<>();
		Map<String, Integer> catalogBest = new HashMap<>();
		Map<String, Boolean> catalogBestDerived = new HashMap<>();

		Map<String, LocalDate> firstAdd = schemeFirstAdds();
		LocalDate root = firstAdd.values().stream().min(Comparator.naturalOrder()).orElse(MIN);
		catalogClaims(claims, catalogBest, catalogBestDerived, firstAdd, derivedLabelFirstAdds(), root);
		snapshotClaims(claims, "references/catalogs/fmm-lille-catalog.json", "FMM-Lille");
		snapshotClaims(claims, "references/catalogs/perminov-catalog.json", "Perminov catalog");
		snapshotClaims(claims, "references/catalogs/perminov-serendipitous-catalog.json", "Perminov catalog");
		upstreamCommitClaims(claims);
		upstreamRankClaims(claims);
		citedBoundClaims(claims);

		List<Verdict> verdicts = new ArrayList<>();
		for (Map.Entry<String, List<Claim>> e : claims.entrySet()) {
			Verdict v = verdict(e.getKey(), e.getValue(), catalogBest.get(e.getKey()),
					Boolean.TRUE.equals(catalogBestDerived.get(e.getKey())));
			if (v != null) verdicts.add(v);
		}
		write(verdicts, root);
	}

	// ── verdict ─────────────────────────────────────────────────────────────

	static Verdict verdict(String format, List<Claim> claims, Integer heldRank, boolean heldDerived) {
		int best = claims.stream().mapToInt(Claim::rank).min().orElse(Integer.MAX_VALUE);
		if (best == Integer.MAX_VALUE) return null;
		List<Party> parties = parties(claims.stream().filter(c -> c.rank() == best).toList());
		LocalDate minLatest = parties.stream().map(Party::latest).min(Comparator.naturalOrder()).orElseThrow();
		List<Party> candidates = parties.stream().filter(p -> !p.earliest().isAfter(minLatest)).toList();
		String first = candidates.size() == 1 ? candidates.get(0).party() : null;
		boolean held = heldRank != null && heldRank == best;
		return new Verdict(format, best, first != null ? "first" : "undetermined", first, candidates, parties, held,
				held && heldDerived);
	}

	/** Groups claims by party and intersects their intervals (all of one party's evidence is true). */
	static List<Party> parties(List<Claim> claims) {
		Map<String, List<Claim>> by = new LinkedHashMap<>();
		for (Claim c : claims) by.computeIfAbsent(c.party(), k -> new ArrayList<>()).add(c);
		List<Party> out = new ArrayList<>();
		for (Map.Entry<String, List<Claim>> e : by.entrySet()) {
			List<Claim> cs = e.getValue();
			LocalDate earliest = MIN, latest = LocalDate.MAX;
			for (Claim c : cs) {
				if (c.earliest().isAfter(earliest)) earliest = c.earliest();
				if (c.latest().isBefore(latest)) latest = c.latest();
			}
			if (earliest.isAfter(latest)) {
				// Inconsistent evidence (two publications under one key, e.g. a 2023 and a 2026 paper of
				// one author): keep the claim that ends first, the strongest statement of priority.
				Claim c = cs.stream().min(Comparator.comparing(Claim::latest)).orElseThrow();
				earliest = c.earliest();
				latest = c.latest();
			}
			out.add(new Party(e.getKey(), cs.stream().map(Claim::label).distinct().toList(), earliest, latest,
					tier(earliest, latest), cs.stream().map(Claim::evidence).distinct().toList()));
		}
		out.sort(Comparator.comparing(Party::latest).thenComparing(Party::earliest));
		return out;
	}

	static String tier(LocalDate earliest, LocalDate latest) {
		if (earliest.equals(latest)) return "dated";
		if (earliest.equals(MIN)) return "no-later-than";
		if (earliest.getDayOfYear() == 1 && latest.equals(earliest.plusYears(1).minusDays(1))) return "year";
		if (earliest.getDayOfMonth() == 1 && latest.equals(earliest.plusMonths(1).minusDays(1))) return "month";
		return "interval";
	}

	static String partyKey(String label) {
		if (label.contains("⟨") || label.contains("⊗")) return FMM;
		Matcher m = Pattern.compile("[A-Za-z][A-Za-z\\-]*").matcher(label);
		String k = m.find() ? m.group().toLowerCase(Locale.ROOT) : label.toLowerCase(Locale.ROOT);
		return ALIASES.getOrDefault(k, k);
	}

	static String formatKey(int a, int b, int c) {
		int[] f = { a, b, c };
		Arrays.sort(f);
		return f[0] + "x" + f[1] + "x" + f[2];
	}

	/** An arXiv identifier {@code yymm.nnnnn} dates a paper's first version to that month. */
	static LocalDate[] arxivMonth(String url) {
		Matcher m = ARXIV.matcher(url);
		if (!m.find()) return null;
		LocalDate start = LocalDate.of(2000 + Integer.parseInt(m.group(1)), Integer.parseInt(m.group(2)), 1);
		return new LocalDate[] { start, start.plusMonths(1).minusDays(1) };
	}

	static void add(Map<String, List<Claim>> claims, String format, Claim c) {
		claims.computeIfAbsent(format, k -> new ArrayList<>()).add(c);
	}

	// ── our catalog ─────────────────────────────────────────────────────────

	/** Path (relative to the schemes root) → date of its first commit, following renames. */
	static Map<String, LocalDate> schemeFirstAdds() throws IOException {
		Map<String, LocalDate> first = new HashMap<>();
		LocalDate d = MIN;
		for (String l : git(CATALOG, "log", "--reverse", "-M", "--name-status", "--date=short", "--format=@%ad", "--",
				"schemes")) {
			if (l.startsWith("@")) {
				d = LocalDate.parse(l.substring(1));
				continue;
			}
			String[] t = l.split("\t");
			if (t.length == 2 && t[0].equals("A")) first.putIfAbsent(t[1], d);
			if (t.length == 3 && t[0].startsWith("R")) first.putIfAbsent(t[2], first.getOrDefault(t[1], d));
		}
		return first;
	}

	/**
	 * Earliest date any file labelled {@code {shape}-r{rank}-derived…} was added, deleted ones included.
	 * The filename is a historical label here: those files are gone, their content cannot be read.
	 */
	static Map<String, LocalDate> derivedLabelFirstAdds() throws IOException {
		Pattern label = Pattern.compile("(?:^|/)(\\d+)x(\\d+)x(\\d+)-r(\\d+)-derived[^/]*\\.json$");
		Map<String, LocalDate> first = new HashMap<>();
		LocalDate d = MIN;
		for (String l : git(CATALOG, "log", "--reverse", "--no-renames", "--diff-filter=A", "--name-only",
				"--date=short", "--format=@%ad", "--", "schemes")) {
			if (l.startsWith("@")) {
				d = LocalDate.parse(l.substring(1));
				continue;
			}
			Matcher m = label.matcher(l);
			if (m.find()) {
				first.putIfAbsent(formatKey(Integer.parseInt(m.group(1)), Integer.parseInt(m.group(2)),
						Integer.parseInt(m.group(3))) + "@" + m.group(4), d);
			}
		}
		return first;
	}

	static void catalogClaims(Map<String, List<Claim>> claims, Map<String, Integer> best,
			Map<String, Boolean> bestDerived, Map<String, LocalDate> firstAdd, Map<String, LocalDate> derivedLabelFirst,
			LocalDate root) throws IOException {
		for (JsonNode s : MAPPER.readTree(new File("docs/catalog.json")).path("schemes")) {
			List<String> fields = new ArrayList<>();
			s.path("fields").forEach(x -> fields.add(x.asString()));
			if (!fields.contains("Q")) continue;
			JsonNode f = s.path("format");
			String fmt = formatKey(f.get(0).asInt(), f.get(1).asInt(), f.get(2).asInt());
			int rank = s.path("rank").asInt();
			String source = s.path("source").asString("unknown");
			boolean atom = s.path("atom").asBoolean(false);
			boolean derived = !atom
					&& ("unknown".equals(source) || source.toLowerCase(Locale.ROOT).startsWith("derived"));
			int held = best.getOrDefault(fmt, Integer.MAX_VALUE);
			if (held > rank || held == rank && derived) {
				best.put(fmt, rank);
				bestDerived.put(fmt, derived);
			}
			String file = s.path("file").asString();
			LocalDate added = firstAdd.get("schemes/" + file);
			if (derived) {
				LocalDate d = derivedLabelFirst.getOrDefault(fmt + "@" + rank, added);
				if (d == null) continue;
				if (added != null && added.isBefore(d)) d = added;
				boolean atRoot = d.equals(root);
				add(claims, fmt, new Claim(OURS, "matmulcatalog (derived)", rank, atRoot ? MIN : d, d,
						atRoot ? "no-later-than" : "dated",
						"schemes repository: first commit carrying a derived ⟨" + fmt + "⟩:" + rank));
			} else if (atom && !"unknown".equals(source)) {
				if (added != null) {
					add(claims, fmt, new Claim(partyKey(source), source, rank, MIN, added, "no-later-than",
							"imported here (" + file + ")"));
				}
				int year = s.path("year").asInt(0);
				if (year > 1900) {
					add(claims, fmt, new Claim(partyKey(source), source, rank, LocalDate.of(year, 1, 1),
							LocalDate.of(year, 12, 31), "year", "the import's year field"));
				}
			}
		}
	}

	// ── other catalogs, through the git history of our snapshots ───────────

	/**
	 * Every version of a snapshot in this repository's history: the first version listing a (format,
	 * rank) dates it "no later than" that commit. An entry's reference label and year, or its paper's
	 * arXiv month, become claims of that author.
	 */
	static void snapshotClaims(Map<String, List<Claim>> claims, String path, String catalog) throws IOException {
		Map<String, LocalDate> seen = new HashMap<>();
		Map<String, JsonNode> lastEntry = new HashMap<>();
		for (String l : git(".", "log", "--reverse", "--date=short", "--format=%H %ad", "--", path)) {
			String[] t = l.split(" ");
			JsonNode root;
			try (InputStream in = gitShow(t[0] + ":" + path)) {
				root = MAPPER.readTree(in);
			} catch (IOException | RuntimeException e) {
				continue; // a version that does not parse: skip it
			}
			for (JsonNode e : root.path("entries")) {
				if (e.has("field") && !List.of("Z", "ZT", "Q", "R", "C").contains(e.path("field").asString())) continue;
				JsonNode f = e.path("format");
				String k = formatKey(f.get(0).asInt(), f.get(1).asInt(), f.get(2).asInt()) + "@"
						+ e.path("rank").asInt();
				seen.putIfAbsent(k, LocalDate.parse(t[1]));
				lastEntry.put(k, e);
			}
		}
		for (Map.Entry<String, LocalDate> s : seen.entrySet()) {
			String fmt = s.getKey().substring(0, s.getKey().indexOf('@'));
			int rank = Integer.parseInt(s.getKey().substring(s.getKey().indexOf('@') + 1));
			JsonNode e = lastEntry.get(s.getKey());
			String desc = e.path("description").asString(e.path("source").asString(""))
					.replaceAll("\\s*\\[(DOI|pdf|url|arXiv)\\]", "").trim();
			String label = desc.isEmpty() ? catalog : desc;
			String party = partyKey(label);
			add(claims, fmt, new Claim(party, label, rank, MIN, s.getValue(), "no-later-than",
					catalog + " as snapshotted here (" + path + ")"));
			LocalDate[] month = arxivMonth(e.path("source_paper_url").asString(""));
			if (month != null) {
				add(claims, fmt, new Claim(party, label, rank, month[0], month[1], "month",
						"arXiv identifier " + e.path("source_paper_url").asString("")));
			}
			Matcher y = YEAR.matcher(desc);
			if (y.find()) {
				int year = Integer.parseInt(y.group(1));
				add(claims, fmt, new Claim(party, label, rank, LocalDate.of(year, 1, 1), LocalDate.of(year, 12, 31),
						"year", catalog + " reference " + e.path("references")));
			}
		}
	}

	/** Every version of {@code upstream-repo-ranks.json} plus the working copy. */
	static List<JsonNode> upstreamRankVersions(List<LocalDate> dates) throws IOException {
		String path = "references/catalogs/upstream-repo-ranks.json";
		List<JsonNode> versions = new ArrayList<>();
		for (String l : git(".", "log", "--reverse", "--date=short", "--format=%H %ad", "--", path)) {
			String[] t = l.split(" ");
			try (InputStream in = gitShow(t[0] + ":" + path)) {
				versions.add(MAPPER.readTree(in));
				dates.add(LocalDate.parse(t[1]));
			} catch (IOException | RuntimeException e) {
				// a version that does not parse: skip it
			}
		}
		versions.add(MAPPER.readTree(new File(path)));
		dates.add(LocalDate.now());
		return versions;
	}

	/** A repository's rank first listed in our ranks file: "no later than" that version. */
	static void upstreamRankClaims(Map<String, List<Claim>> claims) throws IOException {
		List<LocalDate> dates = new ArrayList<>();
		List<JsonNode> versions = upstreamRankVersions(dates);
		Map<String, LocalDate> seen = new HashMap<>();
		for (int i = 0; i < versions.size(); i++) {
			LocalDate d = dates.get(i);
			for (Map.Entry<String, JsonNode> r : versions.get(i).path("repos").properties()) {
				String source = r.getValue().path("source").asString(r.getKey());
				for (Map.Entry<String, JsonNode> x : r.getValue().path("ranks").properties()) {
					String[] f = x.getKey().split("x");
					if (f.length != 3) continue;
					seen.putIfAbsent(formatKey(Integer.parseInt(f[0]), Integer.parseInt(f[1]), Integer.parseInt(f[2]))
							+ "@" + x.getValue().path("rank").asInt(0) + "@" + source, d);
				}
			}
		}
		for (Map.Entry<String, LocalDate> s : seen.entrySet()) {
			String[] k = s.getKey().split("@", 3);
			add(claims, k[0], new Claim(partyKey(k[2]), k[2], Integer.parseInt(k[1]), MIN, s.getValue(),
					"no-later-than", "listed in references/catalogs/upstream-repo-ranks.json"));
		}
	}

	/**
	 * The commit that added each wired repository's file, from a blobless clone of the origin: a
	 * {@code dated} claim of its author. Every version of the ranks file is read, so a rank later
	 * superseded upstream is still dated by its own file. A file in Perminov's mirror for another author
	 * (Canli, Stapleton) only bounds that author's publication from above.
	 */
	static void upstreamCommitClaims(Map<String, List<Claim>> claims) throws IOException {
		List<JsonNode> versions = upstreamRankVersions(new ArrayList<>());
		Map<String, Map<String, LocalDate>> addsByRepo = new HashMap<>();
		Set<String> done = new HashSet<>();
		for (JsonNode root : versions) {
			for (Map.Entry<String, JsonNode> r : root.path("repos").properties()) {
				String repo = r.getValue().path("repo").asString("");
				String source = r.getValue().path("source").asString(r.getKey());
				if (repo.isEmpty()) continue;
				Map<String, LocalDate> adds = addsByRepo.computeIfAbsent(repo, DraftFirstPublicationMap::upstreamAdds);
				boolean mirror = repo.equals("dronperminov/FastMatrixMultiplication")
						&& !partyKey(source).equals("perminov");
				for (Map.Entry<String, JsonNode> x : r.getValue().path("ranks").properties()) {
					String[] d = x.getKey().split("x");
					String file = x.getValue().path("path").asString("");
					LocalDate added = adds.get(file);
					if (d.length != 3 || added == null || !done.add(repo + "\0" + file)) continue;
					add(claims, formatKey(Integer.parseInt(d[0]), Integer.parseInt(d[1]), Integer.parseInt(d[2])),
							new Claim(partyKey(source), source, x.getValue().path("rank").asInt(0),
									mirror ? MIN : added, added, mirror ? "no-later-than" : "dated",
									(mirror ? "added to the mirror " : "added to ") + repo + " on " + added));
				}
			}
		}
	}

	/** Path → date of the commit that first added it, from a blobless clone (fetched if present). */
	static Map<String, LocalDate> upstreamAdds(String repo) {
		try {
			Path dir = UPSTREAM_GIT.resolve(repo.replace('/', '_'));
			if (Files.isDirectory(dir)) {
				git(dir.toString(), "fetch", "-q", "origin");
			} else {
				Files.createDirectories(UPSTREAM_GIT);
				run(List.of("git", "clone", "-q", "--bare", "--filter=blob:none", "https://github.com/" + repo + ".git",
						dir.toString()));
			}
			Map<String, LocalDate> first = new HashMap<>();
			LocalDate d = MIN;
			for (String l : git(dir.toString(), "log", "--all", "--reverse", "--no-renames", "--diff-filter=A",
					"--name-only", "--date=short", "--format=@%ad")) {
				if (l.startsWith("@")) d = LocalDate.parse(l.substring(1));
				else if (!l.isBlank()) first.merge(l, d, (a, b) -> a.isBefore(b) ? a : b);
			}
			return first;
		} catch (IOException e) {
			System.err.println("DraftFirstPublicationMap: no history for " + repo + ": " + e.getMessage());
			return Collections.emptyMap();
		}
	}

	/** {@code docs/cited-bounds.json}: published rank claims without matrices, with their year. */
	static void citedBoundClaims(Map<String, List<Claim>> claims) throws IOException {
		for (JsonNode e : MAPPER.readTree(new File("docs/cited-bounds.json")).path("entries")) {
			// Border-rank bounds are not rank claims; symbolic families have no single format.
			if (!e.path("rank").isNumber() || !e.path("format").isArray()) continue;
			String field = e.path("field").asString("");
			if (field.contains("F2") || field.contains("F3") || field.contains("Z2")
					|| e.path("commutative").asBoolean(false) || field.toLowerCase(Locale.ROOT).contains("comm")) {
				continue;
			}
			int year = e.path("year").asInt(0);
			if (year < 1900) continue;
			JsonNode f = e.path("format");
			String source = e.path("source").asString(e.path("algorithm").asString("cited"));
			add(claims, formatKey(f.get(0).asInt(), f.get(1).asInt(), f.get(2).asInt()),
					new Claim(partyKey(source), source, e.path("rank").asInt(), LocalDate.of(year, 1, 1),
							LocalDate.of(year, 12, 31), "year", "docs/cited-bounds.json"));
		}
	}

	// ── output ──────────────────────────────────────────────────────────────

	static void write(List<Verdict> verdicts, LocalDate root) throws IOException {
		ObjectNode out = MAPPER.createObjectNode();
		out.put("_description", "DRAFT, not a published attribution (composed schemes are not attributed: "
				+ "README). Evidence intervals: 'dated' (a commit adding the scheme here after the " + root
				+ " root, or to its origin repository), 'no-later-than' (a snapshot listing it, or a file at the "
				+ "root), 'year' / 'month' (a paper year, an arXiv month). 'first' only when one party's latest "
				+ "date precedes every other party's earliest.");
		out.put("generated_by", DraftFirstPublicationMap.class.getSimpleName());
		ObjectNode sum = out.putObject("summary");
		ArrayNode arr = out.putArray("formats");
		Map<String, Integer> firstBy = new TreeMap<>();
		int undetermined = 0, held = 0, heldDerived = 0, heldDerivedFirst = 0;
		for (Verdict v : verdicts) {
			if (v.first() != null) firstBy.merge(v.first(), 1, Integer::sum);
			else undetermined++;
			if (v.heldHere()) held++;
			if (v.derivedHere()) {
				heldDerived++;
				if (OURS.equals(v.first())) heldDerivedFirst++;
			}
			ObjectNode o = arr.addObject();
			o.put("format", v.format());
			o.put("rank", v.rank());
			o.put("status", v.status());
			if (v.first() != null) o.put("first", v.first());
			o.put("held_here", v.heldHere());
			o.put("derived_here", v.derivedHere());
			ArrayNode ps = o.putArray("claims");
			for (Party p : v.all()) {
				ObjectNode po = ps.addObject();
				po.put("party", p.party());
				po.put("could_be_first", v.candidates().contains(p));
				po.put("tier", p.tier());
				if (!p.earliest().equals(MIN)) po.put("earliest", p.earliest().toString());
				po.put("latest", p.latest().toString());
				po.set("labels", MAPPER.valueToTree(p.labels()));
				po.set("evidence", MAPPER.valueToTree(p.evidence()));
			}
		}
		sum.put("formats", verdicts.size());
		sum.put("undetermined", undetermined);
		sum.set("first_by", MAPPER.valueToTree(firstBy));
		sum.put("best_held_here", held);
		sum.put("best_held_here_by_a_derivation", heldDerived);
		sum.put("of_which_first_published_here", heldDerivedFirst);
		Files.createDirectories(OUT.getParent());
		Files.writeString(OUT, MAPPER.writerWithDefaultPrettyPrinter().writeValueAsString(out) + "\n");
		System.out.println("DraftFirstPublicationMap: " + sum + " → " + OUT);
	}

	// ── git ─────────────────────────────────────────────────────────────────

	static List<String> git(String dir, String... args) throws IOException {
		List<String> cmd = new ArrayList<>(List.of("git", "-C", dir));
		cmd.addAll(List.of(args));
		String s = new String(run(cmd), StandardCharsets.UTF_8);
		return s.isEmpty() ? List.of() : List.of(s.split("\n"));
	}

	static InputStream gitShow(String rev) throws IOException {
		return new ByteArrayInputStream(run(List.of("git", "show", rev)));
	}

	static byte[] run(List<String> cmd) throws IOException {
		Process p = new ProcessBuilder(cmd).start();
		byte[] b = p.getInputStream().readAllBytes();
		try {
			if (p.waitFor() != 0) throw new IOException(String.join(" ", cmd) + " failed");
		} catch (InterruptedException e) {
			Thread.currentThread().interrupt();
			throw new IOException(e);
		}
		return b;
	}
}
