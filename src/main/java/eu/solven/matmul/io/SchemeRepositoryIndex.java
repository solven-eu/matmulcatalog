package eu.solven.matmul.io;

import java.io.IOException;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Optional;
import java.util.Set;

import tools.jackson.databind.JsonNode;

/**
 * The index file a scheme repository publishes to be wired into the catalog
 * ({@code matmulcatalog-index/1}, specified in {@code PUBLISHING_SCHEMES.md} § "The index file").
 * It describes the repository (licence, citation, authors, default layout) and lists every
 * scheme file with its format, rank, coefficient class, the SHA-256 the author publishes
 * for it, and optional provenance (construction, outer scheme, block sizes, inputs).
 *
 * <p>What the importer does with it ({@code ImportUpstreamSchemeRepos}):</p>
 * <ul>
 *   <li>a listed path counts as a scheme file even when the registry's path pattern does not
 *       name it; the declared format, rank and class are taken from the index;</li>
 *   <li>the published {@code sha256} (bytes as stored) and {@code json_sha256} (decompressed)
 *       must match what is downloaded ({@link #checkBytes}), so the importer cannot pin or copy
 *       bytes the author did not publish;</li>
 *   <li>a repository whose index declares no licence ({@code "none"}) is pinned only, never
 *       copied (PUBLISHING_SCHEMES.md § Licence);</li>
 *   <li>licence, citation and per-scheme provenance are stamped on the imported file
 *       ({@link Entry#stamp}) under {@code upstream_*} keys. {@code discovery} is not taken
 *       from {@code claim}: it stays {@code "TBD"} until audited.</li>
 * </ul>
 *
 * @param spec     {@code matmulcatalog-index/<major>}; only major 1 is read
 * @param licence  an SPDX id, or {@code "none"}
 * @param layout   default scheme layout ({@code dense-rows}, {@code sparse-rows}, {@code catalog-sparse}), may be null
 * @param cOrder   default flattening of C ({@code column-major} / {@code row-major}), may be null
 */
public record SchemeRepositoryIndex(String spec, String name, List<String> authors, String licence, String citation,
		String paper, String layout, String cOrder, Map<String, Entry> schemes) {

	public static final String SPEC_PREFIX = "matmulcatalog-index/";
	public static final String SPEC_V1 = SPEC_PREFIX + "1";

	static final Set<String> LAYOUTS = Set.of("dense-rows", "sparse-rows", "catalog-sparse");
	static final Set<String> C_ORDERS = Set.of("column-major", "row-major");
	static final Set<String> CLASSES = Set.of("ZT", "Z", "Q");
	static final Set<String> CLAIMS = Set.of("new", "rediscovery", "unknown");

	/** A date as an author may know it: {@code YYYY}, {@code YYYY-MM} or {@code YYYY-MM-DD}. */
	static final java.util.regex.Pattern PARTIAL_DATE = java.util.regex.Pattern
			.compile("^(\\d{4})(?:-(\\d{2})(?:-(\\d{2}))?)?$");

	/**
	 * The author's own account of when a scheme was found (spec decided 2026-12-16, additive to
	 * {@code matmulcatalog-index/1}). Both dates name the day this rank was first reached for this
	 * format; re-encoding or reducing additions keeps them. {@code published} (first public appearance,
	 * checkable through {@code evidence}) is the recommended one; {@code found} (private, uncheckable) is
	 * optional; at least one is required. {@code by} (defaults to the index's authors) and
	 * {@code evidence} (a commit, release or paper link) are optional. It is a
	 * self-declaration, recorded as such: the catalog stamps it, it does not compare or rank dates.
	 */
	public record Contribution(String found, String published, List<String> by, String evidence) {

		Map<String, Object> stamp() {
			Map<String, Object> out = new LinkedHashMap<>();
			if (found != null) out.put("found", found);
			if (published != null) out.put("published", published);
			if (by != null && !by.isEmpty()) out.put("by", by);
			if (evidence != null) out.put("evidence", evidence);
			return out;
		}
	}

	/** One scheme file of the repository. */
	public record Entry(String path, int n, int m, int p, int rank, String cls, String sha256, String jsonSha256,
			String layout, String cOrder, String construction, String outerScheme, JsonNode blocksPerAxis,
			List<String> builtFrom, String claim, List<String> rediscovers, String note, Contribution contribution) {

		/**
		 * The {@code upstream_*} metadata to stamp on the imported file: the author's own
		 * account of the scheme, kept apart from what the catalog derives itself.
		 */
		public Map<String, Object> stamp(SchemeRepositoryIndex index, String indexUrl) {
			Map<String, Object> out = new LinkedHashMap<>();
			out.put("upstream_index", indexUrl);
			out.put("upstream_licence", index.licence());
			if (index.citation() != null) out.put("upstream_citation", index.citation());
			if (sha256 != null) out.put("upstream_sha256", sha256);
			if (construction != null) out.put("upstream_construction", construction);
			if (outerScheme != null) out.put("upstream_outer_scheme", outerScheme);
			if (blocksPerAxis != null && !blocksPerAxis.isNull()) out.put("upstream_blocks_per_axis", blocksPerAxis);
			if (builtFrom != null && !builtFrom.isEmpty()) out.put("upstream_built_from", builtFrom);
			if (claim != null) out.put("upstream_claim", claim);
			if (rediscovers != null && !rediscovers.isEmpty()) out.put("upstream_rediscovers", rediscovers);
			if (note != null) out.put("upstream_note", note);
			if (contribution != null) out.put("upstream_contribution", contribution.stamp());
			return out;
		}
	}

	/** Parses an optional {@code contribution} object, adding any problem to {@code problems}. */
	static Contribution contribution(List<String> problems, String where, JsonNode c) {
		if (c == null || c.isNull()) return null;
		if (!c.isObject()) {
			problems.add(where + " must be an object");
			return null;
		}
		String found = c.path("found").isString() ? c.path("found").asString() : null;
		String published = c.path("published").isString() ? c.path("published").asString() : null;
		if (found == null && published == null) {
			problems.add(where + " needs 'published' or 'found' (YYYY, YYYY-MM or YYYY-MM-DD)");
			return null;
		}
		java.time.LocalDate foundStart = found == null ? null : partialDate(problems, where + ".found", found);
		java.time.LocalDate publishedStart = published == null ? null
				: partialDate(problems, where + ".published", published);
		if (foundStart != null && publishedStart != null && found.length() == 10 && published.length() == 10
				&& publishedStart.isBefore(foundStart)) {
			problems.add(where + ": published " + published + " is before found " + found);
		}
		List<String> by = new ArrayList<>();
		JsonNode b = c.get("by");
		if (b != null && b.isArray()) b.forEach(x -> by.add(x.asString()));
		String evidence = c.path("evidence").isString() ? c.path("evidence").asString() : null;
		return new Contribution(found, published, by, evidence);
	}

	/** The first day a partial date can mean, or null (with a problem) if it is malformed or in the future. */
	static java.time.LocalDate partialDate(List<String> problems, String where, String v) {
		java.util.regex.Matcher m = PARTIAL_DATE.matcher(v);
		if (!m.matches()) {
			problems.add(where + ": '" + v + "' is not YYYY, YYYY-MM or YYYY-MM-DD");
			return null;
		}
		try {
			java.time.LocalDate d = java.time.LocalDate.of(Integer.parseInt(m.group(1)),
					m.group(2) == null ? 1 : Integer.parseInt(m.group(2)),
					m.group(3) == null ? 1 : Integer.parseInt(m.group(3)));
			if (d.isAfter(java.time.LocalDate.now())) {
				problems.add(where + ": " + v + " is in the future");
				return null;
			}
			return d;
		} catch (java.time.DateTimeException e) {
			problems.add(where + ": '" + v + "' is not a valid date");
			return null;
		}
	}

	/** Whether the repository grants a licence (anything but absent / {@code "none"}). */
	public boolean licensed() {
		return licence != null && !licence.isBlank() && !"none".equalsIgnoreCase(licence.trim());
	}

	public Optional<Entry> entry(String path) {
		return Optional.ofNullable(schemes.get(path));
	}

	/**
	 * This index plus the entries of a <b>nested</b> index of the same repository (a per-release
	 * {@code construction/<release>/matmulcatalog-index.json}), whose paths are relative to the
	 * repository root like ours. An entry this index already lists wins. Each nested entry keeps the
	 * layout and C order its own index resolved. Refused (this index returned unchanged) when the
	 * nested index declares another licence: which terms would apply to its files is then not ours to
	 * guess. Paprzycki's repository lists one scheme per format at its root and 1,200 more (integer
	 * alternatives, release variants) only in 18 nested indexes, unread until 2027-01-01.
	 */
	public SchemeRepositoryIndex withNested(SchemeRepositoryIndex nested) {
		if (nested == null || !java.util.Objects.equals(licence, nested.licence())) return this;
		Map<String, Entry> merged = new LinkedHashMap<>(schemes);
		nested.schemes().forEach(merged::putIfAbsent);
		return new SchemeRepositoryIndex(spec, name, authors, licence, citation, paper, layout, cOrder, merged);
	}

	/**
	 * Refuse bytes that differ from what the index publishes for {@code e}: {@code raw} is the
	 * file as stored (what {@code sha256} covers), {@code json} its decompressed content
	 * ({@code json_sha256}). A missing published hash is not checked.
	 */
	public static void checkBytes(Entry e, byte[] raw, byte[] json) throws IOException {
		if (e.sha256() != null && !e.sha256().equals(UpstreamPin.sha256(raw))) {
			throw new IOException(e.path() + ": sha256 " + UpstreamPin.sha256(raw) + " differs from the index's "
					+ e.sha256() + " - not the bytes the author published");
		}
		if (e.jsonSha256() != null && !e.jsonSha256().equals(UpstreamPin.sha256(json))) {
			throw new IOException(e.path() + ": decompressed sha256 " + UpstreamPin.sha256(json)
					+ " differs from the index's json_sha256 " + e.jsonSha256());
		}
	}

	/** Parse and validate an index; every problem is reported at once. */
	public static SchemeRepositoryIndex parse(JsonNode root) throws IOException {
		List<String> problems = new ArrayList<>();
		if (root == null || !root.isObject()) throw new IOException("index: not a JSON object");
		String spec = text(root, "spec");
		if (spec == null || !spec.startsWith(SPEC_PREFIX)) {
			throw new IOException("index: 'spec' must be " + SPEC_V1 + ", got " + spec);
		}
		if (!spec.equals(SPEC_V1)) {
			// A later major may change meanings: refuse rather than misread it.
			throw new IOException("index: unsupported " + spec + " (this importer reads " + SPEC_V1 + ")");
		}
		String licence = text(root, "licence");
		if (licence == null) licence = text(root, "license");
		if (licence == null) problems.add("'licence' is required (an SPDX id, or \"none\")");
		String citation = text(root, "citation");
		if (citation == null) problems.add("'citation' is required");
		String layout = text(root, "layout");
		String cOrder = text(root, "c_order");
		checkEnum(problems, "layout", layout, LAYOUTS);
		checkEnum(problems, "c_order", cOrder, C_ORDERS);

		Map<String, Entry> schemes = new LinkedHashMap<>();
		JsonNode list = root.get("schemes");
		if (list == null || !list.isArray()) {
			problems.add("'schemes' must be a list");
		} else {
			int i = 0;
			for (JsonNode s : list) {
				String where = "schemes[" + i++ + "]";
				String path = text(s, "path");
				JsonNode f = s.get("format");
				int rank = s.path("rank").asInt(-1);
				String cls = text(s, "class");
				if (path == null) problems.add(where + ": 'path' is required");
				if (f == null || !f.isArray() || f.size() != 3 || !positive(f)) {
					problems.add(where + ": 'format' must be [n, m, p] with positive integers");
				}
				if (rank <= 0) problems.add(where + ": 'rank' must be a positive integer");
				if (cls == null) problems.add(where + ": 'class' is required (ZT, Z or Q)");
				else checkEnum(problems, where + ".class", cls, CLASSES);
				String sha = hex(problems, where + ".sha256", text(s, "sha256"));
				String jsonSha = hex(problems, where + ".json_sha256", text(s, "json_sha256"));
				String eLayout = text(s, "layout");
				String eOrder = text(s, "c_order");
				checkEnum(problems, where + ".layout", eLayout, LAYOUTS);
				checkEnum(problems, where + ".c_order", eOrder, C_ORDERS);
				String claim = text(s, "claim");
				checkEnum(problems, where + ".claim", claim, CLAIMS);
				List<String> builtFrom = new ArrayList<>();
				JsonNode bf = s.get("built_from");
				if (bf != null && bf.isArray()) bf.forEach(x -> builtFrom.add(x.asString()));
				List<String> rediscovers = new ArrayList<>();
				JsonNode rd = s.get("rediscovers");
				if (rd != null && rd.isArray()) rd.forEach(x -> rediscovers.add(x.asString()));
				if (!rediscovers.isEmpty() && !"rediscovery".equals(claim)) {
					problems.add(where + ".rediscovers needs \"claim\": \"rediscovery\"");
				}
				Contribution contribution = contribution(problems, where + ".contribution", s.get("contribution"));
				if (path != null && schemes.containsKey(path)) problems.add(where + ": duplicate path " + path);
				if (path == null || f == null || !f.isArray() || f.size() != 3 || rank <= 0 || cls == null) continue;
				schemes.put(path,
						new Entry(path, f.get(0).asInt(), f.get(1).asInt(), f.get(2).asInt(), rank, cls, sha, jsonSha,
								eLayout != null ? eLayout : layout, eOrder != null ? eOrder : cOrder,
								text(s, "construction"), text(s, "outer_scheme"), s.get("blocks_per_axis"), builtFrom,
								claim, rediscovers, text(s, "note"), contribution));
			}
		}
		if (!problems.isEmpty()) throw new IOException("index: " + String.join("; ", problems));
		List<String> authors = new ArrayList<>();
		JsonNode a = root.get("authors");
		if (a != null && a.isArray()) a.forEach(x -> authors.add(x.asString()));
		return new SchemeRepositoryIndex(spec, text(root, "name"), authors, licence, citation, text(root, "paper"), layout,
				cOrder, schemes);
	}

	private static String text(JsonNode node, String key) {
		JsonNode v = node.get(key);
		if (v == null || v.isNull()) return null;
		String s = v.asString();
		return s == null || s.isBlank() ? null : s.trim();
	}

	private static boolean positive(JsonNode format) {
		for (JsonNode d : format) {
			if (!d.isIntegralNumber() || d.asInt() <= 0) return false;
		}
		return true;
	}

	private static void checkEnum(List<String> problems, String what, String value, Set<String> allowed) {
		if (value != null && !allowed.contains(value)) problems.add(what + ": '" + value + "' not in " + allowed);
	}

	private static String hex(List<String> problems, String what, String value) {
		if (value == null) return null;
		String v = value.toLowerCase(java.util.Locale.ROOT);
		if (!v.matches("[0-9a-f]{64}")) {
			problems.add(what + ": not a 64-hex SHA-256");
			return null;
		}
		return v;
	}
}
