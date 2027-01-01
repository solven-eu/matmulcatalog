package eu.solven.matmul.docs.migrate;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.Optional;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import java.util.stream.Stream;

import eu.solven.matmul.catalog.MatrixJsonFormatter;
import lombok.extern.slf4j.Slf4j;
import tools.jackson.databind.JsonNode;
import tools.jackson.databind.json.JsonMapper;
import tools.jackson.databind.node.ObjectNode;

/**
 * Turns every {@code "upstream_seen"} stored as a string back into the JSON object it was meant to
 * be. {@code SchemeIO.putValue} stringified Map values, so the pin stubs of 2026-12 carry
 * {@code "upstream_seen": "{no_later_than=2026-12-13, commit=4c74…, basis=committer date …}"}, a
 * {@code Map.toString()}, where {@code StampReproductions} reads
 * {@code upstream_seen.no_later_than} (and found nothing).
 *
 * <p>A string is converted only when it parses unambiguously: either as a JSON object, or as the
 * exact {@code Map.toString()} of {@code ImportUpstreamSchemeRepos.seenStamp}
 * ({@code {no_later_than=YYYY-MM-DD, commit=<40 hex>, basis=…}}, keys in that order; {@code basis} is
 * free text, last). Anything else is reported and left alone. Only that key changes, in place; a
 * file that is not canonical on disk is skipped and reported.</p>
 *
 * <pre>mvn -q -ntp exec:java -Dexec.mainClass=eu.solven.matmul.docs.migrate.FixUpstreamSeenStrings \
 *     -Dexec.args="--execute --changed-list=target/upstream-seen.changed"</pre>
 */
@Slf4j
public final class FixUpstreamSeenStrings {

	private static final Path SCHEMES_ROOT = Path.of("src/main/resources/catalog/schemes");
	private static final JsonMapper MAPPER = JsonMapper.builder().build();
	static final String KEY = "upstream_seen";

	/** {@code ImportUpstreamSchemeRepos.seenStamp}'s map, as {@code LinkedHashMap.toString()} wrote it. */
	private static final Pattern MAP_TO_STRING = Pattern.compile(
			"\\{no_later_than=(\\d{4}-\\d{2}-\\d{2}), commit=(" + eu.solven.matmul.io.UpstreamPin.COMMIT_ID + "), basis=([^=]*)\\}", Pattern.DOTALL);

	private FixUpstreamSeenStrings() {}

	/** The object a stringified {@code upstream_seen} stands for, or empty when it does not parse unambiguously. */
	static Optional<ObjectNode> parse(String s) {
		String t = s.strip();
		if (t.startsWith("{\"")) {
			try {
				JsonNode n = MAPPER.readTree(t);
				return n instanceof ObjectNode o ? Optional.of(o) : Optional.empty();
			} catch (RuntimeException e) {
				return Optional.empty();
			}
		}
		Matcher m = MAP_TO_STRING.matcher(t);
		if (!m.matches()) return Optional.empty();
		ObjectNode o = MAPPER.createObjectNode();
		o.put("no_later_than", m.group(1));
		o.put("commit", m.group(2));
		o.put("basis", m.group(3));
		return Optional.of(o);
	}

	/**
	 * The canonical file text with a stringified {@code upstream_seen} replaced by its object, null when
	 * there is nothing to fix; throws when the string does not parse.
	 */
	static String fixed(ObjectNode node) {
		JsonNode v = node.get(KEY);
		if (v == null || !v.isString()) return null;
		ObjectNode obj = parse(v.asString()).orElseThrow(() -> new IllegalArgumentException(
				"unparseable " + KEY + ": " + v.asString()));
		ObjectNode out = node.objectNode();
		for (Map.Entry<String, JsonNode> e : node.properties()) {
			out.set(e.getKey(), e.getKey().equals(KEY) ? obj : e.getValue());
		}
		return MatrixJsonFormatter.format(out);
	}

	public static void main(String[] args) throws Exception {
		List<String> a = List.of(args);
		boolean execute = a.contains("--execute");
		String changedList = a.stream().filter(s -> s.startsWith("--changed-list=")).map(s -> s.substring(15))
				.findFirst().orElse(null);
		List<Path> files;
		try (Stream<Path> walk = Files.walk(SCHEMES_ROOT)) {
			files = walk.filter(p -> p.toString().endsWith(".json")).sorted().toList();
		}
		List<String> changed = new ArrayList<>(), refused = new ArrayList<>(), skipped = new ArrayList<>();
		int done = 0;
		for (Path f : files) {
			if (++done % 2000 == 0) log.info("[progress] {}/{} scanned, {} fixed", done, files.size(), changed.size());
			String existing = Files.readString(f);
			if (!existing.contains("\"" + KEY + "\": \"")) continue;
			ObjectNode node = (ObjectNode) MAPPER.readTree(existing);
			String next;
			try {
				next = fixed(node);
			} catch (IllegalArgumentException e) {
				refused.add(f + "\t" + e.getMessage());
				continue;
			}
			if (next == null) continue;
			if (!MatrixJsonFormatter.format(existing).equals(existing)) {
				skipped.add(f + "\tnot canonical on disk");
				continue;
			}
			changed.add(f.toString());
			if (execute) Files.writeString(f, next);
		}
		refused.forEach(s -> log.warn("  REFUSED {}", s));
		skipped.forEach(s -> log.warn("  SKIPPED {}", s));
		log.info("FixUpstreamSeenStrings: {} files, {} fixed, {} refused (unparseable), {} skipped, execute={}",
				files.size(), changed.size(), refused.size(), skipped.size(), execute);
		if (changedList != null) Files.write(Path.of(changedList), changed);
	}
}
