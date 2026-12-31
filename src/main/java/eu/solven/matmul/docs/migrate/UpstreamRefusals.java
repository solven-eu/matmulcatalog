package eu.solven.matmul.docs.migrate;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.time.LocalDate;
import java.util.Map;
import java.util.TreeMap;

import tools.jackson.databind.JsonNode;
import tools.jackson.databind.json.JsonMapper;
import tools.jackson.databind.node.ArrayNode;
import tools.jackson.databind.node.ObjectNode;

/**
 * Upstream scheme files our gate refused, so a later pass does not download and gate them again.
 *
 * <p>Key: {@code (repository, path, git blob sha)}. The blob sha comes with the tree listing, so a
 * refused file is skipped <em>before</em> its download; and an author who fixes the file changes its
 * blob sha, so the new version is tried again. Only <em>content</em> refusals belong here (gate
 * failure, content disagreeing with the filename, a program that does not replay, an undecodable
 * file); a network or I/O error is transient and never recorded.</p>
 *
 * <p>Why: a large contribution is processed over many runs (the 3-hourly sync pins a few files per
 * repository), and without a memory every run re-downloaded and re-gated the files it had already
 * refused - at ⟨17..32⟩ the gate is minutes per file. The ledger is committed, sorted, one entry per
 * line group, so a refusal is reviewable in a diff; a refusal that came from a bug of ours is undone
 * by deleting its entry, or for a whole run by {@code --retry-refused}.</p>
 */
public final class UpstreamRefusals {
	/** The committed ledger, next to {@link UpstreamRepoRanks#FILE}. */
	public static final Path FILE = Path.of("references/catalogs/upstream-refusals.json");

	private static final JsonMapper MAPPER = JsonMapper.builder().build();

	/** One refusal. */
	public record Refusal(String repo, String path, String blob, String reason, String date) {
	}

	private final Path file;
	/** Sorted by key, so the written file is stable. */
	private final Map<String, Refusal> byKey = new TreeMap<>();
	private boolean dirty;

	private UpstreamRefusals(Path file) {
		this.file = file;
	}

	/** The ledger at {@code file}, empty when the file does not exist yet. */
	public static UpstreamRefusals load(Path file) throws IOException {
		UpstreamRefusals out = new UpstreamRefusals(file);
		if (!Files.isRegularFile(file)) return out;
		JsonNode root = MAPPER.readTree(Files.readString(file, StandardCharsets.UTF_8));
		for (JsonNode r : root.path("refusals")) {
			Refusal refusal = new Refusal(r.path("repo").asString(), r.path("path").asString(),
					r.path("blob").asString(), r.path("reason").asString(), r.path("date").asString());
			out.byKey.put(key(refusal.repo(), refusal.path(), refusal.blob()), refusal);
		}
		return out;
	}

	private static String key(String repo, String path, String blob) {
		return repo + "\u0000" + path + "\u0000" + blob;
	}

	/** Was this exact version of the file refused before? A null blob (unknown) is never refused. */
	public boolean isRefused(String repo, String path, String blob) {
		return blob != null && byKey.containsKey(key(repo, path, blob));
	}

	/** Record a content refusal of this version of the file; a null blob is not recorded. */
	public void refuse(String repo, String path, String blob, String reason) {
		if (blob == null) return;
		byKey.put(key(repo, path, blob), new Refusal(repo, path, blob, reason, LocalDate.now().toString()));
		dirty = true;
	}

	/** Drop every refusal of {@code path} in {@code repo}, whatever its blob; true when one was dropped. */
	public boolean clear(String repo, String path) {
		boolean removed = byKey.values().removeIf(r -> r.repo().equals(repo) && r.path().equals(path));
		dirty |= removed;
		return removed;
	}

	public int size() {
		return byKey.size();
	}

	/** Write the ledger back when a refusal was added. */
	public void save() throws IOException {
		if (!dirty) return;
		ObjectNode root = MAPPER.createObjectNode();
		root.put("description", "Upstream scheme files the import gate refused, keyed by (repo, path, git blob sha): "
				+ "skipped before download until the file changes upstream. Written by ImportUpstreamSchemeRepos; "
				+ "delete an entry (or run with --retry-refused) to try a file again.");
		ArrayNode arr = root.putArray("refusals");
		for (Refusal r : byKey.values()) {
			ObjectNode o = arr.addObject();
			o.put("repo", r.repo());
			o.put("path", r.path());
			o.put("blob", r.blob());
			o.put("reason", r.reason());
			o.put("date", r.date());
		}
		Files.createDirectories(file.toAbsolutePath().getParent());
		Files.writeString(file, MAPPER.writerWithDefaultPrettyPrinter().writeValueAsString(root) + "\n",
				StandardCharsets.UTF_8);
		dirty = false;
	}
}
