package eu.solven.matmul.catalog;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.UncheckedIOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.function.IntPredicate;

import tools.jackson.databind.JsonNode;
import tools.jackson.databind.json.JsonMapper;
import tools.jackson.databind.node.ArrayNode;
import tools.jackson.databind.node.ObjectNode;

/**
 * The one reader of the SPA manifest {@code docs/catalog.json}.
 *
 * <p>Since 2026-12 the manifest is sharded by {@code max_dim} (= max(n,m,p) of the entry's format):</p>
 * <ul>
 * <li>{@code docs/catalog.json} is the INDEX: {@code total}, the global lists
 * ({@code corrupted_files}, {@code dangling_base_files}) and one row per shard
 * {@code {max_dim, file, entries, bytes, sha256}} under {@code shards};</li>
 * <li>{@code docs/catalog/dNN.json} (zero-padded) holds {@code {max_dim, schemes:[…]}}: exactly the entries
 * whose {@code max_dim} is {@code NN}, in the generator's order.</li>
 * </ul>
 *
 * <p>Every Java consumer reads through here, never with a bare {@code readTree("docs/catalog.json")}: that
 * would now see an index with no {@code schemes} and silently iterate nothing. {@link #readMerged} rebuilds
 * the pre-split view ({@code schemes} = every shard concatenated in {@code max_dim} order), so a reader only
 * swaps its parse call. Cross-shape order differs from the pre-split file (which was sorted by scheme path);
 * the order WITHIN a shape is unchanged, since a shape's entries all live in one shard.</p>
 *
 * <p>A legacy single-file manifest (a {@code schemes} array in the index itself) is returned as is.</p>
 */
public final class CatalogManifest {

	private CatalogManifest() {}

	/** The index, relative to the repository root (the working directory of every driver and test). */
	public static final Path DEFAULT_INDEX = Path.of("docs", "catalog.json");

	/** The shards' directory, relative to the index's directory. */
	public static final String SHARD_DIR = "catalog";

	private static final JsonMapper MAPPER = JsonMapper.builder().build();

	/** {@code catalog/d07.json}: the shard path of {@code maxDim}, relative to the index's directory. */
	public static String shardRelativePath(int maxDim) {
		return SHARD_DIR + "/" + String.format("d%02d.json", maxDim);
	}

	/** One index row. */
	public record Shard(int maxDim, String file, int entries, long bytes, String sha256) {}

	public static JsonNode readJson(Path path) {
		try (BufferedReader r = Files.newBufferedReader(path)) {
			return MAPPER.readTree(r);
		} catch (IOException e) {
			throw new UncheckedIOException("reading " + path, e);
		}
	}

	/** The index node itself (for a legacy single-file manifest: the whole file). */
	public static JsonNode readIndex(Path index) {
		return readJson(index);
	}

	/** The index rows, in {@code max_dim} order. Empty for a legacy single-file manifest. */
	public static List<Shard> shards(JsonNode index) {
		List<Shard> out = new ArrayList<>();
		JsonNode rows = index.get("shards");
		if (rows == null || !rows.isArray()) {
			return out;
		}
		for (JsonNode r : rows) {
			out.add(new Shard(r.path("max_dim").asInt(),
					r.path("file").asString(),
					r.path("entries").asInt(),
					r.path("bytes").asLong(),
					r.path("sha256").asString()));
		}
		out.sort(java.util.Comparator.comparingInt(Shard::maxDim));
		return out;
	}

	/** Resolve a shard row's file against the index's directory. */
	public static Path shardPath(Path index, Shard shard) {
		Path dir = index.toAbsolutePath().getParent();
		return dir.resolve(shard.file());
	}

	/** The entries of the default manifest (all shards). */
	public static ArrayNode readSchemes() {
		return readSchemes(DEFAULT_INDEX, d -> true);
	}

	/** The entries of every shard of {@code index} whose {@code max_dim} passes {@code maxDims}, in shard order. */
	public static ArrayNode readSchemes(Path index, IntPredicate maxDims) {
		JsonNode root = readIndex(index);
		JsonNode legacy = root.get("schemes");
		ArrayNode out = MAPPER.createArrayNode();
		if (legacy != null && legacy.isArray()) {
			for (JsonNode e : legacy) {
				if (maxDims.test(maxDimOf(e))) {
					out.add(e);
				}
			}
			return out;
		}
		for (Shard s : shards(root)) {
			if (!maxDims.test(s.maxDim())) {
				continue;
			}
			JsonNode schemes = readJson(shardPath(index, s)).get("schemes");
			if (schemes != null && schemes.isArray()) {
				schemes.forEach(out::add);
			}
		}
		return out;
	}

	/** {@link #readMerged(Path)} on {@link #DEFAULT_INDEX}. */
	public static ObjectNode readMerged() {
		return readMerged(DEFAULT_INDEX);
	}

	/**
	 * The pre-split view: every top-level key of the index except {@code shards}, plus {@code schemes} = all
	 * shards concatenated. Throws {@link UncheckedIOException} when the index or a listed shard is missing or
	 * unreadable: a manifest with a hole must not read as a smaller catalog.
	 */
	public static ObjectNode readMerged(Path index) {
		JsonNode root = readIndex(index);
		if (root.has("schemes")) {
			return (ObjectNode) root;
		}
		ObjectNode merged = MAPPER.createObjectNode();
		root.properties().forEach(e -> {
			if (!"shards".equals(e.getKey())) {
				merged.set(e.getKey(), e.getValue());
			}
		});
		merged.set("schemes", readSchemes(index, d -> true));
		return merged;
	}

	/** The {@code max_dim} of an entry: its stamped value, else max of {@code format}. */
	public static int maxDimOf(JsonNode entry) {
		JsonNode md = entry.get("max_dim");
		if (md != null && md.isIntegralNumber()) {
			return md.asInt();
		}
		int max = 0;
		for (JsonNode d : entry.path("format")) {
			max = Math.max(max, d.asInt());
		}
		return max;
	}
}
