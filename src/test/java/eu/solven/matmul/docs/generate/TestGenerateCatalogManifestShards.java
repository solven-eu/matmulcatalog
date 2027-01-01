package eu.solven.matmul.docs.generate;

import static org.assertj.core.api.Assertions.assertThat;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.function.IntPredicate;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import eu.solven.matmul.catalog.CatalogManifest;
import tools.jackson.databind.JsonNode;
import tools.jackson.databind.json.JsonMapper;
import tools.jackson.databind.node.ObjectNode;

/**
 * {@link GenerateCatalogManifest#writeShards}: entries land in the shard of their {@code max_dim} in the order
 * given, the index rows describe the bytes written, an unchanged shard is not rewritten, and a shard that lost
 * its last entry is deleted (a stale {@code dNN.json} would linger unlisted, or worse, listed with old data).
 */
class TestGenerateCatalogManifestShards {
	static final JsonMapper M = JsonMapper.builder().build();

	static ObjectNode entry(int n, int m, int p, int rank, String file) {
		ObjectNode e = M.createObjectNode();
		e.set("format", M.createArrayNode().add(n).add(m).add(p));
		e.put("max_dim", Math.max(n, Math.max(m, p)));
		e.put("rank", rank);
		e.set("fields", M.createArrayNode().add("Z").add("Q"));
		e.put("file", file);
		return e;
	}

	@Test
	void shards_by_max_dim_and_deletes_stale(@TempDir Path docs) throws Exception {
		Path index = docs.resolve("catalog.json");
		List<ObjectNode> entries = new ArrayList<>(List.of(
				entry(2, 2, 3, 11, "a"), entry(2, 2, 2, 7, "b"), entry(3, 3, 3, 23, "c"), entry(2, 3, 3, 15, "d"),
				entry(10, 10, 10, 650, "e")));
		ObjectNode idx = M.createObjectNode();
		idx.put("manifest_version", 2);
		GenerateCatalogManifest.writeShards(index, idx, entries, M);

		JsonNode written = CatalogManifest.readIndex(index);
		assertThat(written.path("total").asInt()).isEqualTo(5);
		assertThat(CatalogManifest.shards(written)).extracting(CatalogManifest.Shard::maxDim).containsExactly(2, 3, 10);
		assertThat(docs.resolve("catalog/d03.json")).isRegularFile();
		assertThat(docs.resolve("catalog/d10.json")).isRegularFile();
		// Order inside a shard = order given.
		assertThat(CatalogManifest.readSchemes(index, d -> d == 3)).extracting(e -> e.get("file").asString())
				.containsExactly("a", "c", "d");
		assertThat(CatalogManifest.readMerged(index).get("schemes").size()).isEqualTo(5);

		// Unchanged shard: same bytes, not rewritten (mtime kept).
		Path d02 = docs.resolve("catalog/d02.json");
		Files.setLastModifiedTime(d02, java.nio.file.attribute.FileTime.fromMillis(0));
		entries.removeIf(e -> e.get("max_dim").asInt() == 10);
		GenerateCatalogManifest.writeShards(index, M.createObjectNode(), entries, M);
		assertThat(Files.getLastModifiedTime(d02).toMillis()).isZero();
		// d10 lost its only entry: deleted, and gone from the index.
		assertThat(docs.resolve("catalog/d10.json")).doesNotExist();
		assertThat(CatalogManifest.shards(CatalogManifest.readIndex(index)))
				.extracting(CatalogManifest.Shard::maxDim).containsExactly(2, 3);
	}

	@Test
	void max_dims_option_parses_ranges_and_lists() {
		IntPredicate p = GenerateCatalogManifest.parseMaxDims("2,5, 20-25");
		assertThat(p.test(2)).isTrue();
		assertThat(p.test(3)).isFalse();
		assertThat(p.test(5)).isTrue();
		assertThat(p.test(20)).isTrue();
		assertThat(p.test(25)).isTrue();
		assertThat(p.test(26)).isFalse();
	}
	@Test
	void rows_above_32_are_slim_and_rows_up_to_32_untouched() {
		JsonMapper json = JsonMapper.builder().build();
		ObjectNode small = json.createObjectNode().put("max_dim", 32).put("rank", 5).put("buds", "x").put("bud_score", 3);
		ObjectNode big = json.createObjectNode().put("max_dim", 40).put("rank", 5).put("buds", "x").put("bud_score", 3)
				.put("has_buds", true).put("lineage_compact", "kron(a,b)");
		big.set("fmm_lille", json.createObjectNode().put("best_rank", 1));
		assertThat(GenerateCatalogManifest.slimAbove32(small)).isSameAs(small);
		ObjectNode slim = GenerateCatalogManifest.slimAbove32(big);
		assertThat(slim.has("rank")).isTrue();
		assertThat(slim.has("lineage_compact")).isTrue();
		for (String k : GenerateCatalogManifest.SLIM_ABOVE_32_DROPPED) assertThat(slim.has(k)).as(k).isFalse();
		assertThat(big.has("buds")).as("the input row is not mutated").isTrue();
	}
}
