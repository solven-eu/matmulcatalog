package eu.solven.matmul.catalog;

import static org.assertj.core.api.Assertions.assertThat;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.security.MessageDigest;
import java.util.ArrayList;
import java.util.HexFormat;
import java.util.List;
import java.util.Set;
import java.util.TreeSet;
import java.util.regex.Pattern;
import java.util.stream.Stream;

import org.junit.jupiter.api.Test;

import tools.jackson.databind.JsonNode;
import tools.jackson.databind.node.ArrayNode;

/**
 * The committed SPA manifest is an index ({@code docs/catalog.json}) plus one shard per {@code max_dim}
 * ({@code docs/catalog/dNN.json}). A shard the index forgets, a stale shard the index no longer lists, or an
 * entry filed under the wrong {@code max_dim} fails silently: the SPA and every Java reader just see a smaller
 * catalog (or, for a deep link, "no scheme matches"). These guards pin the two files' agreement and the
 * loader's equivalence with reading the shards one by one.
 */
class TestCatalogManifestShards {
	static final Path INDEX = CatalogManifest.DEFAULT_INDEX;
	static final Pattern SHARD_NAME = Pattern.compile("d\\d{2}\\.json");

	@Test
	void index_and_shards_agree() throws Exception {
		JsonNode index = CatalogManifest.readIndex(INDEX);
		assertThat(index.has("schemes")).as("the index must not carry the entries itself").isFalse();
		List<CatalogManifest.Shard> shards = CatalogManifest.shards(index);
		assertThat(shards).as("index lists no shard").isNotEmpty();

		long sum = 0;
		Set<String> listed = new TreeSet<>();
		Set<Integer> dims = new TreeSet<>();
		for (CatalogManifest.Shard s : shards) {
			assertThat(dims.add(s.maxDim())).as("max_dim listed twice: " + s.maxDim()).isTrue();
			assertThat(s.file()).isEqualTo(CatalogManifest.shardRelativePath(s.maxDim()));
			Path p = CatalogManifest.shardPath(INDEX, s);
			assertThat(p).as("shard listed in the index").isRegularFile();
			listed.add(p.getFileName().toString());
			byte[] bytes = Files.readAllBytes(p);
			assertThat((long) bytes.length).as(s.file() + " bytes").isEqualTo(s.bytes());
			assertThat(sha256(bytes)).as(s.file() + " sha256").isEqualTo(s.sha256());

			JsonNode shard = CatalogManifest.readJson(p);
			assertThat(shard.path("max_dim").asInt()).as(s.file() + " max_dim").isEqualTo(s.maxDim());
			JsonNode schemes = shard.get("schemes");
			assertThat(schemes.size()).as(s.file() + " entries").isEqualTo(s.entries());
			assertThat(s.entries()).as(s.file() + " is listed but empty").isPositive();
			for (JsonNode e : schemes) {
				int maxOfFormat = 0;
				for (JsonNode d : e.get("format")) {
					maxOfFormat = Math.max(maxOfFormat, d.asInt());
				}
				assertThat(maxOfFormat).as(e.path("file").asString() + " filed in " + s.file()).isEqualTo(s.maxDim());
				assertThat(e.path("max_dim").asInt()).as(e.path("file").asString()).isEqualTo(s.maxDim());
			}
			sum += s.entries();
		}
		assertThat(index.path("total").asLong()).as("index total = sum of shard entries").isEqualTo(sum);

		// No stale shard on disk that the index does not list (the SPA would never fetch it; a reader that
		// globbed the directory would double-count it).
		Set<String> onDisk = new TreeSet<>();
		try (Stream<Path> s = Files.list(INDEX.toAbsolutePath().getParent().resolve(CatalogManifest.SHARD_DIR))) {
			s.map(p -> p.getFileName().toString()).filter(n -> SHARD_NAME.matcher(n).matches()).forEach(onDisk::add);
		}
		assertThat(onDisk).as("shard files on disk = shard files in the index").isEqualTo(listed);
	}

	@Test
	void loader_returns_every_shard_entry_in_shard_order() {
		JsonNode index = CatalogManifest.readIndex(INDEX);
		List<JsonNode> direct = new ArrayList<>();
		for (CatalogManifest.Shard s : CatalogManifest.shards(index)) {
			CatalogManifest.readJson(CatalogManifest.shardPath(INDEX, s)).get("schemes").forEach(direct::add);
		}
		JsonNode merged = CatalogManifest.readMerged();
		JsonNode schemes = merged.get("schemes");
		assertThat(schemes.size()).isEqualTo(direct.size()).isEqualTo(index.path("total").asInt());
		for (int i = 0; i < direct.size(); i++) {
			assertThat(schemes.get(i)).isEqualTo(direct.get(i));
		}
		assertThat(merged.has("shards")).as("the merged view is the pre-split layout").isFalse();
		assertThat(merged.path("total").asInt()).isEqualTo(direct.size());

		// A max_dim-restricted read returns exactly that shard.
		CatalogManifest.Shard last = CatalogManifest.shards(index).getLast();
		ArrayNode one = CatalogManifest.readSchemes(INDEX, d -> d == last.maxDim());
		assertThat(one.size()).isEqualTo(last.entries());
	}

	@Test
	void legacy_single_file_manifest_still_reads(@org.junit.jupiter.api.io.TempDir Path dir) throws IOException {
		Path legacy = dir.resolve("catalog.json");
		Files.writeString(legacy, "{\"total\": 2, \"schemes\": [{\"format\": [2, 2, 2], \"max_dim\": 2, \"rank\": 7},"
				+ " {\"format\": [2, 3, 3], \"rank\": 15}]}");
		assertThat(CatalogManifest.readMerged(legacy).get("schemes").size()).isEqualTo(2);
		assertThat(CatalogManifest.readSchemes(legacy, d -> d == 3).size()).isEqualTo(1);
	}

	@Test
	void a_listed_shard_that_is_missing_fails_loudly(@org.junit.jupiter.api.io.TempDir Path dir) throws IOException {
		Path index = dir.resolve("catalog.json");
		Files.writeString(index, "{\"total\": 1, \"shards\": [{\"max_dim\": 2, \"file\": \"catalog/d02.json\","
				+ " \"entries\": 1, \"bytes\": 1, \"sha256\": \"x\"}]}");
		org.assertj.core.api.Assertions.assertThatThrownBy(() -> CatalogManifest.readMerged(index))
				.isInstanceOf(java.io.UncheckedIOException.class);
	}

	/**
	 * Every Java file naming the manifest by path must read it through {@link CatalogManifest}: a bare
	 * {@code readTree("docs/catalog.json").get("schemes")} now meets the index, finds no {@code schemes} and
	 * iterates nothing, without an error.
	 */
	@Test
	void no_reader_bypasses_the_loader() throws IOException {
		Pattern literal = Pattern.compile("(?<![-\\w])catalog\\.json\"");
		List<String> offenders = new ArrayList<>();
		for (String root : new String[] { "src/main/java", "src/test/java" }) {
			try (Stream<Path> files = Files.walk(Path.of(root))) {
				for (Path f : files.filter(p -> p.toString().endsWith(".java")).toList()) {
					String name = f.getFileName().toString();
					if (name.equals("CatalogManifest.java") || name.equals("TestCatalogManifestShards.java")
							// writes a decoy "catalog.json" into a temp schemes root, never reads the manifest
							|| name.equals("TestScanUpstreamSources.java")) {
						continue;
					}
					String src = Files.readString(f);
					if (literal.matcher(src).find() && !src.contains("CatalogManifest")) {
						offenders.add(f.toString());
					}
				}
			}
		}
		assertThat(offenders).as("files naming catalog.json without reading it via CatalogManifest").isEmpty();
	}

	private static String sha256(byte[] bytes) throws Exception {
		return HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256").digest(bytes));
	}
}
