package eu.solven.matmul.docs.generate;

import static org.assertj.core.api.Assertions.assertThat;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Set;

import org.junit.jupiter.api.Assumptions;
import org.junit.jupiter.api.Test;

import eu.solven.matmul.catalog.SchemeIO;
import tools.jackson.databind.JsonNode;
import tools.jackson.databind.json.JsonMapper;

/**
 * The SPA's deep link ({@code docs/index.html#…&open=<shape>@<hash7>}) names a scheme by the
 * {@code hash7} that {@code GenerateCatalogManifest} writes into {@code docs/catalog.json}. A
 * manifest without it, or with a hash that is not the scheme's, turns every shared link into "no
 * scheme matches" or, worse, opens another scheme: silently, since the page still loads.
 */
class TestCatalogManifestHashes {
	static final Path MANIFEST = Path.of("docs/catalog.json");
	static final Path SCHEMES = Path.of("src/main/resources/catalog/schemes");
	/** Stubs and pins are a few KB; their stamped hash sits in the header. Explicit files are skipped. */
	static final long MAX_READ_BYTES = 256 * 1024;

	@Test
	void every_manifest_entry_carries_its_schemes_hash7() throws Exception {
		Assumptions.assumeTrue(Files.isRegularFile(MANIFEST) && Files.isDirectory(SCHEMES),
				"manifest or catalog submodule missing");
		JsonNode schemes = eu.solven.matmul.catalog.CatalogManifest.readMerged(MANIFEST).get("schemes");
		int entries = 0, withHash = 0, checked = 0;
		List<String> problems = new ArrayList<>();
		Set<String> refs = new HashSet<>();
		for (JsonNode s : schemes) {
			entries++;
			String file = s.path("file").asText("");
			String hash7 = s.path("hash7").asText("");
			if (hash7.isEmpty()) {
				// Complex-coefficient and commutative-only (non-bilinear) schemes have no content hash:
				// their deep link names the file (`file:<path>`).
				if (!s.path("complex").asBoolean(false) && !s.path("commutative").asBoolean(false)) {
					problems.add(file + ": no hash7");
				}
				continue;
			}
			withHash++;
			if (!hash7.matches("[0-9a-f]{7}")) problems.add(file + ": malformed hash7 " + hash7);
			JsonNode f = s.get("format");
			String ref = f.get(0).asInt() + "x" + f.get(1).asInt() + "x" + f.get(2).asInt() + "@" + hash7;
			refs.add(ref);
			Path p = SCHEMES.resolve(file);
			if (!Files.isRegularFile(p) || Files.size(p) > MAX_READ_BYTES) continue;
			String stamped = SchemeIO.readHash(SchemeIO.parseJson(p.toFile()));
			if (stamped == null) continue;
			checked++;
			if (!stamped.startsWith(hash7)) problems.add(file + ": hash7 " + hash7 + " but the file stamps " + stamped);
		}
		assertThat(problems).as("%d entries, %d with hash7, %d checked against their file", entries, withHash, checked)
				.isEmpty();
		assertThat(checked).as("a check that read no file is blind").isGreaterThan(1000);
		// Same-content twins (an import and a derived copy) legitimately share a ref; the SPA then
		// opens the import. Anything beyond a few percent would mean hash7 stopped identifying schemes.
		assertThat(refs).as("distinct shape@hash7 refs").hasSizeGreaterThan(withHash * 9 / 10);
	}
}
