package eu.solven.matmul.io;

import static org.assertj.core.api.Assertions.assertThat;
import static org.assertj.core.api.Assertions.assertThatThrownBy;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.regex.Pattern;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.docs.migrate.ImportUpstreamSchemeRepos;
import eu.solven.matmul.docs.migrate.ImportUpstreamSchemeRepos.Candidate;
import eu.solven.matmul.docs.migrate.UpstreamSchemeRepos.UpstreamSchemeRepo;
import tools.jackson.databind.json.JsonMapper;

/**
 * The {@code matmulcatalog-index/1} reader (PUBLISHING_SCHEMES.md § "The index file") and what the
 * importer does with it: listed files are candidates even off-pattern, a published hash that
 * does not match refuses the bytes, and an index without a licence forces pin-only.
 */
public class TestSchemeRepositoryIndex {
	static final JsonMapper MAPPER = JsonMapper.builder().build();

	static final byte[] FILE = "{\"n\":[2,2,2],\"m\":7}".getBytes(StandardCharsets.UTF_8);

	static String index(String licence, String sha) {
		return """
				{
				  "spec": "matmulcatalog-index/1",
				  "name": "Example",
				  "licence": %s,
				  "citation": "Jane Doe, Example FMM records, 2026",
				  "layout": "dense-rows",
				  "c_order": "column-major",
				  "schemes": [
				    {"path": "out/strassen.json", "format": [2, 2, 2], "rank": 7, "class": "ZT", "sha256": %s,
				     "construction": "uneven block recombination", "outer_scheme": "<4,3,6>:54",
				     "blocks_per_axis": [[4, 4, 4, 4], [6, 6, 6], [4, 3, 3, 3, 3, 3]], "claim": "new"},
				    {"path": "schemes/20x20x20_m6000_Q.json.gz", "format": [20, 20, 20], "rank": 6000, "class": "Q"}
				  ]
				}
				""".formatted(licence == null ? "null" : "\"" + licence + "\"", sha == null ? "null" : "\"" + sha + "\"");
	}

	static SchemeRepositoryIndex parse(String json) throws IOException {
		return SchemeRepositoryIndex.parse(MAPPER.readTree(json));
	}

	static final UpstreamSchemeRepo REPO = new UpstreamSchemeRepo("example", "jdoe/fmm-records", "main",
			Pattern.compile("^schemes/(\\d+)x(\\d+)x(\\d+)_m(\\d+)_(ZT|Z|Q)\\.json\\.gz$"), "example_2026", "Example 2026",
			2026, "Jane Doe", 0, true, 16).withIndex("matmulcatalog-index.json");

	@Test
	public void reads_a_valid_index_with_defaults_inherited() throws IOException {
		SchemeRepositoryIndex idx = parse(index("CC-BY-4.0", UpstreamPin.sha256(FILE)));
		assertThat(idx.licensed()).isTrue();
		assertThat(idx.schemes()).hasSize(2);
		SchemeRepositoryIndex.Entry e = idx.entry("out/strassen.json").orElseThrow();
		assertThat(e.rank()).isEqualTo(7);
		assertThat(e.layout()).isEqualTo("dense-rows");
		assertThat(e.cOrder()).isEqualTo("column-major");
		Map<String, Object> stamp = e.stamp(idx, "https://example/index.json");
		assertThat(stamp).containsEntry("upstream_licence", "CC-BY-4.0").containsEntry("upstream_outer_scheme", "<4,3,6>:54")
				.containsEntry("upstream_claim", "new").containsKey("upstream_blocks_per_axis")
				.doesNotContainKey("discovery");
	}

	@Test
	public void reports_every_problem_at_once() {
		String bad = """
				{"spec": "matmulcatalog-index/1", "schemes": [
				  {"path": "a.json", "format": [2, 2], "rank": 0, "class": "F7", "sha256": "xyz"}]}
				""";
		assertThatThrownBy(() -> parse(bad)).isInstanceOf(IOException.class)
				.hasMessageContainingAll("'licence' is required", "'citation' is required", "'format'", "'rank'",
						"class", "sha256");
	}

	@Test
	public void refuses_a_later_major_rather_than_misreading_it() {
		assertThatThrownBy(() -> parse(index("MIT", null).replace("index/1", "index/2")))
				.hasMessageContaining("unsupported matmulcatalog-index/2");
	}

	@Test
	public void a_published_hash_that_does_not_match_refuses_the_bytes() throws IOException {
		SchemeRepositoryIndex idx = parse(index("MIT", UpstreamPin.sha256(FILE)));
		SchemeRepositoryIndex.Entry e = idx.entry("out/strassen.json").orElseThrow();
		SchemeRepositoryIndex.checkBytes(e, FILE, FILE); // the published bytes pass
		byte[] other = "{\"n\":[2,2,2],\"m\":8}".getBytes(StandardCharsets.UTF_8);
		assertThatThrownBy(() -> SchemeRepositoryIndex.checkBytes(e, other, other))
				.hasMessageContaining("not the bytes the author published");
	}

	@Test
	public void listed_files_are_candidates_even_off_pattern() throws IOException {
		SchemeRepositoryIndex idx = parse(index("MIT", null));
		List<String> tree = List.of("out/strassen.json", "schemes/20x20x20_m6000_Q.json.gz", "README.md");
		assertThat(REPO.parse("out/strassen.json")).isEmpty();
		assertThat(REPO.parse("out/strassen.json", idx)).hasValueSatisfying(c -> {
			assertThat(c.rank()).isEqualTo(7);
			assertThat(c.cls()).isEqualTo("ZT");
		});
		Set<String> have = new HashSet<>();
		List<Candidate> explicit = ImportUpstreamSchemeRepos.plan(p -> REPO.parse(p, idx), REPO.explicitMaxDim(idx),
				REPO.source(), tree, have, Map.of(), 2, 32);
		assertThat(explicit).extracting(Candidate::path).containsExactly("out/strassen.json");
		List<Candidate> large = ImportUpstreamSchemeRepos.planLarge(p -> REPO.parse(p, idx), REPO.explicitMaxDim(idx),
				REPO.source(), tree, have, 32);
		assertThat(large).extracting(Candidate::path).containsExactly("schemes/20x20x20_m6000_Q.json.gz");
	}

	@Test
	public void an_index_without_licence_forces_pin_only() throws IOException {
		SchemeRepositoryIndex none = parse(index("none", null));
		assertThat(none.licensed()).isFalse();
		assertThat(REPO.explicitMaxDim(none)).isZero();
		assertThat(REPO.explicitMaxDim(parse(index("Apache-2.0", null)))).isEqualTo(16);
		assertThat(REPO.explicitMaxDim(null)).isEqualTo(16); // no index: the registry decides

		List<String> tree = List.of("out/strassen.json", "schemes/20x20x20_m6000_Q.json.gz");
		assertThat(ImportUpstreamSchemeRepos.plan(p -> REPO.parse(p, none), REPO.explicitMaxDim(none), REPO.source(),
				tree, new HashSet<>(), Map.of(), 2, 32)).isEmpty();
		assertThat(ImportUpstreamSchemeRepos.planLarge(p -> REPO.parse(p, none), REPO.explicitMaxDim(none),
				REPO.source(), tree, new HashSet<>(), 32)).hasSize(2);
	}

	/** An index with one contribution section on its second scheme. */
	static String withContribution(String contribution) {
		return index("MIT", null).replace(
				"\"rank\": 6000, \"class\": \"Q\"}",
				"\"rank\": 6000, \"class\": \"Q\", \"contribution\": " + contribution + "}");
	}

	/**
	 * Contribution dates are the author's own statement (user decision, 2026-12-16): read from the
	 * index, validated, stamped as {@code upstream_contribution}, never inferred from git history.
	 */
	@Test
	public void a_declared_contribution_is_stamped_as_the_authors_statement() throws IOException {
		SchemeRepositoryIndex idx = parse(withContribution("""
				{"found": "2026-11-30", "published": "2026-12-02", "by": ["Jane Doe"],
				 "evidence": "https://github.com/jdoe/fmm-records/commit/0123456"}"""));
		SchemeRepositoryIndex.Entry e = idx.entry("schemes/20x20x20_m6000_Q.json.gz").orElseThrow();
		assertThat(e.contribution().found()).isEqualTo("2026-11-30");
		assertThat(e.stamp(idx, "u")).extractingByKey("upstream_contribution").asInstanceOf(
				org.assertj.core.api.InstanceOfAssertFactories.MAP).containsEntry("found", "2026-11-30")
				.containsEntry("published", "2026-12-02")
				.containsEntry("evidence", "https://github.com/jdoe/fmm-records/commit/0123456");
		// No section, no date: the catalog never invents one.
		assertThat(idx.entry("out/strassen.json").orElseThrow().stamp(idx, "u")).doesNotContainKey("upstream_contribution");
	}

	@Test
	public void a_partial_date_is_accepted() throws IOException {
		SchemeRepositoryIndex idx = parse(withContribution("{\"found\": \"2026-11\"}"));
		assertThat(idx.entry("schemes/20x20x20_m6000_Q.json.gz").orElseThrow().contribution().found())
				.isEqualTo("2026-11");
	}

	/** {@code published} alone is enough, and is the recommended date (spec 2026-12-16). */
	@Test
	public void a_published_date_alone_is_accepted() throws IOException {
		SchemeRepositoryIndex idx = parse(withContribution("{\"published\": \"2026-12-02\"}"));
		SchemeRepositoryIndex.Entry e = idx.entry("schemes/20x20x20_m6000_Q.json.gz").orElseThrow();
		assertThat(e.contribution().published()).isEqualTo("2026-12-02");
		assertThat(e.stamp(idx, "u")).extractingByKey("upstream_contribution")
				.asInstanceOf(org.assertj.core.api.InstanceOfAssertFactories.MAP).doesNotContainKey("found");
	}

	/** A rediscovery may name what it rediscovered; only a rediscovery may. */
	@Test
	public void rediscovers_goes_with_a_rediscovery_claim() throws IOException {
		String base = index("MIT", null);
		String target = "\"rank\": 6000, \"class\": \"Q\"}";
		SchemeRepositoryIndex idx = parse(base.replace(target, "\"rank\": 6000, \"class\": \"Q\", "
				+ "\"claim\": \"rediscovery\", \"rediscovers\": [\"https://fmm.univ-lille.fr/20x20x20.html\"]}"));
		assertThat(idx.entry("schemes/20x20x20_m6000_Q.json.gz").orElseThrow().stamp(idx, "u"))
				.containsEntry("upstream_rediscovers", List.of("https://fmm.univ-lille.fr/20x20x20.html"));
		assertThatThrownBy(() -> parse(base.replace(target, "\"rank\": 6000, \"class\": \"Q\", "
				+ "\"claim\": \"new\", \"rediscovers\": [\"x\"]}"))).hasMessageContaining("rediscovers needs");
	}

	@Test
	public void a_malformed_contribution_refuses_the_index() {
		assertThatThrownBy(() -> parse(withContribution("{\"by\": [\"Jane Doe\"]}")))
				.hasMessageContaining("needs 'published' or 'found'");
		assertThatThrownBy(() -> parse(withContribution("{\"found\": \"30/11/2026\"}")))
				.hasMessageContaining("is not YYYY");
		assertThatThrownBy(() -> parse(withContribution("{\"found\": \"2999-01-01\"}")))
				.hasMessageContaining("in the future");
		assertThatThrownBy(() -> parse(withContribution("{\"found\": \"2026-12-02\", \"published\": \"2026-11-30\"}")))
				.hasMessageContaining("before found");
	}

	/**
	 * Paprzycki's repository lists one scheme per format in its root index and 1,200 more only in 18
	 * per-release indexes ({@code construction/<release>/matmulcatalog-index.json}), unread until
	 * 2027-01-01. A nested index adds the paths the root lacks, never replaces a root entry, and is
	 * refused when it declares another licence.
	 */
	@Test
	public void a_nested_index_adds_its_paths_and_keeps_root_entries() throws IOException {
		SchemeRepositoryIndex root = parse(index("CC-BY-4.0", null));
		String nestedJson = """
				{
				  "spec": "matmulcatalog-index/1",
				  "licence": "CC-BY-4.0",
				  "citation": "Jane Doe, release 2",
				  "layout": "sparse-rows",
				  "schemes": [
				    {"path": "schemes/20x20x20_m6000_Q.json.gz", "format": [20, 20, 20], "rank": 5999, "class": "Q"},
				    {"path": "schemes/balanced/20x20x20_m6000_Z.json.gz", "format": [20, 20, 20], "rank": 6000, "class": "Z"}
				  ]
				}
				""";
		SchemeRepositoryIndex merged = root.withNested(parse(nestedJson));
		assertThat(merged.schemes()).hasSize(3);
		assertThat(merged.entry("schemes/20x20x20_m6000_Q.json.gz").orElseThrow().rank()).isEqualTo(6000);
		SchemeRepositoryIndex.Entry z = merged.entry("schemes/balanced/20x20x20_m6000_Z.json.gz").orElseThrow();
		assertThat(z.cls()).isEqualTo("Z");
		assertThat(z.layout()).isEqualTo("sparse-rows");
		assertThat(merged.licence()).isEqualTo("CC-BY-4.0");

		SchemeRepositoryIndex otherLicence = parse(nestedJson.replace("CC-BY-4.0", "none"));
		assertThat(root.withNested(otherLicence)).isSameAs(root);
	}
}
