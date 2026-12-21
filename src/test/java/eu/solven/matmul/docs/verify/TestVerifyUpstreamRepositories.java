package eu.solven.matmul.docs.verify;

import static org.assertj.core.api.Assertions.assertThat;

import java.util.Base64;
import java.util.List;
import java.util.Map;
import java.util.Optional;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.docs.verify.VerifyUpstreamRepositories.Finding;
import eu.solven.matmul.docs.verify.VerifyUpstreamRepositories.Level;
import eu.solven.matmul.io.UpstreamRepositoryRegistry;

import tools.jackson.databind.JsonNode;
import tools.jackson.databind.json.JsonMapper;

/** The weekly registry check, against a literal GitHub: no network. */
public class TestVerifyUpstreamRepositories {
	private static final JsonMapper M = JsonMapper.builder().build();

	private static UpstreamRepositoryRegistry.Registry registry(String licence, Integer cap) {
		String json = """
				{"mirrorOrg": "solven-eu", "repositories": [{
				  "key": "x", "constant": "X", "repo": "alice/fmm", "branch": "main", "pathPattern": "(?!)",
				  "note": "x_2026", "source": "X 2026", "year": 2026, "citation": "c", "explicitMaxDim": %s,
				  "rankRows": false, "slpGroup": 0, "index": null, "readVia": "direct", "origin": null,
				  "perminovMirror": null, "mirror": "solven-eu/fmm", "sameNetworkAs": null,
				  "reference": {"number": 1, "anchor": "1-x"}, "licence": "%s", "licenceNote": null,
				  "authors": [{"name": "Alice", "links": []}], "notes": null}],
				 "nonRepoPerminovSubtrees": []}""".formatted(cap == null ? "null" : cap.toString(), licence);
		return UpstreamRepositoryRegistry.parse(M.readTree(json));
	}

	private static VerifyUpstreamRepositories.GitHub github(Map<String, String> answers) {
		return path -> Optional.ofNullable(answers.get(path)).map(s -> (JsonNode) M.readTree(s));
	}

	@Test
	public void a_mirror_forked_from_another_network_is_an_error() {
		var gh = github(Map.of("repos/alice/fmm",
				"{\"full_name\":\"alice/fmm\",\"fork\":false,\"license\":{\"spdx_id\":\"MIT\"}}",
				"repos/alice/fmm/branches/main", "{\"name\":\"main\"}", "repos/solven-eu/fmm",
				"{\"full_name\":\"solven-eu/fmm\",\"fork\":true,\"source\":{\"full_name\":\"bob/fmm\"}}"));
		List<Finding> f = VerifyUpstreamRepositories.verify(registry("MIT", 16), gh);
		assertThat(f).anyMatch(x -> x.level() == Level.ERROR && x.message().contains("network of bob/fmm"));
		assertThat(f).anyMatch(x -> x.level() == Level.OK && x.message().equals("licence MIT"));
	}

	@Test
	public void a_missing_mirror_is_an_error_only_when_the_entry_may_pin() {
		var gh = github(Map.of("repos/alice/fmm",
				"{\"full_name\":\"alice/fmm\",\"fork\":false,\"license\":{\"spdx_id\":\"NOASSERTION\"}}",
				"repos/alice/fmm/branches/main", "{\"name\":\"main\"}", "repos/alice/fmm/license",
				"{\"content\":\"" + Base64.getEncoder().encodeToString("Licensed under CC BY 4.0.".getBytes()) + "\"}"));
		assertThat(VerifyUpstreamRepositories.verify(registry("CC-BY-4.0", 16), gh))
				.anyMatch(x -> x.level() == Level.ERROR && x.message().contains("does not exist"))
				.anyMatch(x -> x.level() == Level.OK && x.message().contains("licence file text"));
		assertThat(VerifyUpstreamRepositories.verify(registry("CC-BY-4.0", null), gh))
				.noneMatch(x -> x.level() == Level.ERROR);
	}

	@Test
	public void a_licence_added_after_registration_is_reported() {
		var gh = github(Map.of("repos/alice/fmm",
				"{\"full_name\":\"alice/fmm\",\"fork\":false,\"license\":{\"spdx_id\":\"MIT\"}}",
				"repos/alice/fmm/branches/main", "{\"name\":\"main\"}"));
		assertThat(VerifyUpstreamRepositories.verify(registry("none", 0), gh))
				.anyMatch(x -> x.level() == Level.WARN && x.message().contains("now reports MIT"));
	}
}
