package eu.solven.matmul.io;

import static org.assertj.core.api.Assertions.assertThat;

import java.lang.reflect.Modifier;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.regex.Pattern;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.catalog.PerminovKnownAttribution;
import eu.solven.matmul.docs.migrate.UpstreamSchemeRepos;
import eu.solven.matmul.io.UpstreamRepositoryRegistry.Entry;
import eu.solven.matmul.io.UpstreamRepositoryRegistry.ReadVia;

import tools.jackson.databind.JsonNode;
import tools.jackson.databind.json.JsonMapper;

/**
 * Offline cross-checks of {@code references/catalogs/upstream-repositories.json} against the other
 * registries that name the same repositories: REFERENCES.md, {@code docs/catalog.js}'s source →
 * reference mapping and {@link PerminovKnownAttribution}. Two registries must never be able to
 * contradict each other in silence (CLAUDE.md). The network checks (origin reachable, fork network,
 * licence, branch) are {@code docs.verify.VerifyUpstreamRepositories}, weekly.
 */
public class TestUpstreamRepositoryRegistry {
	private static final UpstreamRepositoryRegistry.Registry REG = UpstreamRepositoryRegistry.get();

	/** The key order every repository object is written in (stable diffs). */
	static final List<String> KEY_ORDER = List.of("key", "constant", "repo", "branch", "pathPattern", "note", "source",
			"year", "citation", "explicitMaxDim", "rankRows", "slpGroup", "index", "extraIndexes", "readVia", "origin",
			"perminovMirror", "mirror", "sameNetworkAs", "reference", "licence", "licenceNote", "authors", "notes");

	@Test
	public void entries_are_unique_and_written_in_the_canonical_layout() throws Exception {
		assertThat(REG.repositories()).extracting(Entry::key).doesNotHaveDuplicates();
		assertThat(REG.repositories()).extracting(Entry::note).doesNotHaveDuplicates();
		assertThat(REG.repositories()).extracting(Entry::constant).doesNotHaveDuplicates();
		String raw = Files.readString(UpstreamRepositoryRegistry.FILE);
		assertThat(raw).doesNotContain("\t").endsWith("}\n").startsWith("{\n  \"");
		JsonNode root = JsonMapper.builder().build().readTree(raw);
		for (JsonNode e : root.path("repositories")) {
			List<String> names = new ArrayList<>();
			e.propertyNames().forEach(names::add);
			assertThat(names).as(e.path("key").asString()).containsExactlyElementsOf(KEY_ORDER);
		}
	}

	@Test
	public void every_java_handle_names_a_json_entry() throws Exception {
		for (var f : UpstreamSchemeRepos.class.getFields()) {
			if (!Modifier.isStatic(f.getModifiers()) || f.getType() != UpstreamSchemeRepos.UpstreamSchemeRepo.class) {
				continue;
			}
			Entry e = REG.repositories().stream().filter(x -> x.constant().equals(f.getName())).findFirst()
					.orElseThrow(() -> new AssertionError("no JSON entry has constant " + f.getName()));
			assertThat(((UpstreamSchemeRepos.UpstreamSchemeRepo) f.get(null)).key()).isEqualTo(e.key());
		}
	}

	@Test
	public void read_via_agrees_with_the_importer_fields() {
		for (Entry e : REG.repositories()) {
			assertThat(e.readVia() == ReadVia.INDEX).as(e.key() + ": index <=> readVia index")
					.isEqualTo(e.index() != null);
			// Never copy (policy since 2026-12-22): every scheme from every repository is a pinned stub;
			// the bytes stay upstream, replayed from the cache / origin / solven-eu mirror at a commit.
			assertThat(e.explicitMaxDim()).as(e.key() + ": explicitMaxDim must be 0 (we never copy coefficients)")
					.isEqualTo(0);
			assertThat(e.mirror()).as(e.key() + ": a pinned source needs a solven-eu mirror").startsWith("solven-eu/");
			assertThat(e.readVia() == ReadVia.PERMINOV_MIRROR).as(e.key() + ": perminov-mirror <=> Perminov's repo")
					.isEqualTo(e.repo().equals("dronperminov/FastMatrixMultiplication"));
			assertThat(e.licence()).as(e.key()).matches("none|[A-Za-z0-9.+-]+");
			assertThat(e.authors()).as(e.key()).isNotEmpty();
		}
	}

	@Test
	public void every_reference_number_exists_in_references_md_and_catalog_js() throws Exception {
		String refs = Files.readString(Path.of("REFERENCES.md"));
		String js = Files.readString(Path.of("docs/catalog.js"));
		for (Entry e : REG.repositories()) {
			assertThat(e.referenceAnchor()).as(e.key()).startsWith(e.referenceNumber() + "-");
			assertThat(refs).as(e.key() + " in REFERENCES.md")
					.contains("## [" + e.referenceNumber() + "] <a name=\"" + e.referenceAnchor() + "\"></a>");
			// docs/catalog.js: sourceKey === "<source>" ... return "<anchor>";
			Pattern p = Pattern.compile("sourceKey === \"" + Pattern.quote(e.source()) + "\"\\)\\s*return \""
					+ Pattern.quote(e.referenceAnchor()) + "\"");
			assertThat(p.matcher(js).find()).as(e.key() + ": docs/catalog.js maps '" + e.source() + "' to "
					+ e.referenceAnchor()).isTrue();
		}
	}

	@Test
	public void every_perminov_mapped_subtree_is_a_registry_entry_or_declared_non_repo() {
		for (String sub : PerminovKnownAttribution.MAPPED_SUBTREES) {
			String mapped = PerminovKnownAttribution.forPath("schemes/known/" + sub + "/x.json").orElseThrow().source();
			var entry = REG.repositories().stream().filter(e -> sub.equals(e.perminovMirror())).findFirst();
			var nonRepo = REG.nonRepoPerminovSubtrees().stream().filter(s -> s.subtree().equals(sub)).findFirst();
			assertThat(entry.isPresent() || nonRepo.isPresent())
					.as("known/" + sub + " is neither a registry entry's perminovMirror nor in nonRepoPerminovSubtrees")
					.isTrue();
			assertThat(entry.isPresent() && nonRepo.isPresent()).as(sub + " declared twice").isFalse();
			entry.ifPresent(e -> assertThat(mapped).as("known/" + sub).isEqualTo(e.source()));
			nonRepo.filter(s -> s.source() != null)
					.ifPresent(s -> assertThat(mapped).as("known/" + sub).isEqualTo(s.source()));
		}
		for (Entry e : REG.repositories()) {
			if (e.perminovMirror() != null) {
				assertThat(PerminovKnownAttribution.isMappedSubtree(e.perminovMirror())).as(e.key()).isTrue();
			}
		}
	}
}
