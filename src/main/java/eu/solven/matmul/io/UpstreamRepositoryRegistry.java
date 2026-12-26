package eu.solven.matmul.io;

import java.io.IOException;
import java.io.UncheckedIOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.Optional;

import tools.jackson.databind.JsonNode;
import tools.jackson.databind.json.JsonMapper;

/**
 * The registry of third-party scheme repositories, read from
 * {@code references/catalogs/upstream-repositories.json} — the single source of truth (2026-12-21).
 * Before, the same facts lived in five places that could drift apart silently: the Java constants of
 * {@code UpstreamSchemeRepos}, {@link UpstreamPin}'s mirror overrides, a {@code case} in
 * {@code scripts/sync-upstream-mirrors.sh}, the REFERENCES numbers and {@code docs/catalog.js}.
 *
 * <p>Consumers: {@code docs.migrate.UpstreamSchemeRepos} (the importer's view: pattern, cap, layout),
 * {@link UpstreamPin#mirrorOf} (the mirror fork), the two shell scripts (through {@code jq}),
 * {@code docs.generate.GenerateWiredRepositories} ({@code references/WIRED_REPOSITORIES.md}) and
 * {@code docs.verify.VerifyUpstreamRepositories} (the weekly check against GitHub).</p>
 *
 * <p>The file is read from the working directory (every driver and test runs from the repository
 * root), or from {@code -Dmatmul.upstream.registry=<path>}.</p>
 */
public final class UpstreamRepositoryRegistry {
	private UpstreamRepositoryRegistry() {}

	public static final Path FILE = Path.of("references/catalogs/upstream-repositories.json");

	/** How the importer reads a repository. */
	public enum ReadVia {
		/** Its files, matched by the path pattern. */
		DIRECT("direct"),
		/** Perminov's {@code schemes/known/<sub>} copy, because the origin has no JSON or no repository. */
		PERMINOV_MIRROR("perminov-mirror"),
		/** Its {@code matmulcatalog-index/1} file only. */
		INDEX("index"),
		/** Pinned stubs only: nothing is copied ({@code explicitMaxDim = 0}). */
		PIN_ONLY("pin-only");

		public final String json;

		ReadVia(String json) {
			this.json = json;
		}

		static ReadVia of(String s) {
			for (ReadVia v : values()) if (v.json.equals(s)) return v;
			throw new IllegalArgumentException("unknown readVia '" + s + "'");
		}
	}

	public record Link(String label, String url, String note) {}

	public record Author(String name, List<Link> links) {}

	/** The layouts an {@link ExtraIndex} may be written in; each has a reader, so none is silently ignored. */
	public enum IndexFormat {
		/**
		 * A tab-separated file with the header {@code shape rank field file sha256}: one scheme per row,
		 * {@code shape} as {@code NxMxP}, {@code field} the coefficient algebra ({@code GF(2)}, …),
		 * {@code sha256} of the raw file bytes ({@link ShapeRankFieldTsvIndex}). MetaFlip's
		 * {@code index.tsv} (issue #70).
		 */
		SHAPE_RANK_FIELD_TSV("shape-rank-field-tsv");

		public final String json;

		IndexFormat(String json) {
			this.json = json;
		}

		static IndexFormat of(String s) {
			for (IndexFormat f : values()) if (f.json.equals(s)) return f;
			throw new IllegalArgumentException("unknown index format '" + s + "': add a reader before declaring it");
		}
	}

	/**
	 * An index the importer reads besides the {@code matmulcatalog-index/1} file ({@link Entry#index}):
	 * another listing of the repository's schemes, in its own layout.
	 *
	 * @param path   repo-relative path of the index file
	 * @param format its layout ({@link IndexFormat})
	 * @param field  the class every row must declare ({@code F2}: GF(2) certificates, pinned with
	 *               {@code class=F2} and gated mod 2 only); a row stating another one is refused
	 */
	public record ExtraIndex(String path, IndexFormat format, String field) {}

	/** A Perminov {@code schemes/known/<sub>} folder that is not a scheme-file repository we register. */
	public record NonRepoSubtree(String subtree, String source, String reason) {}

	/**
	 * One repository, field for field as in the JSON.
	 *
	 * @param explicitMaxDim null: no cap (every dimension is imported as an explicit file)
	 * @param licence        SPDX id of the repository we read ({@code repo}), or {@code none}
	 * @param extraIndexes   further indexes, each in its own layout, read on top of {@code index}
	 *                       (MetaFlip's GF(2) {@code index.tsv}); empty for most repositories
	 */
	public record Entry(String key, String constant, String repo, String branch, String pathPattern, String note,
			String source, int year, String citation, Integer explicitMaxDim, boolean rankRows, int slpGroup,
			String index, List<ExtraIndex> extraIndexes, ReadVia readVia, String origin, String perminovMirror, String mirror, String sameNetworkAs,
			int referenceNumber, String referenceAnchor, String licence, String licenceNote, List<Author> authors,
			String notes) {

		/** The cap as the importer uses it: {@link Integer#MAX_VALUE} when there is none. */
		public int explicitMaxDimOrMax() {
			return explicitMaxDim == null ? Integer.MAX_VALUE : explicitMaxDim;
		}

		/** Can the importer write {@code Upstream(...)} pins for this repository (so its mirror must exist)? */
		public boolean mayPin() {
			return explicitMaxDim != null;
		}
	}

	/** The whole file. */
	public record Registry(String mirrorOrg, List<Entry> repositories, List<NonRepoSubtree> nonRepoPerminovSubtrees) {
		public Optional<Entry> byKey(String key) {
			return repositories.stream().filter(e -> e.key().equals(key)).findFirst();
		}

		/** The first entry scanning {@code repo} (several entries may read Perminov's repository). */
		public Optional<Entry> byRepo(String repo) {
			return repositories.stream().filter(e -> e.repo().equals(repo)).findFirst();
		}

		/**
		 * The entry that PUBLISHES a pin's file, for its licence and citation: a file under Perminov's
		 * {@code schemes/known/<sub>/} is a mirror of another author's work, so it resolves to the entry
		 * whose {@code perminovMirror} is {@code <sub>} (Canli's {@code known/arhancanli/} → licence
		 * {@code none}); any other file to its repository's entry. Empty for an unregistered repository
		 * or an unmapped {@code known/<sub>} (then nothing about its licence is known).
		 */
		public Optional<Entry> publisherOf(UpstreamPin pin) {
			String known = "schemes/known/";
			if (pin.path().startsWith(known)) {
				int slash = pin.path().indexOf('/', known.length());
				if (slash > 0) {
					String sub = pin.path().substring(known.length(), slash);
					Optional<Entry> author = repositories.stream().filter(e -> sub.equals(e.perminovMirror())).findFirst();
					if (author.isPresent()) return author;
					boolean nonRepo = nonRepoPerminovSubtrees.stream().anyMatch(s -> s.subtree().equals(sub));
					return nonRepo ? byRepo(pin.repo()) : Optional.empty();
				}
			}
			return byRepo(pin.repo());
		}
	}

	private static volatile Registry cached;

	/** The registry file in force (see the class doc), parsed once. */
	public static Registry get() {
		Registry r = cached;
		if (r == null) {
			synchronized (UpstreamRepositoryRegistry.class) {
				r = cached;
				if (r == null) {
					String override = System.getProperty("matmul.upstream.registry");
					try {
						r = read(override != null && !override.isBlank() ? Path.of(override) : FILE);
					} catch (IOException e) {
						throw new UncheckedIOException("cannot read the upstream repository registry " + FILE
								+ " (run from the repository root)", e);
					}
					cached = r;
				}
			}
		}
		return r;
	}

	public static Registry read(Path file) throws IOException {
		return parse(JsonMapper.builder().build().readTree(Files.readAllBytes(file)));
	}

	public static Registry parse(JsonNode root) {
		List<Entry> entries = new ArrayList<>();
		for (JsonNode e : root.path("repositories")) {
			List<Author> authors = new ArrayList<>();
			for (JsonNode a : e.path("authors")) {
				List<Link> links = new ArrayList<>();
				for (JsonNode l : a.path("links")) {
					links.add(new Link(text(l, "label"), text(l, "url"), text(l, "note")));
				}
				authors.add(new Author(text(a, "name"), List.copyOf(links)));
			}
			JsonNode ref = e.path("reference");
			List<ExtraIndex> extra = new ArrayList<>();
			for (JsonNode x : e.path("extraIndexes")) {
				extra.add(new ExtraIndex(required(x, "path"), IndexFormat.of(required(x, "format")), required(x, "field")));
			}
			entries.add(new Entry(required(e, "key"), required(e, "constant"), required(e, "repo"),
					required(e, "branch"), required(e, "pathPattern"), required(e, "note"), required(e, "source"),
					e.path("year").asInt(), required(e, "citation"),
					e.path("explicitMaxDim").isNull() || e.path("explicitMaxDim").isMissingNode() ? null
							: e.path("explicitMaxDim").asInt(),
					e.path("rankRows").asBoolean(false), e.path("slpGroup").asInt(0), text(e, "index"),
					List.copyOf(extra), ReadVia.of(required(e, "readVia")), text(e, "origin"), text(e, "perminovMirror"),
					required(e, "mirror"), text(e, "sameNetworkAs"), ref.path("number").asInt(),
					text(ref, "anchor"), required(e, "licence"), text(e, "licenceNote"), List.copyOf(authors),
					text(e, "notes")));
		}
		List<NonRepoSubtree> nonRepo = new ArrayList<>();
		for (JsonNode s : root.path("nonRepoPerminovSubtrees")) {
			nonRepo.add(new NonRepoSubtree(required(s, "subtree"), text(s, "source"), text(s, "reason")));
		}
		return new Registry(required(root, "mirrorOrg"), Collections.unmodifiableList(entries),
				Collections.unmodifiableList(nonRepo));
	}

	private static String text(JsonNode n, String field) {
		JsonNode v = n.get(field);
		return v == null || v.isNull() ? null : v.asString();
	}

	private static String required(JsonNode n, String field) {
		String v = text(n, field);
		if (v == null) throw new IllegalArgumentException("upstream registry: '" + field + "' missing in " + n);
		return v;
	}
}
