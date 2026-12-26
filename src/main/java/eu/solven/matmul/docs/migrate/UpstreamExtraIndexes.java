package eu.solven.matmul.docs.migrate;

import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Optional;

import eu.solven.matmul.io.ShapeRankFieldTsvIndex;
import eu.solven.matmul.io.UpstreamRepositoryRegistry;
import eu.solven.matmul.io.UpstreamRepositoryRegistry.ExtraIndex;

import lombok.extern.slf4j.Slf4j;

/**
 * The indexes a registry entry declares besides its {@code matmulcatalog-index/1} file
 * ({@link UpstreamRepositoryRegistry.Entry#extraIndexes}), read and merged into one path → row map.
 *
 * <p>Why a list per entry, not a MetaFlip special case: MetaFlip publishes its exact schemes over ℚ in a
 * {@code matmulcatalog-index/1} file and its 38 GF(2) certificates in a second, tab-separated index;
 * the importer read only the first, so the certificates were skipped in silence (issue #70). Every
 * declared index is now fetched and parsed; one that cannot be read is reported loudly (a sync-job
 * annotation), never read as "nothing new". {@code TestUpstreamExtraIndexes} checks that every index
 * of every registry entry is requested and yields candidates.</p>
 */
@Slf4j
public final class UpstreamExtraIndexes {

	/** Fetches a repo-relative path at the ref being scanned; throws on any failure. */
	@FunctionalInterface
	public interface Fetcher {
		byte[] fetch(String path) throws Exception;
	}

	/** What one run read: the rows by path, and per declared index whether it was read. */
	private final Map<String, ShapeRankFieldTsvIndex.Entry> rows;
	private final Map<String, ExtraIndex> indexOf;
	private final Map<ExtraIndex, Integer> readCounts;

	private UpstreamExtraIndexes(Map<String, ShapeRankFieldTsvIndex.Entry> rows, Map<String, ExtraIndex> indexOf,
			Map<ExtraIndex, Integer> readCounts) {
		this.rows = rows;
		this.indexOf = indexOf;
		this.readCounts = readCounts;
	}

	public static UpstreamExtraIndexes empty() {
		return new UpstreamExtraIndexes(Map.of(), Map.of(), Map.of());
	}

	/** The declared index that listed {@code path}. */
	public Optional<ExtraIndex> indexOf(String path) {
		return Optional.ofNullable(indexOf.get(path));
	}

	/** Rows of every extra index, keyed by repo-relative scheme path. */
	public Map<String, ShapeRankFieldTsvIndex.Entry> rows() {
		return rows;
	}

	/** Per declared index, the number of rows read ({@code -1}: unreadable). */
	public Map<ExtraIndex, Integer> readCounts() {
		return readCounts;
	}

	public Optional<ShapeRankFieldTsvIndex.Entry> entry(String path) {
		return Optional.ofNullable(rows.get(path));
	}

	/** The candidate an extra-index row stands for. */
	public Optional<ImportUpstreamSchemeRepos.Candidate> candidate(String path) {
		return entry(path).map(e -> new ImportUpstreamSchemeRepos.Candidate(path, e.n(), e.m(), e.p(), e.rank(),
				KnownSchemeKeys.classOfTag(e.cls())));
	}

	/** The declared extra indexes of {@code key}'s registry entry (none for an unregistered repository). */
	public static List<ExtraIndex> declared(String key) {
		return UpstreamRepositoryRegistry.get().byKey(key).map(UpstreamRepositoryRegistry.Entry::extraIndexes)
				.orElse(List.of());
	}

	/**
	 * Read every index in {@code declared} with {@code fetcher}. An unreadable index is logged and
	 * annotated ({@code ::warning}) and contributes no row; so is a readable index that lists a path the
	 * tree lacks ({@code paths}, null = not checked).
	 */
	public static UpstreamExtraIndexes load(String repoName, List<ExtraIndex> declared, Fetcher fetcher,
			List<String> paths) {
		Map<String, ShapeRankFieldTsvIndex.Entry> rows = new LinkedHashMap<>();
		Map<String, ExtraIndex> indexOf = new LinkedHashMap<>();
		Map<ExtraIndex, Integer> counts = new LinkedHashMap<>();
		java.util.Set<String> listed = paths == null ? null : new java.util.HashSet<>(paths);
		for (ExtraIndex x : declared) {
			try {
				String text = new String(fetcher.fetch(x.path()), StandardCharsets.UTF_8);
				ShapeRankFieldTsvIndex idx = switch (x.format()) {
					case SHAPE_RANK_FIELD_TSV -> ShapeRankFieldTsvIndex.parse(text, x.field());
				};
				List<String> missing = new ArrayList<>();
				for (var e : idx.entries().values()) {
					if (listed != null && !listed.contains(e.path())) missing.add(e.path());
					rows.put(e.path(), e);
					indexOf.put(e.path(), x);
				}
				if (!missing.isEmpty()) {
					log.warn("{}: index {} lists {} file(s) absent from the tree, e.g. {}", repoName, x.path(),
							missing.size(), missing.get(0));
					System.out.println("::warning title=" + repoName + " index " + x.path() + "::" + missing.size()
							+ " listed file(s) absent from the repository");
				}
				if (idx.entries().isEmpty()) {
					log.warn("{}: index {} lists no scheme — read as blind, not as nothing new", repoName, x.path());
					System.out.println("::warning title=" + repoName + " index " + x.path() + "::the index lists no scheme");
				}
				counts.put(x, idx.entries().size());
				log.info("{}: extra index {} ({}, field {}) — {} schemes", repoName, x.path(), x.format().json,
						x.field(), idx.entries().size());
			} catch (Exception e) {
				counts.put(x, -1);
				log.warn("{}: unreadable extra index {}: {}", repoName, x.path(), e.toString());
				System.out.println("::warning title=" + repoName + " index unreadable::" + x.path() + ": " + e.getMessage());
			}
		}
		return new UpstreamExtraIndexes(Collections.unmodifiableMap(rows), Collections.unmodifiableMap(indexOf),
				Collections.unmodifiableMap(counts));
	}
}
