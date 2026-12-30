package eu.solven.matmul.docs.generate;

import java.io.File;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.function.Function;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.LineageBudInference;
import eu.solven.matmul.catalog.LineageBudInference.Profile;
import eu.solven.matmul.catalog.ProvenMetrics;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.io.UpstreamPinStubs;
import tools.jackson.databind.JsonNode;

/**
 * The manifest's lineage-level bud inference, with atoms resolved the way lineages name them today:
 * {@code shape@hash7} (pinned content), {@code Upstream(…)} (a pin stub), {@code naive-NxMxP} (built in
 * code) — not only the legacy filename stems the manifest's first resolver keyed on, which no lineage
 * has used since the 2026-06 migration (so most composites stayed UNKNOWN: 13,803 of 21,000 manifest rows
 * had no bud profile on 2026-12-30).
 *
 * <p>An atom's profile is read, never decoded when avoidable: its stamped {@code bud_classes}
 * ({@link ProvenMetrics#profileOf}) first; an explicit file ≤ {@link #EXPAND_MAX_DIM} is expanded; a
 * derived stub is inferred from its own lineage (recursively, memoised, cycle-guarded). A pin without
 * the stamp stays UNKNOWN (decoding it is what the manifest must not do).</p>
 */
final class ManifestBudResolver {
	/** Explicit files up to this dimension are expanded to read their profile (cheap, local). */
	static final int EXPAND_MAX_DIM = 16;

	private static final Pattern HASH_REF = Pattern.compile("(\\d+)x(\\d+)x(\\d+)@([0-9a-f]{7,64})");
	private static final Pattern NAIVE_REF = Pattern.compile("naive-(\\d+)x(\\d+)x(\\d+)");

	private final Map<String, File> byShapeHash7 = new HashMap<>();
	private final Map<String, File> byPinRef = new HashMap<>();
	private final Function<String, NonCubicBilinearAlgorithm> legacyAtoms;
	private final Function<int[], Profile> leafShape;
	private final Map<String, Profile> memo = new HashMap<>();
	private final Set<String> inProgress = new HashSet<>();

	/**
	 * @param files       every scheme file of the catalog
	 * @param legacyAtoms the manifest's filename-stem resolver (legacy refs, recombination bases)
	 * @param leafShape   the recombination leaf-by-shape resolver
	 */
	ManifestBudResolver(List<File> files, Function<String, NonCubicBilinearAlgorithm> legacyAtoms,
			Function<int[], Profile> leafShape) {
		this.legacyAtoms = legacyAtoms;
		this.leafShape = leafShape;
		for (File f : files) {
			try {
				JsonNode root = SchemeIO.parseJson(f);
				JsonNode n = root.get("n");
				String hash = SchemeIO.readHash(root);
				if (n == null || !n.isArray() || n.size() != 3) continue;
				if (hash != null && hash.length() >= 7) {
					byShapeHash7.putIfAbsent(n.get(0).asInt() + "x" + n.get(1).asInt() + "x" + n.get(2).asInt() + "@"
							+ hash.substring(0, 7), f);
				}
				UpstreamPinStubs.pinOf(root).ifPresent(pin -> byPinRef.putIfAbsent(pin.ref(), f));
			} catch (Exception e) {
				// unreadable: not an atom target
			}
		}
	}

	/** The file a pinned atom ref names, or null (bare shapes and code-built leaves have none). */
	File fileOf(String ref) {
		if (ref.startsWith("Upstream(")) return byPinRef.get(ref);
		Matcher m = HASH_REF.matcher(ref);
		if (!m.matches()) return null;
		return byShapeHash7.get(m.group(1) + "x" + m.group(2) + "x" + m.group(3) + "@" + m.group(4).substring(0, 7));
	}

	/** Matrices of a small pinned atom (a recombination base), else the legacy resolver's answer. */
	NonCubicBilinearAlgorithm atomMatrices(String ref) {
		File f = fileOf(ref);
		if (f != null) {
			try {
				JsonNode root = SchemeIO.parseJson(f);
				JsonNode n = root.get("n");
				int maxDim = Math.max(n.get(0).asInt(), Math.max(n.get(1).asInt(), n.get(2).asInt()));
				if (maxDim <= EXPAND_MAX_DIM && (!SchemeIO.isStub(root) || UpstreamPinStubs.pinOf(root).isPresent())) {
					return SchemeIO.read(root);
				}
			} catch (Exception e) {
				return null;
			}
			return null;
		}
		return legacyAtoms.apply(ref);
	}

	/** Bud profile of an atom ref (never null: UNKNOWN when it cannot be read without decoding). */
	Profile atomProfile(String ref) {
		Matcher nv = NAIVE_REF.matcher(ref);
		if (nv.matches()) {
			return LineageBudInference.naive(Integer.parseInt(nv.group(1)), Integer.parseInt(nv.group(2)),
					Integer.parseInt(nv.group(3)));
		}
		File f = fileOf(ref);
		if (f == null) {
			NonCubicBilinearAlgorithm alg = legacyAtoms.apply(ref);
			return alg == null ? unknown() : LineageBudInference.fromExpanded(alg);
		}
		return fileProfile(f);
	}

	/** Bud profile of a scheme file, by the rules of the class javadoc. */
	Profile fileProfile(File f) {
		String key = f.getAbsolutePath();
		Profile cached = memo.get(key);
		if (cached != null) return cached;
		if (!inProgress.add(key)) return unknown(); // a cycle: never trust it
		Profile p;
		try {
			p = computeFileProfile(f);
		} finally {
			inProgress.remove(key);
		}
		memo.put(key, p);
		return p;
	}

	private Profile computeFileProfile(File f) {
		try {
			JsonNode root = SchemeIO.parseJson(f);
			Profile stamped = ProvenMetrics.profileOf(root);
			if (stamped != null) return stamped;
			JsonNode n = root.get("n");
			int maxDim = Math.max(n.get(0).asInt(), Math.max(n.get(1).asInt(), n.get(2).asInt()));
			if (!SchemeIO.isStub(root)) {
				return maxDim <= EXPAND_MAX_DIM ? LineageBudInference.fromExpanded(SchemeIO.read(root)) : unknown();
			}
			if (UpstreamPinStubs.pinOf(root).isPresent()) return unknown(); // never decode a pin here
			java.util.Optional<Lineage.Node> ln = SchemeIO.readLineage(root);
			if (ln.isEmpty()) return unknown();
			return infer(ln.get());
		} catch (Exception e) {
			return unknown();
		}
	}

	/** Infer {@code lineage}'s profile with this resolver's atoms. */
	Profile infer(Lineage.Node lineage) {
		return LineageBudInference.inferFromProfiles(lineage, this::atomProfile, this::atomMatrices, leafShape);
	}

	private static Profile unknown() {
		return Profile.UNKNOWN;
	}
}
