package eu.solven.matmul.docs.migrate;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.Set;
import java.util.concurrent.ConcurrentHashMap;
import java.util.stream.Stream;

import eu.solven.matmul.catalog.SchemeIO;

import lombok.extern.slf4j.Slf4j;
import tools.jackson.databind.JsonNode;

/**
 * The idempotence index of the upstream scheme importers
 * ({@link ImportPerminovSchemes}, {@link ImportWitteveenSchemes}): which
 * {@code (shape, rank, coefficient class)} the catalog already holds under
 * {@code schemes/known/}, read from scheme <b>content</b> ({@code n}, {@code m},
 * {@code fields[]}, {@code commutative}, the stored {@code zt} flag or the
 * coefficients themselves) — never from the filename.
 *
 * <p>The class ladder is {@code ZT ⊂ Z ⊂ Q} (ternary integer ⊂ integer ⊂ rational):
 * a held ternary scheme covers an upstream {@code Z} or {@code Q} file at the same
 * {@code (shape, rank)}, but a held <em>non-ternary</em> scheme does <b>not</b> cover
 * an upstream {@code ZT} file. Until 2026-09-30 the Perminov importer keyed on
 * {@code (shape, rank)} alone (parsed from {@code -perminov_} filenames), so a new
 * ternary scheme at a rank we held only as {@code Z}/{@code Q} was skipped without
 * being downloaded — ⟨2,13,15⟩=304, ⟨2,13,16⟩=324, ⟨2,15,16⟩=374 and four more ZT
 * records never reached the catalog while the sync job reported "0 imported".</p>
 *
 * <p>Shapes are canonical (sorted dims): rank and ternarity are invariant under the
 * transposition symmetries, so a scheme held at any orientation covers the upstream
 * file. Commutative-only schemes and C-only schemes cover nothing. An F₂-native scheme (fields hold
 * F₂ but not {@code Q}) has a class of its own, {@code F2}, outside the ladder: it covers an upstream
 * GF(2) certificate at its {@code (shape, rank)} and nothing in characteristic 0, and a
 * characteristic-0 scheme that merely reduces mod 2 does not cover a GF(2) certificate (a different
 * file, gated and compared by content, issue #70).</p>
 */
@Slf4j
final class KnownSchemeKeys {
	private KnownSchemeKeys() {}

	static final String ZT = "ZT";
	static final String Z = "Z";
	static final String Q = "Q";
	/** A GF(2) certificate: its own class, not on the {@code ZT ⊂ Z ⊂ Q} ladder. */
	static final String F2 = "F2";

	/** {@code "{a}x{b}x{c}-r{rank}-{class}"} with {@code a≤b≤c}. */
	static String key(int n, int m, int p, int rank, String cls) {
		int[] d = { n, m, p };
		Arrays.sort(d);
		return d[0] + "x" + d[1] + "x" + d[2] + "-r" + rank + "-" + cls;
	}

	/** Do we hold a scheme at {@code (shape, rank)} whose class is {@code cls} or finer, from any source? */
	static boolean covers(Set<String> keys, int n, int m, int p, int rank, String cls) {
		return keys.contains(key(n, m, p, rank, cls));
	}

	/**
	 * Does {@code source} itself hold a scheme at {@code (shape, rank)} whose class is {@code cls} or
	 * finer? The per-source duplicate rule of {@link ImportUpstreamSchemeRepos} (2026-12-21): another
	 * author's scheme at the same key is a different scheme, not a duplicate.
	 */
	static boolean coversFrom(Set<String> keys, int n, int m, int p, int rank, String cls, String source) {
		return source != null && keys.contains(sourced(key(n, m, p, rank, cls), source));
	}

	/** {@code key@source}: the per-source form of a key (never equal to a bare key). */
	static String sourced(String key, String source) {
		return key + "@" + source;
	}

	/** Record a scheme of class {@code cls}: it also stands for every coarser class. */
	static void add(Set<String> keys, int n, int m, int p, int rank, String cls) {
		add(keys, n, m, p, rank, cls, null);
	}

	/** {@link #add} and, when {@code source} is known, the per-source keys of {@link #coversFrom}. */
	static void add(Set<String> keys, int n, int m, int p, int rank, String cls, String source) {
		List<String> ladder = F2.equals(cls) ? List.of(F2)
				: ZT.equals(cls) ? List.of(Q, Z, ZT) : Z.equals(cls) ? List.of(Q, Z) : List.of(Q);
		for (String c : ladder) {
			String k = key(n, m, p, rank, c);
			keys.add(k);
			if (source != null) keys.add(sourced(k, source));
		}
	}

	/** {@code "{n}x{m}x{p}-r{rank}"} in the given orientation: where {@link Held#files} files a scheme. */
	static String orientedKey(int n, int m, int p, int rank) {
		return n + "x" + m + "x" + p + "-r" + rank;
	}

	/**
	 * What {@code known/} holds: the keys ({@link #covers} / {@link #coversFrom}) and, per oriented
	 * {@code (shape, rank)}, the files — so a downloaded scheme can be compared by content with the
	 * few files at its key ({@link #sameContent}), never with the whole catalog.
	 */
	record Held(Set<String> keys, java.util.Map<String, List<Path>> files) {
		static Held empty() {
			return new Held(ConcurrentHashMap.newKeySet(), new ConcurrentHashMap<>());
		}

		void add(Path file, int n, int m, int p, int rank, String cls, String source) {
			KnownSchemeKeys.add(keys, n, m, p, rank, cls, source);
			if (file != null) {
				files.computeIfAbsent(orientedKey(n, m, p, rank), k -> java.util.Collections.synchronizedList(
						new java.util.ArrayList<>())).add(file);
			}
		}
	}

	/** {@link #scan} with the per-file index of {@link Held}. */
	static Held scanHeld(Path known) throws IOException {
		Held held = Held.empty();
		if (!Files.isDirectory(known)) {
			return held;
		}
		List<Path> files;
		try (Stream<Path> w = Files.walk(known)) {
			files = w.filter(f -> f.getFileName().toString().endsWith(".json")).toList();
		}
		files.parallelStream().forEach(f -> {
			try {
				addFile(held, f);
			} catch (Exception e) {
				log.debug("KnownSchemeKeys: skipping {}: {}", f.getFileName(), e.toString());
			}
		});
		return held;
	}

	/**
	 * The held file whose matrices are exactly {@code alg}'s (same content hash, same orientation), or
	 * null. A stub is compared through its stamped {@code hash}; an explicit file is read.
	 * {@code hashes} caches the hash of every file read (one catalog file is hashed once per run).
	 */
	static Path sameContent(Held held, eu.solven.matmul.NonCubicBilinearAlgorithm alg,
			java.util.Map<Path, String> hashes) {
		List<Path> at = held.files().get(orientedKey(alg.n, alg.m, alg.p, alg.r));
		if (at == null) return null;
		String want = SchemeIO.contentHash(alg);
		for (Path f : List.copyOf(at)) {
			String h = hashes.computeIfAbsent(f, KnownSchemeKeys::hashOf);
			if (want.equals(h)) return f;
		}
		return null;
	}

	private static String hashOf(Path f) {
		try {
			JsonNode root = SchemeIO.parseJson(f.toFile());
			String stamped = SchemeIO.readHash(root);
			if (stamped != null) return stamped;
			if (SchemeIO.isStub(root) || root.path("complex").asBoolean(false)) return "";
			return SchemeIO.contentHash(SchemeIO.readBilinear(f.toFile()));
		} catch (Exception e) {
			log.debug("KnownSchemeKeys.sameContent: cannot hash {}: {}", f.getFileName(), e.toString());
			return "";
		}
	}

	/** Normalise an upstream filename tag / directory segment to a class. */
	static String classOfTag(String tag) {
		String t = tag.toUpperCase(java.util.Locale.ROOT);
		if (t.equals(F2) || t.equals("GF(2)") || t.equals("Z2")) return F2;
		if (t.contains(ZT)) return ZT;
		if (t.contains(Q)) return Q;
		return Z;
	}

	/** Scan {@code known/} (parallel; every {@code *.json} is parsed once). */
	static Set<String> scan(Path known) throws IOException {
		Set<String> keys = ConcurrentHashMap.newKeySet();
		if (!Files.isDirectory(known)) {
			return keys;
		}
		List<Path> files;
		try (Stream<Path> w = Files.walk(known)) {
			files = w.filter(f -> f.getFileName().toString().endsWith(".json")).toList();
		}
		Held held = new Held(keys, new ConcurrentHashMap<>());
		files.parallelStream().forEach(f -> {
			try {
				addFile(held, f);
			} catch (Exception e) {
				log.debug("KnownSchemeKeys: skipping {}: {}", f.getFileName(), e.toString());
			}
		});
		return keys;
	}

	/**
	 * Which {@code (shape, rank, class)} keys already carry a straight-line program from a
	 * given source ({@code slp.source} of the scheme JSON): the idempotence index of the
	 * addition-reduced channel, which must pull a program even when the matrices are held.
	 */
	static java.util.Map<String, Set<String>> scanSlpSources(Path known) throws IOException {
		java.util.Map<String, Set<String>> out = new ConcurrentHashMap<>();
		if (!Files.isDirectory(known)) {
			return out;
		}
		List<Path> files;
		try (Stream<Path> w = Files.walk(known)) {
			files = w.filter(f -> f.getFileName().toString().endsWith(".json")).toList();
		}
		files.parallelStream().forEach(f -> {
			try {
				JsonNode root = SchemeIO.parseJson(f.toFile());
				JsonNode dims = root.get("n");
				JsonNode rank = root.get("m");
				JsonNode slp = root.get("slp");
				if (dims == null || !dims.isArray() || dims.size() != 3 || rank == null || !rank.isInt() || slp == null
						|| !slp.isObject() || !slp.has("source")) {
					return;
				}
				List<String> fields = SchemeIO.fieldTags(root);
				String cls = fields.contains(Z) ? (isTernary(root) ? ZT : Z) : Q;
				String key = key(dims.get(0).asInt(), dims.get(1).asInt(), dims.get(2).asInt(), rank.asInt(), cls);
				out.computeIfAbsent(key, k -> ConcurrentHashMap.newKeySet()).add(slp.get("source").asString());
			} catch (Exception e) {
				log.debug("KnownSchemeKeys.scanSlpSources: skipping {}: {}", f.getFileName(), e.toString());
			}
		});
		return out;
	}

	private static void addFile(Held held, Path f) throws IOException {
		JsonNode root = SchemeIO.parseJson(f.toFile());
		JsonNode dims = root.get("n");
		JsonNode rank = root.get("m");
		if (dims == null || !dims.isArray() || dims.size() != 3 || rank == null || !rank.isInt()) {
			return;
		}
		if (root.path("commutative").asBoolean(false)) {
			return;
		}
		List<String> fields = SchemeIO.fieldTags(root);
		JsonNode source = root.get("source");
		String src = source == null || source.isNull() ? null : source.asString();
		if (!fields.isEmpty() && !fields.contains(Q)) {
			// F₂-native: its own class (a GF(2) certificate is held); C-only: no claim at all.
			if (fields.contains(F2)) {
				held.add(f, dims.get(0).asInt(), dims.get(1).asInt(), dims.get(2).asInt(), rank.asInt(), F2, src);
			}
			return;
		}
		String cls = Q;
		if (fields.contains(Z)) {
			cls = isTernary(root) ? ZT : Z;
		}
		held.add(f, dims.get(0).asInt(), dims.get(1).asInt(), dims.get(2).asInt(), rank.asInt(), cls, src);
	}

	/** Stored {@code zt} flag when stamped, else the coefficients (explicit schemes only). */
	private static boolean isTernary(JsonNode root) throws IOException {
		return Boolean.TRUE.equals(SchemeIO.ternaryOf(root));
	}
}
