package eu.solven.matmul.catalog;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.AtomicMoveNotSupportedException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardCopyOption;
import java.util.Optional;
import java.util.concurrent.atomic.AtomicLong;
import java.util.regex.Pattern;

import eu.solven.matmul.NonCubicBilinearAlgorithm;

/**
 * On-disk cache of <em>replayed</em> schemes, keyed by {@link SchemeIO#contentHash}: the matrices a
 * derived stub's lineage replays to, so a later run (or another JVM) reads them back instead of
 * replaying the lineage again.
 *
 * <p>Why it exists (user decision, 2026-12-25): the catalog stores a scheme that has a lineage as a
 * lineage-only stub, whatever its size; explicit matrices are a cache any procedure may rebuild, up
 * to the size it needs ({@link CatalogPolicy#MATERIALISE_MAX_DIM} for the search lookup). The memory
 * layer is {@link FieldAwareLookup}'s parse cache; this class is the disk layer under it.</p>
 *
 * <ul>
 *   <li>Location: {@code -Dmatmul.replay.cache=<dir>}, default
 *       {@code ~/.cache/matmulcatalog/replayed}; an empty value disables the disk layer.</li>
 *   <li>Entry: {@code <contentHash>.json}, canonical sparse JSON ({@link SchemeIO#toJsonSparse} through
 *       {@link MatrixJsonFormatter}).</li>
 *   <li>Integrity: a read recomputes the content hash and drops a mismatching entry (a truncated or
 *       tampered file is never served); a write goes to a temp file in the same directory, then an
 *       atomic move, so concurrent writers and readers never see half a file.</li>
 *   <li>Only full 64-hex hashes are keys: a short prefix cannot be verified.</li>
 * </ul>
 */
public final class ReplayCache {
	private static final org.slf4j.Logger LOG = org.slf4j.LoggerFactory.getLogger(ReplayCache.class);

	private static final Pattern FULL_HASH = Pattern.compile("[0-9a-f]{64}");

	private ReplayCache() {}

	/** Disk hits (verified), misses, rejected (hash mismatch / unreadable, dropped), writes. */
	static final AtomicLong DISK_HITS = new AtomicLong();
	static final AtomicLong DISK_MISSES = new AtomicLong();
	static final AtomicLong DISK_REJECTED = new AtomicLong();
	static final AtomicLong DISK_WRITES = new AtomicLong();

	/** The cache directory, or empty when the disk layer is disabled ({@code -Dmatmul.replay.cache=}). */
	public static Optional<Path> dir() {
		String p = System.getProperty("matmul.replay.cache");
		if (p == null) {
			return Optional.of(Path.of(System.getProperty("user.home"), ".cache", "matmulcatalog", "replayed"));
		}
		if (p.isBlank()) return Optional.empty();
		return Optional.of(Path.of(p));
	}

	/** Whether {@code hash} can key the cache (a full, lower-case 64-hex content hash). */
	public static boolean isKey(String hash) {
		return hash != null && FULL_HASH.matcher(hash).matches();
	}

	/**
	 * The scheme cached under {@code hash}, verified: the matrices read back must hash to
	 * {@code hash}, else the entry is deleted and empty is returned.
	 */
	public static Optional<NonCubicBilinearAlgorithm> get(String hash) {
		Optional<Path> d = dir();
		if (d.isEmpty() || !isKey(hash)) return Optional.empty();
		Path f = d.get().resolve(hash + ".json");
		if (!Files.isRegularFile(f)) {
			DISK_MISSES.incrementAndGet();
			return Optional.empty();
		}
		try {
			NonCubicBilinearAlgorithm alg = SchemeIO.read(SchemeIO.parseJson(f.toFile()));
			if (hash.equals(SchemeIO.contentHash(alg))) {
				DISK_HITS.incrementAndGet();
				return Optional.of(alg);
			}
			LOG.warn("replay cache: {} does not hash to its name — dropped", f);
		} catch (IOException | RuntimeException e) {
			LOG.warn("replay cache: {} unreadable ({}) — dropped", f, e.toString());
		}
		DISK_REJECTED.incrementAndGet();
		try {
			Files.deleteIfExists(f);
		} catch (IOException e) {
			LOG.warn("replay cache: cannot delete rejected entry {}: {}", f, e.toString());
		}
		return Optional.empty();
	}

	/**
	 * Store {@code alg} under its content hash. Refuses (returns false) when {@code expectedHash} is
	 * not {@code alg}'s content hash, so an entry can never be filed under the wrong key. Failures to
	 * write are logged and swallowed: the cache is an optimisation, never a dependency.
	 */
	public static boolean put(String expectedHash, NonCubicBilinearAlgorithm alg) {
		Optional<Path> d = dir();
		if (d.isEmpty() || !isKey(expectedHash)) return false;
		if (!expectedHash.equals(SchemeIO.contentHash(alg))) return false;
		Path f = d.get().resolve(expectedHash + ".json");
		if (Files.isRegularFile(f)) return true;
		Path tmp = null;
		try {
			Files.createDirectories(d.get());
			tmp = Files.createTempFile(d.get(), expectedHash + ".", ".tmp");
			Files.writeString(tmp, MatrixJsonFormatter.format(SchemeIO.toJsonSparse(alg)), StandardCharsets.UTF_8);
			try {
				Files.move(tmp, f, StandardCopyOption.ATOMIC_MOVE, StandardCopyOption.REPLACE_EXISTING);
			} catch (AtomicMoveNotSupportedException e) {
				Files.move(tmp, f, StandardCopyOption.REPLACE_EXISTING);
			}
			DISK_WRITES.incrementAndGet();
			return true;
		} catch (IOException | RuntimeException e) {
			LOG.warn("replay cache: cannot write {}: {}", f, e.toString());
			if (tmp != null) {
				try {
					Files.deleteIfExists(tmp);
				} catch (IOException ignored) {
					// best effort
				}
			}
			return false;
		}
	}
}
