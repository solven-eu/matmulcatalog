package eu.solven.matmul.catalog;

import java.io.File;
import java.io.IOException;
import java.lang.ref.SoftReference;
import java.nio.file.Path;
import java.util.Map;
import java.util.concurrent.ConcurrentHashMap;

import eu.solven.matmul.NonCubicBilinearAlgorithm;

/**
 * A scheme file read once per <em>file version</em>, with its content hash.
 *
 * <p>Every recombination-pool build ({@code BlockSplitSearch.extendedPool} /
 * {@code buildPool} / {@code rootPool}) re-read and re-hashed every admitted leaf of the
 * catalog: 82% of a pool build was {@link SchemeIO#read} + {@link SchemeIO#contentHash} on
 * the same few hundred small files (JFR, 2026-12-12). Sweeps and the test suite build many
 * pools per JVM, with different caps and fields, so the same files were parsed again and
 * again (the default CI test job spent most of its 15 minutes there).</p>
 *
 * <p>The key is the file version: {@code (absolute path, last-modified, length)}. A file
 * rewritten during a long run (a materialiser writing stubs, a restamp) is read again, never
 * served stale. Values are held by {@link SoftReference}, so the JVM reclaims them under
 * memory pressure instead of failing. Sharing is safe because {@link NonCubicBilinearAlgorithm}
 * is immutable (private final factor matrices without mutators; the {@code dense*()} views
 * are copies).</p>
 */
public final class LeafReadCache {
	private LeafReadCache() {}

	/** A parsed scheme and its {@link SchemeIO#contentHash}. */
	public record Leaf(NonCubicBilinearAlgorithm alg, String contentHash) {
	}

	private record Entry(long lastModified, long length, Leaf leaf) {
	}

	private static final Map<Path, SoftReference<Entry>> CACHE = new ConcurrentHashMap<>();

	/** {@code f} parsed and hashed, from the cache when this version of the file was read before. */
	public static Leaf read(File f) throws IOException {
		Path key = f.toPath().toAbsolutePath().normalize();
		long lastModified = f.lastModified();
		long length = f.length();
		SoftReference<Entry> ref = CACHE.get(key);
		Entry e = ref == null ? null : ref.get();
		if (e != null && e.lastModified() == lastModified && e.length() == length) {
			return e.leaf();
		}
		// Stub-aware: a derived stub under the cache cap reads as its replayed matrices (the pool
		// walkers would otherwise drop it, as they dropped every stub before 2026-12-25).
		NonCubicBilinearAlgorithm alg = FieldAwareLookup.readSchemeFile(f)
				.orElseThrow(() -> new IOException("no matrices to read in " + f));
		Leaf leaf = new Leaf(alg, SchemeIO.contentHash(alg));
		CACHE.put(key, new SoftReference<>(new Entry(lastModified, length, leaf)));
		return leaf;
	}

	/** Drop every cached read (tests). */
	public static void clear() {
		CACHE.clear();
	}
}
