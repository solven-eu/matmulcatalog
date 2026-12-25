package eu.solven.matmul.catalog;

import static org.assertj.core.api.Assertions.assertThat;

import java.io.ByteArrayOutputStream;
import java.io.File;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import java.util.Optional;
import java.util.zip.GZIPOutputStream;

import org.junit.jupiter.api.AfterEach;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.algebra.Field;
import eu.solven.matmul.io.UpstreamPin;
import eu.solven.matmul.recombination.BlockSplitSearch;

/**
 * The default pool must never re-enter its own build through a stub read (2026-12-25, after PR #99
 * "stubs everywhere"). Building it reads every root base ({@code BlockSplitSearch.rootPool}); a root
 * base that is a stub was handed to the lookup's derived-stub replay, whose replayer is built on the
 * default pool, which read the same root base again, until a {@link StackOverflowError} (or a
 * {@code BootstrapMethodError} when the overflow hit a lambda bootstrap). Two root bases are Perminov
 * pin stubs (⟨2,4,4⟩=26, ⟨7,7,7⟩=250): with {@code -Dmatmul.lookup.pins=off} they did not decode and
 * were replayed as derived stubs. {@code TestLineageDagAcyclic} failed alone and passed in CI only when
 * an earlier test had warmed the leaf cache: order-dependent.
 */
class TestPoolBuildDoesNotReenter {
	private static final List<String> ALL_FIELDS = List.of("F2", "F3", "Z", "Q", "R", "C");

	@TempDir
	Path work;
	@TempDir
	Path upstreamCache;

	private String previousPins;
	private String previousReplayCache;
	private String previousUpstreamCache;

	@BeforeEach
	void saveProperties() {
		previousPins = System.getProperty("matmul.lookup.pins");
		previousReplayCache = System.getProperty("matmul.replay.cache");
		previousUpstreamCache = System.getProperty("matmul.upstream.cache");
		// No disk replay cache: a stub must really be replayed (that is the path that recursed).
		System.setProperty("matmul.replay.cache", "");
		System.setProperty("matmul.upstream.cache", upstreamCache.toString());
	}

	@AfterEach
	void restoreProperties() {
		restore("matmul.lookup.pins", previousPins);
		restore("matmul.replay.cache", previousReplayCache);
		restore("matmul.upstream.cache", previousUpstreamCache);
		LeafReadCache.clear();
		FieldAwareLookup.invalidateCache();
	}

	private static void restore(String key, String value) {
		if (value == null) System.clearProperty(key);
		else System.setProperty(key, value);
	}

	private static NonCubicBilinearAlgorithm strassen() throws Exception {
		return SchemeIO.read(SchemeResolver
				.byHint("src/main/resources/catalog/schemes/known/section2/strassen-2x2x2_m7_a18.json"));
	}

	/** A temp catalog: Strassen explicit + ⟨4,4,4⟩=49 = Strassen⊗Strassen as a derived stub. */
	private File writeKronStub(Path schemes) throws Exception {
		NonCubicBilinearAlgorithm s = strassen();
		Path s2 = Files.createDirectories(schemes.resolve("known/section2"));
		File sf = s2.resolve(SchemeIO.canonicalName(s, "strassen_1969")).toFile();
		SchemeIO.write(s, sf);
		SchemeIO.updateFields(sf, Map.of("fields", ALL_FIELDS), List.of(), true);
		NonCubicBilinearAlgorithm k = Compose.kroneckerGeneral(s, s);
		Lineage.Node leaf = new Lineage.Atom("2x2x2@" + SchemeIO.contentHash(s).substring(0, 7));
		File stub = Files.createDirectories(schemes.resolve("derived/section4"))
				.resolve(SchemeIO.canonicalName(k, "derived"))
				.toFile();
		SchemeIO.writeStub(k, stub, new Lineage.KronProduct(leaf, leaf), ALL_FIELDS);
		FieldAwareLookup.onSchemeWritten(stub); // drop the writer's in-memory copy: force a replay
		return stub;
	}

	/** A temp catalog holding only a pin stub of Strassen, its bytes seeded in the upstream cache. */
	private File writePinStub(Path schemes) throws Exception {
		NonCubicBilinearAlgorithm s = strassen();
		Path plain = work.resolve("plain.json");
		SchemeIO.write(s, plain.toFile());
		ByteArrayOutputStream bos = new ByteArrayOutputStream();
		try (GZIPOutputStream gz = new GZIPOutputStream(bos)) {
			gz.write(Files.readAllBytes(plain));
		}
		Files.delete(plain);
		byte[] raw = bos.toByteArray();
		String sha = UpstreamPin.sha256(raw);
		Files.write(upstreamCache.resolve(sha), raw);
		UpstreamPin pin = new UpstreamPin("someone/some_repo", "Z", "0123456789abcdef0123456789abcdef01234567",
				"large/2x2x2_m7_Z.json.gz", sha);
		File stub = Files.createDirectories(schemes.resolve("known/section2"))
				.resolve("2x2x2-r7-pinned-0000000.json")
				.toFile();
		SchemeIO.writeStub(s, stub, new Lineage.Atom(pin.ref()), ALL_FIELDS);
		FieldAwareLookup.onSchemeWritten(stub);
		return stub;
	}

	@Test
	void a_derived_stub_read_during_the_root_pool_build_does_not_rebuild_the_pool() throws Exception {
		Path schemes = work.resolve("schemes");
		File stub = writeKronStub(schemes);
		String stamped = SchemeIO.readHash(SchemeIO.parseJson(stub));
		FieldAwareLookup lookup = new FieldAwareLookup(Field.Q, schemes);

		long nestedBefore = BlockSplitSearch.nestedRootPoolBuilds();
		Optional<NonCubicBilinearAlgorithm> read =
				BlockSplitSearch.asRootPoolBuild(() -> lookup.readScheme(stub.toPath()));
		assertThat(BlockSplitSearch.nestedRootPoolBuilds())
				.as("the stub read inside a root-pool build must not start another root-pool build")
				.isEqualTo(nestedBefore);
		assertThat(read).as("replayed without the pool, still served").isPresent();
		assertThat(SchemeIO.contentHash(read.get())).as("exactly the stamped content").isEqualTo(stamped);
	}

	@Test
	void an_undecoded_pin_stub_is_not_replayed_as_a_derived_stub() throws Exception {
		Path schemes = work.resolve("schemes");
		File stub = writePinStub(schemes);
		long replaysBefore = FieldAwareLookup.STATS.replayed.get();

		// Pins off: pins are invisible - no matrices, and no replay of the Upstream atom (a download).
		System.setProperty("matmul.lookup.pins", "off");
		FieldAwareLookup off = new FieldAwareLookup(Field.Q, schemes);
		assertThat(off.find(2, 2, 2)).as("pins off: the pin stub has no matrices").isEmpty();
		assertThat(off.readScheme(stub.toPath())).isEmpty();
		assertThat(FieldAwareLookup.readSchemeFile(stub)).isEmpty();

		// Cached mode with the bytes absent from the cache: same - not a derived stub either.
		System.setProperty("matmul.lookup.pins", "cached");
		System.setProperty("matmul.upstream.cache", work.resolve("empty-cache").toString());
		FieldAwareLookup.invalidateCache();
		assertThat(new FieldAwareLookup(Field.Q, schemes).readScheme(stub.toPath())).isEmpty();

		assertThat(FieldAwareLookup.STATS.replayed.get()).as("no lineage replay was attempted for the pin stub")
				.isEqualTo(replaysBefore);

		// Control: with its bytes in the cache, the same stub decodes.
		System.setProperty("matmul.upstream.cache", upstreamCache.toString());
		FieldAwareLookup.invalidateCache();
		assertThat(new FieldAwareLookup(Field.Q, schemes).readScheme(stub.toPath())).isPresent();
	}

	/** The real root pool, pins off, cold caches: the exact configuration that overflowed. */
	@Test
	void the_default_pool_builds_with_pins_off_and_cold_caches() {
		System.setProperty("matmul.lookup.pins", "off");
		LeafReadCache.clear();
		FieldAwareLookup.invalidateCache();
		long nestedBefore = BlockSplitSearch.nestedRootPoolBuilds();

		List<BlockSplitSearch.NamedBase> pool = BlockSplitSearch.defaultPool();

		assertThat(BlockSplitSearch.nestedRootPoolBuilds()).isEqualTo(nestedBefore);
		assertThat(pool).extracting(BlockSplitSearch.NamedBase::label)
				.as("explicit root bases are in")
				.anyMatch(l -> l.startsWith("Strassen<2,2,2>=7"))
				.anyMatch(l -> l.startsWith("Laderman<3,3,3>=23"))
				.as("pins off: the Perminov pin bases are invisible, not replayed")
				.noneMatch(l -> l.startsWith("HK<2,4,4>=26 (Perminov-ZT rep)"));
	}
}
