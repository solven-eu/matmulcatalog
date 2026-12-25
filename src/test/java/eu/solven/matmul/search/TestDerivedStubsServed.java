package eu.solven.matmul.search;

import static org.assertj.core.api.Assertions.assertThat;

import java.io.File;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import java.util.Optional;
import java.util.Set;
import java.util.stream.Stream;

import org.junit.jupiter.api.AfterEach;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.algebra.Field;
import eu.solven.matmul.catalog.Compose;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.LeafReadCache;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.MatrixJsonFormatter;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.catalog.SchemeResolver;
import eu.solven.matmul.recombination.BlockSplitSearch;
import tools.jackson.databind.JsonNode;

/**
 * User decision 2026-12-25: a scheme with a lineage is stored as a lineage-only stub WHATEVER its
 * size; explicit matrices are a cache any procedure rebuilds up to the size it needs. Until then the
 * search lookup ({@code FieldAwareLookup.find / findWithSource}) skipped every derived stub and relied
 * on the explicit ≤16 files, so turning those files into stubs would have silently removed ~1.3k
 * schemes from every search's view. These guards pin the new contract on a temp catalog:
 * <ul>
 *   <li>a small shape that exists ONLY as a derived stub is found, with the exact stamped content;</li>
 *   <li>a sweep entry gets the same result whether the shape is a stub or explicit;</li>
 *   <li>a stub whose lineage crosses itself is a skipped candidate (logged), never a crash and never
 *       a silent worse pick under the stub's claimed rank;</li>
 *   <li>the materialiser writes a stub below the cap, and that stub is served back.</li>
 * </ul>
 */
class TestDerivedStubsServed {
	private static final List<String> ALL_FIELDS = List.of("F2", "F3", "Z", "Q", "R", "C");

	@TempDir
	Path cache;
	@TempDir
	Path work;

	private String previousCache;

	@BeforeEach
	void useTempCache() {
		previousCache = System.getProperty("matmul.replay.cache");
		System.setProperty("matmul.replay.cache", cache.toString());
	}

	@AfterEach
	void restore() {
		if (previousCache == null) System.clearProperty("matmul.replay.cache");
		else System.setProperty("matmul.replay.cache", previousCache);
		System.clearProperty("matmul.lookup.stubReplayCap");
	}

	private static NonCubicBilinearAlgorithm strassen() throws Exception {
		return SchemeIO.read(SchemeResolver
				.byHint("src/main/resources/catalog/schemes/known/section2/strassen-2x2x2_m7_a18.json"));
	}

	/** A catalog root holding Strassen ⟨2,2,2⟩=7 (explicit, the only atom). */
	private static Path rootWithStrassen(Path root) throws Exception {
		NonCubicBilinearAlgorithm s = strassen();
		Path dir = Files.createDirectories(root.resolve("schemes/known/section2"));
		File f = dir.resolve(SchemeIO.canonicalName(s, "strassen_1969")).toFile();
		SchemeIO.write(s, f);
		SchemeIO.updateFields(f, Map.of("fields", ALL_FIELDS), List.of(), true);
		return root.resolve("schemes");
	}

	private static Lineage.Node strassenSquared(NonCubicBilinearAlgorithm s) {
		Lineage.Node leaf = new Lineage.Atom("2x2x2@" + SchemeIO.contentHash(s).substring(0, 7));
		return new Lineage.KronProduct(leaf, leaf);
	}

	/** ⟨4,4,4⟩=49 = Strassen ⊗ Strassen, written as a stub (or explicit + lineage). */
	private static File write444(Path schemes, boolean stub) throws Exception {
		NonCubicBilinearAlgorithm s = strassen();
		NonCubicBilinearAlgorithm k = Compose.kroneckerGeneral(s, s);
		Path dir = Files.createDirectories(schemes.resolve("derived/section4"));
		File f = dir.resolve(SchemeIO.canonicalName(k, "derived")).toFile();
		if (stub) {
			SchemeIO.writeStub(k, f, strassenSquared(s), ALL_FIELDS);
		} else {
			SchemeIO.write(k, f, strassenSquared(s));
			SchemeIO.updateFields(f, Map.of("fields", ALL_FIELDS), List.of(), true);
		}
		return f;
	}

	private static RecursiveMaterialiser kronOnly(FieldAwareLookup lookup, Path writeRoot, boolean write) {
		List<BlockSplitSearch.NamedBase> pool = List.of();
		// Priced by the catalog itself (findRank): a recursive-closure SOTA would price shapes this
		// tiny catalog holds no file for, which LOAD mode then cannot fetch.
		RecursiveMaterialiser m = new RecursiveMaterialiser(lookup, pool, lookup::findRank, writeRoot, write, false);
		m.setStrategies(Set.of(RecursiveMaterialiser.STRAT_KRONECKER));
		return m;
	}

	@Test
	void lookup_serves_a_small_derived_stub() throws Exception {
		Path schemes = rootWithStrassen(work);
		File stub = write444(schemes, true);
		// Drop the in-memory copy the writer may have left: the lookup must REPLAY it.
		FieldAwareLookup.onSchemeWritten(stub);
		String stamped = SchemeIO.readHash(SchemeIO.parseJson(stub));

		FieldAwareLookup lookup = new FieldAwareLookup(Field.Q, schemes);
		Optional<FieldAwareLookup.WithSource> hit = lookup.findWithSource(4, 4, 4);
		assertThat(hit).as("the stub is the only ⟨4,4,4⟩ in this catalog").isPresent();
		assertThat(hit.get().path().toFile()).isEqualTo(stub);
		assertThat(hit.get().alg().r).isEqualTo(49);
		assertThat(SchemeIO.contentHash(hit.get().alg())).as("exactly the stamped content").isEqualTo(stamped);
		assertThat(lookup.findExplicitWithSource(4, 4, 4)).as("the matrices-on-disk view is unchanged").isEmpty();
		assertThat(cache.resolve(stamped + ".json")).as("the replay landed in the disk cache").isRegularFile();

		// The pool walkers (extendedPool → LeafReadCache) read it too.
		assertThat(SchemeIO.contentHash(LeafReadCache.read(stub).alg())).isEqualTo(stamped);

		// Cap 0 = the pre-2026-12-25 behaviour: derived stubs are not served (what made this guard).
		System.setProperty("matmul.lookup.stubReplayCap", "0");
		FieldAwareLookup.onSchemeWritten(stub);
		assertThat(new FieldAwareLookup(Field.Q, schemes).find(4, 4, 4)).isEmpty();
	}

	@Test
	void a_sweep_entry_gets_the_same_result_from_a_stub_as_from_the_explicit_file() throws Exception {
		Path explicitSchemes = rootWithStrassen(work.resolve("explicit"));
		write444(explicitSchemes, false);
		Path stubSchemes = rootWithStrassen(work.resolve("stub"));
		FieldAwareLookup.onSchemeWritten(write444(stubSchemes, true));

		RecursiveMaterialiser.Result[] direct = new RecursiveMaterialiser.Result[2];
		RecursiveMaterialiser.Result[] kron = new RecursiveMaterialiser.Result[2];
		int i = 0;
		for (Path schemes : List.of(explicitSchemes, stubSchemes)) {
			FieldAwareLookup lookup = new FieldAwareLookup(Field.Q, schemes);
			RecursiveMaterialiser mat = kronOnly(lookup, null, false);
			direct[i] = mat.materialise(4, 4, 4).orElseThrow();
			kron[i] = mat.tryKronecker(8, 8, 4, Long.MAX_VALUE);
			i++;
		}
		assertThat(direct[1].fromDisk()).as("the stub is a direct catalog hit, as the explicit file is").isTrue();
		assertThat(direct[1].alg().r).isEqualTo(direct[0].alg().r).isEqualTo(49);
		assertThat(SchemeIO.contentHash(direct[1].alg())).isEqualTo(SchemeIO.contentHash(direct[0].alg()));
		assertThat(Lineage.prettyCompact(direct[1].lineage())).isEqualTo(Lineage.prettyCompact(direct[0].lineage()));

		assertThat(kron[0]).isNotNull();
		assertThat(kron[1]).isNotNull();
		assertThat(kron[1].alg().r).isEqualTo(kron[0].alg().r).isLessThanOrEqualTo(343);
		assertThat(SchemeIO.contentHash(kron[1].alg())).isEqualTo(SchemeIO.contentHash(kron[0].alg()));
	}

	@Test
	void a_stub_crossing_itself_is_a_skipped_candidate() throws Exception {
		Path schemes = rootWithStrassen(work);
		// The honest ⟨2,2,4⟩=14: two Strassens side by side, explicit.
		NonCubicBilinearAlgorithm s = strassen();
		NonCubicBilinearAlgorithm concat = Compose.concatRight(s, s);
		Path dir = Files.createDirectories(schemes.resolve("derived/section4"));
		File honest = dir.resolve(SchemeIO.canonicalName(concat, "derived")).toFile();
		SchemeIO.write(concat, honest);
		SchemeIO.updateFields(honest, Map.of("fields", ALL_FIELDS), List.of(), true);
		// A stub claiming 13 whose lineage is its own shape: replaying it re-enters itself.
		File cyclic = dir.resolve("2x2x4-r13-derived-cycle00.json").toFile();
		String json = "{\"n\": [2, 2, 4], \"m\": 13, \"hash\": \"" + "ab".repeat(32) + "\", \"fields\": [\"Q\", \"R\", \"C\"],"
				+ " \"scheme_type\": \"stub\", \"lineage\": " + Lineage.toJson(new Lineage.Atom("2x2x4")) + "}";
		Files.writeString(cyclic.toPath(), MatrixJsonFormatter.format(json));

		FieldAwareLookup lookup = new FieldAwareLookup(Field.Q, schemes);
		assertThat(lookup.findRank(2, 2, 4)).as("precondition: the cyclic stub ranks first").isEqualTo(13);
		Optional<FieldAwareLookup.WithSource> hit = lookup.findWithSource(2, 2, 4);
		assertThat(hit).isPresent();
		assertThat(hit.get().path().toFile()).as("the cyclic stub is skipped, the honest file served").isEqualTo(honest);
		assertThat(hit.get().alg().r).isEqualTo(14);
		assertThat(cache.resolve("ab".repeat(32) + ".json")).as("nothing filed under the stub's hash").doesNotExist();
	}

	@Test
	void a_pin_on_the_oriented_form_still_resolves_once_the_file_is_a_stub() throws Exception {
		// SerendipitousProduct bases are pinned by the hash of the base ORIENTED to the product frame,
		// which findByHash matched on explicit files only; a stub's stamped hash is the stored form.
		Path schemes = rootWithStrassen(work);
		NonCubicBilinearAlgorithm s = strassen();
		NonCubicBilinearAlgorithm concat = Compose.concatRight(s, s);
		Lineage.Node leaf = new Lineage.Atom("2x2x2@" + SchemeIO.contentHash(s).substring(0, 7));
		Path dir = Files.createDirectories(schemes.resolve("derived/section4"));
		File stub = dir.resolve(SchemeIO.canonicalName(concat, "derived")).toFile();
		SchemeIO.writeStub(concat, stub, new Lineage.ConcatCols(leaf, leaf), ALL_FIELDS);
		FieldAwareLookup.onSchemeWritten(stub);

		NonCubicBilinearAlgorithm oriented = concat.orientAs(4, 2, 2).orElseThrow();
		String orientedHash = SchemeIO.contentHash(oriented);
		FieldAwareLookup lookup = new FieldAwareLookup(Field.Q, schemes);
		Optional<FieldAwareLookup.WithSource> hit = lookup.findByHash(4, 2, 2, orientedHash.substring(0, 7));
		assertThat(hit).isPresent();
		assertThat(SchemeIO.contentHash(hit.get().alg())).isEqualTo(orientedHash);
		// A pin on the STAMPED hash is left to the replayer's PINNED_STUB branch (a lineage-DAG edge).
		assertThat(lookup.findByHash(2, 2, 4, SchemeIO.contentHash(concat).substring(0, 7))).isEmpty();
		assertThat(LineageReplayer.withDefaultPool(lookup)
				.classifyLeaf("2x2x4@" + SchemeIO.contentHash(concat).substring(0, 7)).cls())
				.isEqualTo(LineageReplayer.LeafClass.PINNED_STUB);
	}

	/** A hand-written stub: only what the index and the lineage graph read. */
	private static File rawStub(Path dir, String name, int[] n, int m, Lineage.Node lineage) throws Exception {
		File f = dir.resolve(name).toFile();
		String json = "{\"n\": [" + n[0] + ", " + n[1] + ", " + n[2] + "], \"m\": " + m + ", \"hash\": \""
				+ String.valueOf(name.charAt(name.length() - 6)).repeat(64) + "\", \"fields\": [\"Q\", \"R\", \"C\"],"
				+ " \"scheme_type\": \"stub\", \"lineage\": " + Lineage.toJson(lineage) + "}";
		Files.writeString(f.toPath(), MatrixJsonFormatter.format(json));
		FieldAwareLookup.onSchemeWritten(f);
		return f;
	}

	@Test
	void the_producer_sees_a_cycle_closed_through_other_stubs() throws Exception {
		// A = …⟨2,2,5⟩… and B = …⟨2,2,4⟩…, both stubs and both their shape's best: harmless while
		// either held matrices, a replay cycle once both are stubs. The materialiser checks this after
		// writing a stub below the cap and keeps the matrices instead.
		Path schemes = rootWithStrassen(work);
		Path dir = Files.createDirectories(schemes.resolve("derived/section5"));
		File a = rawStub(dir, "2x2x4-r13-derived-aaaaaaa.json", new int[] { 2, 2, 4 }, 13, new Lineage.Atom("2x2x5"));
		File b = rawStub(dir, "2x2x5-r17-derived-bbbbbbb.json", new int[] { 2, 2, 5 }, 17, new Lineage.Atom("2x2x4"));
		FieldAwareLookup lookup = new FieldAwareLookup(Field.Q, schemes);
		RecursiveMaterialiser mat = kronOnly(lookup, schemes, false);
		assertThat(mat.stubReachesItself(a)).isTrue();
		assertThat(mat.stubReachesItself(b)).isTrue();

		// An explicit ⟨2,2,5⟩ better than B is where A's leaf stops: no cycle any more.
		NonCubicBilinearAlgorithm s = strassen();
		NonCubicBilinearAlgorithm c225 = Compose.concatRight(Compose.concatRight(s, s),
				NonCubicBilinearAlgorithm.naive(2, 2, 1));
		File explicit = dir.resolve(SchemeIO.canonicalName(c225, "derived")).toFile();
		SchemeIO.write(c225, explicit);
		SchemeIO.updateFields(explicit, Map.of("fields", ALL_FIELDS), List.of(), true);
		Files.delete(b.toPath());
		FieldAwareLookup.invalidateCache();
		RecursiveMaterialiser fresh = kronOnly(new FieldAwareLookup(Field.Q, schemes), schemes, false);
		assertThat(fresh.stubReachesItself(a)).isFalse();
	}

	@Test
	void the_materialiser_writes_a_stub_below_the_cap_and_it_is_served_back() throws Exception {
		Path schemes = rootWithStrassen(work);
		FieldAwareLookup lookup = new FieldAwareLookup(Field.Q, schemes);
		RecursiveMaterialiser.Result built = kronOnly(lookup, schemes, true).materialise(4, 4, 4).orElseThrow();
		assertThat(built.alg().r).isEqualTo(49);

		List<Path> written;
		try (Stream<Path> w = Files.walk(schemes.resolve("derived"))) {
			written = w.filter(p -> p.toString().endsWith(".json")).toList();
		}
		assertThat(written).hasSize(1);
		JsonNode root = SchemeIO.parseJson(written.get(0).toFile());
		assertThat(SchemeIO.isStub(root)).as("⟨4,4,4⟩ ≤ 16 but has a lineage → stub").isTrue();
		assertThat(root.has("u") || root.has("u_sparse")).isFalse();
		assertThat(SchemeIO.readHash(root)).isEqualTo(SchemeIO.contentHash(built.alg()));

		// Cold: no in-memory copy, empty disk cache → the lookup replays it to the same content.
		FieldAwareLookup.onSchemeWritten(written.get(0).toFile());
		try (Stream<Path> c = Files.list(cache)) {
			for (Path p : c.toList()) Files.delete(p);
		}
		NonCubicBilinearAlgorithm back = new FieldAwareLookup(Field.Q, schemes).find(4, 4, 4).orElseThrow();
		assertThat(SchemeIO.contentHash(back)).isEqualTo(SchemeIO.contentHash(built.alg()));
	}
}
