package eu.solven.matmul.docs.migrate;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Optional;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.recombination.Recombination;
import eu.solven.matmul.search.ExactLeafRef;
import eu.solven.matmul.search.LineageReplayer;
import eu.solven.matmul.verifiers.Verifier;
import lombok.extern.slf4j.Slf4j;
import tools.jackson.databind.JsonNode;

/**
 * Register, as a derived stub, what the lineage of an explicit file replays to TODAY when that is better
 * than the file's own matrices — written with its moving part frozen.
 *
 * <p>An explicit file's lineage is provenance: its {@code Recombination} resolves every sub-block to the
 * catalog-best of the day ({@code LineageReplayer.applyRecomb}), so after the sub-block shapes improved the
 * same lineage replays to a lower rank than the stored matrices (found by
 * {@code docs.verify.ReplayExplicitLineages}). This driver handles a lineage whose root is a
 * {@link Lineage.RecombinationN} over a pinned base: it rebuilds it with a recording sub-block lookup and
 * rewrites the node's {@code leaves} to one exact pin ({@link ExactLeafRef}) per oriented sub-block shape
 * (first-use order; a shape an earlier pin of the same sorted shape reproduces through {@code orientAs} is
 * skipped), i.e. the leaves that make the replay a function of the lineage once leaves are honoured
 * (branch freeze-recombination-leaves). Guards, all before writing: the base has no moving leaf; the new
 * lineage replays (today's replayer) to the same content hash; a build from the pinned leaves alone also
 * gives that hash; the scheme passes {@link Verifier#isExactNonCubic}; its {@code fields[]} are the fields
 * it is exactly valid over ({@link NarrowFields#verifyFields}).</p>
 *
 * <pre>mvn -q -ntp exec:java -Dexec.mainClass=eu.solven.matmul.docs.migrate.MaterialiseExplicitLineageRecords \
 *     -Dexec.args="[--execute] path/to/explicit.json ..."</pre>
 */
@Slf4j
public final class MaterialiseExplicitLineageRecords {
	private MaterialiseExplicitLineageRecords() {}

	public static void main(String[] args) throws Exception {
		boolean execute = List.of(args).contains("--execute");
		FieldAwareLookup lookup = new FieldAwareLookup("Q");
		LineageReplayer replayer = LineageReplayer.withDefaultPool(lookup);
		for (String a : args) {
			if (a.startsWith("--")) continue;
			Path f = Path.of(a);
			Optional<Path> out = materialise(f, replayer, execute);
			log.info("{} → {}", f.getFileName(), out.map(Path::toString).orElse("(dry run)"));
		}
	}

	/** Build, check and (when {@code execute}) write the frozen stub; returns its path when written. */
	public static Optional<Path> materialise(Path explicitFile, LineageReplayer replayer, boolean execute)
			throws Exception {
		JsonNode json = SchemeIO.parseJson(explicitFile.toFile());
		if (SchemeIO.isStub(json)) throw new IllegalArgumentException(explicitFile + " is a stub, not an explicit file");
		NonCubicBilinearAlgorithm own = SchemeIO.read(json);
		Lineage.Node lin = SchemeIO.readLineage(json).orElseThrow();
		if (!(lin instanceof Lineage.RecombinationN r)) {
			throw new IllegalArgumentException(explicitFile + ": lineage root is " + lin.getClass().getSimpleName()
					+ ", only a Recombination root is handled");
		}
		List<String> baseRefs = new ArrayList<>();
		collectAtoms(r.base(), baseRefs);
		for (String ref : baseRefs) {
			if (!replayer.classifyLeaf(ref).cls().precise()) {
				throw new IllegalStateException(explicitFile + ": base leaf " + ref + " is not pinned");
			}
		}

		NonCubicBilinearAlgorithm base = replayer.replay(r.base());
		int la = r.allocA().length, lb = r.allocB().length, lc = r.allocC().length;
		if (base.n != la || base.m != lb || base.p != lc) base = base.orientAs(la, lb, lc).orElse(base);
		Map<String, LineageReplayer.ShapeResolution> used = new LinkedHashMap<>();
		Recombination.AlgorithmLookup recording = (n, mm, p) -> {
			try {
				LineageReplayer.ShapeResolution s = replayer.resolveShapeWithSource(n, mm, p);
				used.putIfAbsent(n + "x" + mm + "x" + p, s);
				return Optional.of(s.alg());
			} catch (Exception e) {
				return Optional.empty();
			}
		};
		NonCubicBilinearAlgorithm built = Recombination.constructWithAllocation(base, recording, r.allocA(), r.allocB(),
				r.allocC());
		if (built.n != own.n || built.m != own.m || built.p != own.p) {
			built = built.orientAs(own.n, own.m, own.p).orElseThrow();
		}
		String hash = SchemeIO.contentHash(built);
		log.info("{}: stored r={}, today's replay r={} ({})", explicitFile.getFileName(), own.r, built.r, hash.substring(0, 7));
		if (built.r >= own.r) throw new IllegalStateException("not better than the stored matrices");

		List<Lineage.Node> leaves = leavesOf(used, replayer);
		Lineage.RecombinationN frozen = new Lineage.RecombinationN(r.base(), r.allocA().clone(), r.allocB().clone(),
				r.allocC().clone(), leaves);

		// Guard 1: today's replayer (sub-blocks = catalog-best) gives the same content.
		NonCubicBilinearAlgorithm today = orient(replayer.replay(frozen), own);
		if (!SchemeIO.contentHash(today).equals(hash)) {
			throw new IllegalStateException("frozen lineage replays " + SchemeIO.contentHash(today).substring(0, 7)
					+ " today, not " + hash.substring(0, 7));
		}
		// Guard 2: a build from the pinned leaves alone (what a leaf-honouring replay does) gives it too.
		NonCubicBilinearAlgorithm fromLeaves = orient(buildFromLeaves(base, frozen, replayer), own);
		if (!SchemeIO.contentHash(fromLeaves).equals(hash)) {
			throw new IllegalStateException("pinned leaves build " + SchemeIO.contentHash(fromLeaves).substring(0, 7)
					+ ", not " + hash.substring(0, 7));
		}
		// Guard 3: exact verification; fields = what the scheme is exactly valid over.
		if (!Verifier.isExactNonCubic(built)) throw new IllegalStateException("fails exact verification over Q");
		List<String> fields = NarrowFields.verifyFields(built);
		log.info("  exact over Q; valid over {}; {} pinned leaves", fields, leaves.size());

		if (!execute) {
			log.info("  lineage: {}", Lineage.toJson(frozen));
			return Optional.empty();
		}
		Path dir = explicitFile.getParent().getParent().getParent().resolve("derived")
				.resolve("section" + Math.max(own.n, Math.max(own.m, own.p)));
		Files.createDirectories(dir);
		Path out = dir.resolve(SchemeIO.canonicalName(built, "derived"));
		if (Files.exists(out)) throw new IllegalStateException(out + " already exists");
		SchemeIO.writeStub(built, out.toFile(), frozen, fields);
		Map<String, Object> prov = new LinkedHashMap<>();
		prov.put("notes", "Today's replay of the lineage of the explicit file " + explicitFile.getFileName()
				+ " (stored r=" + own.r + "): its Recombination sub-blocks resolve to better schemes than when its"
				+ " matrices were written. Leaves pinned to the sub-blocks used (ReplayExplicitLineages, "
				+ "MaterialiseExplicitLineageRecords).");
		SchemeIO.addFields(out.toFile(), prov, true);
		// Re-read: the written stub must replay to the same content.
		NonCubicBilinearAlgorithm back = replayer.replayFromFile(out.toFile());
		if (!SchemeIO.contentHash(back).equals(hash)) {
			Files.delete(out);
			throw new IllegalStateException("written stub replays " + SchemeIO.contentHash(back).substring(0, 7));
		}
		return Optional.of(out);
	}

	private static NonCubicBilinearAlgorithm orient(NonCubicBilinearAlgorithm a, NonCubicBilinearAlgorithm like) {
		if (a.n == like.n && a.m == like.m && a.p == like.p) return a;
		return a.orientAs(like.n, like.m, like.p).orElse(a);
	}

	/** Same rule as the leaf-honouring replay: a sub-block takes the leaf of its exact shape, else of its sorted shape re-oriented. */
	static NonCubicBilinearAlgorithm buildFromLeaves(NonCubicBilinearAlgorithm base, Lineage.RecombinationN r,
			LineageReplayer replayer) {
		Map<String, NonCubicBilinearAlgorithm> exact = new HashMap<>();
		Map<String, NonCubicBilinearAlgorithm> sorted = new HashMap<>();
		for (Lineage.Node lf : r.leaves()) {
			NonCubicBilinearAlgorithm a = replayer.replay(lf);
			exact.putIfAbsent(a.n + "x" + a.m + "x" + a.p, a);
			sorted.putIfAbsent(sortedKey(a.n, a.m, a.p), a);
		}
		Recombination.AlgorithmLookup fromLeaves = (n, mm, p) -> {
			NonCubicBilinearAlgorithm a = exact.get(n + "x" + mm + "x" + p);
			if (a == null) {
				NonCubicBilinearAlgorithm s = sorted.get(sortedKey(n, mm, p));
				a = s == null ? null : s.orientAs(n, mm, p).orElse(null);
			}
			return Optional.ofNullable(a);
		};
		return Recombination.constructWithAllocation(base, fromLeaves, r.allocA(), r.allocB(), r.allocC());
	}

	/** One exact pin per oriented sub-block shape, first-use order, skipping orientAs-reproducible repeats. */
	static List<Lineage.Node> leavesOf(Map<String, LineageReplayer.ShapeResolution> used, LineageReplayer replayer) {
		List<Lineage.Node> out = new ArrayList<>();
		Map<String, NonCubicBilinearAlgorithm> firstBySorted = new HashMap<>();
		for (Map.Entry<String, LineageReplayer.ShapeResolution> e : used.entrySet()) {
			NonCubicBilinearAlgorithm a = e.getValue().alg();
			String sk = sortedKey(a.n, a.m, a.p);
			NonCubicBilinearAlgorithm first = firstBySorted.get(sk);
			if (first != null) {
				Optional<NonCubicBilinearAlgorithm> o = first.orientAs(a.n, a.m, a.p);
				if (o.isPresent() && SchemeIO.contentHash(o.get()).equals(SchemeIO.contentHash(a))) continue;
			} else {
				firstBySorted.put(sk, a);
			}
			if (e.getValue().source() == null) {
				throw new IllegalStateException("sub-block ⟨" + e.getKey() + "⟩ has no source file to pin");
			}
			out.add(ExactLeafRef.of(e.getValue().source(), a, replayer));
		}
		return out;
	}

	private static String sortedKey(int n, int m, int p) {
		int[] s = { n, m, p };
		Arrays.sort(s);
		return s[0] + "x" + s[1] + "x" + s[2];
	}

	private static void collectAtoms(Lineage.Node node, List<String> out) {
		if (node instanceof Lineage.Atom at) {
			out.add(at.ref());
			return;
		}
		for (Lineage.Node c : Lineage.childrenOf(node)) collectAtoms(c, out);
	}
}
