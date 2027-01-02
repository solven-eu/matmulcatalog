package eu.solven.matmul.catalog;

import static org.assertj.core.api.Assertions.assertThat;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.stream.Stream;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.Rational;
import tools.jackson.databind.JsonNode;

/**
 * The exact-rational storage (issue #73) must not move any content hash: hashes are the identity
 * of a scheme (filenames, {@code shape@hash} pins, lineages). Every explicit catalog file is read
 * and re-hashed; the result must equal the {@code hash} the old {@code double} code stamped.
 */
public class TestContentHashExact {

	@Test
	@org.junit.jupiter.api.Tag("catalog-iterating")
	public void every_explicit_catalog_file_keeps_its_stamped_hash() throws Exception {
		Path root = Path.of("src/main/resources/catalog/schemes");
		List<String> moved = new ArrayList<>();
		int checked = 0;
		java.util.Map<String, Integer> skip = new java.util.TreeMap<>();
		java.util.Map<String, Integer> kinds = new java.util.TreeMap<>();
		try (Stream<Path> s = Files.walk(root)) {
			for (Path p : (Iterable<Path>) s.filter(x -> x.toString().endsWith(".json"))::iterator) {
				JsonNode r = SchemeIO.parseJson(p.toFile());
				String stamped = SchemeIO.readHash(r);
				if (SchemeIO.isStub(r)) { skip.merge("stub", 1, Integer::sum); continue; }
				String ref = stamped;
				String refKind = "stamped";
				if (ref == null) {
					java.util.regex.Matcher mt = java.util.regex.Pattern.compile("-([0-9a-f]{7})\\.json$").matcher(p.getFileName().toString());
					if (mt.find()) { ref = mt.group(1); refKind = "filename"; }
				}
				if (SchemeIO.isComplex(r)) { skip.merge("complex", 1, Integer::sum); continue; }
				if (SchemeIO.isNonBilinear(r)) { skip.merge("non-bilinear", 1, Integer::sum); continue; }
				NonCubicBilinearAlgorithm a;
				try {
					a = SchemeIO.read(r);
				} catch (Exception e) {
					skip.merge("unreadable " + e.getClass().getSimpleName(), 1, Integer::sum);
					continue; // unreadable formats are other tests' business
				}
				if (ref == null) { ref = SchemeIO.legacyDoubleContentHash(a); refKind = "legacy-double"; }
				checked++;
				kinds.merge(refKind, 1, Integer::sum);
				String now = SchemeIO.contentHash(a);
				if (!now.startsWith(ref)) moved.add(refKind + " " + p.getFileName() + " " + ref.substring(0, 7) + " -> " + now.substring(0, 7));
			}
		}
		System.out.println("checked " + checked + " explicit files, moved " + moved.size() + ", skipped " + skip + ", references " + kinds);
		moved.stream().limit(40).forEach(System.out::println);
		// Not blind, without an absolute floor on explicit files: they shrink by design (copies become pins,
		// derived schemes become stubs: 1,000+ in 2026-12, 965 on 2027-01-02 after schemes#51 pinned 56
		// Perminov copies). The catalog as a whole only grows, and every explicit bilinear file must be read.
		int files = checked + skip.values().stream().mapToInt(Integer::intValue).sum();
		int unreadable = skip.entrySet().stream().filter(e -> e.getKey().startsWith("unreadable"))
				.mapToInt(java.util.Map.Entry::getValue).sum();
		assertThat(files).as("the walk found the catalog (stubs + explicit files)").isGreaterThan(30_000);
		assertThat(checked).as("explicit bilinear files re-hashed").isPositive();
		assertThat(unreadable).as("explicit files the reader could not decode, vs re-hashed")
				.isLessThanOrEqualTo(checked / 20);
		assertThat(moved).isEmpty();
	}

	/**
	 * Stubs get their hash from a replay, which composes in exact rationals (the last double producer,
	 * {@code SubstitutionProjection}, went exact on 2026-12-30). Invariant: rebuilding a replayed scheme
	 * whose coefficients are double-identifiable from its {@code double} views gives the same exact values,
	 * hence the same hash. (A stub's STAMPED
	 * hash is not the reference here: on 2026-12-22, 22 of 300 sampled stubs carried a stale stamped
	 * hash under the old code and the new one alike — a catalog issue of its own.)
	 */
	@Test
	@org.junit.jupiter.api.Tag("catalog-iterating")
	public void replayed_stubs_round_trip_through_double_views() throws Exception {
		Path root = Path.of("src/main/resources/catalog/schemes");
		List<Path> stubs = new ArrayList<>();
		try (Stream<Path> s = Files.walk(root)) {
			for (Path p : (Iterable<Path>) s.filter(x -> x.toString().endsWith(".json"))::iterator) {
				JsonNode r = SchemeIO.parseJson(p.toFile());
				JsonNode n = r.get("n");
				if (!SchemeIO.isStub(r) || SchemeIO.readHash(r) == null || n == null || !n.isArray()) continue;
				if (n.get(0).asInt() * n.get(1).asInt() * n.get(2).asInt() > 2_000) continue;
				stubs.add(p);
			}
		}
		java.util.Collections.sort(stubs);
		java.util.Collections.shuffle(stubs, new java.util.Random(73));
		// Each stub replays in its own universe: an F2-only stub's atoms are not in the Q lookup (the
		// F2 closure, schemes#29, added ~1,200 of them; a Q-only replayer failed on the first one sampled).
		FieldAwareLookup q = new FieldAwareLookup("Q");
		List<String> moved = new ArrayList<>();
		int checked = 0, beyondDouble = 0;
		for (Path p : stubs.subList(0, Math.min(300, stubs.size()))) {
			eu.solven.matmul.search.LineageReplayer replayer = eu.solven.matmul.docs.VerifySchemes
					.replayerFor(eu.solven.matmul.docs.VerifySchemes.lookupFor(SchemeIO.parseJson(p.toFile()), q));
			NonCubicBilinearAlgorithm a = replayer.replayFromFile(p.toFile());
			// An exact replay of exact leaves may hold rationals no double identifies (MetaFlip's Q pins carry
			// 40-digit denominators: 2x21x29-r895-derived-0e9c000, a Project of one, 2026-12-30). Nothing passed
			// through a double there, and none can carry them: the invariant is about double-identifiable values.
			if (!doubleIdentifiable(a)) {
				beyondDouble++;
				continue;
			}
			String now = SchemeIO.contentHash(a);
			@SuppressWarnings("deprecation")
			NonCubicBilinearAlgorithm again = new NonCubicBilinearAlgorithm(a.n, a.m, a.p, a.denseU(), a.denseV(), a.denseW());
			String back = SchemeIO.contentHash(again);
			checked++;
			if (!now.equals(back)) moved.add(p.getFileName() + " " + now.substring(0, 7) + " -> " + back.substring(0, 7));
		}
		System.out.println("replayed " + checked + " stubs, moved " + moved.size() + ", " + beyondDouble
				+ " skipped (a coefficient no double identifies)");
		moved.forEach(System.out::println);
		assertThat(checked).isGreaterThan(100);
		assertThat(moved).isEmpty();
	}

	@Test
	public void tokens_match_the_legacy_double_tokens() {
		assertThat(Rational.ofDouble(-0.3333333333333333).toString()).isEqualTo("-1/3");
		assertThat(Rational.ofDouble(0.5).hashToken()).isEqualTo("1/2");
		double numeric = -0.2407112438963912;
		assertThat(Rational.ofDouble(numeric).hashToken()).isEqualTo(Double.toString(numeric));
		assertThat(Rational.ofDouble(numeric).doubleValue()).isEqualTo(numeric);
		// beyond the 10⁶ cap but identified by its double (He's denominators): recovered exactly,
		// hashed as before
		Rational he = Rational.ofDouble(25.0 / 1_075_648);
		assertThat(he).isEqualTo(Rational.of(25, 1_075_648));
		assertThat(Rational.of(25, 1_075_648).hashToken()).isEqualTo(Double.toString(25.0 / 1_075_648));
		Rational huge = Rational.parse("1/1992140206517810423693653943727836345510943827562963530651011033139611901925304899");
		assertThat(huge.hashToken()).isEqualTo(huge.toString());
	}

	/** Every exact coefficient is what {@link Rational#ofDouble} reads back from its own double. */
	static boolean doubleIdentifiable(NonCubicBilinearAlgorithm a) {
		for (eu.solven.matmul.FactorMatrix f : List.of(a.u(), a.v(), a.w())) {
			if (!(f instanceof eu.solven.matmul.SparseFactorMatrix s)) continue;
			// Integers too: beyond 2^53 a double holds only a neighbour (Orly's 2x14x22-r441 carries 40-digit
			// integer coefficients; the integral factors used to be skipped and the stub reported as "moved").
			boolean[] ok = { true };
			for (int k = 0; k < s.cols() && ok[0]; k++) {
				s.forEachExactInColumn(k, (row, q) -> {
					if (ok[0] && !Rational.ofDouble(q.doubleValue()).equals(q)) ok[0] = false;
				});
			}
			if (!ok[0]) return false;
		}
		return true;
	}
}
