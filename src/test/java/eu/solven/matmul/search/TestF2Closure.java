package eu.solven.matmul.search;

import static org.assertj.core.api.Assertions.assertThat;

import java.util.List;
import java.util.Optional;

import org.junit.jupiter.api.BeforeAll;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.recombination.BlockSplitSearch;
import eu.solven.matmul.verifiers.Verifier;

/**
 * Record guards for the GF(2) closure (2026-12-26) and for the char-0 / F₃ records of the same night,
 * the F₂ sibling of {@link TestSweepSpotsSota}. Every row is an upper bound ({@code ≤}): an
 * improvement never fails it, a regression does.
 *
 * <p>The silent bug behind it: an F₂ lookup filtered catalog files on their NARROWEST field, so it
 * admitted only F₂-ONLY schemes (AlphaTensor F₂, flips_mod2, the MetaFlip certificates) and never the
 * thousands of integer schemes stamped F2. An F₂ sweep could not put Strassen next to a MetaFlip pin,
 * and returned naïve ranks at shapes the catalog covers over ℤ. A prime-field lookup now admits every
 * scheme whose {@code fields[]} names the field ({@code FieldAwareLookup.admits}).</p>
 */
public class TestF2Closure {

	private static FieldAwareLookup f2;
	private static FieldAwareLookup q;
	private static RecursiveMaterialiser f2Mat;

	@BeforeAll
	static void setUp() {
		f2 = new FieldAwareLookup("F2");
		q = new FieldAwareLookup("Q");
		List<BlockSplitSearch.NamedBase> pool = List.of();
		RecursiveClosureSota sota = new RecursiveClosureSota(f2, pool, true, true);
		// Fill mode, dry run: a disk hit is returned as is, nothing is written.
		f2Mat = new RecursiveMaterialiser(f2, pool, sota, null, false, true);
	}

	/** An integer scheme carries F2: the F₂ lookup must see it (the narrowest-field filter did not). */
	@Test
	public void f2_lookup_admits_integer_schemes() {
		// ⟨2,2,7⟩: no F₂-only scheme in the catalog, only integer ones (Hopcroft-Kerr ⌈7n/2⌉ = 25).
		int f2Rank = f2.findRank(2, 2, 7);
		assertThat(f2Rank).as("F2⟨2,2,7⟩ from the integer schemes, not the naïve 28").isLessThanOrEqualTo(26);
		// ⟨2,22,29⟩: Hopcroft-Kerr's integer 972 sits next to MetaFlip's GF(2) 899; the F₂ best is the pin.
		assertThat(f2.findRank(2, 22, 29)).isLessThanOrEqualTo(899);
	}

	/**
	 * F₂ disk hits: the MetaFlip GF(2) certificates (pin stubs, class=F2), decoded through
	 * {@code UpstreamPin}, verified mod 2.
	 */
	@ParameterizedTest(name = "F2⟨{0},{1},{2}⟩ ≤ {3} (MetaFlip pin)")
	@CsvSource({
			"2, 22, 29, 899",
			"5, 7, 23, 568",
	})
	public void f2_disk_hit_on_metaflip_pin(int n, int m, int p, int bound) {
		Optional<FieldAwareLookup.WithSource> hit = f2.findWithSource(n, m, p);
		assertThat(hit).as("F2⟨%d,%d,%d⟩ resolves", n, m, p).isPresent();
		NonCubicBilinearAlgorithm alg = hit.get().alg();
		assertThat(alg.r).isLessThanOrEqualTo(bound);
		assertThat(Verifier.passesRandomMatmulSpotCheckFp(alg, 2)).as("valid mod 2").isTrue();
	}

	/** Char-0 and F₃ records of 2026-12-26 (rank lookup: the stubs stand above the replay cap). */
	@ParameterizedTest(name = "{0}⟨{1},{2},{3}⟩ ≤ {4}")
	@CsvSource({
			"Q,  6, 26, 27, 2553", // #113: Recombination stub
			"Z,  2, 11, 27,  442", // #114: first Z claim, ConcatCols stub
			"Z, 16, 17, 30, 4668", // #114: first Z claim, Recombination stub
			"F3, 13, 13, 16, 1703", // #106: Recombination stub, valid mod 3
	})
	public void tonight_records_hold(String field, int n, int m, int p, int bound) {
		FieldAwareLookup l = switch (field) {
			case "Q" -> q;
			case "F2" -> f2;
			default -> new FieldAwareLookup(field);
		};
		assertThat(l.findRank(n, m, p)).as("%s⟨%d,%d,%d⟩", field, n, m, p).isLessThanOrEqualTo(bound);
	}

	/**
	 * No cross-contamination: what a Q lookup serves is valid in characteristic 0, what an F₂ lookup
	 * serves is valid mod 2 — at a shape where the two bests differ in both directions.
	 */
	@Test
	public void no_cross_contamination_between_q_and_f2() {
		// ⟨4,4,4⟩: 47 over F₂ only (AlphaTensor), 48 over Q (DPS 2025, ½ coefficients: not mod 2).
		NonCubicBilinearAlgorithm overQ = q.find(4, 4, 4).orElseThrow();
		NonCubicBilinearAlgorithm overF2 = f2.find(4, 4, 4).orElseThrow();
		assertThat(overQ.r).isEqualTo(48);
		assertThat(overF2.r).isEqualTo(47);
		assertThat(Verifier.passesRandomMatmulSpotCheck(overQ)).as("Q serves a char-0 scheme").isTrue();
		assertThat(Verifier.passesRandomMatmulSpotCheckFp(overF2, 2)).as("F2 serves a mod-2 scheme").isTrue();
		assertThat(Verifier.passesRandomMatmulSpotCheck(overF2)).as("the F2 47 is not char-0 valid").isFalse();

		// ⟨2,22,29⟩: the Q lookup must never see the GF(2) certificate (899, fields [F2]).
		Optional<FieldAwareLookup.WithSource> qHit = q.findWithSource(2, 22, 29);
		assertThat(qHit).isPresent();
		assertThat(Verifier.passesRandomMatmulSpotCheck(qHit.get().alg())).as("Q⟨2,22,29⟩ is char-0 valid").isTrue();
		for (java.nio.file.Path f : q.findFiles(2, 22, 29)) {
			assertThat(fieldsOf(f)).as("%s served over Q", f.getFileName()).containsAnyOf("Z", "Q");
		}
		for (java.nio.file.Path f : f2.findFiles(2, 22, 29)) {
			assertThat(fieldsOf(f)).as("%s served over F2", f.getFileName()).contains("F2");
		}
	}

	/** Disk hit through the materialiser (fill mode): the F₂ pipeline reaches the F₂ best at ⟨4,4,4⟩. */
	@Test
	public void f2_materialiser_spots_alphatensor_47() {
		Optional<RecursiveMaterialiser.Result> r = f2Mat.materialise(4, 4, 4);
		assertThat(r).isPresent();
		assertThat(r.get().alg().r).isLessThanOrEqualTo(47);
		assertThat(Verifier.passesRandomMatmulSpotCheckFp(r.get().alg(), 2)).isTrue();
	}

	/**
	 * F₂ compositions, computed (improve mode: the committed stub is not returned, the shape is
	 * composed again with one strategy). Each stands on an F₂-ONLY leaf, so the result is valid mod 2
	 * and not in characteristic 0 — the F₂ closure's own territory, unreachable from the ℚ catalog.
	 */
	@ParameterizedTest(name = "F2⟨{0},{1},{2}⟩ ≤ {3} via {4}")
	@CsvSource({
			"4, 4,  8,  94, concat",    // AlphaTensor F₂ ⟨4,4,4⟩=47, twice (was 96 over F₂; Q: 95)
			"8, 8, 10, 420, kronecker", // ⟨2,2,2⟩=7 ⊗ Kauers-Moosbauer F₂ ⟨4,4,5⟩=60 (was 427; Q: 427)
			"8, 12, 12, 705, kronecker", // ⟨2,3,3⟩=15 ⊗ AlphaTensor F₂ ⟨4,4,4⟩=47 (was 735; Q: 720)
	})
	public void f2_composition_reaches_record(int n, int m, int p, int bound, String strategy) {
		RecursiveClosureSota sota = new RecursiveClosureSota(f2, List.of(), true, true);
		RecursiveMaterialiser improver = new RecursiveMaterialiser(f2, List.of(), sota, null, false, true, true);
		improver.setStrategies(java.util.Set.of(strategy));
		Optional<RecursiveMaterialiser.Result> r = improver.materialise(n, m, p);
		assertThat(r).isPresent();
		NonCubicBilinearAlgorithm alg = r.get().alg();
		assertThat(alg.r).as("F2⟨%d,%d,%d⟩ via %s", n, m, p, strategy).isLessThanOrEqualTo(bound);
		assertThat(Verifier.passesRandomMatmulSpotCheckFp(alg, 2)).as("valid mod 2").isTrue();
		assertThat(r.get().lineage()).as("a composition, with its lineage").isNotNull();
	}

	/**
	 * A ℚ pin whose denominators are odd carries F2 on its stub (UpstreamPin.stubFields), so the F₂
	 * lookup serves it; the lineage inference must then credit it with F2 too. It read the pin's
	 * class ({@code Q → [Q,R,C]}) instead, and an F₂ concat over Aviv Orly's ⟨2,14,17⟩:342 next to an
	 * F₂-only leaf had an EMPTY field intersection: the writer threw and the closure died (2026-12-26).
	 */
	@Test
	public void q_pin_with_odd_denominators_counts_as_f2_leaf() {
		String ref = "Upstream(repo=avivorly/matmul-explicit-schemes,class=Q,"
				+ "commit=5409bc96ac7af970e59cacd66c7bc1a17c6e843f,path=r13/2x14x17-r342.json,"
				+ "sha256=0d276ce00de2e5ad9d2dc60fc2386f2e39cd344b02be80fd0e375f03b562c8ba)";
		assertThat(f2.fieldNamesFromLineage(new eu.solven.matmul.catalog.Lineage.Atom(ref)))
				.as("the pin stub's own fields[]").contains("F2", "Q").doesNotContain("Z");
	}

	/**
	 * A LITA archive cube is a formula atom ({@code TA_lita_npz(n=…,r=…)}), read as [Q,R,C]; but the
	 * stub whose lineage IS that atom carries the fields verified on its coefficients. KGP's
	 * ⟨11,11,11⟩:872 is integer: the F₂ lookup served it, the inference read [Q,R,C], and F₂ builds on
	 * it (⟨22,22,22⟩ by a Strassen pair, ⟨11,11,27⟩ by concat) died at write with an empty field
	 * intersection (2026-12-30). A cube whose stub is ℚ-only must stay ℚ-only.
	 */
	@Test
	public void lita_cube_counts_with_its_stub_fields() {
		assertThat(f2.fieldNamesFromLineage(new eu.solven.matmul.catalog.Lineage.Atom("TA_lita_npz(n=11,r=872)")))
				.as("the integer LITA ⟨11,11,11⟩:872, as stamped on its stub").contains("F2", "Z");
		assertThat(q.fieldNamesFromLineage(new eu.solven.matmul.catalog.Lineage.Atom("TA_lita_npz(n=14,r=1586)")))
				.as("a ℚ-only LITA cube stays ℚ-only").doesNotContain("F2", "F3", "Z").contains("Q");
	}

	/**
	 * A char-0 stub carrying F2 from its coefficients can stand on a leaf that does not carry F2: the
	 * F2 is a property of the composition (here an integer serendipitous product over Aviv Orly's
	 * rational ⟨2,8,8⟩:96, which is F₃ but not F₂). Replayed over F₂, that pinned leaf dangled and
	 * the stub was lost as a projection parent of the F₂ closure. A prime-field replayer now replays
	 * such a stub over Q (LineageReplayer.siblingFor), and must land on its stamped hash.
	 */
	@Test
	public void f2_replayer_replays_char0_stub_over_q() throws Exception {
		java.nio.file.Path stub = f2.findFiles(14, 16, 24).stream()
				.filter(f -> f.getFileName().toString().contains("-2c07738"))
				.findFirst()
				.orElseThrow();
		NonCubicBilinearAlgorithm alg = new LineageReplayer(f2, java.util.Map.of()).replayFromFile(stub.toFile());
		assertThat(SchemeIO.contentHash(alg)).startsWith("2c07738");
		assertThat(alg.r).isEqualTo(3138);
	}

	/**
	 * The stub writer's widening of an F₂-only claim: kept when the scheme is F₂-only (AlphaTensor's
	 * 47), widened to what the coefficients prove when the exact char-0 residual vanishes (an integer
	 * scheme an F₂ build reached through F₂-only leaves of the same rank).
	 */
	@Test
	public void f2_only_claim_widened_only_when_exact_over_q() {
		NonCubicBilinearAlgorithm strassen = q.find(2, 2, 2).orElseThrow();
		assertThat(SchemeIO.withResidualProvenChar0(strassen, List.of("F2")))
				.containsExactly("F2", "F3", "Z", "Q", "R", "C");
		NonCubicBilinearAlgorithm at47 = f2.find(4, 4, 4).orElseThrow();
		assertThat(SchemeIO.withResidualProvenChar0(at47, List.of("F2"))).containsExactly("F2");
	}

	/** F₂ projections of the pin-neighbour pass (lineage-only stubs above the replay cap: rank lookup). */
	@ParameterizedTest(name = "F2⟨{0},{1},{2}⟩ ≤ {3} (projection)")
	@CsvSource({
			"9, 28, 28, 4126", // Project(⟨9,28,29⟩), integer: no scheme carried F2 here before (Q: 3969, rational)
	})
	public void f2_projection_record_holds(int n, int m, int p, int bound) {
		assertThat(f2.findRank(n, m, p)).isLessThanOrEqualTo(bound);
	}

	private static List<String> fieldsOf(java.nio.file.Path f) {
		try {
			return SchemeIO.fieldTags(SchemeIO.parseJson(f.toFile()));
		} catch (java.io.IOException e) {
			throw new java.io.UncheckedIOException(e);
		}
	}
}
