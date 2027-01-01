package eu.solven.matmul.search;

import static org.assertj.core.api.Assertions.assertThat;
import static org.assertj.core.api.Assertions.assertThatThrownBy;

import java.io.File;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.MatrixJsonFormatter;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.catalog.SerendipitousBudProduct;
import eu.solven.matmul.catalog.SerendipitousBudProduct.Bud;
import eu.solven.matmul.catalog.SerendipitousBudProduct.BudDecomposition;
import eu.solven.matmul.catalog.SerendipitousBudProduct.BudType;
import eu.solven.matmul.catalog.SerendipitousBudProduct.Grouping;

/**
 * A {@code SerendipitousProduct} used to re-derive its bud grouping at every replay (the cheapest member of
 * {@link SerendipitousBudProduct#candidateDecompositions}), so the build depended on that family and its
 * greedy — the bud-ordering bug that hid ⟨8,9,9⟩=430 was such a dependence. A recorded {@code grouping} is
 * built as recorded.
 *
 * <p>Fixture: a temp catalog with Strassen ⟨2,2,2⟩:7 and the naive ⟨2,2,1⟩:4. The product
 * {@code naive⟨1,1,2⟩ ⊗ˢ ⟨2,2,1⟩} fuses its one U-bud (terms 0 and 1) into ⟨2,2,2⟩ (rank 7); the unfused
 * grouping is two ⟨2,2,1⟩ copies (rank 8).</p>
 */
public class TestSerendipitousGrouping {
	private static final tools.jackson.databind.json.JsonMapper MAPPER = tools.jackson.databind.json.JsonMapper.builder().build();
	private static final Lineage.Atom BASE = new Lineage.Atom("naive-1x1x2");

	private static void put(Path root, NonCubicBilinearAlgorithm alg, String source) throws Exception {
		Path dir = Files.createDirectories(root.resolve("known").resolve("section2"));
		File f = dir.resolve(SchemeIO.canonicalName(alg, source)).toFile();
		SchemeIO.write(alg, f);
		SchemeIO.updateFields(f, Map.of("fields", List.of("F2", "F3", "Z", "Q", "R", "C"), "source", source), List.of(),
				true);
	}

	private static LineageReplayer replayer(Path tmp) throws Exception {
		NonCubicBilinearAlgorithm strassen = LineageReplayer.withDefaultPool(new FieldAwareLookup("Q"))
				.replay(new Lineage.Atom("2x2x2"));
		assertThat(strassen.r).isEqualTo(7);
		put(tmp, strassen, "strassen");
		put(tmp, NonCubicBilinearAlgorithm.naive(2, 2, 1), "naive");
		return LineageReplayer.withDefaultPool(new FieldAwareLookup("Q", tmp));
	}

	private static Lineage.Node roundTrip(Lineage.Node node) throws Exception {
		return SchemeIO.readLineage(MAPPER.readTree(MatrixJsonFormatter.format("{\"lineage\":" + Lineage.toJson(node) + "}")))
				.orElseThrow();
	}

	@Test
	public void a_recorded_grouping_is_built_as_recorded_not_re_derived(@TempDir Path tmp) throws Exception {
		LineageReplayer r = replayer(tmp);
		Lineage.SerendipitousProduct legacy = new Lineage.SerendipitousProduct(BASE, 2, 2, 1);
		assertThat(r.replay(legacy).r).as("the search's choice: the U-bud fused into one ⟨2,2,2⟩").isEqualTo(7);

		// A recorded grouping that is NOT the cheapest: no fusion. The replay must honour it.
		Grouping unfused = new Grouping(new BudDecomposition(List.of(), List.of(), new int[] { 0, 1 }), false);
		Lineage.SerendipitousProduct recorded = legacy.withGrouping(unfused);
		NonCubicBilinearAlgorithm built = r.replay(recorded);
		assertThat(built.r).as("the recorded grouping wins over the greedy").isEqualTo(8);
		assertThat(eu.solven.matmul.verifiers.Verifier.isExactNonCubic(built)).isTrue();

		Grouping fused = new Grouping(new BudDecomposition(List.of(new Bud(BudType.U, new int[] { 0, 1 })), List.of(),
				new int[0]), true);
		assertThat(r.replay(legacy.withGrouping(fused)).r).isEqualTo(7);
	}

	@Test
	public void freezing_records_the_grouping_and_it_survives_the_json_round_trip(@TempDir Path tmp) throws Exception {
		LineageReplayer r = replayer(tmp);
		Lineage.SerendipitousProduct legacy = new Lineage.SerendipitousProduct(BASE, 2, 2, 1);
		Lineage.SerendipitousProduct frozen = r.freezeSerendipitousInners(legacy);
		assertThat(frozen.grouping()).isEqualTo(new Grouping(
				new BudDecomposition(List.of(new Bud(BudType.U, new int[] { 0, 1 })), List.of(), new int[0]), true));
		assertThat(Lineage.toJson(frozen)).contains("\"grouping\":{\"trivial\":[],\"buds\":[[\"U\",0,1]]}");

		Lineage.Node parsed = roundTrip(frozen);
		assertThat(parsed).isEqualTo(frozen);
		assertThat(SchemeIO.contentHash(r.replay(parsed))).isEqualTo(SchemeIO.contentHash(r.replay(legacy)));

		// The unfused fallback keeps its flag through the round trip.
		Lineage.SerendipitousProduct unfused = legacy
				.withGrouping(new Grouping(new BudDecomposition(List.of(), List.of(), new int[] { 1, 0 }), false));
		assertThat(Lineage.toJson(unfused)).contains("\"fused\":false");
		assertThat(roundTrip(unfused)).isEqualTo(unfused);
	}

	@Test
	public void a_grouping_that_is_not_a_bud_decomposition_of_the_base_is_refused(@TempDir Path tmp) throws Exception {
		LineageReplayer r = replayer(tmp);
		Lineage.SerendipitousProduct legacy = new Lineage.SerendipitousProduct(BASE, 2, 2, 1);
		// The two terms of naive⟨1,1,2⟩ share their U factor (a₁₁) but not their V factor.
		Grouping wrongType = new Grouping(new BudDecomposition(List.of(new Bud(BudType.V, new int[] { 0, 1 })), List.of(),
				new int[0]), true);
		assertThatThrownBy(() -> r.replay(legacy.withGrouping(wrongType))).hasStackTraceContaining("do not share a V class");
		Grouping missing = new Grouping(new BudDecomposition(List.of(), List.of(), new int[] { 0 }), false);
		assertThatThrownBy(() -> r.replay(legacy.withGrouping(missing))).hasStackTraceContaining("term 1 is missing");
		Grouping twice = new Grouping(new BudDecomposition(List.of(), List.of(), new int[] { 0, 1, 1 }), false);
		assertThatThrownBy(() -> r.replay(legacy.withGrouping(twice))).hasStackTraceContaining("used twice");
	}
}
