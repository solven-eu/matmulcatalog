package eu.solven.matmul.recombination;

import static org.assertj.core.api.Assertions.assertThat;

import java.io.File;
import java.util.List;
import java.util.Optional;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.verifiers.Verifier;
import tools.jackson.databind.json.JsonMapper;

/**
 * The pieces of the dead-product recombination ({@link RecombinationDce}): dropping zero products,
 * the exact change of basis ({@code Lineage.Isotropy}), moving a rank-one factor onto a chosen cell,
 * and the lineage JSON round-trip of the two ops.
 */
public class TestRecombinationDce {

	private static NonCubicBilinearAlgorithm strassen() throws java.io.IOException {
		return SchemeIO.read(new File("src/main/resources/catalog/schemes/known/section2/2x2x2-r7-strassen-db11bcc.json"));
	}

	@Test
	public void dropDeadProducts_removes_a_product_with_a_zero_factor_only() {
		NonCubicBilinearAlgorithm naive = NonCubicBilinearAlgorithm.naive(2, 2, 2);
		double[][] u = naive.denseU(), v = naive.denseV(), w = naive.denseW();
		// append a 9th product whose V column is zero: it contributes nothing
		double[][] u9 = widen(u), v9 = widen(v), w9 = widen(w);
		u9[0][8] = 1;
		w9[3][8] = 1;
		NonCubicBilinearAlgorithm padded = new NonCubicBilinearAlgorithm(2, 2, 2, u9, v9, w9);
		assertThat(padded.r).isEqualTo(9);
		assertThat(Verifier.isExactNonCubic(padded)).isTrue();

		NonCubicBilinearAlgorithm dce = RecombinationDce.dropDeadProducts(padded);
		assertThat(dce.r).isEqualTo(8);
		assertThat(Verifier.isExactNonCubic(dce)).isTrue();
		assertThat(RecombinationDce.dropDeadProducts(naive)).isSameAs(naive);
	}

	private static double[][] widen(double[][] m) {
		double[][] out = new double[m.length][m[0].length + 1];
		for (int i = 0; i < m.length; i++) System.arraycopy(m[i], 0, out[i], 0, m[i].length);
		return out;
	}

	@Test
	public void isotropy_keeps_the_scheme_exact() throws Exception {
		NonCubicBilinearAlgorithm s = strassen();
		long[][] p = { { 1, 1 }, { 0, 1 } }, q = { { 1, 0 }, { -1, 1 } }, r = { { 0, 1 }, { 1, 0 } };
		NonCubicBilinearAlgorithm t = RecombinationDce.isotropy(s, p, q, r);
		assertThat(t.r).isEqualTo(7);
		assertThat(Verifier.isExactNonCubic(t)).isTrue();
		assertThat(SchemeIO.contentHash(t)).isNotEqualTo(SchemeIO.contentHash(s));
		// identity everywhere is the identity
		assertThat(SchemeIO.contentHash(RecombinationDce.isotropy(s, null, null, null)))
				.isEqualTo(SchemeIO.contentHash(s));
	}

	@Test
	public void isotropyToCell_moves_a_rank_one_factor_onto_the_cell() throws Exception {
		NonCubicBilinearAlgorithm s = strassen();
		// every rank-one factor of Strassen can be moved onto every cell, the scheme staying exact
		int moved = 0;
		for (int f = 0; f < 3; f++) {
			for (int q = 0; q < s.r; q++) {
				long[][][] iso = RecombinationDce.isotropyToCell(s, f, q, 1, 1);
				if (iso == null) continue;
				NonCubicBilinearAlgorithm t = RecombinationDce.isotropy(s, iso[0], iso[1], iso[2]);
				assertThat(Verifier.isExactNonCubic(t)).isTrue();
				double[][] fac = f == 0 ? t.denseU() : f == 1 ? t.denseV() : t.denseW();
				int nz = 0;
				for (int row = 0; row < fac.length; row++) {
					if (fac[row][q] != 0) {
						nz++;
						assertThat(row).as("factor %d of product %d lands on cell (1,1)", f, q).isEqualTo(3);
					}
				}
				assertThat(nz).isEqualTo(1);
				moved++;
			}
		}
		assertThat(moved).as("Strassen has rank-one factors").isGreaterThan(0);
	}

	@Test
	public void masks_see_the_cell_no_block_reaches() throws Exception {
		NonCubicBilinearAlgorithm s = strassen();
		// uneven blocks: some product sums blocks of different shapes, leaving a corner dead
		RecombinationDce.BlockMasks[] masks = RecombinationDce.masks(s, new int[] { 2, 1 }, new int[] { 1, 2 },
				new int[] { 2, 2 });
		boolean anyDead = false;
		for (RecombinationDce.BlockMasks bm : masks) {
			if (bm != null) anyDead |= RecombinationDce.anyDeadCell(bm);
		}
		assertThat(anyDead).isTrue();
		// even blocks: nothing dead
		for (RecombinationDce.BlockMasks bm : RecombinationDce.masks(s, new int[] { 2, 2 }, new int[] { 2, 2 },
				new int[] { 2, 2 })) {
			assertThat(RecombinationDce.anyDeadCell(bm)).isFalse();
		}
	}

	@Test
	public void lineage_json_round_trips_dce_isotropy_axisPermute() throws Exception {
		Lineage.Node leaf = new Lineage.AxisPermute(
				new Lineage.Isotropy(new Lineage.Atom("2x2x2@db11bcc"), new long[][] { { 1, 0 }, { 1, 1 } }, null,
						new long[][] { { 0, 1 }, { 1, 0 } }),
				new int[] { 1, 0 }, new int[] { 0, 1 }, new int[] { 0, 1 });
		Lineage.Node root = new Lineage.Dce(new Lineage.RecombinationN(new Lineage.Atom("2x2x2@db11bcc"),
				new int[] { 1, 1 }, new int[] { 1, 1 }, new int[] { 1, 1 }, List.of(leaf)));
		String json = "{\"lineage\":" + Lineage.toJson(root) + "}";
		Optional<Lineage.Node> back = SchemeIO.readLineage(JsonMapper.builder().build().readTree(json));
		assertThat(back).isPresent();
		assertThat(Lineage.prettyString(back.get())).isEqualTo(Lineage.prettyString(root));
		assertThat(Lineage.toJson(back.get())).isEqualTo(Lineage.toJson(root));
	}
}
