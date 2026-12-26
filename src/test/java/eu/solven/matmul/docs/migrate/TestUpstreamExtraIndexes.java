package eu.solven.matmul.docs.migrate;

import static org.assertj.core.api.Assertions.assertThat;

import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Optional;
import java.util.function.Function;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.docs.migrate.ImportUpstreamSchemeRepos.Candidate;
import eu.solven.matmul.io.Gf2MaskScheme;
import eu.solven.matmul.io.ShapeRankFieldTsvIndex;
import eu.solven.matmul.io.TestGf2MaskScheme;
import eu.solven.matmul.io.UpstreamRepositoryRegistry;
import eu.solven.matmul.io.UpstreamRepositoryRegistry.ExtraIndex;

/**
 * The GF(2) intake (issue #70). MetaFlip's 38 GF(2) certificates sat behind a second index the
 * importer never read: nothing failed, the sync just reported nothing new. These guards make that
 * silence impossible: every index a registry entry declares is requested and yields candidates, the
 * candidates are planned as {@code F2} pins, gated mod 2, and kept out of the ℚ rank digest.
 */
public class TestUpstreamExtraIndexes {

	private static final String SHA = "a".repeat(64);

	private static String tsv(String field, String... rows) {
		StringBuilder sb = new StringBuilder(ShapeRankFieldTsvIndex.HEADER).append('\n');
		for (String r : rows) sb.append(r).append('\n');
		return sb.toString();
	}

	@Test
	public void every_declared_index_of_every_registry_entry_is_read() {
		int declaredTotal = 0;
		for (UpstreamRepositoryRegistry.Entry e : UpstreamRepositoryRegistry.get().repositories()) {
			List<String> requested = new ArrayList<>();
			UpstreamExtraIndexes x = UpstreamExtraIndexes.load(e.repo(), e.extraIndexes(), path -> {
				requested.add(path);
				int i = requested.size();
				return tsv("F2", i + "x2x2\t7\tGF(2)\tdir" + i + "/" + i + "x2x2.txt.gz\t" + SHA)
						.replace("GF(2)", e.extraIndexes().get(i - 1).field())
						.getBytes(StandardCharsets.UTF_8);
			}, null);
			assertThat(requested).as(e.key() + ": every declared index is fetched")
					.containsExactlyElementsOf(e.extraIndexes().stream().map(ExtraIndex::path).toList());
			assertThat(x.readCounts().values()).as(e.key() + ": every declared index is parsed").allMatch(n -> n == 1);
			assertThat(x.rows()).as(e.key() + ": every declared index yields its row").hasSize(e.extraIndexes().size());
			declaredTotal += e.extraIndexes().size();
		}
		assertThat(UpstreamExtraIndexes.declared("metaflip")).as("MetaFlip's GF(2) index.tsv is declared")
				.extracting(ExtraIndex::path, ExtraIndex::field).containsExactly(org.assertj.core.groups.Tuple.tuple("index.tsv", "F2"));
		assertThat(declaredTotal).isGreaterThanOrEqualTo(1);
	}

	@Test
	public void an_unreadable_index_is_reported_not_read_as_empty() {
		ExtraIndex decl = new ExtraIndex("index.tsv", UpstreamRepositoryRegistry.IndexFormat.SHAPE_RANK_FIELD_TSV, "F2");
		UpstreamExtraIndexes broken = UpstreamExtraIndexes.load("a/b", List.of(decl), p -> {
			throw new java.io.IOException("HTTP 404");
		}, null);
		assertThat(broken.readCounts()).containsEntry(decl, -1);
		UpstreamExtraIndexes wrongField = UpstreamExtraIndexes.load("a/b", List.of(decl),
				p -> tsv("Q", "2x2x2\t7\tQ\tx/2x2x2.txt.gz\t" + SHA).getBytes(StandardCharsets.UTF_8), null);
		assertThat(wrongField.readCounts()).as("a row stating another class refuses the index").containsEntry(decl, -1);
		assertThat(wrongField.rows()).isEmpty();
	}

	@Test
	public void index_rows_plan_as_f2_pins_and_stay_out_of_the_rank_digest() {
		ExtraIndex decl = new ExtraIndex("index.tsv", UpstreamRepositoryRegistry.IndexFormat.SHAPE_RANK_FIELD_TSV, "F2");
		List<String> listing = List.of("index.tsv", "coefficients/2x22x29.txt.gz", "schemes/2x22x29_m899_Q.json.gz");
		UpstreamExtraIndexes x = UpstreamExtraIndexes.load("tungsten-lang/metaflip-gf2", List.of(decl),
				p -> tsv("F2", "2x22x29\t899\tGF(2)\tcoefficients/2x22x29.txt.gz\t" + SHA).getBytes(StandardCharsets.UTF_8),
				listing);
		Function<String, Optional<Candidate>> parser = ImportUpstreamSchemeRepos.parser(UpstreamSchemeRepos.METAFLIP, null, x);

		Candidate c = parser.apply("coefficients/2x22x29.txt.gz").orElseThrow();
		assertThat(c.cls()).isEqualTo(KnownSchemeKeys.F2);
		assertThat(c.rank()).isEqualTo(899);

		// Held: MetaFlip's own Q scheme at the same (shape, rank) — it does not hide the certificate.
		var have = new HashSet<String>();
		KnownSchemeKeys.add(have, 2, 22, 29, 899, KnownSchemeKeys.Q, "MetaFlip 2026");
		List<Candidate> large = ImportUpstreamSchemeRepos.planLarge(parser, 0, "MetaFlip 2026", listing, have, 32);
		assertThat(large).extracting(Candidate::path).contains("coefficients/2x22x29.txt.gz");
		// Once the F2 stub is held, it is not planned again.
		KnownSchemeKeys.add(have, 2, 22, 29, 899, KnownSchemeKeys.F2, "MetaFlip 2026");
		assertThat(ImportUpstreamSchemeRepos.planLarge(parser, 0, "MetaFlip 2026", listing, have, 32))
				.extracting(Candidate::path).doesNotContain("coefficients/2x22x29.txt.gz");

		var digest = UpstreamRepoRanks.of(UpstreamSchemeRepos.METAFLIP, listing, parser);
		assertThat(digest.ranks()).as("an F2 rank is no Q claim for the upstream scan").isEmpty();
	}

	@Test
	public void the_f2_gate_passes_strassen_mod_2_and_records_what_its_coefficients_refute() throws Exception {
		NonCubicBilinearAlgorithm ok = Gf2MaskScheme.read(
				TestGf2MaskScheme.STRASSEN_MOD2.getBytes(StandardCharsets.US_ASCII), 2, 2, 2);
		ImportUpstreamSchemeRepos.F2Gate g = ImportUpstreamSchemeRepos.gateF2(ok);
		assertThat(g.passed()).isTrue();
		assertThat(g.fields()).containsExactly("F2");
		assertThat(g.fieldsNot()).containsExactly("F3", "Z", "Q", "R", "C");
		assertThat(g.wrongMod3()).isPositive();
		assertThat(g.wrongChar0()).isPositive();

		NonCubicBilinearAlgorithm bad = Gf2MaskScheme.read(
				TestGf2MaskScheme.STRASSEN_MOD2.replace("a c 1\n", "a c 2\n").getBytes(StandardCharsets.US_ASCII), 2, 2, 2);
		ImportUpstreamSchemeRepos.F2Gate refused = ImportUpstreamSchemeRepos.gateF2(bad);
		assertThat(refused.passed()).isFalse();
		assertThat(refused.fields()).isEmpty();
	}

	@Test
	public void a_naive_0_1_scheme_is_not_refuted_in_characteristic_0() throws Exception {
		// ⟨1,2,3⟩ naive as masks: exact over Z, so nothing is refuted (the char-0 residual is exact for 0/1).
		StringBuilder sb = new StringBuilder();
		for (int j = 0; j < 2; j++) {
			for (int k = 0; k < 3; k++) {
				sb.append(Integer.toHexString(1 << j)).append(' ').append(Integer.toHexString(1 << (j * 3 + k)))
						.append(' ').append(Integer.toHexString(1 << k)).append('\n');
			}
		}
		NonCubicBilinearAlgorithm naive = Gf2MaskScheme.read(sb.toString().getBytes(StandardCharsets.US_ASCII), 1, 2, 3);
		ImportUpstreamSchemeRepos.F2Gate g = ImportUpstreamSchemeRepos.gateF2(naive);
		assertThat(g.fields()).containsExactly("F2", "F3", "Z", "Q", "R", "C");
		assertThat(g.fieldsNot()).isEmpty();
	}

	@Test
	public void the_tsv_index_checks_hashes_and_fields() throws Exception {
		ShapeRankFieldTsvIndex idx = ShapeRankFieldTsvIndex.parse(
				tsv("F2", "5x7x23\t568\tGF(2)\tcoefficients/5x7x23.txt.gz\t" + SHA), "F2");
		ShapeRankFieldTsvIndex.Entry e = idx.entry("coefficients/5x7x23.txt.gz").orElseThrow();
		assertThat(new int[] { e.n(), e.m(), e.p(), e.rank() }).containsExactly(5, 7, 23, 568);
		assertThat(e.cls()).isEqualTo("F2");
		org.assertj.core.api.Assertions.assertThatThrownBy(() -> ShapeRankFieldTsvIndex.checkBytes(e, new byte[] { 1 }))
				.hasMessageContaining("differs from the index");
		org.assertj.core.api.Assertions.assertThatThrownBy(() -> ShapeRankFieldTsvIndex.parse("shape\trank\n", "F2"))
				.hasMessageContaining("header");
		assertThat(Map.of("GF(2)", "F2", "F3", "F3", "Q", "Q").entrySet())
				.allMatch(m -> ShapeRankFieldTsvIndex.normaliseField(m.getKey()).equals(m.getValue()));
	}
}
