package eu.solven.matmul.io;

import static org.assertj.core.api.Assertions.assertThat;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.io.FmmPageConstruction.Kind;
import eu.solven.matmul.io.FmmPageConstruction.Parsed;
import eu.solven.matmul.io.FmmPageConstruction.Term;

/**
 * The FMM-Lille page phrase parser, on the "Algorithm definition" sections of real pages saved on
 * 2026-12-25 ({@code src/test/resources/fmm-pages/}). The kind decides whether an import's rank is
 * credited to a construction ({@code discovery:false}) or left to a cited publication, so a wording the
 * parser does not know must never read as a construction.
 */
class TestFmmPageConstruction {

	static Parsed page(String shape) throws Exception {
		return FmmPageConstruction
				.parse(Files.readString(Path.of("src/test/resources/fmm-pages/" + shape + "-definition.html"),
						StandardCharsets.UTF_8));
	}

	@Test
	void kronecker_10x10x10_is_strassen_times_5x5x5_93() throws Exception {
		Parsed p = page("10x10x10");
		assertThat(p.subject()).isEqualTo(new Term(10, 10, 10, 651));
		assertThat(p.kind()).isEqualTo(Kind.KRONECKER);
		assertThat(p.terms()).containsExactly(new Term(2, 2, 2, 7), new Term(5, 5, 5, 93));
		assertThat(p.expression()).isEqualTo("⟨2,2,2⟩:7 ⊗ ⟨5,5,5⟩:93");
	}

	@Test
	void decomposition_is_the_right_hand_side_only() throws Exception {
		Parsed p = page("2x4x9");
		assertThat(p.subject()).isEqualTo(new Term(2, 4, 9, 58));
		assertThat(p.kind()).isEqualTo(Kind.DECOMPOSITION);
		// The subject repeated before '=' and the trace identity that follows are not terms.
		assertThat(p.terms()).containsExactly(new Term(2, 4, 4, 26), new Term(2, 4, 5, 32));
		assertThat(p.expression()).isEqualTo("⟨2,4,4⟩:26 + ⟨2,4,5⟩:32");
	}

	@Test
	void serendipitous_product_keeps_its_multipliers() throws Exception {
		Parsed p = page("10x12x15");
		assertThat(p.kind()).isEqualTo(Kind.SERENDIPITOUS);
		assertThat(p.terms()).containsExactly(new Term(5, 4, 5, 76), new Term(2, 3, 3, 15), new Term(4, 3, 3, 29));
		assertThat(p.expression()).contains("- 36").contains("⊗").contains("+18");
	}

	@Test
	void a_cited_scheme_is_not_a_construction() throws Exception {
		Parsed p = page("2x2x2");
		assertThat(p.subject()).isEqualTo(new Term(2, 2, 2, 7));
		assertThat(p.kind()).isEqualTo(Kind.REFERENCE);
		assertThat(p.kind().isConstruction()).isFalse();
		assertThat(p.terms()).isEmpty();
	}

	@Test
	void an_unknown_wording_is_never_a_construction() {
		assertThat(FmmPageConstruction.parse("<html><body>maintenance</body></html>").kind())
				.isEqualTo(Kind.UNKNOWN);
		assertThat(FmmPageConstruction.parse("").kind().isConstruction()).isFalse();
	}
}
