package eu.solven.matmul.io;

import static org.assertj.core.api.Assertions.assertThat;
import static org.assertj.core.api.Assertions.assertThatThrownBy;

import java.io.ByteArrayOutputStream;
import java.nio.charset.StandardCharsets;
import java.util.zip.GZIPOutputStream;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.verifiers.Verifier;

/**
 * The GF(2) hex-mask layout (MetaFlip's {@code coefficients/*.txt.gz}, issue #70) decodes to a 0/1
 * scheme whose identity holds mod 2 exactly when the certificate does. The fixture is Strassen's
 * ⟨2,2,2⟩:7 with its signs dropped: valid over F₂, wrong over ℤ and mod 3.
 */
public class TestGf2MaskScheme {

	/**
	 * Strassen mod 2 (A, B, C row-major, bit 0 the top-left entry): one product per line, {@code u v w}.
	 * M1 = (a00+a11)(b00+b11) → C00, C11; M2 = (a10+a11) b00 → C10, C11; M3 = a00 (b01+b11) → C01, C11;
	 * M4 = a11 (b00+b10) → C00, C10; M5 = (a00+a01) b11 → C00, C01; M6 = (a00+a10)(b00+b01) → C11;
	 * M7 = (a01+a11)(b10+b11) → C00.
	 */
	public static final String STRASSEN_MOD2 = "9 9 9\nc 1 c\n1 a a\n8 5 5\n3 8 3\n5 3 8\na c 1\n";

	public static byte[] gzip(String text) throws Exception {
		ByteArrayOutputStream bos = new ByteArrayOutputStream();
		try (GZIPOutputStream gz = new GZIPOutputStream(bos)) {
			gz.write(text.getBytes(StandardCharsets.US_ASCII));
		}
		return bos.toByteArray();
	}

	@Test
	public void strassen_masks_decode_to_a_scheme_exact_mod_2_only() throws Exception {
		NonCubicBilinearAlgorithm alg = Gf2MaskScheme.read(STRASSEN_MOD2.getBytes(StandardCharsets.US_ASCII),
				"coefficients/2x2x2.txt");
		assertThat(new int[] { alg.n, alg.m, alg.p, alg.r }).containsExactly(2, 2, 2, 7);
		assertThat(Verifier.residualNonCubicFp(alg, 2).exact()).as("mod 2").isTrue();
		assertThat(Verifier.residualNonCubicFp(alg, 3).exact()).as("the signs are gone: not mod 3").isFalse();
		assertThat(Verifier.passesRandomMatmulSpotCheck(alg)).as("nor over Z").isFalse();
	}

	@Test
	public void the_pin_decoder_reads_the_gzipped_file_by_its_name() throws Exception {
		NonCubicBilinearAlgorithm alg = UpstreamPin.decode(gzip(STRASSEN_MOD2), "coefficients/2x2x2.txt.gz");
		assertThat(alg.r).isEqualTo(7);
		assertThat(Verifier.residualNonCubicFp(alg, 2).exact()).isTrue();
		assertThat(Gf2MaskScheme.matchesPath("coefficients/2x22x29.txt.gz")).isTrue();
		assertThat(Gf2MaskScheme.matchesPath("schemes/2x22x29_m899_Q.json.gz")).isFalse();
	}

	@Test
	public void a_corrupted_mask_fails_the_mod_2_identity() throws Exception {
		// M7's output moved from C00 to C01: still well formed, no longer a certificate.
		String corrupted = STRASSEN_MOD2.replace("a c 1\n", "a c 2\n");
		NonCubicBilinearAlgorithm alg = Gf2MaskScheme.read(corrupted.getBytes(StandardCharsets.US_ASCII), 2, 2, 2);
		assertThat(Verifier.residualNonCubicFp(alg, 2).exact()).isFalse();
	}

	@Test
	public void malformed_lines_are_refused_not_read_as_zero() {
		byte[] wide = "10 1 1\n".getBytes(StandardCharsets.US_ASCII); // bit 4 of a 2x2 A
		assertThatThrownBy(() -> Gf2MaskScheme.read(wide, 2, 2, 2)).hasMessageContaining("outside its 4 entries");
		byte[] zero = "0 1 1\n".getBytes(StandardCharsets.US_ASCII);
		assertThatThrownBy(() -> Gf2MaskScheme.read(zero, 2, 2, 2)).hasMessageContaining("is zero");
		byte[] two = "1 1\n".getBytes(StandardCharsets.US_ASCII);
		assertThatThrownBy(() -> Gf2MaskScheme.read(two, 2, 2, 2)).hasMessageContaining("three hex masks");
		byte[] upper = "A 1 1\n".getBytes(StandardCharsets.US_ASCII);
		assertThatThrownBy(() -> Gf2MaskScheme.read(upper, 2, 2, 2)).hasMessageContaining("lowercase hex");
		assertThatThrownBy(() -> Gf2MaskScheme.read(new byte[0], "x/2x2x2.txt")).hasMessageContaining("no product");
		assertThatThrownBy(() -> Gf2MaskScheme.read(STRASSEN_MOD2.getBytes(StandardCharsets.US_ASCII), "masks.txt"))
				.hasMessageContaining("{n}x{m}x{p}");
	}

	/** Non-square, to pin the bit conventions: ⟨1,2,3⟩ naive, u bit j, v bit j·3+k, w bit k. */
	@Test
	public void bit_order_is_row_major_for_a_b_and_c() throws Exception {
		StringBuilder sb = new StringBuilder();
		for (int j = 0; j < 2; j++) {
			for (int k = 0; k < 3; k++) {
				sb.append(Integer.toHexString(1 << j)).append(' ').append(Integer.toHexString(1 << (j * 3 + k)))
						.append(' ').append(Integer.toHexString(1 << k)).append('\n');
			}
		}
		NonCubicBilinearAlgorithm alg = Gf2MaskScheme.read(sb.toString().getBytes(StandardCharsets.US_ASCII), 1, 2, 3);
		assertThat(alg.r).isEqualTo(6);
		assertThat(Verifier.isExactNonCubic(alg)).as("the naive scheme holds over Z").isTrue();
	}
}
