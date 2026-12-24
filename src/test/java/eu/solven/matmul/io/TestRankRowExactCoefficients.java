package eu.solven.matmul.io;

import static org.assertj.core.api.Assertions.assertThat;

import java.math.BigInteger;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.Rational;
import tools.jackson.databind.ObjectMapper;

/**
 * Issue #71: MetaFlip's ⟨2,22,29⟩:899 holds the integer 28122838867568768006441592367887385321079,
 * which a {@code double} turns into 28122838867568767206895275250528737558528. The rank-row reader
 * must keep integers of any size, and fractions, exact.
 */
public class TestRankRowExactCoefficients {

	private static final ObjectMapper JSON = new ObjectMapper();

	@Test
	public void a_41_digit_integer_survives() throws Exception {
		String big = "28122838867568768006441592367887385321079";
		Rational q = RankRowSchemeJson.coefficient(JSON.readTree(big));
		assertThat(q).isEqualTo(new Rational(new BigInteger(big), BigInteger.ONE));
		assertThat(RankRowSchemeJson.coefficient(JSON.readTree("\"" + big + "\"")).num()).isEqualTo(new BigInteger(big));
	}

	@Test
	public void fractions_stay_fractions() throws Exception {
		assertThat(RankRowSchemeJson.coefficient(JSON.readTree("\"-5/6\""))).isEqualTo(Rational.of(-5, 6));
		assertThat(RankRowSchemeJson.coefficient(JSON.readTree("\"2125597/3226944\"")))
				.isEqualTo(Rational.of(2125597, 3226944));
	}

	@Test
	public void a_double_literal_of_he_s_fraction_is_recovered_exactly() {
		// the loose 10⁶ rationaliser alone reads this as 447082/678731
		assertThat(Rational.ofDouble(2125597.0 / 3226944)).isEqualTo(Rational.of(2125597, 3226944));
	}
}
