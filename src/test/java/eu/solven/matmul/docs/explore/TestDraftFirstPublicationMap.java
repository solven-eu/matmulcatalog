package eu.solven.matmul.docs.explore;

import static org.assertj.core.api.Assertions.assertThat;

import java.time.LocalDate;
import java.util.List;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.docs.explore.DraftFirstPublicationMap.Claim;
import eu.solven.matmul.docs.explore.DraftFirstPublicationMap.Party;
import eu.solven.matmul.docs.explore.DraftFirstPublicationMap.Verdict;

/**
 * The verdict logic of the {@link DraftFirstPublicationMap} draft must never credit more than its
 * evidence proves: a party is "first" only when its latest possible date precedes every rival's
 * earliest.
 */
public class TestDraftFirstPublicationMap {

	static final LocalDate MIN = DraftFirstPublicationMap.MIN;

	static Claim dated(String party, int rank, String date) {
		LocalDate d = LocalDate.parse(date);
		return new Claim(party, party, rank, d, d, "dated", "test");
	}

	static Claim noLaterThan(String party, int rank, String date) {
		return new Claim(party, party, rank, MIN, LocalDate.parse(date), "no-later-than", "test");
	}

	static Claim year(String party, int rank, int y) {
		return new Claim(party, party, rank, LocalDate.of(y, 1, 1), LocalDate.of(y, 12, 31), "year", "test");
	}

	@Test
	public void an_earlier_dated_claim_is_first() {
		Verdict v = DraftFirstPublicationMap.verdict("2x3x4",
				List.of(dated("matmulcatalog", 20, "2026-09-30"), dated("cloudroom", 20, "2026-10-08")), 20, true);
		assertThat(v.first()).isEqualTo("matmulcatalog");
		assertThat(v.derivedHere()).isTrue();
	}

	/** A snapshot only bounds a publication from above: against a later date, nothing is decided. */
	@Test
	public void a_snapshot_bound_against_a_later_date_is_undetermined() {
		Verdict v = DraftFirstPublicationMap.verdict("2x3x4",
				List.of(dated("matmulcatalog", 20, "2026-09-30"), noLaterThan("fmm-lille", 20, "2026-11-01")), 20,
				true);
		assertThat(v.status()).isEqualTo("undetermined");
		assertThat(v.candidates()).extracting(Party::party).containsExactlyInAnyOrder("matmulcatalog", "fmm-lille");
	}

	@Test
	public void a_snapshot_bound_before_a_dated_claim_is_first() {
		Verdict v = DraftFirstPublicationMap.verdict("2x3x4",
				List.of(noLaterThan("fmm-lille", 20, "2026-06-16"), dated("matmulcatalog", 20, "2026-09-30")), 20,
				true);
		assertThat(v.first()).isEqualTo("fmm-lille");
	}

	@Test
	public void claims_of_one_party_intersect() {
		List<Party> ps = DraftFirstPublicationMap
				.parties(List.of(year("perminov", 20, 2026), noLaterThan("perminov", 20, "2026-06-16")));
		assertThat(ps).hasSize(1);
		assertThat(ps.get(0).earliest()).isEqualTo(LocalDate.of(2026, 1, 1));
		assertThat(ps.get(0).latest()).isEqualTo(LocalDate.of(2026, 6, 16));
	}

	@Test
	public void only_the_best_rank_counts() {
		Verdict v = DraftFirstPublicationMap.verdict("2x3x4",
				List.of(year("laderman", 21, 1976), dated("matmulcatalog", 20, "2026-09-30")), 20, true);
		assertThat(v.rank()).isEqualTo(20);
		assertThat(v.first()).isEqualTo("matmulcatalog");
	}

	@Test
	public void formula_descriptions_are_fmm_lille_and_projects_meet_their_authors() {
		assertThat(DraftFirstPublicationMap.partyKey("(⟨3×4×3:29⟩ - 4) ⊗ ⟨3×4×7:63⟩+2⟨6×4×7:123⟩"))
				.isEqualTo(DraftFirstPublicationMap.FMM);
		assertThat(DraftFirstPublicationMap.partyKey("Sidebottom 2026")).isEqualTo("sidebottom");
		assertThat(DraftFirstPublicationMap.partyKey("AlphaEvolve 2025"))
				.isEqualTo(DraftFirstPublicationMap.partyKey("Novikov et ali (AlphaEvolve 2025)"));
	}

	@Test
	public void an_arxiv_identifier_dates_its_month() {
		assertThat(DraftFirstPublicationMap.arxivMonth("https://arxiv.org/abs/2606.02480"))
				.containsExactly(LocalDate.of(2026, 6, 1), LocalDate.of(2026, 6, 30));
		assertThat(DraftFirstPublicationMap.arxivMonth("https://example.org/x")).isNull();
	}
}
