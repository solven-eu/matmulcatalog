package eu.solven.matmul.docs;

import static org.assertj.core.api.Assertions.assertThat;

import org.junit.jupiter.api.BeforeAll;
import org.junit.jupiter.api.Test;

import eu.solven.matmul.catalog.FieldAwareLookup;

/**
 * Guards the 2026-12-22 silent report bug: {@code SchemeSweep --mode=materialize} measured
 * each WIN against {@code lookup.find(…)}, which skips derived stubs. A shape the catalog
 * holds only as stubs printed "—" as its incumbent (48 of the 100 ⟨4,m,n⟩ wins), and a
 * shape with both an explicit file and a better stub printed the explicit file's rank, so
 * the reported gain was overstated (⟨4,27,27⟩: "1876" instead of the stub 1852 beaten).
 */
public class TestSchemeSweepBaseline {

	private static FieldAwareLookup lookup;

	@BeforeAll
	static void setUp() {
		lookup = new FieldAwareLookup("Q");
	}

	/** ⟨4,25,29⟩ is held only by derived stubs (1838 before the sweep, 1834 after). */
	@Test
	void stub_only_shape_has_a_catalog_baseline() {
		int naive = 4 * 25 * 29;
		assertThat(SchemeSweep.catalogBaseline(lookup, 4, 25, 29)).isPositive().isLessThanOrEqualTo(1838).isLessThan(naive);
	}

	/** The baseline is orientation-free: any axis permutation reads the same incumbent. */
	@Test
	void baseline_is_permutation_invariant() {
		int canonical = SchemeSweep.catalogBaseline(lookup, 4, 25, 29);
		assertThat(SchemeSweep.catalogBaseline(lookup, 29, 4, 25)).isEqualTo(canonical);
		assertThat(SchemeSweep.catalogBaseline(lookup, 25, 29, 4)).isEqualTo(canonical);
	}
}
