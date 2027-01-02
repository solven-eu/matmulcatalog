package eu.solven.matmul.io;

import static org.assertj.core.api.Assertions.assertThat;

import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;

import org.junit.jupiter.api.Tag;
import org.junit.jupiter.api.Test;

import eu.solven.matmul.catalog.FieldAwareLookup;

/**
 * No format one step below a pinned scheme may stand above it in the catalog.
 *
 * <p>Dropping a row, a column or a slice never adds a product, so ⟨n−1,m,p⟩ ≤ ⟨n,m,p⟩. The He 2026
 * pins (2026-11-29) sat for two weeks above 24 formats the catalog still recorded worse - e.g.
 * ⟨16,18,19⟩=3204 under He's ⟨17,18,19⟩=3133 - because nothing projected a pin onto its
 * neighbours. The sync now runs {@code ProjectFmmGaps --pin-neighbours} after pinning; this guard
 * turns a skipped or broken projection step into a failure instead of a silently stale catalog.
 * Index-only (no matrix is replayed), so it stays fast.</p>
 */
@Tag("catalog-iterating")
public class TestPinNeighboursProjected {
	private static final Path SCHEMES = Path.of("src/main/resources/catalog/schemes");

	@Test
	public void no_neighbour_of_a_pin_stands_above_it() {
		List<PinNeighbours.Pin> pins = PinNeighbours.pins(SCHEMES);
		assertThat(pins).as("the catalog holds pinned stubs (He, Sidebottom, Zortex); none found means the scan "
				+ "is blind, not that the catalog is clean").hasSizeGreaterThan(50);
		FieldAwareLookup q = new FieldAwareLookup("Q");
		List<String> stale = new ArrayList<>();
		for (PinNeighbours.Pin pin : pins) {
			for (int[] s : PinNeighbours.below(pin, 1)) {
				int best = q.findRank(s[0], s[1], s[2]);
				if (best > pin.rank()) {
					stale.add(String.format("⟨%d,%d,%d⟩=%d stands above pinned ⟨%d,%d,%d⟩=%d (%s)", s[0], s[1], s[2], best,
							pin.n(), pin.m(), pin.p(), pin.rank(), pin.file().getFileName()));
				}
			}
		}
		assertThat(stale).as("formats one step below a pin, recorded worse than the pin itself: run "
				+ "ProjectFmmGaps --pin-neighbours").isEmpty();
	}

	@Test
	public void neighbours_are_one_axis_steps_sorted_and_never_degenerate() {
		PinNeighbours.Pin pin = new PinNeighbours.Pin(Path.of("x.json"), 2, 18, 19, 500);
		assertThat(PinNeighbours.below(pin, 2)).extracting(java.util.Arrays::toString)
				.containsExactly("[2, 17, 19]", "[2, 16, 19]", "[2, 18, 18]", "[2, 17, 18]")
				.as("⟨1,18,19⟩ would be degenerate (an axis < 2) and is skipped");
		assertThat(PinNeighbours.neighbourFormats(List.of(pin, new PinNeighbours.Pin(Path.of("y.json"), 2, 17, 19, 470)),
				1)).extracting(java.util.Arrays::toString)
				.as("a pinned format is still a target (a neighbour pin may beat it: ⟨4,7,44⟩=863 under "
						+ "⟨4,7,45⟩=860, 2027-01-02); duplicates collapse")
				.containsExactly("[2, 16, 19]", "[2, 17, 19]", "[2, 17, 18]", "[2, 18, 18]");
	}
}
