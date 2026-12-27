package eu.solven.matmul.io;

import static org.assertj.core.api.Assertions.assertThat;

import java.nio.file.Files;
import java.nio.file.Path;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

/**
 * A GF(2) pin ({@code class=F2}, issue #70) is no ℚ bound: {@link PinNeighbours} (and with it
 * {@code TestPinNeighboursProjected} and the sync's projection step) must not compare it with the ℚ
 * catalog, or every char-0 neighbour would read as stale below MetaFlip's F₂ ranks.
 */
public class TestPinNeighboursCharacteristic {
	private static final String C = "0123456789abcdef0123456789abcdef01234567";

	private static void stub(Path dir, String name, String cls, int n, int m, int p, int r) throws Exception {
		stub(dir, name, cls, n, m, p, r, null);
	}

	private static void stub(Path dir, String name, String cls, int n, int m, int p, int r, String fields)
			throws Exception {
		String ref = "Upstream(repo=a/b,class=" + cls + ",commit=" + C + ",path=x,sha256=" + "0".repeat(64) + ")";
		Files.writeString(dir.resolve(name), "{\n  \"lineage\": {\"op\": \"Atom\", \"ref\": \"" + ref + "\"},\n  \"n\": [" + n
				+ ", " + m + ", " + p + "],\n  \"m\": " + r + ",\n"
				+ (fields == null ? "" : "  \"fields\": [\n    " + fields + "\n  ],\n")
				+ "  \"scheme_type\": \"stub\"\n}\n");
	}

	@Test
	public void f2_pins_are_not_neighbour_sources(@TempDir Path root) throws Exception {
		stub(root, "q.json", "Q", 2, 22, 29, 899);
		stub(root, "f2.json", "F2", 3, 17, 24, 903);
		assertThat(PinNeighbours.pins(root)).extracting(PinNeighbours.Pin::rank).containsExactly(899);
	}

	/**
	 * The F₂ closure's pin list (2026-12-26): every pin whose {@code fields[]} names F2 — the GF(2)
	 * certificates and the char-0 pins that reduce mod 2 — and none that does not (a ℚ pin with an
	 * even denominator bounds nothing over F₂).
	 */
	@Test
	public void f2_pins_are_the_f2_neighbour_sources(@TempDir Path root) throws Exception {
		stub(root, "q-even.json", "Q", 2, 22, 29, 899, "\"Q\",\n    \"R\",\n    \"C\"");
		stub(root, "q-odd.json", "Q", 2, 14, 17, 342, "\"F2\",\n    \"Q\",\n    \"R\",\n    \"C\"");
		stub(root, "f2.json", "F2", 3, 17, 24, 903, "\"F2\"");
		assertThat(PinNeighbours.pins(root, "F2")).extracting(PinNeighbours.Pin::rank)
				.containsExactlyInAnyOrder(342, 903);
		assertThat(PinNeighbours.pins(root, "Q")).extracting(PinNeighbours.Pin::rank)
				.containsExactlyInAnyOrder(899, 342);
	}
}
