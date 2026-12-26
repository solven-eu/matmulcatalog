package eu.solven.matmul.io;

import static org.assertj.core.api.Assertions.assertThat;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import java.util.stream.Collectors;
import java.util.stream.Stream;

import eu.solven.matmul.catalog.SchemeIO;
import org.junit.jupiter.api.Assumptions;
import org.junit.jupiter.api.Test;
import tools.jackson.databind.JsonNode;

/**
 * Offline: every {@code Upstream(...)} pin in the committed catalog can be replayed in principle — it
 * parses as a pin (40-hex commit, never a branch; 64-hex sha256; class ZT|Z|Q), names a repository
 * of {@code references/catalogs/upstream-repositories.json} with a {@code solven-eu} mirror (the
 * fallback replay and {@code scripts/sync-upstream-mirrors.sh} need one), and resolves to a
 * publisher whose licence is known (what the replay snapshot's bundle decides on). A pin stub also
 * carries what makes it checkable: format, rank, fields consistent with its class, and the 64-hex
 * content hash a replay is compared to.
 *
 * <p>Before this, a malformed atom ({@code commit=main}, a truncated sha) only failed when someone
 * replayed that stub, and an unregistered repository only drew a warning in the mirror script. The
 * network half (the bytes really are served) is {@code TestPinReplayColdCache} and the monthly
 * {@code docs.verify.ReplaySnapshot}.</p>
 */
class TestCatalogPinsWellFormed {
	static final Path SCHEMES = Path.of("src/main/resources/catalog/schemes");
	/**
	 * Anything that looks like a pin atom, well-formed or not: one pin at a time. Not greedy across
	 * parentheses: the display strings ({@code lineage_str}, {@code lineage_compact}) hold several pins
	 * in one string ({@code Upstream(…), OrientAs(Upstream(…), ⟨…⟩)}), which a greedy match glued into
	 * one "malformed pin" (2026-12-25, the ⟨3..5,m,n⟩ sweep stubs).
	 */
	static final Pattern ANY_PIN = Pattern.compile("Upstream\\([^()\"]*\\)");
	/** Pin stubs are a few KB; explicit files (MBs) never hold a pin, so skip reading them. */
	static final long MAX_STUB_BYTES = 256 * 1024;

	@Test
	void every_pin_in_the_catalog_is_well_formed_registered_and_mirrored() throws Exception {
		Assumptions.assumeTrue(Files.isDirectory(SCHEMES), "catalog submodule not checked out");
		UpstreamRepositoryRegistry.Registry registry = UpstreamRepositoryRegistry.get();
		List<Path> files;
		try (Stream<Path> s = Files.walk(SCHEMES)) {
			files = s.filter(p -> p.toString().endsWith(".json")).collect(Collectors.toList());
		}
		List<String> problems = new ArrayList<>();
		int pins = 0, pinStubs = 0;
		for (Path f : files) {
			if (Files.size(f) > MAX_STUB_BYTES) continue;
			String text = Files.readString(f);
			if (!text.contains("Upstream(")) continue;
			String name = SCHEMES.relativize(f).toString();
			Matcher m = ANY_PIN.matcher(text);
			while (m.find()) {
				String ref = m.group();
				pins++;
				var pin = UpstreamPin.parse(ref);
				if (pin.isEmpty()) {
					problems.add(name + ": malformed pin " + ref);
					continue;
				}
				var entry = registry.byRepo(pin.get().repo());
				if (entry.isEmpty()) {
					problems.add(name + ": repository not in the registry: " + pin.get().repo());
					continue;
				}
				if (entry.get().mirror() == null || !entry.get().mirror().startsWith("solven-eu/")) {
					problems.add(name + ": no solven-eu mirror for " + pin.get().repo());
				}
				var publisher = registry.publisherOf(pin.get());
				if (publisher.isEmpty()) {
					problems.add(name + ": no registry entry publishes " + pin.get().path() + " (licence unknown)");
				}
			}
			JsonNode root = SchemeIO.parseJson(f.toFile());
			var stubPin = UpstreamPinStubs.pinOf(root);
			if (stubPin.isEmpty()) continue;
			pinStubs++;
			String hash = SchemeIO.readHash(root);
			if (hash == null || !hash.matches("[0-9a-f]{64}")) problems.add(name + ": pin stub without a 64-hex hash");
			JsonNode n = root.get("n");
			if (n == null || !n.isArray() || n.size() != 3 || root.path("m").asInt(-1) <= 0) {
				problems.add(name + ": pin stub without format/rank");
			}
			List<String> fields = SchemeIO.fieldTags(root);
			String cls = stubPin.get().cls();
			boolean consistent;
			if (cls.equals("F2")) {
				// A GF(2)-only certificate (#104): valid mod 2, and no characteristic-0 claim.
				consistent = fields.contains("F2") && fields.stream().noneMatch(List.of("Z", "Q", "R", "C")::contains);
			} else {
				consistent = fields.contains("Z") == !cls.equals("Q");
			}
			if (fields.isEmpty() || !consistent) {
				problems.add(name + ": fields " + fields + " contradict the pin class " + stubPin.get().cls());
			}
		}
		assertThat(problems).as("%d pin(s) in %d pin stub(s) checked", pins, pinStubs).isEmpty();
		assertThat(pinStubs).as("the catalog holds pin stubs since 2026-12-22 (a walk that sees none is blind)")
				.isGreaterThan(1000);
	}
}
