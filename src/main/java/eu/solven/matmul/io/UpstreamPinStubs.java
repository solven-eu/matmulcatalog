package eu.solven.matmul.io;

import java.io.IOException;
import java.nio.file.Files;
import java.util.Optional;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.SchemeIO;
import tools.jackson.databind.JsonNode;

/**
 * Decoding a <em>pin stub</em> — a stub whose whole lineage is one {@code Upstream(...)} atom — into
 * its matrices. Such a stub is explicit content stored upstream, so every reader that wants matrices
 * ({@link SchemeIO#read(JsonNode)}, the catalog lookup) gets them: turning a copy into a pin must never
 * remove a scheme from a search's view.
 *
 * <p>{@code -Dmatmul.lookup.pins}: {@code fetch} (default) reads the local cache, else downloads at the
 * pinned commit ({@link UpstreamPin#build}); {@code cached} decodes only what the cache holds; {@code off}
 * gives pin stubs no matrices, the behaviour before 2026-12-22. An undecoded pin stub is never served
 * as a derived stub (whose lineage the lookup replays since 2026-12-25): its lineage is the
 * {@code Upstream(...)} atom itself, so "replaying" it would download it all the same.</p>
 */
public final class UpstreamPinStubs {
	private static final org.slf4j.Logger LOG = org.slf4j.LoggerFactory.getLogger(UpstreamPinStubs.class);

	private UpstreamPinStubs() {}

	public static String mode() {
		return System.getProperty("matmul.lookup.pins", "fetch");
	}

	/** The pin a stub's lineage names, if its lineage is exactly one {@code Upstream(...)} atom. */
	public static Optional<UpstreamPin> pinOf(JsonNode root) {
		if (!SchemeIO.isStub(root)) return Optional.empty();
		Optional<Lineage.Node> lin = SchemeIO.readLineage(root);
		if (lin.isEmpty() || !(lin.get() instanceof Lineage.Atom a)) return Optional.empty();
		return UpstreamPin.parse(a.ref());
	}

	/** The matrices of a pin stub, or empty (not a pin stub, mode off/cached-miss, or undecodable). */
	public static Optional<NonCubicBilinearAlgorithm> decode(JsonNode root) {
		if ("off".equals(mode())) return Optional.empty();
		Optional<UpstreamPin> pin = pinOf(root);
		if (pin.isEmpty()) return Optional.empty();
		return decode(pin.get());
	}

	/**
	 * The matrices of {@code pin} under the lookup's pin mode ({@link #mode()}), or empty. Served from
	 * {@link UpstreamPin#buildCached}: one shared instance per sha256, never a copy.
	 */
	public static Optional<NonCubicBilinearAlgorithm> decode(UpstreamPin pin) {
		String mode = mode();
		if ("off".equals(mode)) return Optional.empty();
		if ("cached".equals(mode) && !Files.isRegularFile(UpstreamPin.cacheDir().resolve(pin.sha256()))) {
			return Optional.empty();
		}
		try {
			return Optional.of(pin.buildCached());
		} catch (IOException | RuntimeException e) {
			LOG.warn("pin stub not decodable ({}): {}", pin.ref(), e.toString());
			return Optional.empty();
		}
	}
}
