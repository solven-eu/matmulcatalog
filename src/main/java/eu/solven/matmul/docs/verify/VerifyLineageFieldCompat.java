package eu.solven.matmul.docs.verify;

import java.nio.file.Path;
import java.util.List;
import java.util.Optional;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.algebra.Field;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.FieldRefutation;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.search.LineageReplayer;

import tools.jackson.databind.JsonNode;

/**
 * CI guard: a derived scheme must not declare a characteristic-0 field
 * <i>narrower</i> than the field its lineage atoms can actually support — a
 * <b>lightweight, no-dense-materialization</b> check.
 *
 * <h3>The bug this catches</h3>
 * <p>The derived ⟨3,3,8⟩=55 stub declared {@code [Z,Q,R]} (claiming <b>Z</b>)
 * while it is built by concatenating an alphatensor ⟨3,3,2⟩ (Z) with the
 * <b>Q-only</b> {@code smirnov13} ⟨3,3,6⟩ (which holds {@code 1/8}
 * coefficients). The composed scheme lives in the smallest field containing
 * both leaves — Q, not Z — so the Z claim is false. Nothing checked this:
 * {@code VerifyAllSchemes} only verifies the bilinear <i>identity</i>, which
 * holds over every characteristic-0 field regardless of whether the
 * coefficients are integers, so it can never disprove a bogus Z.</p>
 *
 * <h3>What it checks (and what it deliberately does NOT)</h3>
 * <p>For every scheme carrying a {@code lineage}, we infer the char-0
 * <i>floor</i> from the atoms via
 * {@link FieldAwareLookup#inferFieldFromLineage} (pure metadata — it reads the
 * leaves' own {@code fields[]}, never materializes a tensor) and assert that
 * the scheme declares no char-0 field strictly below that floor
 * ({@code Z < Q < R < C}).</p>
 *
 * <p>F₂/F₃ membership is <b>intentionally excluded</b>: it is a coefficient
 * mod-p representability fact, not derivable from the lineage (a Q leaf with
 * denominators coprime to 3 still reduces into F₃). Those are validated from
 * content by {@code BackfillMissingFields}/{@code SanityCatalogMigration}, not
 * here. We also skip schemes whose lineage field is "unknown" (an unresolved
 * leaf) or finite-only — this check is purely about the char-0 over-claim.</p>
 *
 * <p>This class is a LIBRARY — the CLI lives in {@code VerifySchemes}
 * ({@code --check=lineage}). {@link #check} is the reusable per-scheme predicate.</p>
 */
public final class VerifyLineageFieldCompat {
	private VerifyLineageFieldCompat() {}

	/** A char-0 over-claim: {@code declared} names a field narrower than the lineage {@code floor}. */
	public record Violation(Path file, String declaredNarrowest, String floor, String lineage) {
		@Override public String toString() {
			return file.getFileName() + ": declares " + declaredNarrowest
					+ " but lineage floor is " + floor + "  [" + lineage + "]";
		}
	}

	/**
	 * Returns a {@link Violation} iff {@code root}'s declared {@code fields[]}
	 * names a characteristic-0 field strictly narrower than what its lineage
	 * atoms support. Empty for atoms (no lineage), unknown-leaf lineages, and
	 * finite-field floors, and when the scheme's own coefficients prove the declared field
	 * ({@link #contentProves}). Pure metadata for every scheme that passes the floor; only a
	 * suspect is read (explicit) or replayed (stub).
	 */
	public static Optional<Violation> check(Path file, JsonNode root, FieldAwareLookup lookup) {
		Optional<Lineage.Node> lin = SchemeIO.readLineage(root);
		if (lin.isEmpty()) return Optional.empty();
		Optional<Field> inferred = lookup.inferFieldFromLineage(lin.get()).field();
		if (inferred.isEmpty() || !isChar0(inferred.get())) return Optional.empty();
		int floor = char0Rank(inferred.get());

		// Narrowest char-0 field the scheme actually declares.
		List<String> declared = SchemeIO.fieldTags(root);
		Field narrowest = null;
		for (String tag : declared) {
			Field d = parseChar0(tag);
			if (d != null && (narrowest == null || char0Rank(d) < char0Rank(narrowest))) {
				narrowest = d;
			}
		}
		if (narrowest == null) return Optional.empty();  // declares no char-0 field at all
		if (char0Rank(narrowest) < floor && !contentProves(file, root, narrowest, lookup)) {
			String lstr = root.has("lineage_compact") ? root.get("lineage_compact").asString()
					: root.has("lineage_str") ? root.get("lineage_str").asString() : "lineage";
			return Optional.of(new Violation(file, narrowest.name(), inferred.get().name(), lstr));
		}
		return Optional.empty();
	}

	/**
	 * A scheme whose own coefficients establish {@code declared} is not an over-claim, whatever its
	 * lineage resolves to today: a bare-shape leaf follows the catalog-best, so a lineage written
	 * over an integer parent reads as "Q floor" once a rational scheme becomes that shape's best
	 * (2026-12-20: ⟨2,7,8⟩:91, cut from an integer ⟨2,7,9⟩ before a Q-only ⟨2,7,9⟩ was imported),
	 * and a serendipitous product's second factor is classified by its bare shape. The coefficients
	 * are ground truth, as in {@code RestampLineageOverclaims}. Only reached when a violation is
	 * otherwise found, so the cost is paid on the rare suspect file.
	 *
	 * <p>Only {@code Z} can be proven this way, and the proof is exact: the floor itself says the
	 * composition is valid over Q (every atom is), and integer coefficients turn that identity into
	 * one over Z ({@link FieldRefutation#provenGivenChar0}). The coefficients are the file's own
	 * matrices or, for a stub, its lineage replayed — accepted only when the replay reproduces the
	 * recorded rank and content hash (a stub whose lineage has moved replays another scheme, and
	 * proves nothing about the record). Until 2026-12-26 stubs were refused outright, which held
	 * back 9 stubs whose replays are integer (e.g. ⟨16,17,30⟩:4668, ⟨3,15,30⟩:1000) and forced stub
	 * writers to cap their claim at the leaves' floor.</p>
	 */
	static boolean contentProves(Path file, JsonNode root, Field declared, FieldAwareLookup lookup) {
		if (declared != Field.Z) return false;
		try {
			NonCubicBilinearAlgorithm alg;
			if (SchemeIO.isStub(root)) {
				if (file == null || lookup == null) return false;
				alg = replayerFor(lookup).replayFromFile(file.toFile());
				String hash = SchemeIO.readHash(root);
				if (alg.r != root.path("m").asInt(-1) || hash == null || hash.isEmpty()
						|| !hash.equals(SchemeIO.contentHash(alg))) {
					return false;
				}
			} else if (root.has("u") || root.has("u_sparse")) {
				alg = SchemeIO.isReduced(root) ? SchemeIO.readReduced(root) : SchemeIO.read(root);
			} else {
				return false;
			}
			// Exact denominators (never doubles). That the matrices compute matmul is the floor's
			// premise here; for explicit matrices the coefficients / full checks also judge it.
			return FieldRefutation.provenGivenChar0(FieldRefutation.denominators(alg)).contains("Z");
		} catch (RuntimeException | java.io.IOException e) {
			return false;
		}
	}

	private static volatile FieldAwareLookup replayerLookup;
	private static volatile LineageReplayer replayer;

	/** One replayer per lookup (thread-safe: its replay descent is thread-local). */
	private static LineageReplayer replayerFor(FieldAwareLookup lookup) {
		if (replayer == null || replayerLookup != lookup) {
			synchronized (VerifyLineageFieldCompat.class) {
				if (replayer == null || replayerLookup != lookup) {
					replayer = LineageReplayer.withDefaultPool(lookup);
					replayerLookup = lookup;
				}
			}
		}
		return replayer;
	}

	/**
	 * {@code fields} without the characteristic-0 tags strictly narrower than the floor the
	 * lineage's atoms support — what a <em>stub</em> writer must stamp so that {@link #check}
	 * holds for the file it writes. F₂ / F₃ are left as given (not a lineage fact).
	 *
	 * <p>A stub's replay can have integer coefficients while one of its atoms declares only
	 * {@code Q} (an under-claiming parent, or a Q base whose rational part cancels). Stamping
	 * {@code Z} from those coefficients then contradicts the lineage — the claim would not be
	 * what the atoms prove. Two writers did exactly that until 2026-11-25
	 * ({@code MaterialiseSubstitutionProjections}: fields from the built coefficients;
	 * {@code RestampStubRanks}: the old stub's fields kept while its bare-shape leaves had moved
	 * to newly imported Q-only bases) and the PR's catalog verification refused four stubs.</p>
	 *
	 * <p>Since 2026-12-26 {@link #check} accepts a {@code Z} the stub's own replayed coefficients
	 * prove, and {@code SchemeIO.writeStub} adds it back at birth when they do
	 * ({@code SchemeIO.withCoefficientProvenFields}): this cap now only removes a {@code Z} nothing
	 * proves (an old claim carried over a lineage whose leaves moved), never one the coefficients
	 * establish.</p>
	 */
	public static List<String> cappedAtLineageFloor(List<String> fields, Lineage.Node lineage,
			FieldAwareLookup lookup) {
		Optional<Field> inferred = lookup.inferFieldFromLineage(lineage).field();
		if (inferred.isEmpty() || !isChar0(inferred.get())) return fields;
		int floor = char0Rank(inferred.get());
		List<String> out = new java.util.ArrayList<>();
		for (String tag : fields) {
			Field f = parseChar0(tag);
			if (f == null || char0Rank(f) >= floor) out.add(tag);
		}
		return out;
	}

	private static boolean isChar0(Field f) {
		return f == Field.Z || f == Field.Q || f == Field.R || f == Field.C;
	}

	private static Field parseChar0(String tag) {
		return switch (tag) {
			case "Z" -> Field.Z;
			case "Q" -> Field.Q;
			case "R" -> Field.R;
			case "C" -> Field.C;
			default -> null;  // F2 / F3 are not part of the char-0 floor check
		};
	}

	private static int char0Rank(Field f) {
		return switch (f) {
			case Z -> 0;
			case Q -> 1;
			case R -> 2;
			case C -> 3;
			default -> -1;
		};
	}
}
