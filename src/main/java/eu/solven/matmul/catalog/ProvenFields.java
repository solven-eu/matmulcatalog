package eu.solven.matmul.catalog;

import java.util.ArrayList;
import java.util.Collection;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.verifiers.Verifier;
import lombok.extern.slf4j.Slf4j;
import tools.jackson.databind.JsonNode;
import tools.jackson.databind.node.ArrayNode;
import tools.jackson.databind.node.ObjectNode;

/**
 * THE field stamp of a scheme being written: given the exact matrices about to be recorded and the
 * writer's claim, the full proven {@code fields} and the exact {@code fields_not}. Every writer that
 * records or rewrites a scheme (explicit or stub) with its matrices in hand goes through here, so a
 * scheme is born with every field its coefficients prove and no later widening pass is needed.
 *
 * <p>Why one function (2026-12-27): {@code writeStub} widened since #114 / #119, but lineage-only
 * rewriters ({@code RestoreStubHashes}, {@code FreezeLineageLeaves}, {@code RepinDanglingLineageRefs}),
 * the explicit {@code SchemeIO.write} and the importers' hard-coded claims carried the old
 * {@code fields} over. A drifted stub is skipped by {@code WidenProvenFields} (its replay is not its
 * hash), so once {@code RestoreStubHashes} repaired it, its under-claim stayed for good:
 * {@code 24x24x28-r8434-943d627} sat at {@code [Q,R,C]} with odd-denominator integer coefficients.</p>
 *
 * <p>Rule (exact rationals, never doubles), {@code claim} being the writer's statement:</p>
 * <ul>
 *   <li><b>characteristic 0</b>: the claim names {@code Z, Q, R} or {@code C} (taken as the premise:
 *       for a lineage-built stub it rests on the composition rules over valid leaves, the same premise
 *       its {@code Q} already rests on; the exact residual on a ⟨28..32⟩ takes minutes), else the exact
 *       residual {@link Verifier#isExactNonCubic} is computed. Valid: {@code Q, R, C}, plus {@code Z}
 *       from integer coefficients and {@code F_p} from denominators coprime to p
 *       ({@link FieldRefutation#provenGivenChar0}). Refuted by the residual: {@code Z, Q, R, C}.</li>
 *   <li><b>F_p</b>, when characteristic 0 is not established: a claimed F_p is the premise; an
 *       unclaimed one is proven or refuted by the exact residual mod p
 *       ({@link Verifier#residualNonCubicFp}) — the residual {@link FieldRefutation#refute} ran anyway
 *       for {@code fields_not}.</li>
 *   <li>Denominators refute {@code Z} (non-integer), {@code F2} (even), {@code F3} (divisible by 3).</li>
 * </ul>
 * <p>The stamped {@code fields} = claim ∪ proven, minus what is refuted (a claim never exceeds the
 * proof: an over-claim is dropped and logged, never silently kept); {@code fields_not} = refuted.
 * A numerical (raw-double) coefficient proves and refutes nothing modular: the claim is kept as is.
 * Non-universe tags of the claim keep their place at the end.</p>
 */
@Slf4j
public final class ProvenFields {

	private ProvenFields() {}

	/** GF(p) samples of the refutation shortcut: a wrong scheme passes each with probability at most 1/2. */
	static final int SPOT_SAMPLES = 40;

	/**
	 * @param fields     to stamp, canonical order ({@link FieldRefutation#UNIVERSE}), then non-universe tags
	 * @param fieldsNot  refuted fields, canonical order, disjoint from {@code fields}
	 * @param overclaims claimed fields the coefficients refute (dropped from {@code fields})
	 */
	public record Stamp(List<String> fields, List<String> fieldsNot, List<String> overclaims) {}

	/** {@link #prove} with the reason for each refuted field: tests and reports. */
	public static Stamp prove(NonCubicBilinearAlgorithm alg, Collection<String> claim) {
		return prove(alg, claim, new LinkedHashMap<>());
	}

	static Stamp prove(NonCubicBilinearAlgorithm alg, Collection<String> claimIn, Map<String, String> why) {
		List<String> claim = claimIn == null ? List.of() : List.copyOf(claimIn);
		FieldRefutation.Denominators d = FieldRefutation.denominators(alg);
		if (d.nonInteger()) why.put("Z", "a coefficient is not an integer");
		if (d.den2()) why.put("F2", "a coefficient's denominator is even");
		if (d.den3()) why.put("F3", "a coefficient's denominator is divisible by 3");
		List<String> proven = new ArrayList<>();
		if (!d.numerical()) {
			boolean char0 = FieldRefutation.claimsChar0(claim);
			if (!char0) {
				// A disagreeing sample mod a large prime is an exact witness that the char-0 residual is
				// nonzero: skip the full exact check, which costs hours on a dense dim-30 scheme.
				char0 = Verifier.spotCheckFpOutcome(alg, Verifier.SPOT_PRIME_CHAR0, 3) != Verifier.SPOT_DISAGREES
						&& Verifier.isExactNonCubic(alg);
				if (!char0) {
					String r = "the exact characteristic-0 residual is nonzero";
					why.putIfAbsent("Z", r);
					for (String f : List.of("Q", "R", "C")) why.put(f, r);
				}
			}
			if (char0) {
				proven.addAll(FieldRefutation.provenGivenChar0(d));
			} else {
				for (int p : new int[] { 2, 3 }) {
					String f = "F" + p;
					if (why.containsKey(f) || claim.contains(f)) continue;
					// Same shortcut mod p: a disagreeing GF(p) sample refutes F_p exactly, in about a second,
					// where the full residual below runs for an hour on a dense dim-30 F3 stub.
					if (Verifier.spotCheckFpOutcome(alg, p, SPOT_SAMPLES) == Verifier.SPOT_DISAGREES) {
						why.put(f, "a random matmul sample mod " + p + " disagrees (exact arithmetic)");
						continue;
					}
					Verifier.FpReduction red = Verifier.residualNonCubicFp(alg, p);
					if (red.exact()) proven.add(f);
					else if (red.representable() && red.wrong() > 0) {
						why.put(f, "the exact residual mod " + p + " is nonzero (" + red.wrong() + " wrong terms)");
					}
				}
			}
		}
		List<String> fields = new ArrayList<>();
		List<String> over = new ArrayList<>();
		for (String f : FieldRefutation.UNIVERSE) {
			boolean refuted = why.containsKey(f);
			if (claim.contains(f) && refuted) over.add(f);
			if (!refuted && (claim.contains(f) || proven.contains(f))) fields.add(f);
		}
		for (String f : claim) {
			if (!FieldRefutation.UNIVERSE.contains(f) && !fields.contains(f)) fields.add(f);
		}
		List<String> fieldsNot = new ArrayList<>();
		for (String f : FieldRefutation.UNIVERSE) if (why.containsKey(f)) fieldsNot.add(f);
		return new Stamp(List.copyOf(fields), List.copyOf(fieldsNot), List.copyOf(over));
	}

	/**
	 * Stamp {@code root} (a scheme JSON about to be written) in place: its own {@code fields} is the
	 * claim, {@code alg} the exact content {@code root} records. {@code fields} is rewritten where it
	 * stands (else inserted after {@code hash}, else after {@code m}), {@code fields_not} right after
	 * it; every other key keeps its place. A stamp with no field (nothing claimed, nothing proven)
	 * leaves {@code root} untouched.
	 *
	 * @param label for the over-claim log line (file name)
	 * @return the stamp applied
	 */
	public static Stamp apply(ObjectNode root, NonCubicBilinearAlgorithm alg, String label) {
		return apply(root, alg, SchemeIO.fieldTags(root), label);
	}

	/** {@link #apply(ObjectNode, NonCubicBilinearAlgorithm, String)} with an explicit {@code claim}. */
	public static Stamp apply(ObjectNode root, NonCubicBilinearAlgorithm alg, Collection<String> claim, String label) {
		Stamp s = prove(alg, claim);
		if (!s.overclaims().isEmpty()) {
			log.warn("{}: claimed {} refuted by its coefficients — dropped (claim was {})", label, s.overclaims(), claim);
		}
		if (s.fields().isEmpty()) return s;
		ArrayNode fa = root.arrayNode();
		s.fields().forEach(fa::add);
		ArrayNode fn = root.arrayNode();
		s.fieldsNot().forEach(fn::add);
		String anchor = root.has("fields") ? "fields" : root.has("hash") ? "hash" : root.has("m") ? "m" : null;
		Map<String, JsonNode> kept = new LinkedHashMap<>();
		root.properties().forEach(e -> kept.put(e.getKey(), e.getValue()));
		root.removeAll();
		boolean placed = false;
		for (Map.Entry<String, JsonNode> e : kept.entrySet()) {
			String k = e.getKey();
			if ("fields".equals(k) || "fields_not".equals(k)) {
				if (!placed) {
					root.set("fields", fa);
					root.set("fields_not", fn);
					placed = true;
				}
				continue;
			}
			root.set(k, e.getValue());
			if (k.equals(anchor) && !placed) {
				root.set("fields", fa);
				root.set("fields_not", fn);
				placed = true;
			}
		}
		if (!placed) {
			root.set("fields", fa);
			root.set("fields_not", fn);
		}
		return s;
	}
}
