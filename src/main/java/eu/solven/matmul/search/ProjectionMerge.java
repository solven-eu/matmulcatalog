package eu.solven.matmul.search;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.algebra.Field;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.recombination.Recombination;
import eu.solven.matmul.recombination.SharedFactorMerge;

/**
 * Free merges after a projection: the closure's projection operators ({@code Project}, {@code SubstProject})
 * price a candidate after {@link SharedFactorMerge} has merged the products that coincide or share a factor.
 *
 * <p>Why: restricting a parent to fewer rows zeroes coordinates, and two products that differed only on a
 * dropped row then read the same factor. The kin-row full pass (2026-12-31) found most of its 26,262 saved
 * products that way on stubs the closure had written, because the closure never merged after projecting.
 * Pricing inside the engine lets a projection that only wins after its merges be found by the sweep itself,
 * and lets later compositions stand on the merged rank.</p>
 *
 * <p>The merge runs in the sweep's characteristic: exact ℚ for the characteristic-0 fields, {@code GF(2)} /
 * {@code GF(3)} for F₂ / F₃ (the only pass an F₂-only scheme admits; the layers record {@code mod}). Over
 * {@code Z} a merge whose result leaves the integers is dropped (the candidate keeps its unmerged rank). The
 * merge is a greedy pass, so the rank is an upper bound, as every closure rank is.</p>
 *
 * <p>Switches: {@code -Dmatmul.projection.merge=false} restores the old pricing;
 * {@code -Dmatmul.projection.mergeSlackPct=N} (default 2) widens the projection search's upper bound by
 * {@code N}% so a candidate whose unmerged rank sits just above the incumbent is still produced and merged.</p>
 */
public final class ProjectionMerge {
	private ProjectionMerge() {}

	static boolean enabled() {
		return !"false".equals(System.getProperty("matmul.projection.merge", "true"));
	}

	/** A projected candidate after its free merges; {@code saved == 0} when nothing merged. */
	public record Merged(NonCubicBilinearAlgorithm alg, Lineage.Node tree, int saved) {}

	/** The merge characteristic of a sweep field: 2 / 3 for F₂ / F₃, else 0 (ℚ). */
	public static int modFor(Field f) {
		if (f == Field.F2) return 2;
		if (f == Field.F3) return 3;
		return 0;
	}

	/**
	 * Merge the products of projected candidate {@code alg} (lineage {@code tree}) over {@code field}; returns the
	 * candidate unchanged when merging saves nothing, is not valid in that characteristic, or (over {@code Z})
	 * would leave the integers.
	 */
	public static Merged after(NonCubicBilinearAlgorithm alg, Lineage.Node tree, Field field) {
		Merged same = new Merged(alg, tree, 0);
		if (!enabled()) return same;
		SharedFactorMerge.Result r;
		try {
			r = SharedFactorMerge.compressWithStats(alg, modFor(field));
		} catch (ArithmeticException notInThatCharacteristic) {
			return same;
		}
		if (r.steps().isEmpty() || r.alg().r >= alg.r) return same;
		if (field == Field.Z && !RecursiveMaterialiser.integral(r.alg())) return same;
		return new Merged(r.alg(), Lineage.mergeShared(tree, r.steps()), alg.r - r.alg().r);
	}

	/**
	 * How far above {@code upper} a projection search should look so that a candidate which wins only after its
	 * merges is still produced. 0 when merging is off or the incumbent is unknown.
	 */
	public static long slack(long upper) {
		if (!enabled() || upper <= 0 || upper >= Recombination.SotaResolver.UNKNOWN_RANK) return 0;
		int pct = Integer.getInteger("matmul.projection.mergeSlackPct", 2);
		if (pct <= 0) return 0;
		return Math.max(2, upper * pct / 100);
	}
}
