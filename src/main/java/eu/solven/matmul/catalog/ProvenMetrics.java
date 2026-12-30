package eu.solven.matmul.catalog;

import java.util.Collection;
import java.util.LinkedHashMap;
import java.util.Map;
import java.util.TreeMap;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.verifiers.Verifier;
import tools.jackson.databind.node.ObjectNode;

/**
 * THE intrinsic metrics of a scheme being written, from the exact matrices in hand: the sibling of
 * {@link ProvenFields} (which owns {@code fields}/{@code fields_not}). Every writer that records a
 * scheme whose matrices it holds stamps them here, so no reader ever decodes a scheme to learn them:
 *
 * <ul>
 *   <li>{@code additions} — flat count, {@link Verifier#additionCount};</li>
 *   <li>{@code zt} — {@link SchemeIO#isTernary}, emitted <em>only when {@code Z} is among the
 *       fields</em> (ZT is a sub-class of ℤ, not a field), exactly the manifest's derivation;</li>
 *   <li>{@code has_buds} / {@code buds} — {@link SerendipitousBudProduct#summarise} (the greedy
 *       display decomposition; {@code buds} is stamped even when there is no bud, e.g.
 *       {@code "7×⟨1,1,1⟩"}, so "no bud" is a known value, not a missing one);</li>
 *   <li>{@code bud_classes} — the independent per-factor class sizes
 *       ({@link SerendipitousBudProduct#independentClassSizes}) as {@code {"U":{"size":count,…},…}},
 *       sizes ≥ 2 only (singletons = rank − the rest): what {@link LineageBudInference} needs to
 *       propagate buds through a lineage that names this scheme as an atom, without decoding it;</li>
 *   <li>{@code projection_margin} — {@link ProjectionSearch#projectionMargin};</li>
 *   <li>{@code mergeable_products} — {@link SharedProductCensus.Result#mergeable()}: products a single
 *       shared-factor merge layer would save (exact; a bound on what merging can save).</li>
 * </ul>
 *
 * <p>Why (2026-12-30): ~5,200 upstream pin stubs carried none of these, so the catalog manifest
 * downloaded and decoded ~6,000 pinned files on every run (PR #125's profile: 97.5 % of its time) just
 * to count additions and judge {@code zt}. A pin is written once, with its matrices in hand: that is
 * when to measure it. {@code StampProvenMetrics} backfilled the existing files.</p>
 */
public final class ProvenMetrics {
	private ProvenMetrics() {}

	/** The keys this funnel owns, in stamp order. */
	public static final java.util.List<String> KEYS = java.util.List.of("additions", "zt", "has_buds", "buds",
			"bud_classes", "projection_margin", "mergeable_products");

	/**
	 * The metrics of {@code alg}, in stamp order. {@code fields} gates {@code zt} (only with {@code Z}),
	 * and picks the census characteristic: F₂ when the scheme is valid over F₂ but over no
	 * characteristic-0 field, else ℚ. A census that cannot run (an F₂ claim with an even denominator, a
	 * pathological slice) omits {@code mergeable_products}: absent = not computed.
	 */
	public static Map<String, Object> of(NonCubicBilinearAlgorithm alg, Collection<String> fields) {
		Map<String, Object> out = new LinkedHashMap<>();
		out.put("additions", Verifier.additionCount(alg));
		if (fields != null && fields.contains("Z")) out.put("zt", SchemeIO.isTernary(alg));
		SerendipitousBudProduct.BudSummary b = SerendipitousBudProduct.summarise(alg);
		out.put("has_buds", b.hasBuds());
		out.put("buds", b.summary());
		out.put("bud_classes", budClasses(alg));
		out.put("projection_margin", ProjectionSearch.projectionMargin(alg));
		try {
			int ch = censusChar(fields);
			if (ch != 3) out.put("mergeable_products", SharedProductCensus.of(alg, ch).mergeable());
		} catch (RuntimeException e) {
			// not computed: absent
		}
		return out;
	}

	/** 0 when a characteristic-0 field is named (or none is), else 2 for F₂, 3 for F₃ only (not censused). */
	public static int censusChar(Collection<String> fields) {
		if (fields == null || fields.isEmpty()) return 0;
		boolean char0 = fields.contains("Z") || fields.contains("Q") || fields.contains("R") || fields.contains("C");
		if (char0) return 0;
		if (fields.contains("F2")) return 2;
		return fields.contains("F3") ? 3 : 0;
	}

	/** {@code {"U":{"3":12,"2":340},"V":{…},"W":{…}}}: class sizes ≥ 2 → how many, descending size. */
	public static Map<String, Map<String, Integer>> budClasses(NonCubicBilinearAlgorithm alg) {
		int[][] cs = SerendipitousBudProduct.independentClassSizes(alg);
		Map<String, Map<String, Integer>> out = new LinkedHashMap<>();
		String[] names = { "U", "V", "W" };
		for (int t = 0; t < 3; t++) {
			TreeMap<Integer, Integer> bySize = new TreeMap<>(java.util.Comparator.reverseOrder());
			for (int s : cs[t]) if (s >= 2) bySize.merge(s, 1, Integer::sum);
			Map<String, Integer> m = new LinkedHashMap<>();
			bySize.forEach((s, c) -> m.put(Integer.toString(s), c));
			out.put(names[t], m);
		}
		return out;
	}

	/**
	 * The {@link LineageBudInference.Profile} a stamped {@code bud_classes} (plus the rank {@code m})
	 * encodes, or null when {@code root} carries none. Certainty {@code EXACT}: it was measured on the
	 * matrices.
	 */
	public static LineageBudInference.Profile profileOf(tools.jackson.databind.JsonNode root) {
		tools.jackson.databind.JsonNode bc = root.get("bud_classes");
		if (bc == null || !bc.isObject() || !root.path("m").isInt()) return null;
		int rank = root.get("m").asInt();
		int[][] cls = new int[3][];
		String[] names = { "U", "V", "W" };
		for (int t = 0; t < 3; t++) {
			java.util.List<Integer> sizes = new java.util.ArrayList<>();
			int covered = 0;
			tools.jackson.databind.JsonNode m = bc.get(names[t]);
			if (m != null && m.isObject()) {
				for (Map.Entry<String, tools.jackson.databind.JsonNode> e : m.properties()) {
					int s = Integer.parseInt(e.getKey()), c = e.getValue().asInt();
					for (int i = 0; i < c; i++) sizes.add(s);
					covered += s * c;
				}
			}
			for (int i = covered; i < rank; i++) sizes.add(1);
			cls[t] = sizes.stream().sorted(java.util.Comparator.reverseOrder()).mapToInt(Integer::intValue).toArray();
		}
		return new LineageBudInference.Profile(rank, cls[0], cls[1], cls[2], LineageBudInference.Certainty.EXACT);
	}

	/**
	 * Stamp {@code root} in place (every key of {@link #KEYS} this funnel computes is set, overwriting a
	 * stale value; a {@code zt} left on a scheme that no longer names {@code Z} is removed).
	 * {@code fields} is read from {@code root}: call after {@link ProvenFields#apply}.
	 */
	public static Map<String, Object> apply(ObjectNode root, NonCubicBilinearAlgorithm alg) {
		Map<String, Object> m = of(alg, SchemeIO.fieldTags(root));
		if (!m.containsKey("zt")) root.remove("zt");
		tools.jackson.databind.json.JsonMapper mapper = tools.jackson.databind.json.JsonMapper.builder().build();
		m.forEach((k, v) -> root.set(k, mapper.valueToTree(v)));
		return m;
	}
}
