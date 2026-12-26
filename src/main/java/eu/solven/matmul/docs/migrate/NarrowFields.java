package eu.solven.matmul.docs.migrate;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import java.util.stream.Stream;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.verifiers.Verifier;
import eu.solven.matmul.catalog.SchemeIO;
import lombok.extern.slf4j.Slf4j;
import tools.jackson.databind.JsonNode;

/**
 * Expands each bilinear scheme's {@code fields[]} from the single-element tag the
 * structural #174 migration left, to the FULL set of fields the scheme is valid
 * over — so the Z ⊂ Q ⊂ R ⊂ C fallback is explicit rather than inferred (#175).
 *
 * <p>Per the user's 2026-06-03 insight, R/C are free given Z or Q (containment):
 * we never run 6 separate verifications. Instead:</p>
 * <ul>
 *   <li><b>integer</b> coefficients → exact-verify over Z once. Z-exact ⇒ valid
 *       in EVERY field (the integer identity reduces mod any prime), so
 *       {@code [F2,F3,Z,Q,R,C]}. If NOT Z-exact (AlphaTensor-F2 style: {0,1}
 *       coefficients whose identity only holds mod 2), test F2/F3 and tag those.</li>
 *   <li><b>rational</b> coefficients → verify over Q once; Q-valid ⇒
 *       {@code [Q,R,C]} (½ excludes Z/F2/F3).</li>
 * </ul>
 *
 * <p>Exact verification is O(n⁶·r); to stay tractable we only verify schemes with
 * {@code max(n,m,p) ≤ MAX_VERIFY_DIM}. Larger schemes trust their already-corrected
 * base tag and expand mechanically along the containment chain.</p>
 *
 * <p>Rewrites a file only when {@code fields[]} actually changes (minimal diff).</p>
 *
 * <pre>mvn -q exec:java -Dexec.mainClass=eu.solven.matmul.docs.migrate.NarrowFields -Dexec.args="--apply"</pre>
 * <pre>… -Dexec.args="--verify-listed=files.txt [--exact] [--apply]"   (stubs replayed, any dimension)</pre>
 */
@Slf4j
public final class NarrowFields {

	private static final Path SCHEMES_ROOT = Path.of("src/main/resources/catalog/schemes");
	/** Exact verification cap — above this, expand mechanically from the base tag. */
	private static final int MAX_VERIFY_DIM = 10;

	private NarrowFields() {}

	public static void main(String[] args) throws Exception {
		boolean apply = List.of(args).contains("--apply");
		java.util.Optional<String> listed = List.of(args).stream().filter(a -> a.startsWith("--verify-listed=")).findFirst();
		if (listed.isPresent()) {
			verifyListed(Path.of(listed.get().substring("--verify-listed=".length())), apply,
					List.of(args).contains("--exact"));
			return;
		}
		List<Path> files;
		try (Stream<Path> walk = Files.walk(SCHEMES_ROOT)) {
			files = walk.filter(p -> p.toString().endsWith(".json")).toList();
		}
		AtomicInteger changed = new AtomicInteger();
		AtomicInteger verified = new AtomicInteger();
		AtomicInteger mechanical = new AtomicInteger();
		AtomicInteger errors = new AtomicInteger();

		files.parallelStream().forEach(file -> {
			try {
				JsonNode root = SchemeIO.parseJson(file.toFile());
				if (SchemeIO.isNonBilinear(root) || SchemeIO.isComplex(root)) return;
				List<String> cur = SchemeIO.fieldTags(root);
				if (cur.isEmpty()) return;
				// Stubs have no matrices to verify, but the mechanical containment
				// chain still applies to their existing base tag (Z ⇒ F2/F3/Q/R/C is
				// a theorem given the Z claim) — without this, the ~7.8k derived
				// stub under-claimers stay invisible to the SPA's F2/F3 selectors.
				if (SchemeIO.isStub(root) || (!root.has("u_sparse") && !root.has("u"))) {
					List<String> expanded = expandFromBase(cur);
					if (expanded.isEmpty()) { errors.incrementAndGet(); return; }
					mechanical.incrementAndGet();
					if (!sameSet(cur, expanded)) {
						if (apply) rewriteFields(file, expanded, null);
						changed.incrementAndGet();
					}
					return;
				}

				NonCubicBilinearAlgorithm alg = SchemeIO.read(root);
				int maxDim = Math.max(alg.n, Math.max(alg.m, alg.p));
				List<String> fields;
				if (maxDim <= MAX_VERIFY_DIM) {
					fields = verifyFields(alg);
					verified.incrementAndGet();
				} else {
					fields = expandFromBase(cur);
					mechanical.incrementAndGet();
				}
				if (fields.isEmpty()) { errors.incrementAndGet(); return; }

				if (!sameSet(cur, fields) && apply) {
					// Verified from the coefficients: fields_not is what they refute. Mechanically
					// expanded (no verification): an existing fields_not only loses what fields now holds.
					rewriteFields(file, fields, maxDim <= MAX_VERIFY_DIM
							? eu.solven.matmul.catalog.FieldRefutation.refute(alg, fields, false).fieldsNot(fields)
							: null);
					changed.incrementAndGet();
				} else if (!sameSet(cur, fields)) {
					changed.incrementAndGet();
				}
			} catch (Exception e) {
				errors.incrementAndGet();
				log.warn("failed on {}: {}", file.getFileName(), e.getMessage());
			}
		});
		log.info("NarrowFields: changed={} (verified={}, mechanical={}) errors={} apply={}",
				changed.get(), verified.get(), mechanical.get(), errors.get(), apply);
	}

	/**
	 * {@code --verify-listed=PATH}: for each file listed (one path per line; stubs are replayed), narrow
	 * {@code fields[]} to what the replayed coefficients can carry ({@link SchemeIO#narrowFieldsToCoefficients}:
	 * no Z over a non-integer, no F₂ over an even denominator, no F₃ over a denominator divisible by 3). For a
	 * Q-exact scheme that is exact: the identity reduces mod p as soon as every coefficient is p-integral. It
	 * never widens. With {@code --exact}, set {@code fields[]} to {@link #verifyFields} instead (widens too;
	 * exact verification, slow and memory-hungry above dimension ~20). For stubs whose claim was carried over
	 * from an older replay (RestampStubRanks before 2026-12-25 kept an F₂ claim over even denominators:
	 * ⟨3,22,24⟩ 1158).
	 */
	static void verifyListed(Path list, boolean apply, boolean exact) throws Exception {
		eu.solven.matmul.search.LineageReplayer replayer = eu.solven.matmul.search.LineageReplayer
				.withDefaultPool(new eu.solven.matmul.catalog.FieldAwareLookup("Q"));
		List<Path> files = Files.readAllLines(list).stream().map(String::trim).filter(l -> !l.isEmpty()).map(Path::of)
				.toList();
		AtomicInteger changed = new AtomicInteger(), done = new AtomicInteger();
		long t0 = System.currentTimeMillis();
		files.parallelStream().forEach(f -> {
			try {
				JsonNode root = SchemeIO.parseJson(f.toFile());
				List<String> cur = SchemeIO.fieldTags(root);
				NonCubicBilinearAlgorithm rep = replayer.replayFromFile(f.toFile());
				List<String> verified = exact ? verifyFields(rep) : SchemeIO.narrowFieldsToCoefficients(rep, cur);
				if (verified.isEmpty()) {
					log.warn("{}: valid over no field — left as is", f.getFileName());
				} else if (!sameSet(cur, verified)) {
					changed.incrementAndGet();
					log.info("{}: fields {} → {}{}", f.getFileName(), cur, verified, apply ? "" : " (dry run)");
					// Exact: fields_not is what the replayed coefficients refute; otherwise an existing
					// fields_not only loses what fields now holds (same rule as the expansion above).
					if (apply) rewriteFields(f, verified, exact
							? eu.solven.matmul.catalog.FieldRefutation.refute(rep, verified, false).fieldsNot(verified)
							: null);
				}
			} catch (Exception e) {
				log.warn("{}: {}", f.getFileName(), e.toString());
			}
			log.info("[progress] {}/{} verified, {} to rewrite, {} ms", done.incrementAndGet(), files.size(), changed.get(),
					System.currentTimeMillis() - t0);
		});
		log.info("NarrowFields --verify-listed: {} of {} file(s) {}", changed, files.size(), apply ? "rewritten" : "to rewrite");
	}

	/** Exact field set via the cheap Z/Q-base + mechanical-containment rule. */
	public static List<String> verifyFields(NonCubicBilinearAlgorithm alg) {
		if (allIntegers(alg)) {
			if (Verifier.isExactNonCubic(alg)) {
				// Integer-exact ⇒ valid over every field (reduces mod any prime).
				return List.of("F2", "F3", "Z", "Q", "R", "C");
			}
			// Not Z-exact but integer: prime-field-only (e.g. AlphaTensor F₂).
			java.util.List<String> out = new java.util.ArrayList<>();
			if (Verifier.isExactNonCubicF2(alg)) out.add("F2");
			if (Verifier.isExactNonCubicF3(alg)) out.add("F3");
			return out;
		}
		// Rational coefficients: verify once, then R/C are free. A Q-exact scheme
		// ALSO reduces mod a prime p when every denominator is coprime to p
		// (num·den⁻¹ mod p): 1/2 is representable in F₃ (2⁻¹ ≡ 2) but not F₂;
		// 1/3 in F₂ (3 ≡ 1) but not F₃. Verifier.residualNonCubicFp checks
		// representability + exactness per prime.
		if (!Verifier.isExactNonCubic(alg)) return List.of();
		java.util.List<String> out = new java.util.ArrayList<>();
		if (Verifier.isExactNonCubicFp(alg, 2)) out.add("F2");
		if (Verifier.isExactNonCubicFp(alg, 3)) out.add("F3");
		out.addAll(List.of("Q", "R", "C"));
		return out;
	}

	/**
	 * Mechanical expansion from the structural base tags (no verification): the
	 * UNION of every current tag's containment chain. Expansion must never drop a
	 * tag — a verified F2/F3 membership on a Q scheme (e.g. [F3,Q,R,C] from ½-only
	 * denominators) is not derivable from Q and must survive. (2026-07-07: the
	 * pre-fix version returned a hardcoded chain for the strongest base tag, which
	 * silently stripped verified F3 from 3.7k Q schemes above the verify cap.)
	 */
	static List<String> expandFromBase(List<String> cur) {
		java.util.Set<String> out = new java.util.HashSet<>(cur);
		if (cur.contains("Z")) out.addAll(List.of("F2", "F3", "Q", "R", "C"));
		if (cur.contains("Q")) out.addAll(List.of("R", "C"));
		if (cur.contains("R")) out.add("C");
		java.util.List<String> ordered = new java.util.ArrayList<>();
		for (String f : ALL) if (out.contains(f)) ordered.add(f);
		for (String f : cur) if (!ordered.contains(f)) ordered.add(f);
		return ordered;
	}

	private static boolean allIntegers(NonCubicBilinearAlgorithm alg) {
		for (double[][] mat : new double[][][] { alg.denseU(), alg.denseV(), alg.denseW() }) {
			for (double[] row : mat) {
				for (double v : row) {
					if (v != Math.rint(v)) return false;
				}
			}
		}
		return true;
	}

	private static boolean sameSet(List<String> a, List<String> b) {
		return new java.util.HashSet<>(a).equals(new java.util.HashSet<>(b));
	}

	private static final List<String> ALL = List.of("F2", "F3", "Z", "Q", "R", "C");
	private static final Pattern FIELDS = Pattern.compile("\"fields\"\\s*:\\s*\\[[^\\]]*\\]");
	private static final Pattern FIELDS_NOT = Pattern.compile("\"fields_not\"\\s*:\\s*\\[[^\\]]*\\]");

	/**
	 * Textual patch of fields[] / fields_not[] — minimal diff, preserves formatting. {@code not} is
	 * the proven {@code fields_not} ({@link eu.solven.matmul.catalog.FieldRefutation}); null keeps
	 * the existing one minus what {@code fields} now claims (never the complement of fields: a field
	 * left unverified is "not established", not refuted).
	 */
	private static void rewriteFields(Path file, List<String> fields, List<String> not) throws java.io.IOException {
		String s = Files.readString(file);
		String fieldsArr = "\"fields\": [" + quoteJoin(fields) + "]";

		Matcher mf = FIELDS.matcher(s);
		if (mf.find()) s = s.substring(0, mf.start()) + fieldsArr + s.substring(mf.end());
		Matcher mn = FIELDS_NOT.matcher(s);
		if (mn.find()) {
			java.util.List<String> next = not;
			if (next == null) {
				next = new java.util.ArrayList<>();
				for (String t : mn.group().replaceAll("^[^\\[]*\\[|\\]$", "").split(",")) {
					String tag = t.trim().replace("\"", "");
					if (!tag.isEmpty() && !fields.contains(tag)) next.add(tag);
				}
			}
			s = s.substring(0, mn.start()) + "\"fields_not\": [" + quoteJoin(next) + "]" + s.substring(mn.end());
		}
		// Route through the single shared formatter so the on-disk file stays
		// canonical (and is validated as JSON before being written).
		Files.writeString(file, eu.solven.matmul.catalog.MatrixJsonFormatter.format(s));
	}

	private static String quoteJoin(List<String> xs) {
		StringBuilder sb = new StringBuilder();
		for (int i = 0; i < xs.size(); i++) {
			if (i > 0) sb.append(", ");
			sb.append('"').append(xs.get(i)).append('"');
		}
		return sb.toString();
	}
}
