package eu.solven.matmul.io;

import java.util.ArrayList;
import java.util.List;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

/**
 * What an FMM-Lille per-format page ({@code https://fmm.univ-lille.fr/{n}x{m}x{p}.html}) says about
 * <b>where its rank comes from</b>, read from the "Algorithm definition" section:
 *
 * <ul>
 * <li>{@code The algorithm ⟨10×10×10:651⟩ is the (Kronecker) tensor product of ⟨2×2×2:7⟩ with ⟨5×5×5:93⟩.}
 * → {@link Kind#KRONECKER};</li>
 * <li>{@code … could be constructed using the following decomposition: ⟨2×4×9:58⟩ = ⟨2×4×4:26⟩ + ⟨2×4×5:32⟩}
 * → {@link Kind#DECOMPOSITION} (a direct sum / concatenation of smaller formats);</li>
 * <li>{@code … is serendipitous tensor product (⟨5×4×5:76⟩ - 36) ⊗ ⟨2×3×3:15⟩ +18⟨4×3×3:29⟩.}
 * → {@link Kind#SERENDIPITOUS};</li>
 * <li>{@code … is taken from: <bibliography>} → {@link Kind#REFERENCE}: a published scheme, not a
 * construction;</li>
 * <li>anything else that names other formats (projections, …) → {@link Kind#OTHER}; nothing
 * recognisable → {@link Kind#UNKNOWN}.</li>
 * </ul>
 *
 * <p>The parse is deliberately literal: the phrases above are the page generator's fixed wording.
 * A page that does not use one of them is never guessed into a construction.</p>
 */
public final class FmmPageConstruction {
	private FmmPageConstruction() {}

	public enum Kind {
		KRONECKER, DECOMPOSITION, SERENDIPITOUS, OTHER, REFERENCE, UNKNOWN;

		/** A construction from other formats (the rank is derivable), as opposed to a cited scheme. */
		public boolean isConstruction() {
			return this == KRONECKER || this == DECOMPOSITION || this == SERENDIPITOUS || this == OTHER;
		}
	}

	/** One format named by the page: {@code ⟨n×m×p:rank⟩}, in the page's own axis order. */
	public record Term(int n, int m, int p, int rank) {
		public String label() {
			return "⟨" + n + "," + m + "," + p + "⟩:" + rank;
		}

		public int[] sortedShape() {
			int[] s = { n, m, p };
			java.util.Arrays.sort(s);
			return s;
		}
	}

	/**
	 * @param subject    the page's own format and rank (null when the section is missing)
	 * @param kind       how the rank is obtained
	 * @param terms      the formats the construction uses, in page order (empty for a reference)
	 * @param expression the right-hand side as plain text ({@code ⟨2,2,2⟩:7 ⊗ ⟨5,5,5⟩:93}, …)
	 * @param sentence   the definition sentence as plain text (for the report)
	 */
	public record Parsed(Term subject, Kind kind, List<Term> terms, String expression, String sentence) {}

	private static final Pattern TERM = Pattern.compile("⟨\\s*(\\d+)\\s*×\\s*(\\d+)\\s*×\\s*(\\d+)\\s*:\\s*(\\d+)\\s*⟩");

	/** Parse a page's HTML. Never throws on an unexpected page: it answers {@link Kind#UNKNOWN}. */
	public static Parsed parse(String html) {
		String text = plain(section(html));
		Matcher subj = TERM.matcher(text);
		Term subject = subj.find() ? term(subj) : null;
		int afterSubject = subject == null ? 0 : subj.end();
		String sentence = text.length() > 600 ? text.substring(0, 600) : text;
		Kind kind;
		String rest;
		if (text.contains("(Kronecker) tensor product of")) {
			kind = Kind.KRONECKER;
			rest = text.substring(text.indexOf("(Kronecker) tensor product of") + "(Kronecker) tensor product of".length());
		} else if (text.contains("could be constructed using the following decomposition")) {
			kind = Kind.DECOMPOSITION;
			rest = text.substring(text.indexOf("following decomposition") + "following decomposition".length());
			// The MathML repeats the subject before '=': the construction is what follows it.
			int eq = rest.indexOf('=');
			if (eq >= 0) rest = rest.substring(eq + 1);
			// Stop at the explanatory equality ("This decomposition is defined by …").
			int stop = rest.indexOf("This decomposition");
			if (stop >= 0) rest = rest.substring(0, stop);
		} else if (text.contains("serendipitous tensor product")) {
			kind = Kind.SERENDIPITOUS;
			rest = text.substring(text.indexOf("serendipitous tensor product") + "serendipitous tensor product".length());
		} else if (text.contains("is taken from")) {
			return new Parsed(subject, Kind.REFERENCE, List.of(), "", sentence);
		} else {
			rest = afterSubject < text.length() ? text.substring(afterSubject) : "";
			kind = TERM.matcher(rest).find() ? Kind.OTHER : Kind.UNKNOWN;
		}
		List<Term> terms = new ArrayList<>();
		Matcher t = TERM.matcher(rest);
		while (t.find()) terms.add(term(t));
		if (kind != Kind.OTHER && kind != Kind.UNKNOWN && terms.isEmpty()) kind = Kind.UNKNOWN;
		return new Parsed(subject, kind, List.copyOf(terms), expression(kind, rest), sentence);
	}

	private static Term term(java.util.regex.MatchResult m) {
		return new Term(Integer.parseInt(m.group(1)), Integer.parseInt(m.group(2)), Integer.parseInt(m.group(3)),
				Integer.parseInt(m.group(4)));
	}

	/** The construction in compact text: {@code ⟨a,b,c⟩:r} terms, operators kept ({@code ⊗ + -}, multipliers). */
	static String expression(Kind kind, String rest) {
		String s = rest.trim();
		if (s.endsWith(".")) s = s.substring(0, s.length() - 1);
		s = TERM.matcher(s).replaceAll(m -> Matcher.quoteReplacement(term(m).label()));
		s = s.replaceAll("\\s+", " ").trim();
		if (kind == Kind.KRONECKER) s = s.replace(" with ", " ⊗ ");
		if (s.endsWith(".")) s = s.substring(0, s.length() - 1).trim();
		return s;
	}

	/** The "Algorithm definition" section (or the whole page when the heading is absent). */
	static String section(String html) {
		int i = html.indexOf("Algorithm definition");
		if (i < 0) return html;
		int j = html.indexOf("</section>", i);
		int k = html.indexOf("Algorithm description", i);
		int end = j < 0 ? (k < 0 ? html.length() : k) : (k < 0 ? j : Math.min(j, k));
		return html.substring(i + "Algorithm definition".length(), end);
	}

	/** Tags stripped, the HTML entities the generator uses decoded, whitespace collapsed. */
	static String plain(String html) {
		String s = html.replaceAll("(?s)<[^>]*>", " ");
		s = s.replace("&lang;", "⟨").replace("&rang;", "⟩").replace("&times;", "×").replace("&otimes;", "⊗")
				.replace("&ApplyFunction;", "").replace("&InvisibleTimes;", "").replace("&nbsp;", " ")
				.replace("&amp;", "&").replace("&minus;", "-");
		s = s.replaceAll("\\s+", " ").trim();
		// "⟨2×4×5:32⟩ ." → "⟨2×4×5:32⟩."
		return s.replace(" .", ".");
	}
}
