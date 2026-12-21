package eu.solven.matmul.docs.verify;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.Base64;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Optional;
import java.util.concurrent.TimeUnit;

import eu.solven.matmul.io.UpstreamRepositoryRegistry;
import eu.solven.matmul.io.UpstreamRepositoryRegistry.Entry;
import eu.solven.matmul.io.UpstreamRepositoryRegistry.Registry;

import tools.jackson.databind.JsonNode;
import tools.jackson.databind.json.JsonMapper;

/**
 * Check {@code references/catalogs/upstream-repositories.json} against GitHub (network, through
 * {@code gh api}; needs an authenticated {@code gh} or {@code GH_TOKEN}). Weekly, non-blocking, in
 * {@code .github/workflows/scan-upstream-sources.yml}. Per registry entry:
 *
 * <ul>
 *   <li>the scanned repository is reachable, under that name (a rename or transfer is reported), not
 *       archived, and its scanned branch exists; a declared {@code origin} is reachable too;</li>
 *   <li>its licence is the one the JSON says: GitHub's SPDX id, or, when GitHub reports
 *       {@code NOASSERTION}, the text of the licence file names it; {@code none} = no licence file;</li>
 *   <li>its {@code solven-eu} mirror exists, is a fork, and sits in the same fork network (a fork
 *       elsewhere cannot serve the origin's commits). A missing mirror is an error for an entry that
 *       may pin ({@code explicitMaxDim} set), a warning otherwise;</li>
 *   <li>mirrors are unique, except entries declaring {@code sameNetworkAs}, and that declaration is
 *       true; registered repositories in one fork network that do not declare it are reported.</li>
 * </ul>
 *
 * <pre>mvn -q -ntp exec:java -Dexec.mainClass=eu.solven.matmul.docs.verify.VerifyUpstreamRepositories</pre>
 *
 * <p>Prints one line per finding ({@code OK} / {@code INFO} / {@code WARN} / {@code ERROR}) plus a GitHub
 * annotation for each warning and error; exits 1 when an error was found.</p>
 */
public final class VerifyUpstreamRepositories {
	private VerifyUpstreamRepositories() {}

	private static final JsonMapper MAPPER = JsonMapper.builder().build();

	public enum Level {
		OK, INFO, WARN, ERROR
	}

	public record Finding(Level level, String key, String message) {
		@Override
		public String toString() {
			return String.format(Locale.ROOT, "%-5s %-11s %s", level, key, message);
		}
	}

	/** What we ask GitHub: {@code gh api <path>} as JSON, empty on 404 or any failure. */
	public interface GitHub {
		Optional<JsonNode> api(String path);
	}

	public static void main(String[] args) {
		Registry reg = UpstreamRepositoryRegistry.get();
		List<Finding> out = verify(reg, VerifyUpstreamRepositories::gh);
		int errors = 0, warnings = 0;
		for (Finding f : out) {
			System.out.println(f);
			if (f.level() == Level.ERROR) {
				errors++;
				System.out.println("::error title=upstream registry " + f.key() + "::" + f.message());
			} else if (f.level() == Level.WARN) {
				warnings++;
				System.out.println("::warning title=upstream registry " + f.key() + "::" + f.message());
			}
		}
		System.out.println("VerifyUpstreamRepositories: " + reg.repositories().size() + " entries, " + errors
				+ " error(s), " + warnings + " warning(s)");
		if (errors > 0) System.exit(1);
	}

	/** Every check, against the given GitHub (tests pass a literal one). */
	public static List<Finding> verify(Registry reg, GitHub gh) {
		List<Finding> out = new ArrayList<>();
		Map<String, Optional<JsonNode>> repoCache = new LinkedHashMap<>();
		java.util.function.Function<String, Optional<JsonNode>> repo = r -> repoCache.computeIfAbsent(
				r.toLowerCase(Locale.ROOT), k -> gh.api("repos/" + r));

		for (Entry e : reg.repositories()) {
			Optional<JsonNode> info = repo.apply(e.repo());
			if (info.isEmpty()) {
				out.add(new Finding(Level.ERROR, e.key(), e.repo() + " is not reachable (deleted, private or renamed away)"));
				continue;
			}
			JsonNode r = info.get();
			String full = r.path("full_name").asString("");
			if (!full.equalsIgnoreCase(e.repo())) {
				out.add(new Finding(Level.WARN, e.key(), e.repo() + " now answers as " + full + " (renamed or transferred)"));
			}
			if (r.path("archived").asBoolean(false)) {
				out.add(new Finding(Level.INFO, e.key(), e.repo() + " is archived (read-only upstream)"));
			}
			if (gh.api("repos/" + e.repo() + "/branches/" + e.branch()).isEmpty()) {
				out.add(new Finding(Level.ERROR, e.key(), "branch '" + e.branch() + "' of " + e.repo() + " does not exist"
						+ " (default branch: " + r.path("default_branch").asString("?") + ")"));
			} else {
				out.add(new Finding(Level.OK, e.key(), e.repo() + "@" + e.branch() + " reachable"));
			}
			if (e.origin() != null && repo.apply(e.origin()).isEmpty()) {
				out.add(new Finding(Level.WARN, e.key(), "declared origin " + e.origin() + " is not reachable"));
			}
			out.add(licence(e, r, gh));
			out.addAll(mirror(e, r, repo, reg));
		}

		// Mirrors unique, except declared same-network entries.
		Map<String, String> byMirror = new LinkedHashMap<>();
		for (Entry e : reg.repositories()) {
			if (e.sameNetworkAs() != null) continue;
			String prev = byMirror.putIfAbsent(e.mirror(), e.repo());
			if (prev != null && !prev.equals(e.repo())) {
				out.add(new Finding(Level.ERROR, e.key(), "mirror " + e.mirror() + " is also the mirror of " + prev
						+ " (declare sameNetworkAs only if one is a fork of the other)"));
			}
		}
		// Registered repositories in one fork network: declared or not?
		Map<String, List<Entry>> byNetwork = new LinkedHashMap<>();
		for (Entry e : reg.repositories()) {
			repo.apply(e.repo()).ifPresent(r -> byNetwork.computeIfAbsent(networkRoot(r, e.repo()), k -> new ArrayList<>())
					.add(e));
		}
		for (Entry e : reg.repositories()) {
			if (e.sameNetworkAs() == null) continue;
			Optional<JsonNode> a = repo.apply(e.repo());
			Optional<JsonNode> b = repo.apply(e.sameNetworkAs());
			if (a.isPresent() && b.isPresent()
					&& !networkRoot(a.get(), e.repo()).equalsIgnoreCase(networkRoot(b.get(), e.sameNetworkAs()))) {
				out.add(new Finding(Level.ERROR, e.key(), "declares sameNetworkAs " + e.sameNetworkAs()
						+ " but GitHub puts them in different fork networks"));
			}
		}
		byNetwork.forEach((root, entries) -> {
			List<String> repos = entries.stream().map(Entry::repo).distinct().toList();
			if (repos.size() > 1) {
				List<String> undeclared = entries.stream().filter(x -> x.sameNetworkAs() == null)
						.map(Entry::repo).distinct().toList();
				if (undeclared.size() > 1) {
					out.add(new Finding(Level.INFO, entries.get(0).key(), "registered repositories " + repos
							+ " share the fork network of " + root + " (distinct mirrors, which is fine; sameNetworkAs"
							+ " would let them share one)"));
				}
			}
		});
		return out;
	}

	private static Finding licence(Entry e, JsonNode r, GitHub gh) {
		JsonNode lic = r.path("license");
		String spdx = lic.isObject() ? lic.path("spdx_id").asString("") : "";
		String want = e.licence();
		if (want.equals("none")) {
			return spdx.isEmpty() ? new Finding(Level.OK, e.key(), "no licence file, as registered")
					: new Finding(Level.WARN, e.key(), "registered without a licence, GitHub now reports " + spdx
							+ " (review explicitMaxDim / copy-vs-pin)");
		}
		if (spdx.equalsIgnoreCase(want)) return new Finding(Level.OK, e.key(), "licence " + spdx);
		if (spdx.isEmpty()) {
			return new Finding(Level.WARN, e.key(), "registered as " + want + " but GitHub finds no licence file");
		}
		if (spdx.equals("NOASSERTION")) {
			String text = gh.api("repos/" + e.repo() + "/license").map(l -> l.path("content").asString(""))
					.map(c -> new String(Base64.getMimeDecoder().decode(c), StandardCharsets.UTF_8)).orElse("");
			if (licenceTextNames(text, want)) {
				return new Finding(Level.OK, e.key(), "licence " + want + " (licence file text; GitHub: NOASSERTION)");
			}
			return new Finding(Level.WARN, e.key(), "registered as " + want
					+ " but the licence file does not name it (GitHub: NOASSERTION)");
		}
		return new Finding(Level.WARN, e.key(), "registered as " + want + " but GitHub reports " + spdx);
	}

	/** Does a licence file's text name the SPDX licence {@code spdx}? (for GitHub's NOASSERTION) */
	static boolean licenceTextNames(String text, String spdx) {
		String t = text.toLowerCase(Locale.ROOT);
		return switch (spdx) {
		case "CC-BY-4.0" -> t.contains("cc by 4.0") || t.contains("attribution 4.0");
		case "MIT" -> t.contains("mit license") || t.contains("permission is hereby granted, free of charge");
		case "Apache-2.0" -> t.contains("apache license") && t.contains("2.0");
		default -> t.contains(spdx.toLowerCase(Locale.ROOT));
		};
	}

	private static List<Finding> mirror(Entry e, JsonNode r, java.util.function.Function<String, Optional<JsonNode>> repo,
			Registry reg) {
		List<Finding> out = new ArrayList<>();
		Optional<JsonNode> m = repo.apply(e.mirror());
		if (m.isEmpty()) {
			out.add(new Finding(e.mayPin() ? Level.ERROR : Level.WARN, e.key(), "mirror " + e.mirror() + " does not exist"
					+ (e.mayPin() ? " — this entry may pin (explicitMaxDim " + e.explicitMaxDim() + "): fork " + e.repo()
							+ " into " + reg.mirrorOrg()
							: " (not needed until the entry may pin: no explicitMaxDim)")));
			return out;
		}
		JsonNode mm = m.get();
		if (!mm.path("fork").asBoolean(false)) {
			out.add(new Finding(Level.ERROR, e.key(), "mirror " + e.mirror() + " exists but is not a fork"));
			return out;
		}
		String want = networkRoot(r, e.repo());
		String got = networkRoot(mm, e.mirror());
		if (!want.equalsIgnoreCase(got)) {
			out.add(new Finding(Level.ERROR, e.key(), "mirror " + e.mirror() + " is a fork in the network of " + got
					+ ", not of " + want + ": it cannot serve " + e.repo() + "'s commits"));
		} else {
			out.add(new Finding(Level.OK, e.key(), "mirror " + e.mirror() + " (fork network " + want + ")"));
		}
		return out;
	}

	/** The root of a repository's fork network: its {@code source}, or itself when it is not a fork. */
	static String networkRoot(JsonNode repoInfo, String name) {
		String src = repoInfo.path("source").path("full_name").asString("");
		return src.isEmpty() ? repoInfo.path("full_name").asString(name) : src;
	}

	/** {@code gh api path}: the JSON body, empty on a non-zero exit (404 and the like). */
	static Optional<JsonNode> gh(String path) {
		try {
			Process p = new ProcessBuilder("gh", "api", path).redirectError(ProcessBuilder.Redirect.DISCARD).start();
			byte[] body = p.getInputStream().readAllBytes();
			if (!p.waitFor(60, TimeUnit.SECONDS)) {
				p.destroyForcibly();
				return Optional.empty();
			}
			if (p.exitValue() != 0) return Optional.empty();
			return Optional.of(MAPPER.readTree(body));
		} catch (IOException e) {
			throw new IllegalStateException("cannot run `gh api " + path + "` (is gh installed?)", e);
		} catch (InterruptedException e) {
			Thread.currentThread().interrupt();
			return Optional.empty();
		}
	}
}
