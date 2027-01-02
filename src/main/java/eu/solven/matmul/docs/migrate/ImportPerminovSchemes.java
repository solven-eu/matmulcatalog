package eu.solven.matmul.docs.migrate;

import java.io.File;
import java.io.IOException;
import java.net.URI;
import java.net.http.HttpClient;
import java.net.http.HttpRequest;
import java.net.http.HttpResponse;
import java.nio.file.Files;
import java.nio.file.Path;
import java.time.Duration;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import java.util.stream.Stream;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.io.UpstreamPin;
import eu.solven.matmul.algebra.Field;
import eu.solven.matmul.catalog.SchemeIO;

import lombok.extern.slf4j.Slf4j;
import tools.jackson.databind.JsonNode;
import tools.jackson.databind.json.JsonMapper;

/**
 * Import scheme files (factor matrices) from
 * <a href="https://github.com/dronperminov/FastMatrixMultiplication">dronperminov/FastMatrixMultiplication</a>
 * — the Java port of {@code tools/import_dronperminov.py}.
 *
 * <p>Perminov publishes the actual U/V/W per format under {@code schemes/results/<FIELD>/}
 * ({@code <n>x<m>x<p>_m<rank>_<tag>.json}). We rely on those <b>direct scheme JSONs</b> (the
 * {@code status.json} {@code path} pointers are stale / 404): list the tree at the branch head's commit →
 * download at that commit → {@link UpstreamPin#decode} (every layout he has used: dense {@code n}/{@code m},
 * the sparse {@code _reduced} lists, and since 2026-12-29 {@code dimension}/{@code rank} dense rows) → the
 * import gate ({@link ImportContributedSchemes#gate}) → a <b>pin stub</b>
 * {@code known/section{maxdim}/<shape>-r<rank>-perminov_<class>-<hash7>.json} whose lineage is
 * {@code Upstream(repo=dronperminov/FastMatrixMultiplication,class=…,commit=…,path=…,sha256=…)}. Never a
 * copy (CLAUDE.md, 2026-12-22): until 2027-01-02 this driver still wrote explicit files, 70 of them after
 * the 2026-12-21 conversion.</p>
 *
 * <p>{@code schemes/known/tensor/} (his mirror of FMM-Lille's Maple dumps) is read too, narrowly: a file
 * there is pinned when {@code status.json} lists it at the best rank of a class and it beats, in that
 * class, everything the catalog holds at the shape ({@link #tensorCandidates}, {@link #heldAtOrBelow}).
 * Without it the ternary ⟨4,8,12⟩=272 and ⟨6,8,9⟩=296 were reachable by no channel.</p>
 *
 * <p>Idempotent: a {@code (shape, rank, class)} we already carry under {@code known/}
 * (from any source; class = {@code ZT ⊂ Z ⊂ Q}, read from content by
 * {@link KnownSchemeKeys}) is skipped <em>without downloading</em>. A NEW or BETTER
 * (lower-rank) upstream scheme — or a finer class at a held rank, e.g. the first
 * ternary scheme where we only had an integer one — is a fresh key → imported. Run
 * the digest sync ({@code SyncReferenceCatalogs --perminov}) first so the comparison
 * reflects the same upstream snapshot.</p>
 *
 * <p>Scope: {@code schemes/results/*} only. {@code schemes/known/<sub>} is other
 * people's work that Perminov mirrors; each sub-folder needs its own channel
 * ({@link eu.solven.matmul.catalog.PerminovKnownAttribution}), and an unmapped one is
 * reported loudly ({@link #unmappedKnownSubtrees}) instead of being ignored.</p>
 *
 * <p>Run (defaults: maxDim 32, minDim 2, no limit):</p>
 * <pre>MAVEN_OPTS="-Xmx2g" mvn -q -ntp exec:java \
 *   -Dexec.mainClass=eu.solven.matmul.docs.migrate.ImportPerminovSchemes \
 *   -Dexec.args="--max-dim=16"</pre>
 *
 * <p>After importing, stamp + regenerate: {@code StampFields}, {@code StampAdditions},
 * {@code GenerateCatalogManifest} (the latter computes {@code zt} from coefficients).</p>
 */
@Slf4j
public final class ImportPerminovSchemes {

	private ImportPerminovSchemes() {}

	/** The repository this channel reads; every scheme it records is a pin stub on it, never a copy. */
	static final String REPO = "dronperminov/FastMatrixMultiplication";
	/** The branch head, resolved once per run: the listing, the downloads and every pin use that commit. */
	private static final String HEAD_URL = "https://api.github.com/repos/" + REPO + "/commits/master";
	/** Human-browsable GitHub blob base for {@code source_scheme_url} (the scheme's
	 *  file in Perminov's own repo — distinct from {@code source_paper_url}, the paper). */
	static final String BLOB_BASE =
			"https://github.com/dronperminov/FastMatrixMultiplication/blob/master/";
	private static final String USER_AGENT = "solven-matmul-catalog/perminov-import";
	private static final Path KNOWN = Path.of("src/main/resources/catalog/schemes/known");
	/** Reaction bases (bud-rich representatives; rank need not be the catalog best). */
	private static final Path BUD_BASES = Path.of("src/main/resources/catalog/schemes/bud-bases");
	/**
	 * Perminov's serendipitous-product BASES ({@code {shape}_m{rank}_{sha}_{FIELD}.json}):
	 * several CONTENT-DISTINCT schemes per {@code (shape, rank)} — e.g. six
	 * {@code 2x3x11_m55_*} — differing in BUD structure, each the base of published
	 * {@code s1 ⊗ˢ s2} ranks in the 17–32 band (perminov-serendipitous-catalog.json names
	 * the exact file per format). The generic {@code (shape, rank)} skip below kept at
	 * most ONE of them (whichever came first, not necessarily the bud-rich one a recipe
	 * needs), which is why 621 formats of that band sat below our catalog while the sync
	 * job reported "0 imported" (2026-09-30). These are keyed by upstream PATH instead
	 * and land in {@code bud-bases/} as reaction bases.
	 */
	private static final String SER_BASE_DIR = "schemes/results/serendipitous_base/";
	private static final String SER_PAPER_URL = "https://arxiv.org/abs/2606.02480";
	/** Upstream basename: {@code <n>x<m>x<p>_m<rank>_<tag>.json}. */
	private static final Pattern NAME =
			Pattern.compile("^(\\d+)x(\\d+)x(\\d+)_m(\\d+)_(.+)\\.json$");

	private static final JsonMapper MAPPER = JsonMapper.builder().build();

	public static void main(String[] args) throws Exception {
		int minDim = intArg(args, "--min-dim", 2);
		int maxDim = intArg(args, "--max-dim", 32);
		int limit = intArg(args, "--limit", 0);
		boolean overwrite = flag(args, "--overwrite");
		// List what would be downloaded (by key), fetch nothing, write nothing.
		boolean dryRun = flag(args, "--dry-run");

		// (shape, rank, class) we already carry under known/ — from ANY source, read from
		// content — skip those without re-downloading. See KnownSchemeKeys for why the
		// class (ZT ⊂ Z ⊂ Q) is part of the key.
		Set<String> have = KnownSchemeKeys.scan(KNOWN);
		log.info("already carry {} (shape, rank, class) keys under known/", have.size());

		// One commit for the whole run: listed, downloaded and pinned at the same tree, so a push
		// upstream during the run cannot pair one file's path with another commit's bytes.
		String commit = MAPPER.readTree(fetch(HEAD_URL)).path("sha").asString();
		if (!UpstreamPin.isCommitId(commit)) throw new IOException("cannot resolve " + REPO + "@master: " + commit);
		String rawAtCommit = "https://raw.githubusercontent.com/" + REPO + "/" + commit + "/";
		log.info("listing upstream scheme tree at {} …", commit);
		JsonNode tree = MAPPER.readTree(fetch("https://api.github.com/repos/" + REPO + "/git/trees/" + commit
				+ "?recursive=1")).get("tree");
		List<String> paths = new ArrayList<>();
		List<String> allPaths = new ArrayList<>();
		for (JsonNode t : tree) {
			String p = t.path("path").asString();
			allPaths.add(p);
			if (p.startsWith("schemes/results/") && p.endsWith(".json")) paths.add(p);
		}
		log.info("found {} upstream result schemes", paths.size());
		// Perminov's FMM-Lille mirror (known/tensor): a file there is pinned when it beats, in its own
		// class, everything the catalog holds at the shape. Its names carry no rank; status.json does.
		Map<String, TensorCandidate> tensors = Map.of();
		if (flag(args, "--no-tensor")) {
			log.info("--no-tensor: known/tensor not considered");
		} else {
			List<TensorCandidate> classBest = tensorCandidates(MAPPER.readTree(fetch(rawAtCommit + "schemes/status.json")));
			Set<String> everywhere = KnownSchemeKeys.scan(KNOWN.getParent());
			tensors = new LinkedHashMap<>();
			for (TensorCandidate t : classBest) {
				if (!heldAtOrBelow(everywhere, t.n(), t.m(), t.p(), t.rank(), t.cls())) tensors.put(t.path(), t);
			}
			log.info("known/tensor: {} class-best files upstream, {} below the catalog in their class: {}",
					classBest.size(), tensors.size(), tensors.keySet());
			paths.addAll(tensors.keySet());
		}
		reportUnmappedSubtrees(unmappedKnownSubtrees(allPaths));
		// Upstream paths of serendipitous bases we already hold (bud-bases/ + the known/
		// files at the same (shape, rank) keys) — the idempotence key for that directory.
		Set<String> havePaths = existingSerendipitousBasePaths(paths);
		log.info("already carry {} serendipitous-base upstream paths", havePaths.size());

		int wrote = 0, skipExisting = 0, skipRange = 0, fail = 0, processed = 0;
		List<String> failed = new ArrayList<>();
		FieldAwareLookup lookup = null;
		long t0 = System.nanoTime();
		for (String path : paths) {
			String base = path.substring(path.lastIndexOf('/') + 1);
			TensorCandidate tensor = tensors.get(path);
			int n, mm, p, rank;
			String cls;
			if (tensor != null) {
				n = tensor.n(); mm = tensor.m(); p = tensor.p(); rank = tensor.rank(); cls = tensor.cls();
			} else {
				Matcher m = NAME.matcher(base);
				if (!m.matches()) continue;
				n = Integer.parseInt(m.group(1)); mm = Integer.parseInt(m.group(2)); p = Integer.parseInt(m.group(3));
				rank = Integer.parseInt(m.group(4));
				cls = fieldOf(path, m.group(5));
			}
			int maxd = Math.max(n, Math.max(mm, p));
			if (maxd < minDim || maxd > maxDim) { skipRange++; continue; }
			boolean serBase = path.startsWith(SER_BASE_DIR);
			// Rank results: one file per (shape, rank, class) is enough. Serendipitous
			// bases: every content-distinct file matters (bud profile) → key by path.
			if (!overwrite && (serBase ? havePaths.contains(path)
					: KnownSchemeKeys.covers(have, n, mm, p, rank, cls))) {
				skipExisting++;
				continue;
			}
			if (dryRun) {
				log.info("[dry-run] would fetch {} ({})", path, serBase ? "serendipitous base" : cls);
				wrote++;
				continue;
			}

			// Attribute by Perminov's OWN directory layout, not blindly to "Perminov 2023": his
			// schemes/known/<sub> subtree re-hosts others' work (e.g. known/meta_flip_graph = Kauers &
			// Wood 2025). This loop only lists schemes/results/* (Perminov's own), so forPath returns
			// PERMINOV_OWN here — except for the few third-party files he filed under results/
			// (THIRD_PARTY_IN_RESULTS, e.g. Witteveen's ⟨2,p,n⟩ ternary schemes), which come back
			// EXTERNAL. SKIP_FRESH_IMPORT mirrors (tensor=FMM, matmulcatalog=ours, MerlijnW70/lita=pulled
			// from their origin) are never freshly pulled. Path-only: decided before any download.
			var attr = eu.solven.matmul.catalog.PerminovKnownAttribution.forPath(path)
					.orElse(new eu.solven.matmul.catalog.PerminovKnownAttribution.Attribution("Perminov 2023",
							eu.solven.matmul.catalog.PerminovKnownAttribution.Disposition.PERMINOV_OWN));
			// known/tensor is a mirror we otherwise skip; a file that beats the catalog in its class was
			// selected above (tensorCandidates) and is pinned like any other.
			if (tensor == null
					&& attr.disposition() == eu.solven.matmul.catalog.PerminovKnownAttribution.Disposition.SKIP_FRESH_IMPORT) {
				log.info("[skip-mirror] {} — obtained by other means ({})", base, attr.source());
				skipExisting++;
				continue;
			}

			try {
				byte[] raw = fetchBytes(rawAtCommit + path);
				// Every layout Perminov has used: dense n/m/u/v/w, the sparse "_reduced" lists, and
				// since 2026-12-29 dimension/rank dense rows (DenseRowSchemeJson). SchemeIO.read knew
				// only the first two, so each new file failed with "expected array at key 'n'" while
				// the step reported success (22 files, ⟨12,16,16⟩ Q 1800 among them).
				NonCubicBilinearAlgorithm alg = decode(raw, path);
				if (alg.n != n || alg.m != mm || alg.p != p || alg.r != rank) {
					log.warn("[SKIP] {} content {}x{}x{} r{} != filename", base, alg.n, alg.m, alg.p, alg.r);
					fail++;
					failed.add(base + ": content ⟨" + alg.n + "," + alg.m + "," + alg.p + "⟩ r" + alg.r);
					continue;
				}
				String hash = SchemeIO.contentHash(alg);
				String hash7 = hash.substring(0, 7);
				if (!overwrite && existsWithHash(n, mm, p, rank, hash7)) {
					// Identical content already in the catalog under another label (the ONE
					// serendipitous variant the old (shape, rank) rule let into known/; a
					// third-party scheme we hold from its origin repo) — nothing to add.
					if (serBase) havePaths.add(path);
					else KnownSchemeKeys.add(have, n, mm, p, rank, cls);
					skipExisting++;
					continue;
				}
				// The import gate of every upstream channel: exact identity + exact spot-check; the class
				// (ZT / Z / Q) and the fields come from the coefficients, not from the upstream folder.
				if (lookup == null) lookup = new FieldAwareLookup(Field.fromTag("Q"), KNOWN.getParent());
				ImportContributedSchemes.Gate g = ImportContributedSchemes.gate(alg, lookup);
				if (!g.passed()) {
					log.warn("[FAIL] {} did not pass the gate (exact={}, spot-check={})", base, g.exactSymbolic(),
							g.spotCheck());
					fail++;
					failed.add(base + ": gate");
					continue;
				}
				String pinCls = ImportUpstreamSchemeRepos.classOf(g);
				if (tensor != null && LADDER.indexOf(pinCls) > LADDER.indexOf(cls)) {
					// status.json said ZT, the coefficients say Z (or Q): not the record it was selected as.
					log.warn("[FAIL] {} is class {}, status.json says {}", base, pinCls, cls);
					fail++;
					failed.add(base + ": class " + pinCls + ", status.json says " + cls);
					continue;
				}
				UpstreamPin pin = new UpstreamPin(REPO, pinCls, commit, path, UpstreamPin.sha256(raw));
				// Clean cosmetic label: perminov_{ZT|Z|Q} (the raw tag carries cr/cn/
				// hash cruft); content + metadata are authoritative, the name is a label.
				String note = (serBase ? "perminov_serbase_" : tensor != null ? "perminov_tensor_" : "perminov_") + pinCls;
				Path dir = (serBase ? BUD_BASES : KNOWN).resolve("section" + maxd);
				Files.createDirectories(dir);
				File out = dir.resolve(n + "x" + mm + "x" + p + "-r" + rank + "-" + note + "-" + hash7 + ".json").toFile();
				if (out.exists() && !overwrite) { skipExisting++; continue; }
				// Never a copy (2026-12-22): a stub whose lineage pins commit + sha256; the bytes stay
				// upstream (and in the solven-eu mirror fork). Seed the cache so replay needs no second
				// download.
				Files.createDirectories(UpstreamPin.cacheDir());
				Files.write(UpstreamPin.cacheDir().resolve(pin.sha256()), raw);
				List<String> fields = pin.stubFields(g.fields());
				SchemeIO.writeStub(alg, out, new Lineage.Atom(pin.ref()), fields);
				Map<String, Object> meta = new LinkedHashMap<>();
				meta.put("fields", fields);
				if (serBase) {
					// A REACTION base, not a rank claim: the bud-rich representative behind
					// Perminov's published serendipitous products. Stamp the content hash —
					// durableLeafRef refuses to pin an un-hashed base when a reaction wins
					// (the ⟨20,28,28⟩=8434 persist failure, 2026-07-08).
					meta.put("source", "Perminov 2026 (serendipitous)");
					meta.put("year", 2026);
					meta.put("source_paper_url", SER_PAPER_URL);
					meta.put("hash", hash);
					meta.put("discovery", false);
					meta.put("attribution_for_rank", "reaction base only (bud-rich representative of a "
							+ "serendipitous product, Perminov arXiv:2606.02480) — the rank at this shape is "
							+ "attributed by the catalog's rank-best scheme, not by this file");
				} else {
					meta.put("source", attr.source());
					if (!attr.isPerminovOwn()) {
						meta.put("imported_via", "Perminov FastMatrixMultiplication");
					}
				}
				meta.put("original_source_path", path);
				// Clear pointer to the scheme's file in Perminov's own repo, at the pinned commit.
				meta.put("source_scheme_url", pin.blobUrl());
				meta.put("upstream_mirror", "https://github.com/" + pin.mirror());
				meta.put("commutative", false);
				meta.put("verified", true);
				meta.put("verification", "exact identity (Verifier.isExactNonCubic) + random matmul spot-check mod a"
						+ " 31-bit prime on the exact coefficients, run by ImportPerminovSchemes on the pinned bytes"
						+ " (sha256 " + pin.sha256() + ")");
				SchemeIO.addFields(out, meta, /* apply */ true);
				if (serBase) havePaths.add(path);
				else KnownSchemeKeys.add(have, n, mm, p, rank, cls);
				wrote++;
				if (wrote % 50 == 0) {
					long ms = (System.nanoTime() - t0) / 1_000_000L;
					log.info("[progress] {} imported ({} skipped-existing), {}ms elapsed", wrote, skipExisting, ms);
				}
			} catch (RuntimeException | IOException e) {
				log.warn("[ERR] {}: {}", base, e.toString());
				fail++;
				failed.add(base + ": " + e);
			}
			if (limit > 0 && wrote >= limit) break;
			processed++;
		}
		long ms = (System.nanoTime() - t0) / 1_000_000L;
		log.info("Done: {} imported, {} skipped-existing, {} out-of-range, {} failed ({}ms). "
				+ "Next: StampFields / StampAdditions / GenerateCatalogManifest.",
				wrote, skipExisting, skipRange, fail, ms);
		reportFailures(failed);
	}

	/**
	 * A file that fails here fails on every run until the code changes, and the step still succeeds:
	 * the 22 files in Perminov's 2026-12-29 layout sat behind "[ERR]" log lines for three days while
	 * the job was green. On GitHub Actions each failure becomes a workflow warning annotation, shown on
	 * the run page and in the summary.
	 */
	static void reportFailures(List<String> failed) {
		if (failed.isEmpty()) return;
		log.warn("{} upstream result file(s) could not be pinned: {}", failed.size(), failed);
		if (System.getenv("GITHUB_ACTIONS") != null) {
			for (String f : failed) {
				System.out.println("::warning title=ImportPerminovSchemes::" + f.replace('\n', ' '));
			}
		}
	}

	/** The class ladder, finest first ({@code ZT ⊂ Z ⊂ Q}). */
	private static final List<String> LADDER = List.of("ZT", "Z", "Q");

	/** {@code schemes/known/tensor/<n>x<m>x<p>_tensor.mpl}: FMM-Lille's Maple dump, as Perminov mirrors it. */
	private static final Pattern TENSOR = Pattern.compile("^schemes/known/tensor/(\\d+)x(\\d+)x(\\d+)_tensor\\.mpl$");

	/** A {@code known/tensor} file that is Perminov's best for its class: rank and class from status.json. */
	record TensorCandidate(String path, int n, int m, int p, int rank, String cls) {}

	/**
	 * Every {@code known/tensor} file that status.json lists at the best rank of a class, once, with the
	 * finest such class. The tensor filenames carry no rank, and the results/ loop never saw them: the
	 * ternary ⟨4,8,12⟩=272 and ⟨6,8,9⟩=296 (FMM-Lille, mirrored 2026-02-05) sat upstream while we held the
	 * rank only as non-ternary compositions.
	 */
	static List<TensorCandidate> tensorCandidates(JsonNode status) {
		Map<String, TensorCandidate> out = new LinkedHashMap<>();
		for (var e : status.properties()) {
			JsonNode ranks = e.getValue().path("ranks");
			JsonNode schemes = e.getValue().path("schemes");
			for (String cls : LADDER) {
				if (!ranks.path(cls).isInt()) continue;
				int best = ranks.path(cls).asInt();
				for (JsonNode sch : schemes.path(cls)) {
					String src = sch.path("source").asString("");
					Matcher m = TENSOR.matcher(src);
					if (!m.matches() || sch.path("rank").asInt(-1) != best) continue;
					TensorCandidate was = out.get(src);
					if (was != null && LADDER.indexOf(was.cls()) <= LADDER.indexOf(cls)) continue;
					out.put(src, new TensorCandidate(src, Integer.parseInt(m.group(1)), Integer.parseInt(m.group(2)),
							Integer.parseInt(m.group(3)), best, cls));
				}
			}
		}
		return List.copyOf(out.values());
	}

	/** Does the catalog hold a scheme of class {@code cls} or finer at the shape, at rank {@code rank} or below? */
	static boolean heldAtOrBelow(Set<String> keys, int n, int m, int p, int rank, String cls) {
		for (int r = 1; r <= rank; r++) {
			if (KnownSchemeKeys.covers(keys, n, m, p, r, cls)) return true;
		}
		return false;
	}

	/** Decode a Perminov result file in any of its layouts (see {@link UpstreamPin#decode}). */
	static NonCubicBilinearAlgorithm decode(byte[] raw, String path) throws IOException {
		return UpstreamPin.decode(raw, path);
	}

	/** Upstream field-class for an import, from the {@code schemes/results/<FIELD>/} path
	 *  segment (falls back to the filename tag). {@code Z}/{@code ZT} ⇒ integer. */
	private static String fieldOf(String path, String tag) {
		String[] seg = path.split("/");
		if (seg.length >= 3) {
			String f = seg[2];
			if (f.equals("Z") || f.equals("ZT") || f.equals("Q")) return f;
		}
		String t = tag.toUpperCase(java.util.Locale.ROOT);
		if (t.contains("ZT")) return "ZT";
		if (t.contains("Q")) return "Q";
		return "Z"; // integer default (serendipitous_base etc. are ZT/Z)
	}

	/**
	 * {@code schemes/known/<sub>} folders upstream that {@link PerminovKnownAttribution}
	 * does not map → {@code sub → file count}. Such a folder is a third-party source
	 * Perminov started mirroring; this importer (results/ only) will never pull it, and
	 * nothing else knows it exists.
	 */
	static Map<String, Integer> unmappedKnownSubtrees(List<String> upstreamPaths) {
		Map<String, Integer> out = new java.util.TreeMap<>();
		String prefix = "schemes/known/";
		for (String p : upstreamPaths) {
			if (!p.startsWith(prefix)) continue;
			int slash = p.indexOf('/', prefix.length());
			if (slash < 0) continue;
			String sub = p.substring(prefix.length(), slash);
			if (!eu.solven.matmul.catalog.PerminovKnownAttribution.isMappedSubtree(sub)) {
				out.merge(sub, 1, Integer::sum);
			}
		}
		return out;
	}

	/** Loud, not fatal: a log WARN, a GitHub Actions annotation, and the job summary. */
	private static void reportUnmappedSubtrees(Map<String, Integer> unmapped) {
		if (unmapped.isEmpty()) return;
		StringBuilder md = new StringBuilder("### Perminov mirrors a source we do not import\n\n");
		unmapped.forEach((sub, count) -> {
			log.warn("[unmapped-subtree] schemes/known/{} ({} files) is not mapped in PerminovKnownAttribution — "
					+ "a third-party source nobody imports. Map it and give it an import channel.", sub, count);
			System.out.println("::warning title=Unmapped Perminov known/ subtree::schemes/known/" + sub + " ("
					+ count + " files) is not imported by any job — map it in PerminovKnownAttribution");
			md.append("- `schemes/known/").append(sub).append("/` — ").append(count)
					.append(" files, not mapped in `PerminovKnownAttribution`, imported by no job\n");
		});
		String summary = System.getenv("GITHUB_STEP_SUMMARY");
		if (summary != null && !summary.isBlank()) {
			try {
				Files.writeString(Path.of(summary), md + "\n", java.nio.file.StandardOpenOption.CREATE,
						java.nio.file.StandardOpenOption.APPEND);
			} catch (IOException e) {
				log.warn("could not append to the job summary: {}", e.toString());
			}
		}
	}

	/**
	 * Upstream {@code serendipitous_base/} paths already imported: the
	 * {@code original_source_path} of every file under {@code bud-bases/}, plus those of
	 * the {@code known/} Perminov files at a {@code (shape, rank)} that occurs among the
	 * upstream serendipitous bases (the single variant the pre-2026-09-30 rule let in).
	 * Bounded read: only files at those keys are opened.
	 */
	private static Set<String> existingSerendipitousBasePaths(List<String> upstreamPaths) throws IOException {
		Set<String> serKeys = new HashSet<>();
		for (String path : upstreamPaths) {
			if (!path.startsWith(SER_BASE_DIR)) continue;
			Matcher m = NAME.matcher(path.substring(path.lastIndexOf('/') + 1));
			if (m.matches()) serKeys.add(m.group(1) + "x" + m.group(2) + "x" + m.group(3) + "-r" + m.group(4));
		}
		Set<String> out = new HashSet<>();
		Pattern fn = Pattern.compile("^(\\d+x\\d+x\\d+-r\\d+)-.*\\.json$");
		Pattern src = Pattern.compile("\"original_source_path\"\\s*:\\s*\"([^\"]+)\"");
		for (Path root : new Path[] { BUD_BASES, KNOWN }) {
			if (!Files.isDirectory(root)) continue;
			List<Path> files;
			try (Stream<Path> w = Files.walk(root)) {
				files = w.filter(Files::isRegularFile).toList();
			}
			for (Path f : files) {
				Matcher m = fn.matcher(f.getFileName().toString());
				if (!m.matches() || !serKeys.contains(m.group(1))) continue;
				Matcher s = src.matcher(Files.readString(f));
				if (s.find() && s.group(1).startsWith(SER_BASE_DIR)) out.add(s.group(1));
			}
		}
		return out;
	}

	/** Is a scheme with this exact content (hash7 in the canonical filename) already on
	 *  disk at {@code (shape, rank)}, under {@code known/} or {@code bud-bases/}? */
	private static boolean existsWithHash(int n, int m, int p, int rank, String hash7) throws IOException {
		int maxd = Math.max(n, Math.max(m, p));
		String prefix = n + "x" + m + "x" + p + "-r" + rank + "-";
		for (Path root : new Path[] { BUD_BASES, KNOWN }) {
			Path dir = root.resolve("section" + maxd);
			if (!Files.isDirectory(dir)) continue;
			try (Stream<Path> ls = Files.list(dir)) {
				if (ls.anyMatch(f -> {
					String name = f.getFileName().toString();
					return name.startsWith(prefix) && name.endsWith("-" + hash7 + ".json");
				})) {
					return true;
				}
			}
		}
		return false;
	}

	private static int intArg(String[] args, String key, int dflt) {
		for (String a : args) {
			if (a.startsWith(key + "=")) return Integer.parseInt(a.substring(key.length() + 1));
		}
		return dflt;
	}

	private static boolean flag(String[] args, String key) {
		for (String a : args) if (a.equals(key) || a.equals(key + "=true")) return true;
		return false;
	}

	static byte[] fetchBytes(String url) throws IOException, InterruptedException {
		return fetch(url).getBytes(java.nio.charset.StandardCharsets.UTF_8);
	}

	static String fetch(String url) throws IOException, InterruptedException {
		HttpClient client = HttpClient.newBuilder()
				.followRedirects(HttpClient.Redirect.NORMAL)
				.connectTimeout(Duration.ofSeconds(30))
				.build();
		HttpRequest.Builder rb = HttpRequest.newBuilder(URI.create(url))
				.header("User-Agent", USER_AGENT)
				.timeout(Duration.ofSeconds(60))
				.GET();
		// The tree listing is an api.github.com call (60/h unauthenticated per runner IP);
		// use the workflow token when the job exports one.
		String token = System.getenv("GITHUB_TOKEN");
		if (token != null && !token.isBlank() && url.startsWith("https://api.github.com/")) {
			rb.header("Authorization", "Bearer " + token);
		}
		HttpRequest req = rb.build();
		IOException last = null;
		for (int attempt = 0; attempt <= 2; attempt++) {
			try {
				HttpResponse<String> resp = client.send(req, HttpResponse.BodyHandlers.ofString());
				if (resp.statusCode() / 100 == 2) return resp.body();
				last = new IOException("HTTP " + resp.statusCode() + " for " + url);
			} catch (IOException e) {
				last = e;
			}
			if (attempt < 2) Thread.sleep(2000L * (attempt + 1));
		}
		throw last;
	}
}
