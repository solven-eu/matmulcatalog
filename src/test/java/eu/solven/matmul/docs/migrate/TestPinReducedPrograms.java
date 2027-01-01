package eu.solven.matmul.docs.migrate;

import static org.assertj.core.api.Assertions.assertThat;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

import org.junit.jupiter.api.AfterEach;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.additions.SlpJson;
import eu.solven.matmul.additions.SlpJson.SchemeSlp;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.docs.migrate.ImportUpstreamSchemeRepos.Candidate;
import eu.solven.matmul.io.UpstreamPin;
import tools.jackson.databind.JsonNode;
import tools.jackson.databind.json.JsonMapper;
import tools.jackson.databind.node.ObjectNode;

/**
 * Addition-reduced files (Perminov's {@code _reduced} layout: fresh variables shared between products) at
 * {@code explicitMaxDim = 0}. Regression (2027-01): {@link ImportUpstreamSchemeRepos#planLarge} dropped every
 * such file, and only the explicit path read them, so once every repository became pin-only no program of
 * Stapleton, minimumnz, viftode4, weihaoyang or Clark's SMRT was ever pulled, silently. They are pinned now,
 * their program attached <b>by reference</b>: counts plus the pin, never the operations.
 */
public class TestPinReducedPrograms {

	private static final JsonMapper MAPPER = JsonMapper.builder().build();

	/**
	 * ⟨2,1,2⟩ = 4 (the outer product) in the reduced layout, with empty fresh-variable lists:
	 * u = (a0, a1, a0, a1), v = (b0, b0, b1, b1), w = C column-major. Its program costs 0 additions.
	 */
	static final String REDUCED_2x1x2 = """
			{"n": [2, 1, 2], "m": 4,
			 "u_fresh": [],
			 "u": [[{"index": 0, "value": 1}], [{"index": 1, "value": 1}], [{"index": 0, "value": 1}], [{"index": 1, "value": 1}]],
			 "v_fresh": [],
			 "v": [[{"index": 0, "value": 1}], [{"index": 0, "value": 1}], [{"index": 1, "value": 1}], [{"index": 1, "value": 1}]],
			 "w_fresh": [],
			 "w": [[{"index": 0, "value": 1}], [{"index": 1, "value": 1}], [{"index": 2, "value": 1}], [{"index": 3, "value": 1}]]}
			""";

	@TempDir
	Path dir;

	private String previousCache;

	@BeforeEach
	void useTempCache() throws Exception {
		previousCache = System.getProperty("matmul.upstream.cache");
		Path cache = dir.resolve("cache");
		Files.createDirectories(cache);
		System.setProperty("matmul.upstream.cache", cache.toString());
	}

	@AfterEach
	void restoreCache() {
		if (previousCache == null) System.clearProperty("matmul.upstream.cache");
		else System.setProperty("matmul.upstream.cache", previousCache);
	}

	private static final Candidate CR7 = new Candidate("schemes/1.4/3x3x7_m49_cr167_cn404_ZT_reduced.json", 3, 3, 7, 49,
			KnownSchemeKeys.ZT, true);
	private static final Candidate CR5 = new Candidate("schemes/1.2/3x3x7_m49_cr160_cn404_ZT_reduced.json", 3, 3, 7, 49,
			KnownSchemeKeys.ZT, true);
	private static final Candidate RANK = new Candidate("schemes/3x3x8_m56_ZT.json", 3, 3, 8, 56, KnownSchemeKeys.ZT,
			false);

	private static java.util.Optional<Candidate> parse(String path) {
		return List.of(CR7, CR5, RANK).stream().filter(c -> c.path().equals(path)).findFirst();
	}

	@Test
	public void plan_large_reads_reduced_files_when_given_the_programs_held() {
		List<String> tree = List.of(CR7.path(), CR5.path(), RANK.path());
		// Before 2027-01 (and still without slpHave): addition-reduced files are left out.
		assertThat(ImportUpstreamSchemeRepos.planLarge(TestPinReducedPrograms::parse, 0, "Clark 2026", tree,
				new HashSet<>(), 32)).containsExactly(RANK);
		// With the programs held: both reduced files are candidates...
		Map<String, Set<String>> slpHave = new java.util.HashMap<>();
		assertThat(ImportUpstreamSchemeRepos.planLarge(TestPinReducedPrograms::parse, 0, "Clark 2026", tree,
				new HashSet<>(), slpHave, 32)).containsExactlyInAnyOrder(CR7, CR5, RANK);
		// ...fewest declared additions first at one key...
		assertThat(ImportUpstreamSchemeRepos.prioritise(List.of(CR7, CR5), c -> 49)).containsExactly(CR5, CR7);
		assertThat(ImportUpstreamSchemeRepos.declaredReducedAdditions(CR5.path())).isEqualTo(160);
		// ...and none once this source's program is attached at that key; another source's does not count.
		slpHave.put(KnownSchemeKeys.key(3, 3, 7, 49, KnownSchemeKeys.ZT), new HashSet<>(Set.of("Stapleton 2026")));
		assertThat(ImportUpstreamSchemeRepos.planLarge(TestPinReducedPrograms::parse, 0, "Clark 2026", tree,
				new HashSet<>(), slpHave, 32)).contains(CR7, CR5);
		slpHave.get(KnownSchemeKeys.key(3, 3, 7, 49, KnownSchemeKeys.ZT)).add("Clark 2026");
		assertThat(ImportUpstreamSchemeRepos.planLarge(TestPinReducedPrograms::parse, 0, "Clark 2026", tree,
				new HashSet<>(), slpHave, 32)).containsExactly(RANK);
	}

	@Test
	public void a_program_is_attached_by_reference_never_copied() throws Exception {
		JsonNode reduced = MAPPER.readTree(REDUCED_2x1x2);
		NonCubicBilinearAlgorithm alg = SchemeIO.readReduced(reduced);
		SchemeSlp program = SlpJson.fromFreshVars(reduced);
		assertThat(program.reconstructs(alg)).isTrue();

		byte[] raw = REDUCED_2x1x2.getBytes(StandardCharsets.UTF_8);
		String sha = UpstreamPin.sha256(raw);
		UpstreamPin pin = new UpstreamPin("lclarko/smrt-fmm-schemes", "ZT", "0123456789abcdef".repeat(4),
				"schemes/2x1x2_m4_cr0_cn4_ZT_reduced.json", sha);

		// A held file with the same matrices and a costlier program: the new one is attached, by reference.
		Path held = dir.resolve("2x1x2-r4-held.json");
		SchemeIO.write(alg, held.toFile());
		ObjectNode root = (ObjectNode) SchemeIO.parseJson(held.toFile());
		root.put("min_additions", 3);
		eu.solven.matmul.catalog.MatrixJsonFormatter.write(held.toFile(), root);

		assertThat(ImportUpstreamSchemeRepos.attachProgramRef(held.toFile(), alg, program, pin, "m", "Clark 2026"))
				.isTrue();
		JsonNode after = SchemeIO.parseJson(held.toFile());
		assertThat(after.path("min_additions").asInt()).isEqualTo(program.additions());
		JsonNode slp = after.get("slp");
		assertThat(SlpJson.isPinnedProgram(slp)).isTrue();
		assertThat(slp.path("upstream").asString()).isEqualTo(pin.ref());
		assertThat(slp.path("source").asString()).isEqualTo("Clark 2026");
		assertThat(slp.has("a") || slp.has("b") || slp.has("out")).as("no operation is copied").isFalse();

		// The same program again: nothing better, nothing written.
		assertThat(ImportUpstreamSchemeRepos.attachProgramRef(held.toFile(), alg, program, pin, "m", "Clark 2026"))
				.isFalse();

		// VerifySchemes --check=slp: unchecked while the pin is not cached, replayed once it is.
		assertThat(eu.solven.matmul.docs.VerifySchemes.slpViolation(after)).isNull();
		Files.write(UpstreamPin.cacheDir().resolve(sha), raw);
		assertThat(eu.solven.matmul.docs.VerifySchemes.slpViolation(after)).isNull();

		// A pinned program that does not replay to the file's matrices is reported.
		ObjectNode other = (ObjectNode) after.deepCopy();
		NonCubicBilinearAlgorithm swapped = new NonCubicBilinearAlgorithm(2, 1, 2, alg.denseU(), alg.denseV(),
				permuteColumns(alg.denseW()));
		Path wrong = dir.resolve("2x1x2-r4-wrong.json");
		SchemeIO.write(swapped, wrong.toFile());
		ObjectNode wrongRoot = (ObjectNode) SchemeIO.parseJson(wrong.toFile());
		wrongRoot.set("slp", other.get("slp"));
		assertThat(eu.solven.matmul.docs.VerifySchemes.slpViolation(wrongRoot)).contains("does not replay");
	}

	/** W with products 0 and 1 exchanged: a different (wrong) scheme with the same shapes. */
	private static double[][] permuteColumns(double[][] w) {
		double[][] out = new double[w.length][];
		for (int i = 0; i < w.length; i++) {
			out[i] = w[i].clone();
			double t = out[i][0];
			out[i][0] = out[i][1];
			out[i][1] = t;
		}
		return out;
	}
}
