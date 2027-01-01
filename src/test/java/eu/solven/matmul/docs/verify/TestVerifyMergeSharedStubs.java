package eu.solven.matmul.docs.verify;

import static org.assertj.core.api.Assertions.assertThat;

import java.io.File;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.stream.Stream;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.docs.VerifySchemes;
import tools.jackson.databind.JsonNode;

/**
 * The kin-row "free merges" ({@code MergeShared} over a stub's own lineage, schemes#40) were written without the
 * full identity check: only the merge replay vouched for them, and {@code VerifySchemes --check=full} skips
 * stubs (it reads matrices only). This replays the small committed {@code MergeShared} stubs and checks each
 * claimed field on the whole tensor, mod a prime, so a wrong merge cannot sit in the catalog unnoticed; the
 * whole set is {@link VerifyMergeSharedStubs}.
 */
public class TestVerifyMergeSharedStubs {
	static final int MAX_DIM = 13;

	@Test
	@org.junit.jupiter.api.Tag("catalog-iterating")
	public void small_merge_shared_stubs_compute_matmul_in_every_claimed_field() throws Exception {
		List<File> small = new ArrayList<>();
		try (Stream<Path> s = Files.walk(Path.of("src/main/resources/catalog/schemes/derived"))) {
			for (Path p : (Iterable<Path>) s.filter(x -> x.toString().endsWith(".json"))::iterator) {
				String text = Files.readString(p);
				if (!text.contains("\"MergeShared\"")) continue;
				JsonNode r = SchemeIO.parseJson(p.toFile());
				JsonNode n = r.get("n");
				if (Math.max(n.get(0).asInt(), Math.max(n.get(1).asInt(), n.get(2).asInt())) > MAX_DIM) continue;
				if (VerifyMergeSharedStubs.hasMergeShared(r)) small.add(p.toFile());
			}
		}
		// ⟨5,7,11⟩:276, ⟨5,8,11⟩:310, ⟨5,9,11⟩:352, ⟨5,10,11⟩:385, ⟨5,7,13⟩:322, ⟨7,13,13⟩:793 on 2027-01-01
		assertThat(small).hasSizeGreaterThanOrEqualTo(4);

		FieldAwareLookup q = new FieldAwareLookup("Q");
		List<String> failures = new ArrayList<>();
		for (File f : small) {
			JsonNode r = SchemeIO.parseJson(f);
			NonCubicBilinearAlgorithm a = VerifySchemes.replayerFor(VerifySchemes.lookupFor(r, q)).replayFromFile(f);
			assertThat(a).as(f.getName()).isNotNull();
			assertThat(a.r).as(f.getName()).isEqualTo(r.path("m").asInt());
			List<String> why = VerifyMergeSharedStubs.check(a, SchemeIO.fieldTags(r), true);
			if (!why.isEmpty()) failures.add(f.getName() + ": " + why);
		}
		assertThat(failures).isEmpty();
	}

	@SuppressWarnings("deprecation")
	@Test
	@org.junit.jupiter.api.Tag("catalog-iterating")
	public void the_check_refuses_a_merge_that_breaks_one_coefficient() throws Exception {
		File f;
		try (Stream<Path> s = Files.walk(Path.of("src/main/resources/catalog/schemes/derived"))) {
			f = s.filter(x -> x.getFileName().toString().startsWith("5x7x11-r276-")).findFirst().orElseThrow().toFile();
		}
		JsonNode r = SchemeIO.parseJson(f);
		NonCubicBilinearAlgorithm a = VerifySchemes.replayerFor(VerifySchemes.lookupFor(r, new FieldAwareLookup("Q")))
				.replayFromFile(f);
		List<String> fields = SchemeIO.fieldTags(r);
		assertThat(VerifyMergeSharedStubs.check(a, fields, true)).isEmpty();

		double[][] w = a.denseW();
		w[0][0] += 1; // what a wrong coefficient in a merged W column looks like
		NonCubicBilinearAlgorithm broken = new NonCubicBilinearAlgorithm(a.n, a.m, a.p, a.denseU(), a.denseV(), w);
		assertThat(VerifyMergeSharedStubs.check(broken, fields, false)).anyMatch(m -> m.startsWith("spot mod"));
		assertThat(VerifyMergeSharedStubs.check(broken, fields, true)).anyMatch(m -> m.startsWith("full mod"));
	}
}
