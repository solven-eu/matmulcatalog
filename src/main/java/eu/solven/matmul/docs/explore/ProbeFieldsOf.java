package eu.solven.matmul.docs.explore;

import java.io.File;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.FieldAwareLookup;
import eu.solven.matmul.catalog.SchemeIO;
import eu.solven.matmul.docs.migrate.NarrowFields;
import eu.solven.matmul.search.LineageReplayer;
import lombok.extern.slf4j.Slf4j;

/**
 * Print, for each scheme file given (explicit or stub, replayed), the fields it is exactly valid over
 * ({@link NarrowFields#verifyFields}) next to the {@code fields[]} it claims. Answers "is this Q scheme
 * also an F₃ scheme?" for files above NarrowFields' verification cap, whose F₂/F₃ tags were expanded
 * mechanically.
 *
 * <p>{@code --no-fields} skips the field verification (just replay, rank and hash).</p>
 *
 * <pre>mvn -q -ntp exec:java -Dexec.mainClass=eu.solven.matmul.docs.explore.ProbeFieldsOf -Dexec.args="file1.json file2.json"</pre>
 */
@Slf4j
public final class ProbeFieldsOf {
	private ProbeFieldsOf() {}

	public static void main(String[] args) throws Exception {
		LineageReplayer replayer = LineageReplayer.withDefaultPool(new FieldAwareLookup("Q"));
		boolean fields = !java.util.List.of(args).contains("--no-fields");
		for (String a : args) {
			if (a.startsWith("--")) continue;
			File f = new File(a);
			NonCubicBilinearAlgorithm alg = replayer.replayFromFile(f);
			tools.jackson.databind.JsonNode root = SchemeIO.parseJson(f);
			log.info("{} ⟨{},{},{}⟩ recorded m={} replay r={} hash={} stamped hash {} claims {} — exactly valid over {}", f.getName(), alg.n, alg.m, alg.p,
					root.path("m").asInt(-1), alg.r, SchemeIO.contentHash(alg).substring(0, 7),
					String.valueOf(SchemeIO.readHash(root)).substring(0, 7), SchemeIO.fieldTags(root),
					fields ? NarrowFields.verifyFields(alg) : "(not checked: --no-fields)");
		}
	}
}
