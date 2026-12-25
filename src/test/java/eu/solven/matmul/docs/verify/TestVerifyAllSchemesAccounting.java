package eu.solven.matmul.docs.verify;

import static org.assertj.core.api.Assertions.assertThat;

import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.concurrent.atomic.AtomicInteger;

import org.junit.jupiter.api.Test;

/**
 * Every file the verify step walks must end in a verdict. An {@link OutOfMemoryError} escaped the
 * per-file {@code catch (Exception)}, the executor's {@code Future} swallowed it, and the file was
 * counted nowhere: CI run 51051992112 (2026-12-22) reported 15 850 verified + 1 broken of 16 261
 * files, 410 never judged.
 */
public class TestVerifyAllSchemesAccounting {

	@Test
	public void an_error_while_verifying_counts_as_unreadable() {
		List<String> broken = new ArrayList<>();
		AtomicInteger unreadable = new AtomicInteger();
		VerifyAllSchemes.verifyCounted(Path.of("derived/section28/28x28x28-r1-x.json"), () -> {
			throw new OutOfMemoryError("Java heap space");
		}, broken, unreadable);
		assertThat(unreadable).hasValue(1);
		assertThat(broken).singleElement().asString().contains("OutOfMemoryError").contains("28x28x28-r1-x.json");
	}

	@Test
	public void a_normal_verdict_is_left_alone() {
		List<String> broken = new ArrayList<>();
		AtomicInteger unreadable = new AtomicInteger();
		AtomicInteger ran = new AtomicInteger();
		VerifyAllSchemes.verifyCounted(Path.of("x.json"), ran::incrementAndGet, broken, unreadable);
		assertThat(ran).hasValue(1);
		assertThat(unreadable).hasValue(0);
		assertThat(broken).isEmpty();
	}
}
