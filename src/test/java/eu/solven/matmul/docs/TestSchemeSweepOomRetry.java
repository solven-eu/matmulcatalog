package eu.solven.matmul.docs;

import static org.assertj.core.api.Assertions.assertThat;
import static org.assertj.core.api.Assertions.assertThatThrownBy;

import java.util.concurrent.atomic.AtomicInteger;

import org.junit.jupiter.api.Test;

/**
 * A sweep that runs out of memory releases its matrix caches and retries the shape once. Without it a full heap
 * stayed full (every cache is a share of the heap) and the 2027-01-01 33..40 sweep failed 275 heavy shapes in a
 * row, a few seconds apart.
 */
class TestSchemeSweepOomRetry {

	@Test
	void one_oom_releases_the_caches_and_retries() {
		AtomicInteger calls = new AtomicInteger(), released = new AtomicInteger();
		String out = SchemeSweep.withOomRetry("s", () -> {
			if (calls.incrementAndGet() == 1) throw new OutOfMemoryError("test");
			return "built";
		}, released::incrementAndGet);
		assertThat(out).isEqualTo("built");
		assertThat(calls).hasValue(2);
		assertThat(released).hasValue(1);
	}

	@Test
	void a_second_oom_propagates() {
		AtomicInteger released = new AtomicInteger();
		assertThatThrownBy(() -> SchemeSweep.withOomRetry("s", () -> {
			throw new OutOfMemoryError("test");
		}, released::incrementAndGet)).isInstanceOf(OutOfMemoryError.class);
		assertThat(released).hasValue(1);
	}

	@Test
	void no_oom_no_release() {
		AtomicInteger released = new AtomicInteger();
		assertThat(SchemeSweep.withOomRetry("s", () -> 7, released::incrementAndGet)).isEqualTo(7);
		assertThat(released).hasValue(0);
	}

	@Test
	void releasing_every_cache_does_not_throw() {
		SchemeSweep.releaseMemoryCaches();
	}
}
