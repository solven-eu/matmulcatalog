package eu.solven.matmul.docs.migrate;

import static org.assertj.core.api.Assertions.assertThat;

import org.junit.jupiter.api.Test;

import tools.jackson.databind.json.JsonMapper;
import tools.jackson.databind.node.ObjectNode;

/**
 * A scheme taken from Perminov's repository is credited to its publisher, not to FMM-Lille: the 395 files
 * recorded under his {@code known/tensor/} mirror (⟨10,10,10⟩=651 among them) showed "FMM-Lille" in the SPA
 * although the bytes are his (user 2026-12-25). Where the RANK comes from is attribution_for_rank's job.
 */
class TestAttributePerminovKnown {
	private static final JsonMapper MAPPER = JsonMapper.builder().build();

	static ObjectNode file(String source, String via, String osp) {
		ObjectNode o = MAPPER.createObjectNode();
		o.put("source", source);
		if (via != null) o.put("imported_via", via);
		o.put("original_source_path", osp);
		return o;
	}

	@Test
	void fmm_credited_perminov_files_get_the_publisher() {
		assertThat(AttributePerminovKnown.publisherOfFmmCredited(file("FMM-Lille", "Perminov FastMatrixMultiplication",
				"schemes/results/ZT/10x10x10_m651_ZT.json"))).hasValue("Perminov 2023");
		assertThat(AttributePerminovKnown.publisherOfFmmCredited(file("FMM-Lille", "Perminov FastMatrixMultiplication",
				"schemes/known/tensor/2x3x10_tensor.mpl"))).hasValue("Perminov 2023");
	}

	@Test
	void other_files_are_left_alone() {
		// FMM-Lille's own artifacts (ImportFmmTensorArtifacts) keep their source.
		assertThat(AttributePerminovKnown.publisherOfFmmCredited(file("FMM-Lille", null, "7x11x30_tensor.mpl")))
				.isEmpty();
		// A third-party mirror keeps its originator.
		assertThat(AttributePerminovKnown.publisherOfFmmCredited(file("FMM-Lille", "Perminov FastMatrixMultiplication",
				"schemes/known/meta_flip_graph/x.m"))).isEmpty();
		assertThat(AttributePerminovKnown.publisherOfFmmCredited(file("Kauers & Wood 2025",
				"Perminov FastMatrixMultiplication", "schemes/results/ZT/x.json"))).isEmpty();
	}
}
