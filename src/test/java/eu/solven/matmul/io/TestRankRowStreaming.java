package eu.solven.matmul.io;

import static org.assertj.core.api.Assertions.assertThat;

import java.nio.charset.StandardCharsets;
import java.util.Optional;

import org.junit.jupiter.api.Test;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.catalog.SchemeIO;

import tools.jackson.databind.json.JsonMapper;
import tools.jackson.databind.node.ArrayNode;
import tools.jackson.databind.node.ObjectNode;

/**
 * The streaming rank-row reader ({@link RankRowSchemeJson#readStreaming}) must read exactly what the tree reader
 * reads, and decline every other layout so {@link UpstreamPin#decode} falls back to the tree. It exists because the
 * Jackson tree of a dim-30+ Sidebottom / He pin (an {@code ObjectNode} per entry) took over 1 GB: a whole-catalog
 * replay at 2 GB ran out of heap decoding one pin (2027-01-01).
 */
public class TestRankRowStreaming {
	private static final JsonMapper MAPPER = JsonMapper.builder().build();

	/** Naive ⟨2,3,2⟩ (rank 12) in rank rows, values 3 · 1/2 · 2/3 as upstream writes them (ints, string fractions). */
	private static ObjectNode naive(boolean pairs, boolean transposeW, boolean rankKey) {
		int n = 2, m = 3, p = 2, r = n * m * p;
		ObjectNode root = MAPPER.createObjectNode();
		String suffix = pairs ? "_sparse" : "";
		ArrayNode u = MAPPER.createArrayNode(), v = MAPPER.createArrayNode(), w = MAPPER.createArrayNode();
		for (int i = 0; i < n; i++) {
			for (int j = 0; j < m; j++) {
				for (int l = 0; l < p; l++) {
					entry(u.addArray(), pairs, i * m + j, 3);
					entry(v.addArray(), pairs, j * p + l, "1/2");
					entry(w.addArray(), pairs, transposeW ? l * n + i : i * p + l, "2/3");
				}
			}
		}
		// Keys deliberately out of the usual order: factors first, shape and rank last.
		root.set("u" + suffix, u);
		root.set("v" + suffix, v);
		root.set("w" + suffix, w);
		root.putArray(rankKey ? "dimensions" : "n").add(n).add(m).add(p);
		root.put(rankKey ? "rank" : "m", r);
		return root;
	}

	private static void entry(ArrayNode row, boolean pairs, int index, Object value) {
		if (pairs) {
			ArrayNode e = row.addArray().add(index);
			if (value instanceof Integer i) e.add(i);
			else e.add((String) value);
		} else {
			ObjectNode e = row.addObject().put("index", index);
			if (value instanceof Integer i) e.put("value", i);
			else e.put("value", (String) value);
		}
	}

	@Test
	public void streaming_reads_exactly_what_the_tree_reads() throws Exception {
		for (boolean pairs : new boolean[] { false, true }) {
			for (boolean transposeW : new boolean[] { false, true }) {
				for (boolean rankKey : new boolean[] { false, true }) {
					ObjectNode root = naive(pairs, transposeW, rankKey);
					byte[] json = MAPPER.writeValueAsString(root).getBytes(StandardCharsets.UTF_8);
					NonCubicBilinearAlgorithm tree = RankRowSchemeJson.read(MAPPER.readTree(json));
					Optional<NonCubicBilinearAlgorithm> streamed = RankRowSchemeJson.readStreaming(json);
					assertThat(streamed).as("pairs=%s transposeW=%s rankKey=%s", pairs, transposeW, rankKey).isPresent();
					assertThat(SchemeIO.contentHash(streamed.get())).isEqualTo(SchemeIO.contentHash(tree));
					assertThat(UpstreamPin.decode(json, "x.json").r).isEqualTo(12);
				}
			}
		}
	}

	@Test
	public void a_repeated_index_in_a_row_is_summed_like_the_tree_reader() throws Exception {
		ObjectNode root = naive(true, false, false);
		// Split the first u entry (index 0, value 3) into 1 + 2 on the same index.
		ArrayNode first = (ArrayNode) root.get("u_sparse").get(0);
		first.removeAll();
		first.addArray().add(0).add(1);
		first.addArray().add(0).add(2);
		byte[] json = MAPPER.writeValueAsString(root).getBytes(StandardCharsets.UTF_8);
		assertThat(SchemeIO.contentHash(RankRowSchemeJson.readStreaming(json).orElseThrow()))
				.isEqualTo(SchemeIO.contentHash(RankRowSchemeJson.read(MAPPER.readTree(json))));
	}

	@Test
	public void other_layouts_are_declined() throws Exception {
		// Perminov's dense layout: rows of numbers.
		String dense = "{\"n\":[1,1,1],\"m\":1,\"u\":[[1]],\"v\":[[1]],\"w\":[[1]]}";
		assertThat(RankRowSchemeJson.readStreaming(dense.getBytes(StandardCharsets.UTF_8))).isEmpty();
		// w with one row per output position, not per product (Perminov's _reduced): rank mismatch.
		ObjectNode root = naive(true, false, false);
		((ArrayNode) root.get("w_sparse")).remove(0);
		assertThat(RankRowSchemeJson.readStreaming(MAPPER.writeValueAsString(root).getBytes(StandardCharsets.UTF_8)))
				.isEmpty();
		// Not an object at all.
		assertThat(RankRowSchemeJson.readStreaming("[1,2]".getBytes(StandardCharsets.UTF_8))).isEmpty();
	}
}
