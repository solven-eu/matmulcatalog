package eu.solven.matmul.search;

import java.nio.file.Path;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.SymmetryTransforms;
import eu.solven.matmul.catalog.Lineage;
import eu.solven.matmul.catalog.SchemeIO;
import tools.jackson.databind.JsonNode;

/**
 * The exact, durable lineage ref of a scheme taken from a catalog file and used in a given
 * orientation: the file's NATIVE {@code shape@hash}, wrapped in the exact-perm {@link Lineage.Transpose}
 * that reproduces the oriented scheme (bit-exact, checked by content hash), never an oriented
 * {@code NxMxP@hash} the replay must re-derive (ambiguous for equal axes) and never a bare shape
 * (which follows the catalog-best and drifts). Shared by the materialiser's projection parents and
 * {@code FreezeLineageLeaves}.
 */
public final class ExactLeafRef {
	private ExactLeafRef() {}

	/**
	 * @param src      the file the scheme was read from
	 * @param oriented the scheme as used (already oriented to the target shape)
	 * @param replayer resolves {@code src} to its native-orientation scheme
	 * @throws IllegalStateException if {@code src} has no hash, or no S3 perm of it reproduces {@code oriented}
	 */
	public static Lineage.Node of(Path src, NonCubicBilinearAlgorithm oriented, LineageReplayer replayer) {
		int n = oriented.n, m = oriented.m, p = oriented.p;
		String hash;
		JsonNode root;
		try {
			root = SchemeIO.parseJson(src.toFile());
			hash = SchemeIO.readHash(root);
		} catch (Exception e) {
			throw new IllegalStateException(src + " unreadable — refusing a bare ref for ⟨" + n + "," + m + "," + p + "⟩", e);
		}
		if (hash == null || hash.isBlank()) hash = hashFromFilename(src);
		if (hash == null || hash.isBlank()) {
			throw new IllegalStateException(src.getFileName() + " has no content hash — refusing a bare ref.");
		}
		JsonNode shp = root.get("n");
		if (shp == null || !shp.isArray() || shp.size() != 3) {
			throw new IllegalStateException(src.getFileName() + " has no n[] shape.");
		}
		int nn = shp.get(0).asInt(), nm = shp.get(1).asInt(), np = shp.get(2).asInt();
		Lineage.Node atom = new Lineage.Atom(nn + "x" + nm + "x" + np + "@" + hash);
		NonCubicBilinearAlgorithm nativeAlg = replayer.replayFromFile(src.toFile());
		String wanted = SchemeIO.contentHash(oriented);
		if (nn == n && nm == m && np == p && SchemeIO.contentHash(nativeAlg).equals(wanted)) return atom;
		for (SymmetryTransforms.S3Variant v : SymmetryTransforms.s3OrbitWithPerms(nativeAlg)) {
			NonCubicBilinearAlgorithm a = v.alg();
			if (a.n == n && a.m == m && a.p == p && SchemeIO.contentHash(a).equals(wanted)) {
				return new Lineage.Transpose(atom, v.perm());
			}
		}
		throw new IllegalStateException("⟨" + n + "," + m + "," + p + "⟩: no S3 perm of " + src.getFileName()
				+ " reproduces the scheme as used — refusing an ambiguous ref.");
	}

	/** Content hash from a scheme filename's {@code -<hash7>.json} suffix (older imports carry no {@code hash}). */
	static String hashFromFilename(Path src) {
		java.util.regex.Matcher mt = java.util.regex.Pattern.compile("-([0-9a-f]{4,})\\.json$")
				.matcher(src.getFileName().toString());
		return mt.find() ? mt.group(1) : null;
	}
}
