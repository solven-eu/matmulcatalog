package eu.solven.matmul.recombination;

import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;

import eu.solven.matmul.ExactColumnsBuilder;
import eu.solven.matmul.FactorMatrix;
import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.Rational;

/**
 * Shared-factor compression of a bilinear scheme ("merging products that share a factor"), exact.
 *
 * <p>A scheme is a sum of rank-one terms {@code Σ_k u_k ⊗ v_k ⊗ w_k}. Group the products whose
 * factor on one axis is the same direction, {@code u_k = c_k·u}: their part of the tensor is the
 * slice {@code u ⊗ S}, {@code S = Σ_k c_k v_k ⊗ w_k}, a matrix of rank {@code ρ ≤ |group|}. Writing
 * {@code S} as {@code ρ} rank-one terms replaces the group by {@code ρ} products, so the group saves
 * {@code |group| − ρ}. Two products sharing two factor directions ({@code (u,v)}, {@code (u,w)} or
 * {@code (v,w)}) are the {@code ρ = 1} case: one product whose third factor is the sum. The
 * tensor is unchanged, entry by entry, so the result computes the same matmul over every field the
 * input does whose characteristic does not divide a new denominator (the rank decomposition of
 * {@code S} divides only by pivots of {@code S}'s own coordinates; see {@link #compress}).</p>
 *
 * <p>Where it bites: block recombinations on uneven splits. A leaf product whose factor lies on
 * cells one of the outer operand's blocks does not reach reads the same form as a product of
 * another outer product; inside a single published scheme such coincidences are rare, across the
 * leaves of a composition they are not (Aviv Orly, matmulcatalog issues #33 and his release r10:
 * "shared-factor compression").</p>
 *
 * <p>{@link #compress} is deterministic (axes U, V, W in turn, groups in order of their first
 * product, until a full round changes nothing), so {@code Lineage.MergeShared} replays it exactly.
 * It is a greedy pass: an <strong>upper bound</strong> on what merging can save, not the optimum
 * (grouping on U first may consume a product a V group would have used better).</p>
 *
 * <p><strong>Prime characteristic.</strong> {@link #compressWithStats(NonCubicBilinearAlgorithm, int)} with
 * {@code mod = p} (2 or 3) runs the same pass in {@code GF(p)}: every coefficient is reduced mod {@code p}
 * (symmetric representatives, {@code {0,1}} for 2 and {@code {-1,0,1}} for 3), directions, slice ranks and the
 * slice identity are computed mod {@code p}. More products coincide there ({@code u} and {@code -u} are one
 * direction in characteristic 2), and it is the only pass an F₂-only scheme admits: its tensor identity holds
 * mod 2 only, so the rational pass would merge the wrong tensor. The layers record {@code mod}, and their replay
 * reduces its input mod {@code p} first; the output is valid over {@code GF(p)} only.</p>
 */
public final class SharedFactorMerge {
	private SharedFactorMerge() {}

	/**
	 * The coefficient arithmetic of one pass: exact rationals ({@code p = 0}) or {@code GF(p)} with symmetric
	 * integer representatives. Every value a pass produces goes through {@link #norm}.
	 */
	static final class Arith {
		static final Arith Q = new Arith(0);
		final int p;
		private final java.math.BigInteger bigP;

		private Arith(int p) {
			this.p = p;
			this.bigP = java.math.BigInteger.valueOf(p);
		}

		static Arith of(int mod) {
			if (mod == 0) return Q;
			if (mod != 2 && mod != 3 && !java.math.BigInteger.valueOf(mod).isProbablePrime(30))
				throw new IllegalArgumentException("MergeShared modulus must be 0 (ℚ) or a prime, got " + mod);
			return new Arith(mod);
		}

		/**
		 * Shared instances of the small integers: a dim-32 scheme holds millions of ±1 coefficients, one
		 * {@code Rational} (two {@code BigInteger}s) each, and the 17–32 projection sweep ran out of memory on
		 * them (2027-01-01, 18M live Rationals at 8 GB).
		 */
		private static final Rational[] SMALL = new Rational[33];
		static {
			for (int i = 0; i < SMALL.length; i++) SMALL[i] = Rational.of(i - 16);
		}

		static Rational intern(Rational q) {
			if (q.isInteger() && q.num().bitLength() < 5) {
				int v = q.num().intValue();
				if (v >= -16 && v <= 16) return SMALL[v + 16];
			}
			return q;
		}

		Rational norm(Rational q) {
			if (p == 0) return intern(q);
			java.math.BigInteger d = q.den().mod(bigP);
			if (d.signum() == 0)
				throw new ArithmeticException("coefficient " + q + " has a denominator divisible by " + p);
			long v = q.num().mod(bigP).multiply(d.modInverse(bigP)).mod(bigP).longValue();
			if (v > p / 2) v -= p;
			return intern(Rational.of(v));
		}

		Rational add(Rational a, Rational b) {
			return norm(a.add(b));
		}

		Rational sub(Rational a, Rational b) {
			return norm(a.subtract(b));
		}

		Rational mul(Rational a, Rational b) {
			return norm(a.multiply(b));
		}

		Rational inv(Rational q) {
			if (p == 0) return new Rational(q.den(), q.num());
			Rational n = norm(q);
			if (n.isZero()) throw new ArithmeticException("no inverse of 0 mod " + p);
			return norm(Rational.of(n.num().mod(bigP).modInverse(bigP).longValue()));
		}
	}

	/** One exact sparse vector: ascending indices, non-zero values. */
	record Vec(int[] idx, Rational[] val) {
		boolean isZero() {
			return idx.length == 0;
		}

		/** Direction key: the vector divided by its first non-zero. */
		String key() {
			return key(Arith.Q);
		}

		String key(Arith ar) {
			if (idx.length == 0) return "0";
			Rational inv = ar.inv(val[0]);
			StringBuilder sb = new StringBuilder(idx.length * 6);
			for (int i = 0; i < idx.length; i++) sb.append(idx[i]).append(':').append(ar.mul(val[i], inv)).append(',');
			return sb.toString();
		}
	}

	/**
	 * One recorded merge: the products {@code products} (indices into the step's input) share the
	 * direction of {@code products[0]}'s factor on {@code axis} (0=U, 1=V, 2=W), product {@code i}'s being
	 * {@code scale[i]} times it. Their slice is rewritten as {@code coefX.length} products: term {@code j}
	 * keeps the shared factor and takes {@code Σ_i coefX[j][i]·X(basisX[i])} and
	 * {@code Σ_i coefY[j][i]·Y(basisY[i])} on the two other axes ({@code X} = axis+1, {@code Y} = axis+2,
	 * mod 3), the basis indices again naming input products. Exact rationals; nothing re-derived.
	 */
	public record Group(int axis, int[] products, Rational[] scale, int[] basisX, int[] basisY, Rational[][] coefX,
			Rational[][] coefY) {
		public int saved() {
			return products.length - coefX.length;
		}
	}

	/**
	 * One {@code Lineage.MergeShared} layer: drop the products {@code drop} (a zero factor), replace each
	 * group by its terms. Output order: untouched products in input order, then each group's terms.
	 */
	public record Step(int[] drop, List<Group> groups, int mod) {
		/** A layer over ℚ (the historical form, no {@code mod} key). */
		public Step(int[] drop, List<Group> groups) {
			this(drop, groups, 0);
		}

		public int saved() {
			int s = drop.length;
			for (Group g : groups) s += g.saved();
			return s;
		}
	}

	/** Statistics of a compression: ranks, products saved per axis (0=U,1=V,2=W), layers. */
	public record Stats(int rankBefore, int rankAfter, int[] groupsMerged, int[] savedByAxis, int rounds) {
		public int saved() {
			return rankBefore - rankAfter;
		}
	}

	/** Result of {@link #compressWithStats}: the scheme and the layers that produce it from the input. */
	public record Result(NonCubicBilinearAlgorithm alg, Stats stats, List<Step> steps) {}

	/** The fully compressed scheme (greedy to a fixpoint). */
	public static NonCubicBilinearAlgorithm compress(NonCubicBilinearAlgorithm a) {
		return compressWithStats(a).alg();
	}

	/**
	 * Greedy compression to a fixpoint, recorded as layers: first the dead products, then per round
	 * and per axis (U, V, W) one layer of groups. Deterministic.
	 */
	public static Result compressWithStats(NonCubicBilinearAlgorithm a) {
		return compressWithStats(a, 0);
	}

	/**
	 * {@link #compressWithStats(NonCubicBilinearAlgorithm)} in characteristic {@code mod} ({@code 0} = ℚ, else a
	 * prime: every coefficient is read mod {@code mod}, see the class comment). A scheme with a coefficient whose
	 * denominator {@code mod} divides is not valid over {@code GF(mod)}: {@link ArithmeticException}.
	 */
	public static Result compressWithStats(NonCubicBilinearAlgorithm a, int mod) {
		Arith ar = Arith.of(mod);
		List<Vec[]> prods = products(a, ar);
		List<Step> steps = new ArrayList<>();
		List<Integer> dead = new ArrayList<>();
		for (int k = 0; k < prods.size(); k++) {
			Vec[] t = prods.get(k);
			if (t[0].isZero() || t[1].isZero() || t[2].isZero()) dead.add(k);
		}
		if (!dead.isEmpty()) {
			Step s = new Step(dead.stream().mapToInt(Integer::intValue).toArray(), List.of(), mod);
			steps.add(s);
			prods = apply(prods, s);
		}
		int[] groups = new int[3], saved = new int[3];
		int rounds = 0;
		boolean changed = true;
		while (changed) {
			changed = false;
			rounds++;
			for (int axis = 0; axis < 3; axis++) {
				List<Group> gs = planAxis(prods, axis, ar);
				if (gs.isEmpty()) continue;
				Step s = new Step(new int[0], gs, mod);
				steps.add(s);
				prods = apply(prods, s);
				changed = true;
				saved[axis] += s.saved();
				groups[axis] += gs.size();
			}
		}
		NonCubicBilinearAlgorithm out = steps.isEmpty() ? a : build(a, prods);
		return new Result(out, new Stats(a.r, out.r, groups, saved, rounds), steps);
	}

	public static Stats analyze(NonCubicBilinearAlgorithm a) {
		return compressWithStats(a).stats();
	}

	/** Replay of one recorded layer (checks each group's shared direction and slice identity). */
	public static NonCubicBilinearAlgorithm apply(NonCubicBilinearAlgorithm a, Step step) {
		return build(a, apply(products(a, Arith.of(step.mod())), step));
	}

	static List<Vec[]> products(NonCubicBilinearAlgorithm a) {
		return products(a, Arith.Q);
	}

	/** The products of {@code a}, each coefficient read in {@code ar} (reduced mod p; zeros dropped). */
	static List<Vec[]> products(NonCubicBilinearAlgorithm a, Arith ar) {
		List<Vec[]> prods = new ArrayList<>(a.r);
		for (int k = 0; k < a.r; k++)
			prods.add(new Vec[] { column(a.u(), k, ar), column(a.v(), k, ar), column(a.w(), k, ar) });
		return prods;
	}

	/** One recorded layer on products already read in the layer's arithmetic. */
	static List<Vec[]> apply(List<Vec[]> prods, Step step) {
		Arith ar = Arith.of(step.mod());
		boolean[] gone = new boolean[prods.size()];
		for (int d : step.drop()) {
			Vec[] t = prods.get(d);
			if (!(t[0].isZero() || t[1].isZero() || t[2].isZero()))
				throw new IllegalStateException("MergeShared drops product " + d + ", which is not zero");
			gone[d] = true;
		}
		List<Vec[]> tail = new ArrayList<>();
		for (Group g : step.groups()) {
			for (int k : g.products()) {
				if (gone[k]) throw new IllegalStateException("MergeShared uses product " + k + " twice");
				gone[k] = true;
			}
			tail.addAll(replacement(prods, g, ar));
		}
		List<Vec[]> out = new ArrayList<>(prods.size());
		for (int k = 0; k < prods.size(); k++) if (!gone[k]) out.add(prods.get(k));
		out.addAll(tail);
		return out;
	}

	private static List<Vec[]> replacement(List<Vec[]> prods, Group g, Arith ar) {
		int axis = g.axis(), ax1 = (axis + 1) % 3, ax2 = (axis + 2) % 3;
		Vec base = prods.get(g.products()[0])[axis];
		for (int i = 0; i < g.products().length; i++) {
			if (!same(scaled(base, g.scale()[i], ar), prods.get(g.products()[i])[axis]))
				throw new IllegalStateException("MergeShared group: product " + g.products()[i] + " does not share the factor");
		}
		List<Vec> bx = new ArrayList<>(), by = new ArrayList<>();
		for (int k : g.basisX()) bx.add(prods.get(k)[ax1]);
		for (int k : g.basisY()) by.add(prods.get(k)[ax2]);
		List<Vec[]> out = new ArrayList<>();
		for (int j = 0; j < g.coefX().length; j++) {
			Vec[] t = new Vec[3];
			t[axis] = base;
			t[ax1] = combine(bx, g.coefX()[j], ar);
			t[ax2] = combine(by, g.coefY()[j], ar);
			out.add(t);
		}
		// the slice identity Σ scale_i x_i ⊗ y_i = Σ_j x'_j ⊗ y'_j, exactly
		java.util.TreeMap<Long, Rational> lhs = new java.util.TreeMap<>(), rhs = new java.util.TreeMap<>();
		for (int i = 0; i < g.products().length; i++) {
			Vec[] p = prods.get(g.products()[i]);
			addOuter(lhs, p[ax1], p[ax2], g.scale()[i], ar);
		}
		for (Vec[] t : out) addOuter(rhs, t[ax1], t[ax2], Rational.ONE, ar);
		lhs.values().removeIf(Rational::isZero);
		rhs.values().removeIf(Rational::isZero);
		if (!lhs.equals(rhs)) throw new IllegalStateException("MergeShared group does not preserve its slice");
		return out;
	}

	private static void addOuter(java.util.TreeMap<Long, Rational> acc, Vec x, Vec y, Rational c, Arith ar) {
		for (int i = 0; i < x.idx().length; i++)
			for (int j = 0; j < y.idx().length; j++)
				acc.merge(((long) x.idx()[i] << 32) | y.idx()[j], ar.mul(ar.mul(x.val()[i], y.val()[j]), c), ar::add);
	}

	private static boolean same(Vec a, Vec b) {
		return java.util.Arrays.equals(a.idx(), b.idx()) && java.util.Arrays.equals(a.val(), b.val());
	}

	private static Vec scaled(Vec v, Rational c, Arith ar) {
		Rational[] val = new Rational[v.val().length];
		for (int i = 0; i < val.length; i++) val[i] = ar.mul(v.val()[i], c);
		return new Vec(v.idx(), val);
	}

	private static List<Group> planAxis(List<Vec[]> prods, int axis, Arith ar) {
		Map<String, List<Integer>> byKey = new LinkedHashMap<>();
		for (int k = 0; k < prods.size(); k++)
			byKey.computeIfAbsent(prods.get(k)[axis].key(ar), x -> new ArrayList<>()).add(k);
		List<Group> out = new ArrayList<>();
		for (List<Integer> g : byKey.values()) {
			if (g.size() < 2) continue;
			Group gr = reduceSlice(prods, g, axis, ar);
			if (gr != null) out.add(gr);
		}
		return out;
	}

	/**
	 * The group's slice {@code S = Σ c_k x_k ⊗ y_k} (x, y = the two other factors) rewritten as
	 * {@code rank(S)} terms, or {@code null} when that saves nothing.
	 */
	static Group reduceSlice(List<Vec[]> prods, List<Integer> g, int axis) {
		return reduceSlice(prods, g, axis, Arith.Q);
	}

	static Group reduceSlice(List<Vec[]> prods, List<Integer> g, int axis, Arith ar) {
		int ax1 = (axis + 1) % 3, ax2 = (axis + 2) % 3;
		Vec base = prods.get(g.get(0))[axis];
		Rational baseInv = ar.inv(base.val()[0]);
		int n = g.size();
		Rational[] c = new Rational[n];
		Vec[] xs = new Vec[n], ys = new Vec[n];
		for (int t = 0; t < n; t++) {
			Vec[] pr = prods.get(g.get(t));
			c[t] = ar.mul(pr[axis].val()[0], baseInv); // u_t = c_t · base
			xs[t] = pr[ax1];
			ys[t] = pr[ax2];
		}
		Basis bx = Basis.of(xs, ar), by = Basis.of(ys, ar);
		int rx = bx.vectors.size(), ry = by.vectors.size();
		Rational[][] M = new Rational[rx][ry];
		for (int i = 0; i < rx; i++) for (int j = 0; j < ry; j++) M[i][j] = Rational.ZERO;
		for (int t = 0; t < n; t++) {
			Rational[] cx = bx.coords.get(t), cy = by.coords.get(t);
			for (int i = 0; i < rx; i++) {
				if (cx[i].isZero()) continue;
				Rational f = ar.mul(cx[i], c[t]);
				for (int j = 0; j < ry; j++) if (!cy[j].isZero()) M[i][j] = ar.add(M[i][j], ar.mul(f, cy[j]));
			}
		}
		List<Rational[]> as = new ArrayList<>(), bs = new ArrayList<>();
		while (true) {
			int pi = -1, pj = -1;
			outer: for (int i = 0; i < rx; i++)
				for (int j = 0; j < ry; j++)
					if (!M[i][j].isZero()) {
						pi = i;
						pj = j;
						break outer;
					}
			if (pi < 0) break;
			Rational pinv = ar.inv(M[pi][pj]);
			Rational[] a = new Rational[rx], b = new Rational[ry];
			for (int i = 0; i < rx; i++) a[i] = M[i][pj];
			for (int j = 0; j < ry; j++) b[j] = ar.mul(M[pi][j], pinv);
			for (int i = 0; i < rx; i++) {
				if (a[i].isZero()) continue;
				for (int j = 0; j < ry; j++) if (!b[j].isZero()) M[i][j] = ar.sub(M[i][j], ar.mul(a[i], b[j]));
			}
			as.add(a);
			bs.add(b);
			if (as.size() >= n) return null;
		}
		int[] products = g.stream().mapToInt(Integer::intValue).toArray();
		int[] basisX = new int[rx], basisY = new int[ry];
		for (int i = 0; i < rx; i++) basisX[i] = products[bx.positions.get(i)];
		for (int i = 0; i < ry; i++) basisY[i] = products[by.positions.get(i)];
		return new Group(axis, products, c, basisX, basisY, as.toArray(new Rational[0][]), bs.toArray(new Rational[0][]));
	}

	/** A basis of span{vecs} chosen among the vecs, with each vec's coordinates in it. */
	static final class Basis {
		final List<Vec> vectors = new ArrayList<>();
		final List<Integer> positions = new ArrayList<>();
		final List<Rational[]> coords = new ArrayList<>();

		static Basis of(Vec[] vecs) {
			return of(vecs, Arith.Q);
		}

		static Basis of(Vec[] vecs, Arith ar) {
			Basis b = new Basis();
			// echelon rows (dense over the union support) with their expression in the basis
			List<TreeMap<Integer, Rational>> ech = new ArrayList<>();
			List<Integer> piv = new ArrayList<>();
			List<Rational[]> expr = new ArrayList<>();
			int n = vecs.length;
			List<Rational[]> rawCoords = new ArrayList<>();
			for (int pos = 0; pos < vecs.length; pos++) {
				Vec v = vecs[pos];
				TreeMap<Integer, Rational> res = new TreeMap<>();
				for (int i = 0; i < v.idx().length; i++) res.put(v.idx()[i], v.val()[i]);
				Rational[] co = zeros(n);
				for (int e = 0; e < ech.size(); e++) {
					Rational at = res.get(piv.get(e));
					if (at == null) continue;
					Rational f = ar.mul(at, ar.inv(ech.get(e).get(piv.get(e))));
					for (Map.Entry<Integer, Rational> en : ech.get(e).entrySet()) {
						Rational nv = ar.sub(res.getOrDefault(en.getKey(), Rational.ZERO), ar.mul(f, en.getValue()));
						if (nv.isZero()) res.remove(en.getKey());
						else res.put(en.getKey(), nv);
					}
					Rational[] ex = expr.get(e);
					for (int q = 0; q < n; q++) if (!ex[q].isZero()) co[q] = ar.add(co[q], ar.mul(f, ex[q]));
				}
				if (!res.isEmpty()) {
					int bi = b.vectors.size();
					b.vectors.add(v);
					b.positions.add(pos);
					Rational[] ex = zeros(n);
					for (int q = 0; q < n; q++) ex[q] = ar.norm(co[q].negate());
					ex[bi] = ar.add(ex[bi], Rational.ONE);
					ech.add(res);
					piv.add(res.firstKey());
					expr.add(ex);
					co = zeros(n);
					co[bi] = Rational.ONE;
				}
				rawCoords.add(co);
			}
			int rk = b.vectors.size();
			for (Rational[] co : rawCoords) b.coords.add(java.util.Arrays.copyOf(co, rk));
			return b;
		}
	}

	private static Rational[] zeros(int n) {
		Rational[] z = new Rational[n];
		java.util.Arrays.fill(z, Rational.ZERO);
		return z;
	}

	private static Vec combine(List<Vec> basis, Rational[] coef, Arith ar) {
		TreeMap<Integer, Rational> acc = new TreeMap<>();
		for (int i = 0; i < basis.size(); i++) {
			if (coef[i].isZero()) continue;
			Vec v = basis.get(i);
			for (int q = 0; q < v.idx().length; q++) acc.merge(v.idx()[q], ar.mul(v.val()[q], coef[i]), ar::add);
		}
		acc.values().removeIf(Rational::isZero);
		return new Vec(acc.keySet().stream().mapToInt(Integer::intValue).toArray(), acc.values().toArray(new Rational[0]));
	}

	static Rational inverse(Rational q) {
		return new Rational(q.den(), q.num());
	}

	static Vec column(FactorMatrix f, int col) {
		return column(f, col, Arith.Q);
	}

	static Vec column(FactorMatrix f, int col, Arith ar) {
		List<Integer> r = new ArrayList<>();
		List<Rational> v = new ArrayList<>();
		ExactColumnsBuilder.forEachExact(f, col, (row, q0) -> {
			Rational q = ar.norm(q0);
			if (!q.isZero()) {
				r.add(row);
				v.add(q);
			}
		});
		return new Vec(r.stream().mapToInt(Integer::intValue).toArray(), v.toArray(new Rational[0]));
	}

	static NonCubicBilinearAlgorithm build(NonCubicBilinearAlgorithm a, List<Vec[]> prods) {
		int r = prods.size();
		ExactColumnsBuilder u = new ExactColumnsBuilder(a.n * a.m, r);
		ExactColumnsBuilder v = new ExactColumnsBuilder(a.m * a.p, r);
		ExactColumnsBuilder w = new ExactColumnsBuilder(a.n * a.p, r);
		for (int k = 0; k < r; k++) {
			Vec[] t = prods.get(k);
			put(u, k, t[0]);
			put(v, k, t[1]);
			put(w, k, t[2]);
		}
		return NonCubicBilinearAlgorithm.fromFactors(a.n, a.m, a.p, u.build(), v.build(), w.build());
	}

	private static void put(ExactColumnsBuilder b, int col, Vec x) {
		// integer fast path keeps the factor in the small layout
		boolean integral = true;
		for (Rational q : x.val()) if (!q.isInteger() || q.num().bitLength() > 62) { integral = false; break; }
		if (integral) {
			long[] nums = new long[x.val().length];
			for (int i = 0; i < nums.length; i++) nums[i] = x.val()[i].num().longValueExact();
			b.scaled(col, x.idx(), nums, 1L);
		} else {
			b.exact(col, x.idx(), x.val());
		}
	}
}
