package eu.solven.matmul.search;

import java.math.BigInteger;
import java.util.Optional;

import eu.solven.matmul.NonCubicBilinearAlgorithm;
import eu.solven.matmul.Rational;

/**
 * Snap and solve: turn a numerical (floating-point) bilinear scheme into an exact rational one.
 *
 * <p>The Brent equations {@code Σₖ U[a][k]·V[b][k]·W[c][k] = T(a,b,c)} are trilinear, so once
 * {@code U} and {@code V} are exact rationals the system for {@code W} is <b>linear</b> over ℚ: for each
 * {@code C}-entry {@code c}, {@code M·x = t_c} with {@code M[(a,b)][k] = U[a][k]·V[b][k]} and
 * {@code x_k = W[c][k]}. Solving it exactly either yields a rational {@code W} (and the scheme is then
 * exact by construction) or proves that this {@code (U,V)} admits none. No tolerance decides anything:
 * the floating-point input only suggests which rationals to try for {@code U} and {@code V}.
 *
 * <p>Typical use: a numerical search (or a homotopy from a complex scheme) first moves a solution to a
 * point where {@code U} and {@code V} sit on small-denominator rationals (by fixing coordinates one at a
 * time and re-projecting onto the solution set, see {@code research/snap-and-solve/}); this class then
 * closes the last step exactly.
 *
 * <p>Layout as {@link NonCubicBilinearAlgorithm#fromExactDense}: {@code U} is {@code (n·m)×r}
 * ({@code a = i·m+l}), {@code V} is {@code (m·p)×r} ({@code b = l·p+j}), {@code W} is {@code (n·p)×r}
 * ({@code c = i·p+j}).
 */
public final class SnapAndSolve {
	private SnapAndSolve() {
	}

	/**
	 * The rational closest to {@code x} among those with denominator ≤ {@code maxDen} (best
	 * approximation from the continued fraction, including the semiconvergents), if it lies within
	 * {@code maxError} of {@code x}. The tolerance only SELECTS a candidate; every candidate is then
	 * checked exactly by {@link #solveW}.
	 */
	public static Optional<Rational> snap(double x, long maxDen, double maxError) {
		if (Double.isNaN(x) || Double.isInfinite(x)) return Optional.empty();
		boolean neg = x < 0;
		double ax = Math.abs(x);
		long hPrev = 1, h = (long) Math.floor(ax);
		long kPrev = 0, k = 1;
		double frac = ax - Math.floor(ax);
		long bestH = h, bestK = k;
		double bestErr = Math.abs(ax - h);
		for (int iter = 0; iter < 64 && frac > 1e-300; iter++) {
			double inv = 1.0 / frac;
			long a = (long) Math.floor(inv);
			frac = inv - a;
			// semiconvergents h' = t·h + hPrev, t = ⌈a/2⌉..a (t = a is the next convergent)
			boolean stop = false;
			for (long t = Math.max(1, (a + 1) / 2); t <= a; t++) {
				long kk = t * k + kPrev;
				if (kk > maxDen || kk <= 0) {
					stop = true;
					break;
				}
				long hh = t * h + hPrev;
				double err = Math.abs(ax - (double) hh / kk);
				if (err < bestErr) {
					bestErr = err;
					bestH = hh;
					bestK = kk;
				}
			}
			if (stop) break;
			long hNext = a * h + hPrev, kNext = a * k + kPrev;
			hPrev = h;
			h = hNext;
			kPrev = k;
			k = kNext;
		}
		if (bestErr > maxError) return Optional.empty();
		return Optional.of(Rational.of(neg ? -bestH : bestH, bestK));
	}

	/** Snap every entry of a dense grid; empty if any entry has no rational within the bounds. */
	public static Optional<Rational[][]> snapAll(double[][] grid, long maxDen, double maxError) {
		Rational[][] out = new Rational[grid.length][];
		for (int i = 0; i < grid.length; i++) {
			out[i] = new Rational[grid[i].length];
			for (int j = 0; j < grid[i].length; j++) {
				Optional<Rational> q = snap(grid[i][j], maxDen, maxError);
				if (q.isEmpty()) return Optional.empty();
				out[i][j] = q.get();
			}
		}
		return Optional.of(out);
	}

	/**
	 * Solve the Brent equations for {@code W} exactly, given exact {@code U} and {@code V}. Returns the
	 * particular solution with free unknowns set to 0, or empty when the linear system is inconsistent
	 * (no rational — indeed no complex — {@code W} completes this {@code (U,V)} to a matmul scheme).
	 */
	public static Optional<Rational[][]> solveW(int n, int m, int p, Rational[][] U, Rational[][] V) {
		int dimU = n * m, dimV = m * p, dimW = n * p;
		if (U.length != dimU || V.length != dimV) throw new IllegalArgumentException("U/V row counts do not match ⟨" + n + "," + m + "," + p + "⟩");
		int r = U.length == 0 ? 0 : U[0].length;
		int rows = dimU * dimV;
		int cols = r + dimW; // r unknowns, then one right-hand side per C-entry
		// Integer-fraction-free is overkill at these sizes; plain Rational elimination.
		Rational[][] aug = new Rational[rows][cols];
		for (int a = 0; a < dimU; a++) {
			int i = a / m, l = a % m;
			for (int b = 0; b < dimV; b++) {
				int lB = b / p, j = b % p;
				Rational[] row = aug[a * dimV + b];
				for (int k = 0; k < r; k++) {
					Rational u = U[a][k], v = V[b][k];
					row[k] = (u == null || v == null || u.isZero() || v.isZero()) ? Rational.ZERO : u.multiply(v);
				}
				for (int c = 0; c < dimW; c++) {
					row[r + c] = (l == lB && c == i * p + j) ? Rational.ONE : Rational.ZERO;
				}
			}
		}
		int[] pivotCol = new int[Math.min(rows, r)];
		int rank = 0;
		for (int col = 0; col < r && rank < rows; col++) {
			int piv = -1;
			for (int row = rank; row < rows; row++) {
				if (!aug[row][col].isZero()) {
					piv = row;
					break;
				}
			}
			if (piv < 0) continue;
			Rational[] tmp = aug[piv];
			aug[piv] = aug[rank];
			aug[rank] = tmp;
			Rational inv = Rational.ONE.divide(aug[rank][col]);
			for (int c2 = col; c2 < cols; c2++) {
				if (!aug[rank][c2].isZero()) aug[rank][c2] = aug[rank][c2].multiply(inv);
			}
			for (int row = 0; row < rows; row++) {
				if (row == rank || aug[row][col].isZero()) continue;
				Rational f = aug[row][col];
				for (int c2 = col; c2 < cols; c2++) {
					if (!aug[rank][c2].isZero()) aug[row][c2] = aug[row][c2].subtract(f.multiply(aug[rank][c2]));
				}
			}
			pivotCol[rank++] = col;
		}
		// consistency: rows below the rank must have zero right-hand sides
		for (int row = rank; row < rows; row++) {
			for (int c = 0; c < dimW; c++) {
				if (!aug[row][r + c].isZero()) return Optional.empty();
			}
		}
		Rational[][] W = new Rational[dimW][r];
		for (int c = 0; c < dimW; c++) {
			for (int k = 0; k < r; k++) W[c][k] = Rational.ZERO;
			for (int t = 0; t < rank; t++) W[c][pivotCol[t]] = aug[t][r + c];
		}
		return Optional.of(W);
	}

	/** {@link #solveW} and assemble the exact scheme. */
	public static Optional<NonCubicBilinearAlgorithm> complete(int n, int m, int p, Rational[][] U, Rational[][] V) {
		return solveW(n, m, p, U, V).map(W -> NonCubicBilinearAlgorithm.fromExactDense(n, m, p, U, V, W));
	}

	/**
	 * Snap {@code U} and {@code V} of a numerical scheme, then solve {@code W} exactly. Empty when a
	 * coefficient does not snap or the snapped {@code (U,V)} admits no exact {@code W}.
	 */
	public static Optional<NonCubicBilinearAlgorithm> snapAndSolve(int n, int m, int p, double[][] U, double[][] V,
			long maxDen, double maxError) {
		Optional<Rational[][]> u = snapAll(U, maxDen, maxError);
		if (u.isEmpty()) return Optional.empty();
		Optional<Rational[][]> v = snapAll(V, maxDen, maxError);
		if (v.isEmpty()) return Optional.empty();
		return complete(n, m, p, u.get(), v.get());
	}

	/** Largest denominator among the given coefficients (a crude "niceness" measure for reports). */
	public static BigInteger maxDenominator(Rational[][] grid) {
		BigInteger max = BigInteger.ONE;
		for (Rational[] row : grid) for (Rational q : row) if (q != null && q.den().compareTo(max) > 0) max = q.den();
		return max;
	}
}
