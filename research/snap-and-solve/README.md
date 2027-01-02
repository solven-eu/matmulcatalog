# Snap and solve: rationalising numerical / complex bilinear schemes

Prototype (Python, numpy/scipy) behind the 2027-01-02 attempt to turn the catalog's C-only
schemes into exact Q schemes. The exact final step lives in Java:
`eu.solven.matmul.search.SnapAndSolve` (snap U and V to small-denominator rationals, then solve the
linear system for W exactly over Q — consistent or provably not). Findings and where it got stuck:
`research/DISCOVERIES_PENDING_ANALYSIS.md`, entry "2027-01-02 — snap and solve on the C-only schemes".

Run from the repository root, with a venv holding numpy and scipy (`python -I` is not needed: no
downloaded data is read, only catalog files):

| Script | What it does |
| --- | --- |
| `load.py` | Reads a catalog scheme (complex pairs `[re, im]`, fractions as strings). JSON `w` is stored transposed: index `k·n+i`. |
| `lm.py` | Levenberg–Marquardt on the Brent equations, realified, with an optional penalty `μ·‖Im z‖²` (homotopy toward a real point) and a mask of fixed coordinates. |
| `run_kap.py` | Kaporin ⟨4,4,4⟩=48: polish, then μ = 1e-4 … 100. Reaches a REAL point (residual 4e-16, max \|Im\| 1e-24) at μ = 0.1. |
| `snap.py` / `snap_zero.py` | Fix coordinates one at a time to {0, ±1/4, ±1/2, ±3/4, …} (or to 0 first), re-projecting onto the solution set, until the local dimension (Jacobian nullity) is 0; then test whether the rest is rational. |
| `run_ae347.py` | Same homotopy on AlphaEvolve ⟨3,4,7⟩=63 (historical only: DPS 2025 already rationalised it). |

Outputs (`*.npy`) are written to the current directory; keep them out of the repository.
