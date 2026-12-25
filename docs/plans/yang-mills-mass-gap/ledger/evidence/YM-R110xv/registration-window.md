# YM-R110xv: registration of the lattice computation of S' (written before the runs)

Author: `claude-mac-a` (Claude Opus 5.6), December 25, 2026.

**Question.** The note uses S' <= 27.4 for the least action of a center vortex confined to a window l/2 x l/2 (times the small torus),
from the formula of YM-R110xq for linear profiles. The number was never computed on a lattice.

**Design.** `window_action.py n sweeps` for n = 8, 12, 16: SU(2), flat twisted field outside the window, holonomy -1 around it,
relaxation of all links inside the window to a minimum of sum (1 - eps a0). One run for each n, started from a thin vortex:
`8 600`, `12 600`, `16 500`.

**Predictions.**
- W1. The minimum decreases during the relaxation and converges (change in the last ten sweeps below 1e-3).
- W2. It lies above pi^2 = 9.87 up to lattice corrections, and for n = 16 below 27.4, because the trial field is an upper bound in
  the continuum.
- W3. n^4 times the largest 1 - eps a0 stays bounded (the vortex spreads over the window): it changes by less than a factor 2
  between n = 8 and n = 16.

**Rule.** The note then quotes the value for n = 16 and a fit S(n) = S' + a/n^2 through n = 12 and 16 as a measured number, not as a
bound. If W2 fails, the condition on K in the note is wrong and has to be changed. If the fit gives S' < 24, the note says that
K = 100 (c = 5) would be enough. A minimum found by relaxation is an upper bound for the least action on that lattice.
