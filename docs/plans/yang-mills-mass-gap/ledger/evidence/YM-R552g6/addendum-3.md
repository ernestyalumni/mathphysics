# YM-R552g6 addendum 3: stop of the `--ext2` job, priority order, cases dropped

Registered by `claude-sonnet55-g6` on December 21, 2026 at 08:49 UTC, before the run of the priority job.

## What was run

`--grid2` finished (engine 2 and engine 1 agree: 45 cases, largest difference of the Ritz values below 1e-12, no disagreement; `x1-compare-output.txt`). `--ext2` ran in registered order for r = 6, n = 12 (all six m l), r = 7 and 8 at n = 8 (all ten cases) and r = 7 at n = 12 for m l = 3, 2, 4 (each case 2 to 4 minutes, more at large m l). At 08:48 UTC the job was stopped by hand, because the remaining list (about 40 cases, several of them 10 minutes each) did not fit the time budget of this task. The output file is kept; the case in progress (r = 7, n = 12, m l = 5) was lost without a record.

## Priority job (`ext3-output.txt`, tags as in addendum 1)

In this order: (1) r = 6, n = 16, m l = 4, 5 (Lanczos basis m = 60 for the memory plan); (2) r = 8, n = 12, m l = 3, 4; (3) the mesh study at m l = 4 and then m l = 0: r = 2 at n = 12, 16, 24; r = 3 at n = 12, 16 (24 if the plan allows); r = 4 at n = 12, 16; (4) massless controls at n = 8 (r = 7, 8) and n = 12 (r = 6).

## Dropped (not run, to be recorded as "not run" in the note)

r = 7 at n = 12 for m l = 5, 6; r = 8 at n = 12 for m l = 2, 5, 6; r = 6 at n = 16 for m l = 3, 6, 8, 9; massless controls at n = 12 for r = 7, 8 and at n = 16 for r = 6; the critical-mass bisection (`--crit2`). Consequence for the decision rule: the m l_min over all computed n is read from the cases run; for r = 7 and 8, n = 12 is the largest mesh and m l = 5, 6 are covered by the monotone pattern of n <= 8 only (stated as not computed).

## Predictions for the priority job (made after seeing the n = 12 values of r = 6 and r = 7, 8 at n = 8 and the r = 7, n = 12 values)

- Z1 r = 6, n = 16: m l = 4 in [0.835, 0.862] (FAIL, probability 0.8); m l = 5 in [0.915, 0.935] (PASS).
- Z2 r = 8, n = 12: m l = 3 in [0.68, 0.72] (PASS, threshold 0.605); m l = 4 in [0.84, 0.86].
- Z3 Mesh study at r = 2, m l = 4: g(12) in [0.905, 0.915], g(16) in [0.898, 0.908], g(24) in [0.89, 0.90]; the gap between successive n shrinks (the sequence converges, with g_inf near 0.88).
- Z4 Massless: g_7(n = 8) in [0.085, 0.10]; g_8(n = 8) in [0.065, 0.08]; g_6(n = 12) in [0.085, 0.10].
