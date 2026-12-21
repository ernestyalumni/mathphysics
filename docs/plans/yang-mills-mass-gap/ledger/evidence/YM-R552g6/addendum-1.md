# YM-R552g6 addendum 1: orbit-only engine and larger meshes

Registered by `claude-sonnet55-g6` on December 21, 2026, after the registered main grid and extension E1 were run and read (grid-output.txt, ext-output.txt, committed before this addendum), and before any run of the modes below.

## What happened before this addendum (disclosure)

- The registered grid (`--grid`), controls, sector test and self-test ran as registered. Controls: all D2 comparisons PASS; D1 comparisons: 10 of 15 PASS, 5 FAIL by the registered strict-inclusion rule at r = 2 (m l = 0), r = 4 (m l = 0, 1, 2, 8); in each case the computed value exceeds the printed upper bound of D1 by less than the rounding unit of D1's seven-decimal table (3e-8 at most), so the failures are rounding of the printed bracket, recorded as FAIL and not repaired.
- The registered extension run (`--ext`) crashed in E2 at n = 12 (assertion s <= 16 of engine 1) after producing E1 and E2 for n <= 8 at r = 2 and the E1 cases; the output file is kept as it is. Mesh values at r = 3, 4 and n = 12, 16 were not produced by engine 1.
- Engine 2 (below) was written after seeing that g_6 at m l = 4 falls with n (0.9216, 0.9150, 0.8997, 0.8865 at n = 2, 4, 6, 8). One pilot of engine 2 was run before this addendum: r = 6, n = 12, m l = 4, giving g = 0.867941 (certified bracket width 1.3e-8; threshold 0.866020). I have seen this value; the predictions below for r = 6, n >= 12 are informed by it.

## Engine 2

No array of the size of the cube is allocated. Vectors live on the orbits of sites (N^4 / 384 entries); the value at any site is read through the orbit of its sorted fold coordinates min(x, N-1-x). Operators: Q on the orbit representatives (neighbors read through the orbit index); B on representatives: one block solve per orbit of blocks (as in engine 1), and the value at a site is the sum over the at most 16 blocks containing it, each read from the representative solve through the symmetry transformation (reflections and a permutation of the block-local axes). Lanczos stores only the basis w (q = Q w is recomputed; <w_j, t>_Q = w_j . (Q t) by symmetry of Q). Certification: Collatz-Wielandt at the orbit representatives only (rho_j is invariant under the group, because c is invariant by construction and M commutes with the group, so the minimum and maximum over the representatives equal those over all sites); the sums S_j at a representative are formed from the blocks that contain a neighbor of j and do not contain j, from the representative solves with the same margin yerr as in engine 1. Rayleigh quotient as before. The labeled change in the method is the storage, not the bracket.

Memory plan: (m + 12) vectors of orbit size, plus 3 s^4 per block representative, plus block tables; a case whose plan exceeds 420 MB is run with m = 40, and recorded as MEMORY-LIMIT if the plan still exceeds 420 MB.

## Cases (modes `--grid2`, `--ext2`, `--crit2`)

- **X1, cross-check (`--grid2`).** The whole registered main grid and the massless cases, repeated with engine 2 (tags MAIN2, ZERO2). Check: Ritz values equal those of engine 1 to 1e-9, brackets overlap, verdicts equal. A disagreement is a FINDING against one engine.
- **X2, larger meshes (`--ext2`, tags EXT3 and ZERO3).** r = 6: n = 12 and 16, m l in {3, 4, 5, 6, 8, 9}; r = 7 and 8: n = 8 and 12, m l in {2, 3, 4, 5, 6}; massless at n = 6, 8, 12 (r = 7, 8), n = 12, 16 (r = 6). The Lanczos basis size m is 100.
- **X3, mesh study (`--ext2`, tag EXT4).** r = 2, 3, 4, m l in {0, 4}, n in {12, 16, 24}, as far as the memory plan allows.
- **X4, critical mass (`--crit2 r n`).** For selected (r, n): the smallest m l, to 0.005, with certified g_lb > g_0, by bisection on [0, 16] (assuming monotonicity in m l, checked on the grids).

## Decision rule (additions)

- m l_min(r, n) as in Section 5 of the registration, now also for the extension values of n. The answer is reported twice: over the registered meshes (n <= 8 for r = 6, n <= 4 for r = 7, 8), and over all computed meshes (r = 6: n <= 16 at the cells run; r = 7, 8: n <= 12).
- A pass at m l for side r is called **mesh-stable** if the verdict is PASS at every computed n, g decreases monotonically in n from some n on, and the estimate g_inf of the fit g_inf + a/n + b/n^2 through the three largest computed n exceeds g_0. The fit is an estimate and is labeled so. A pass that holds at every computed n but whose estimated limit is below g_0 is reported as **not mesh-stable**.
- The values of g at the largest n are compared with the n = 8 value: if g(n = 16) - g(n = 12) is at least 0.6 of g(n = 12) - g(n = 8) at r = 6, the gap is read as not shrinking.

## Predictions (registered before the runs)

- Y1 Engine 2 agrees with engine 1 to 1e-9 on every case of X1 (informed: four pilot cases agree to 1e-12).
- Y2 r = 6, m l = 4: n = 12: 0.8679 (seen); n = 16 in [0.835, 0.862], so the verdict is FAIL at n = 16 (probability 0.75); the fit through n = 8, 12, 16 gives g_inf in [0.79, 0.85]: m l = 4 is **not mesh-stable** for r = 6.
- Y3 r = 6, m l = 5: n = 12 in [0.925, 0.945], n = 16 in [0.915, 0.94]: PASS at both, g_inf estimate above 0.88: mesh-stable. m l = 3 FAIL at n = 12, 16.
- Y4 r = 7: m l = 3 at n = 8 in [0.72, 0.78] (PASS), at n = 12 in [0.66, 0.74] (INDETERMINATE or FAIL with probability 0.6); m l = 4 PASS at n = 8, 12 with g in [0.84, 0.9]. So m l_min(7) over all computed n is 4 with probability 0.6.
- Y5 r = 8: m l = 3 at n = 8 in [0.70, 0.78] and at n = 12 in [0.64, 0.74]: PASS at both (threshold 0.605); m l = 2 FAIL at n = 8, 12. m l_min(8) over all computed n is 3.
- Y6 Massless: every ZERO3 value FAILS; g decreases with n.
- Y7 Mesh study: at r = 2, m l = 4 the sequence g(n) for n = 2, 4, 6, 8, 12, 16, 24 decreases with decreasing gaps; g(24) in [0.89, 0.915]; the gaps of the cube at r = 6 shrink more slowly than at r = 2.
- Y8 Resources: every case of X2 within the 420 MB plan except possibly r = 6, n = 16; the largest case needs under 10 minutes.
