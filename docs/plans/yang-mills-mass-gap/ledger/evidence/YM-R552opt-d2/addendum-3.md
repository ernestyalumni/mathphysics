# YM-R552opt D2 addendum 3: extension E3 (larger m l), registered after E2 and before its run

Committed before the E3 run. The registered rule and its outcome are unchanged. E3 is outside the design.

## 0. Disclosure

Written after the grid, E1 (cube n = 6) and E2 (pair meshes n = 10, 12, 14; n = 16 recorded as MEMORY-LIMIT) were produced and read (outputs in this directory, commits e84478700, f5b091940 and the E2 commit). At the E2 values, the Theorem B test of the `--decide` table shows that at m l = 16 the test passes at n <= 10 and fails at n = 12 and 14 (certified through Lambda_cap), and that the passing meshes lie at lattice mass mu = m l / n above about 1.4. The question E3 asks is whether that reading is right: that a larger m l restores the pass at the finer meshes, which would mean that no fixed m l is a continuum calibration, only a fixed ratio m l / n.

## 1. E3: what is run

Pair gates delta_3, delta_4 at h/n = 1/2, n in {4, 6, 8, 10, 12, 14} (h = n/2), m l in {32, 64}. Same program and certification; mode `--e3` (added now, calls the unchanged `run_pair`). Memory rule unchanged.

## 2. Diagnostic (applied by the `--decide` table to the union of all outputs)

Per (n, m l): the certified required g_4 = 7/16 + (21/2) delta_3^hi + (63/16) delta_4^hi, and Lambda_cap = 32/21 - 2/3 - 16 delta_3^lo - 6 delta_4^lo. A Lambda_cap <= 0 certifies failure of Theorem B at that (n, m l) for every g_4 <= 1. A required g_4 below the values of g_4 found where it was computed (0.9997 at n = 6, m l = 16; 0.9995 at n = 4) is reported as "pass if g_4 is as large as at the nearest computed mesh", an estimate, since g_4 at n >= 8 is not computed.

## 3. Predictions (informed, registered before the run)

- F1. At m l = 64, Lambda_cap > 0 at every n <= 14, with required g_4 below 0.6.
- F2. At m l = 32, Lambda_cap > 0 at every n <= 14 (mu = 2.3 at n = 14), with required g_4 below 0.8 at n = 14.
- F3. delta_3 at (n = 14, m l = 32) is between 0.01 and 0.03; at (n = 14, m l = 64) between 0.001 and 0.008. The slopes d delta / d ln n are increasing with n at both m l over n <= 14 (the onset of the logarithmic regime is delayed by m l).
- F4. The pass boundary at h/n = 1/2 in the (n, m l) plane, over all certified values of grid, E2 and E3, is at m l / n between 1.3 and 1.7 (every failing case below 1.7 and every passing case above 1.3 are consistent with one threshold in this range), except for effects of g_4 below one that cannot be tested at n >= 8.
