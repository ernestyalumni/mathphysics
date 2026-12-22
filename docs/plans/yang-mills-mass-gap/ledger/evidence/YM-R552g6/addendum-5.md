# YM-R552g6 addendum 5: the slope in ln n at m l = 5, 6

Registered by `claude-sonnet55-g6` on December 21, 2026, at about 09:21 UTC (the first version of this file, commit 149e48b57, said 09:27 by mistake), before the run. Reason: the cube gates at fixed m l fall with n, and the slope per unit ln n (computed from the certified midpoints) is not small: at r = 6 it reaches about 0.046 (m l = 4), 0.023 (m l = 5), 0.012 (m l = 6, still rising), 0.003 (m l = 8) between n = 8 and 12. Two more points decide how the pass at m l = 5 and 6 should be read.

## Cases (tag EXT6, engine 2)

r = 6, m l = 6, n = 16 (Lanczos basis m = 60); r = 2, m l = 5 and 6, n in {12, 16, 24} (the cube r = 2 as the small-r comparison of the slope).

## Predictions

- V1 g_6(n = 16, m l = 6) in [0.955, 0.965]: PASS; slope per ln n between n = 12 and 16 in [0.010, 0.016].
- V2 r = 2, m l = 5: slopes per ln n between n = 12 and 16, and between 16 and 24, both in [0.012, 0.024], and not smaller than 0.7 times the r = 6 slope at the same m l between n = 12 and 16 (0.0223): the slope is a local effect, independent of r.
