# YM-R552opt D2 addendum 2: extension E2 (finer meshes for the corner pairs), registered after the grid and before its run

Committed before the E2 run. The registered design and decision rule are unchanged; E2 is outside the design and is not used by the rule.

## 0. Disclosure

This addendum is written after the grid of `grid-output.txt` (commit e84478700) was produced and read. Its predictions are therefore informed by those data. The grid gave the registered outcome UNRESOLVED. It also showed that every cell grows and that the consecutive ratios shrink slowly (for example, delta_3 at m l = 4, h/n = 1/2: ratios 1.52 then 1.27; massless: 1.27 then 1.16). Ratios of a quantity that grows like a + b ln n tend to one slowly, so the band [0.9, 1.15] is reached by logarithmic growth at moderate n (at delta = 0.17 a step from n to 4n/3 changes it by 15 percent with b = 0.09). The registered ratio rule therefore cannot separate saturation from slow logarithmic growth at n <= 8. E2 adds finer meshes and a second, model-based diagnostic.

## 1. E2: what is run

Pair gates delta_3, delta_4 at h/n = 1/2, n = 10 (h = 5), 12 (h = 6), 14 (h = 7), 16 (h = 8), m l in {0, 4, 8, 16}. Same program, same certification, same memory rule (a case whose plan exceeds the budget is recorded as MEMORY-LIMIT, not shrunk). Mode `--e2` of the program (added after the grid; it calls the unchanged `run_pair`).

## 2. Diagnostics (fixed now; applied to the union of grid and E2 values at h/n = 1/2, midpoints of the certified brackets)

- **Log-slope.** s(n_a, n_b) = (delta(n_b) - delta(n_a)) / ln(n_b / n_a) for consecutive meshes n = 4, 6, 8, 10, 12, (14, 16). For a quantity with a finite limit and corrections of power type, s(n) tends to zero (like 1/n for a 1/n correction); for delta = a + b ln n it is constant. Report the sequence of s for each (class, m l).
- **Models** fitted to the three finest available meshes (not to n = 4): M_log: delta = a + b ln n; M_1: delta = d_inf - c/n; M_2: delta = d_inf - c/n^2. For each, the maximum absolute residual over all meshes n >= 6 not used in the fit, labeled estimate. Not a certified statement.
- No verdict of the registered rule is changed by E2. If the ratios of E2 meshes fall in [0.9, 1.15], that is reported as a ratio observation with the slope diagnostic beside it, and is not promoted to the CONVERGENCE outcome of the rule (the rule is fixed on n = 4, 6, 8).

## 3. Predictions for E2 (informed, registered before the run)

- E1. The log-slope of delta_3 and delta_4 at m l = 0 and 4 stays within [0.07, 0.12] for every consecutive pair up to n = 12 (a constant, not decaying like 1/n). The coefficient b of M_log is about 0.09 for both classes at m l = 0 (the grid gives 0.088 and 0.092 for delta_3, 0.090 for delta_4 between n = 4 and 8).
- E2. Values at h/n = 1/2 (delta_3, bracket midpoints): m l = 0: n = 10 in [0.205, 0.225], n = 12 in [0.220, 0.245]. m l = 4: n = 10 in [0.150, 0.165], n = 12 in [0.163, 0.185]. m l = 16: n = 10 in [0.028, 0.040], n = 12 in [0.036, 0.052]. delta_4 within 0.03 of delta_3.
- E3. Ratios: m l = 0 and 4 at 8 to 10 and 10 to 12 lie in [1.05, 1.17]. A run in which the ratios enter the band while the log-slope stays about 0.09 is the expected signature of logarithmic growth, which the registered rule would misread as convergence at larger n.
- E4. The M_log residual over n in {4, 6, 8, 10, 12} is below 0.003 at m l = 0 (fitted to 8, 10, 12), and M_1 fitted to 8, 10, 12 under-predicts n = 4 by more than 0.01 or over-predicts n = 12 by more than 0.01 when fitted to 4, 6, 8 (that is, the two models are distinguished at the 0.01 level by the finer meshes).
- E5. n = 14 and 16 fit the memory plan for the pairs (box 35^4 and 40^4 entries); if not, they are recorded as MEMORY-LIMIT.
