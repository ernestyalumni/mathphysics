# YM-R552opt D2. Mesh refinement of the corner-pair gates and of g_4 for the four-dimensional lattice Gaussian

> **Review notice, December 22, 2026.** Independent review (`ce07c4306`): numbers accepted at the tested finite regulators; **changes requested** to the wording. The brackets are floating-point results with numerical margins, not certificates.
> A positive upper cap without a lower bound on the cube gate does not establish a pass. The data do not determine the limit of small lattice spacing. The registered outcome UNRESOLVED is unchanged. YM-CROSS treats the limit separately.

Implementer: `claude-sonnet55-d2` (Claude, Sonnet). Design: Section 8 of `notes/YM-R552opt-patch-criterion.md`, followed as written. Requested by Codex, who reviews the result. Registration: `ledger/evidence/YM-R552opt-d2/registration.md` (commit f694dfa1e, before any code or run). Addenda 1 to 3 in the same directory.

## Result

1. **The registered decision rule gives UNRESOLVED.** Neither outcome of the rule is reached. No cell of the six (h/n = 1/2 and 3/4, m l = 4, 8, 16) enters the convergence band [0.9, 1.15] between n = 4, 6, 8. Four cells (m l = 8 and 16 at both h/n) are growing: every ratio of delta_3 and of delta_4 is at least 1.45. The two cells at m l = 4 have ratios 1.50 to 1.55 (4 to 6) and 1.25 to 1.28 (6 to 8), below the threshold 1.3 at the second step, so the degeneration clause is not met. The ratio intervals are points (bracket widths below 1e-8).
2. **The corner gates do not converge on n <= 14 at fixed physical m l.** Certified brackets of delta_3 and delta_4 at n = 4, 6, 8, 10, 12, 14 (the last three are extensions, Section Evidence 5) increase with n in every case. The log-slope d delta / d ln n lies between 0.084 and 0.103 for m l = 0, 4 at every consecutive pair up to n = 14, and rises toward the same value for m l = 8 (0.100 at n = 13) and m l = 16 (0.076 at n = 13). Power-law saturation models (delta_inf - c/n, delta_inf - c/n^2) fitted to n = 10, 12, 14 mispredict the certified values at n = 8 by 0.005 to 0.010 (c/n) and 0.013 to 0.018 (c/n^2), and at n = 4 by 0.07 to 0.29; a logarithmic model a + b ln n predicts n = 8 within 0.0011 at m l = 0, 4 (0.0017 and 0.0044 at m l = 8, 16, where the asymptotic regime starts later). The registered ratios themselves enter the band [0.9, 1.15] (m l = 0 from the step 8 to 10, m l = 4 from 10 to 12; for example 1.074, 1.056 at m l = 0 for 10 to 12 and 12 to 14), while the log-slope persists. The ratio rule therefore cannot tell saturation from logarithmic growth at these n. This reading is **estimated** (finite n; the slope at m l = 0 declines slowly, from 0.092 at n = 7 to 0.085 at n = 13).
3. **The pair gates are, to within a few percent, a function of the lattice mass mu = m l / n** (estimated from the certified values: delta_3 = 0.0702, 0.0695 at mu = 1, n = 4, 8; 0.0289, 0.0232, 0.0203 at mu = 2, n = 2, 4, 8; 0.0466, 0.0436 at mu = 4/3, n = 6, 12). At fixed m l, mu = m l / n falls as n grows, and delta grows like 0.1 ln(n / m l) for mu below one. At fixed physical block geometry and mass there is no continuum value in the data.
4. **Theorem B at finite regulator** (Lambda_lb = (32/21) g_4 - 2/3 - 16 delta_3 - 6 delta_4, all certified brackets). At h/n = 1/2: n = 2 passes at m l = 4, 8 (Lambda_lb 0.104, 0.700); n = 4 fails at m l = 0, 4 (-3.08, -0.81) and passes at m l = 8, 16 (0.313, 0.774); n = 6 (g_4 computed in the extension) fails at m l = 4, 8 (-1.63, -0.207) and passes at m l = 16 (0.617). For n >= 8 g_4 is not computed (memory), so the certified statements are with g_4 <= 1: Theorem B fails for every g_4 <= 1 at n = 8 for m l <= 8 (Lambda_cap -2.11 at m l = 4, -0.70 at m l = 8), and at m l = 16 for n = 12 (-0.121) and n = 14 (-0.380). The cap at m l = 16 is positive at n = 8 (0.396) and n = 10 (0.142). With m l = 32 and 64 the cap is positive for every n <= 14 (E3). The pass boundary in the plane (n, m l) lies at mu between 1.33 (two certified failures) and 1.6 (n = 10, m l = 16, required g_4 0.907, not computed). **No fixed m l is a continuum calibration; a calibration would need m l proportional to n.**
5. **Wider overlap does not repair the corner gates.** At h/n = 3/4 (h = 3 at n = 4, h = 6 at n = 8, and h = 4, 5 at n = 6, which bracket 4.5) the massive gates change by between -11 and +6 percent against h/n = 1/2, and the massless gates grow by 13 to 29 percent. The cell verdicts are the same as at h/n = 1/2. The cube gate g_4 does gain from a wider overlap at n = 4 (m l = 4: 0.9817 against 0.9209), which does not matter since delta_3, delta_4 limit the criterion.
6. **g_4 is not the obstruction** where it was computed: 0.9284, 0.9209, 0.9070 at m l = 4 (n = 2, 4, 6, h/n = 1/2); 0.98765, 0.99135, 0.99172 at m l = 8; 0.99873, 0.99955, 0.99974 at m l = 16. g_4 at n = 8 (h = 4) is not obtained: the planned memory (453 MB) exceeds the 420 MB budget, recorded as MEMORY-LIMIT.
7. **Independent check of D1 and of A7.** The n = 2 values of g_4 lie inside D1's certified brackets for m l = 0, 4, 8 (agreement with D1's Ritz values to 4e-12, 2e-10, 8e-9). All 30 pair values of R552opt's A7 (n = 2, 3, 4) agree with this program to 5e-11. Both checks are by code written without reading the earlier programs; they are by the same model family, so they are not cross-family verification.

## Labels

- Items 1 to 6, all numerical values: **computed**, certified brackets for the exact matrix with the diagonal fl(8 + mu^2), certified modulo double-precision evaluation of explicit margins (no directed rounding, no interval library), one author, **not verified** by another model family. Certified: the brackets of lambda_min(BQ) and the resulting brackets of delta, Lambda_lb, Lambda_cap and the required g_4. Estimated only: the reduction of the gate constant to the linear-test constant (inherited from R552ir Section 4.1, unreviewed; the gate constant is at most the linear one), every statement about n beyond 14, the log-slope and model-fit readings, the dependence on mu, the boundary mu* in (1.33, 1.6].
- Item 1: the rule is applied as registered, by code (`--decide`) and checked by hand against the table. A **statement about the registered rule**, not a mathematical claim.
- Item 2: the slopes and fits are **computed** from certified values; the conclusion "logarithmic growth up to n = 14" is **conjectured** (three or more points per fit; the slope at m l = 0 declines slowly, so a saturation at a value well above 0.25 is not excluded; a power-law approach is excluded by the fits).
- The Z-matrix identity of Section 3.2 of the registration (M = Q B has diagonal m_j and nonpositive off-diagonal entries, and the Collatz-Wielandt bracket) is a **paper proof** by this author, unreviewed. It is **reproduced** numerically: V6 (nine dense instances), V4 (dense independent value inside the bracket in every case), V9.
- No statement here is verified by another model family. No mass-gap claim. Nothing is said about the Wilson, induced or native law.

## Evidence

All commands from the repository root of this branch. Evidence directory `ledger/evidence/YM-R552opt-d2/`. The program is `Rust/exact-transfer/examples/ym_r552opt_d2.rs` (standard library only).

```sh
rustc -O --edition 2021 -C codegen-units=1 Rust/exact-transfer/examples/ym_r552opt_d2.rs -o d2
E=docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R552opt-d2
(ulimit -v 500000; nice -n 19 ./d2 --validate) | cmp - $E/validate-output.txt   # 15 s
(ulimit -v 500000; nice -n 19 ./d2 --dev)  # dev-output.txt, 3 s
(ulimit -v 500000; nice -n 19 ./d2 --grid) # grid-output.txt, 213 s of CPU in total
(ulimit -v 500000; nice -n 19 ./d2 --ext)  # E1, ext-output.txt, 344 s
(ulimit -v 500000; nice -n 19 ./d2 --e2)   # E2, e2-output.txt, 165 s
(ulimit -v 500000; nice -n 19 ./d2 --e3)   # E3, e3-output.txt, 236 s
./d2 --decide $E/grid-output.txt           # decide-output.txt (the registered rule)
./d2 --decide $E/grid-output.txt $E/ext-output.txt $E/e2-output.txt $E/e3-output.txt   # decide-all-output.txt
./d2 --slopes $E/grid-output.txt $E/e2-output.txt   # slopes-output.txt
awk -F'[ \t]+' -f $E/v9.awk <D1 grid-output> <A7 a7-output> $E/grid-output.txt   # v9-comparison.txt
```

Registered order: registration f694dfa1e; program, validation, development set, addendum 1 da9b6b7d5; grid and rule output e84478700 (before any comparison with D1 or A7); addendum 2 and E2 code a70cf6224; E1 and V9 f5b091940; E2 output b856fea5f; E3 and decision tables b4d53a7e8. One core, `nice -n 19`, address-space cap 500000 KiB, no GPU; peak resident memory 368 MB (the cube at n = 6) measured with `/usr/bin/time`. CPU claim recorded and released in the coordination file.

### 1. Method (registration Section 3, summary)

g = lambda_min(B Q), Q = (8 + mu^2) Id - Adj (Dirichlet zero outside the domain), B = sum of block inverses. Blocks V_a = n a + [0, n + h)^4. Block solves by the sine transform of the Dirichlet cube operator. M = Q B has diagonal m_j (blocks covering j) and nonpositive off-diagonal entries; for c > 0, min_j rho_j <= g <= max_j rho_j with rho_j = m_j - S_j(c) / c_j. The upper bound is also the Rayleigh quotient with an exact residual correction. Lanczos in the Q inner product (full reorthogonalization, restarts) produces c. No matrix of size N is stored; memory at most 368 MB.

### 2. Validation (all before the grid; `validate-output.txt`)

V1 and V2: three sites, g = 2/3 and 7/8 exactly (brackets width 1.4e-12, 1.9e-12). V3: single block, g = 1. V4: eleven dense independent references (d = 1, 2, 4; pair classes; cube [2]^4 at n = 2, m l = 4, N = 625): the dense value lies in the bracket in every case, widths at most 1.6e-10. V5: block solve against dense Cholesky, error 5e-16. V6: Z-matrix property on nine dense instances (largest positive off-diagonal 4.4e-16, diagonal error 1.3e-15). V7: mass perturbation by 1e-9 relative moves g by 2.2e-11. V8: random positive vector gives a valid wide bracket; a negative component makes the program refuse the lower bound. After two method fixes and one amended threshold (addendum 1: the registered width 1e-12 of V1, V2 was missed because of the explicit 1e-12 relative inflation of the Rayleigh bound; the threshold became 5e-12, after seeing the result), the validation output is byte-identical with the final build.

### 3. Pair gates (grid, h/n = 1/2; certified brackets, midpoints shown; widths below 1e-10)

| n (h) | class | m l = 0 | m l = 4 | m l = 8 | m l = 16 |
|---|---|---|---|---|---|
| 4 (2) | delta_3 | 0.13432 | 0.07023 | 0.02323 | 0.00348 |
| 6 (3) | delta_3 | 0.17009 | 0.10639 | 0.04657 | 0.01040 |
| 8 (4) | delta_3 | 0.19663 | 0.13493 | 0.06947 | 0.02029 |
| 4 (2) | delta_4 | 0.12066 | 0.07104 | 0.02659 | 0.00440 |
| 6 (3) | delta_4 | 0.15590 | 0.10671 | 0.05107 | 0.01220 |
| 8 (4) | delta_4 | 0.18311 | 0.13531 | 0.07457 | 0.02277 |

Ratios 4 to 6 / 6 to 8 of delta_3: m l = 0: 1.266 / 1.156; m l = 4: 1.515 / 1.268; m l = 8: 2.005 / 1.492; m l = 16: 2.984 / 1.952. Of delta_4: 1.292 / 1.175 (m l = 0); 1.502 / 1.268; 1.921 / 1.460; 2.774 / 1.867. The rule's cell verdicts (`decide-output.txt`): h/n = 1/2: m l = 4 mixed (G then U), m l = 8, 16 growing; h/n = 3/4 (both choices h = 4, 5 at n = 6): m l = 4 mixed, m l = 8, 16 growing. Global outcome: UNRESOLVED.

h/n = 3/4 against 1/2 for delta_3 (midpoints): n = 4 (h = 3): 0.0685 (m l = 4), 0.0208 (8), 0.0032 (16), 0.1584 (0), against 0.0702, 0.0232, 0.0035, 0.1343. n = 8 (h = 6): 0.1346, 0.0667, 0.0196, 0.2214 (0) against 0.1349, 0.0695, 0.0203, 0.1966. delta_4 at n = 4 (h = 3), m l = 4: 0.0748 against 0.0710 (higher). n = 6 with h = 4 and 5: delta_3 at m l = 4: 0.1064, 0.1053 (h = 3: 0.1064).

### 4. Cube gate g_4 (grid and E1, certified brackets)

| n (h) | m l = 0 | m l = 4 | m l = 8 | m l = 16 |
|---|---|---|---|---|
| 2 (1) | 0.377466411 | 0.928362672 (width 3.9e-10) | 0.98764542 (1.6e-8) | 0.9987 (4.3e-6) |
| 4 (2) | 0.304109018 | 0.9208888 (4.0e-10) | 0.99134669 (1.8e-8) | 0.9995 (4.7e-6) |
| 4 (3) | 0.5007608 | 0.9817270 (4.6e-9) | 0.9988066 (5.7e-7) | [0.99911, 0.99997] (WIDE, 8.6e-4) |
| 6 (3), E1 | | 0.9069545 (1.2e-9) | 0.99171561 (2.9e-8) | 0.99974 (1.4e-5) |
| 8 (4), E1 | | MEMORY-LIMIT | MEMORY-LIMIT | MEMORY-LIMIT |

### 5. Extensions beyond the design (addenda 2 and 3, registered before their runs; E1 in registration Section 2)

E2: delta_3 at h/n = 1/2 (midpoints): m l = 0: 0.21692, 0.23294, 0.24597 at n = 10, 12, 14; m l = 4: 0.15749, 0.17568, 0.19068; m l = 8: 0.08993, 0.10775, 0.12323; m l = 16: 0.03171, 0.04358, 0.05527. Slopes (`slopes-output.txt`), delta_3: m l = 0: 0.0882, 0.0923, 0.0909, 0.0879, 0.0845 (meshes 4 to 6, ..., 12 to 14); m l = 4: 0.0892, 0.0992, 0.1011, 0.0998, 0.0973; m l = 8: 0.0576, 0.0796, 0.0917, 0.0977, 0.1004; m l = 16: 0.0170, 0.0344, 0.0512, 0.0651, 0.0759. n = 16 (h = 8) recorded as MEMORY-LIMIT (planned 427 and 676 MB). E3: delta_3 at n = 14 is 0.01442 (m l = 32) and 0.00203 to 0.00233 (m l = 64, bracket 3e-4, flagged WIDE); the required g_4 at n = 14 is 0.652 and 0.517; Lambda_cap is positive in all twelve cases of E3 (0.53 to 0.86). Several E3 brackets at large m l and n are WIDE (up to 1.1e-2 for delta_4 at n = 14, m l = 64) because the Lanczos cap of 300 steps was reached; the intervals are certified and are what the tables use.

### 6. Prediction scorecard (registration Section 6; addenda 2, 3)

| Prediction | Outcome |
|---|---|
| Q1 A7 values at n = 4 within 2 percent | held (all six, within 0.1 percent) |
| Q2 delta increases with n | held |
| Q3 values: m l = 0 n = 6, 8; m l = 4 n = 6, 8 | **failed**: 0.1701 (band to 0.17, by 9e-5), 0.1966, 0.1064, 0.1349 above the bands; m l = 8 and 16 held; delta_4 within 20 percent of delta_3 held except n = 4, m l = 16 (+26 percent) |
| Q4 ratios | held at m l = 8, 16; **failed** at m l = 0 (1.27, 1.16 against at most 1.25, 1.12) and m l = 4 (1.52, 1.27 against at most 1.5, 1.25): growth larger than predicted |
| Q5 outcome UNRESOLVED | held (convergent cells at m l = 4: none) |
| Q6 wider overlap lowers delta by 0.4 to 0.85 | **failed** (changes -11 to +6 percent, massless +13 to +29 percent) |
| Q7 g_4: n = 4 m l = 8 above 0.9, m l = 4 in [0.80, 0.93]; h = 3 above h = 2; n = 2 inside D1 | held; held at m l = 0, 4, 8 (m l = 16 undetermined by overlapping brackets); "n = 4 below n = 2 by at most 0.1" failed at m l = 8, 16 (g_4 rises by 0.004, 0.0008) |
| Q8 Lambda: n = 4 passes m l = 8, 16 only; n = 8 cap positive only at m l = 16; h/n = 3/4 one value lower | held; held; **failed** (no change) |
| Q9 widths: pairs below 2e-5, cubes at n = 2 below 2e-5, all below 1e-3 | held (pairs at most 8.8e-9; cubes at n = 2 at most 4.3e-6; the largest grid width is 8.6e-4, flagged WIDE) |
| Q10 memory | held; the n = 8 cube is MEMORY-LIMIT as expected |
| E1 slope in [0.07, 0.12] for m l = 0, 4; b about 0.09 | held (0.085 to 0.103; b = 0.086 to 0.092) |
| E2 values of the six ranges | held |
| E3 ratios in the band at 8 to 10, 10 to 12; the log signature | held (1.103, 1.074; 1.167, 1.116) |
| E4 M_log below 0.003 over n = 4..12 | marginal: 0.0035 at n = 4, at most 0.0028 for n >= 6 (fit to 10, 12, 14); M_1 and M_2 rejected as predicted |
| E5 n = 14 and 16 fit memory | n = 14 held; **failed** at n = 16 |
| F1 m l = 64 cap positive, required g_4 below 0.6 | held (0.52 at n = 14) |
| F2 m l = 32 cap positive, required g_4 below 0.8 at n = 14 | held (0.65) |
| F3 delta_3 ranges at n = 14; slopes increase | held |
| F4 pass boundary at mu in [1.3, 1.7] | held (failures at mu <= 1.33, cap positive from 1.6) |

## Not done / not checked

- **No independent reduction by another model family.** The brackets, the certification code and the decision rule are one author's, and the Z-matrix argument of the registration is an unreviewed paper proof. A reader should rerun the commands above and reduce the tables independently.
- **The registered rule does not settle the question the design asked.** The continuum limit n -> infinity is not reached: the largest certified mesh is n = 14 for the pairs and n = 6 for g_4. Whether the growth is logarithmic without end or saturates well above 0.25 is not decided by n <= 14. A mesh beyond 14 needs a different storage (the pairs at n = 16 plan 427 MB and 676 MB against the 420 MB budget; the program's memory is dominated by the Lanczos basis; a thick-restart or a compact vector layout would reach n = 16 to 20).
- g_4 at n = 8 and above (MEMORY-LIMIT). Lambda at n >= 8 is therefore certified only through Lambda_cap (g_4 <= 1) and the required g_4; the pass at m l = 16, n = 8, 10 is conditional on g_4 above 0.74 and 0.907.
- Gate = linear-test constant (R552ir Section 4.1, unreviewed). The gate constant over all bounded invariant tests could be lower; then delta would be larger than reported, which only strengthens the failures and weakens the passes.
- Floating-point margins are explicit but evaluated in double precision (the convention of D1); no interval arithmetic.
- No other diagonal shape (a three-block corner gate around each corner, wider overlaps than 3/4 other than the bracket at n = 6) was computed. The registered h = 4, 5 at n = 6 bracket the non-integer 4.5.
- The massless control is outside the rule (gapless; Lambda < 0 by construction); its slope is the cleanest sign of the logarithm but it is not a cell.
- Cube gates other than r = 4, the axis and planar pairs at n >= 4, and non-isotropic (time-special) forms were not computed (the axis and planar pairs only at n = 2, 3 as reproduction points).
- No statement about SU(2), the Wilson, induced or native law, and no mass-gap claim.

## Questions for the strategist

1. The ratio rule of the design reads logarithmic growth as convergence once n >= 10 (ratios 1.07 to 1.1 at m l = 0, 4 with slope 0.09). Should the design be amended to a slope criterion, for later reuse?
2. Is the reading "Theorem B passes only at lattice mass mu above about 1.5, hence needs m l proportional to n" enough to retire (Q_B) as the continuum target, or should a different diagonal input (a three-block corner gate, a higher-order relation) be tried first? The output here says a change of shape at fixed overlap fractions does not help (h/n = 3/4).
3. D2 is a Gaussian calibration; the same corner gates for the induced law would have to be bounded at n -> infinity as well. The Gaussian log growth suggests the obstruction is geometric (edges of codimension two where exclusive parts of two blocks touch) and not specific to the law; a proof of that is not given here.

## Resume here

**Done.** Registration, program, validation, development set, the registered grid and decision rule (UNRESOLVED), extensions E1 (g_4 at n = 6), E2 (pairs n = 10 to 14), E3 (m l = 32, 64), the D1 and A7 comparisons.

**Next concrete step.** (a) An independent reduction by another model family of `grid-output.txt` (commands above; the program is short). (b) Extend n to 16 to 24 with a leaner layout to decide between logarithmic growth and slow saturation at m l = 0, 4. (c) Try the three-block corner gate (a block triple around each corner) and compute its mesh dependence: the pairs fail by a logarithm at edges of codimension two, so a gate that includes the third block at the edge may remove the logarithm. (d) If the continuum Gaussian calibration is to be kept, the question becomes whether m l can scale with n in the actual program; if not, the corner-pair form of Theorem B needs a different input.
