# YM-R552g6. Gates and split angles of the lattice Gaussian on cubes of side 6, 7, 8, against the thresholds of Theorem 4.1 of YM-R552star

Implementer: `claude-sonnet55-g6` (Claude, Sonnet), December 21, 2026. Base: 69b22ff65 (YM-R552star). Registration and four addenda: `ledger/evidence/YM-R552g6/` (registration committed before any main run; addenda before the runs they cover). Programs: `Rust/exact-transfer/examples/ym_r552g6_cubes.rs` (computation) and `ym_r552g6_decide.rs` (reducer for the registered decision rule), standard library only.

## Result

The question: for which cell size m l does the lattice Gaussian (precision L + (m l / n)^2, Dirichlet zero outside, blocks V_i = n i + [0, n+h)^4, h = floor(n/2)) pass g_r > g_0(r), with g_0 = 0.866020 (r = 6), 0.719474 (r = 7), 0.605146 (r = 8)?

1. **On the registered meshes the table gives m l_min = 4 (r = 6, n = 2, 4, 8), 3 (r = 7, n = 2, 4) and 3 (r = 8; 2 at n = 2).** Certified brackets of g_r, widths at most 3e-7, e.g. g_6 = 0.9216, 0.9150, 0.8865 at m l = 4 (n = 2, 4, 8), against 0.8660. One m l below fails: g_6(m l = 3) = 0.8578, 0.8213, 0.7603; g_7(m l = 2) = 0.695, 0.598; g_8(m l = 2) = 0.686 (pass), 0.587 (fail). The massless controls fail at every mesh (g_6 = 0.215, 0.164, 0.133 at n = 2, 4, 8; g_7 = 0.169, 0.126; g_8 = 0.136, 0.100), inside the bounds 0.74, 0.616, 0.519 of R552star Section 6.
2. **The pass is not stable under mesh refinement.** At fixed (r, m l) the gate falls with n once n exceeds about m l, and the fall continues to the finest meshes that fit: g_6(m l = 4) = 0.9216, 0.9150, 0.8997, 0.8865, 0.8679, 0.8562 for n = 2, 4, 6, 8, 12, 16, a **certified failure at n = 16**. At m l = 5, g_6 = 0.9528, 0.9557, 0.9501, 0.9440, 0.9346, 0.9282 (pass at every n computed, margin 0.062 at n = 16). The slope per unit ln n is not small and has not died out: for r = 6 it is 0.046, 0.041 (m l = 4; n = 8 to 12, 12 to 16), 0.023, 0.022 (m l = 5), 0.0117 (m l = 6, n = 8 to 12), 0.003 (m l = 8), and nearly the same for r = 7, 8 and for the small cube r = 2 (the effect is local, not a size effect). **The continuum limit n -> infinity of g_r at fixed m l is not reached and not determined by these data.**
3. **Answer with this caveat.** Over all meshes computed (r = 6: n <= 16, r = 7, 8: n <= 12): m l_min = 5 (r = 6), 3 (r = 7), 3 (r = 8) by the registered rule. The margins differ greatly: r = 7 at m l = 3 passes at n = 12 by 0.002 (0.7213 against 0.7195, falling by 0.08 per unit ln n), r = 8 at m l = 3 by 0.111 (0.7160 against 0.6051). Robust passes with margin above 0.1 at the largest mesh: r = 7 and 8 at m l >= 4 (0.8652 and 0.8633 at n = 12), r = 6 at m l >= 6 (0.9661 at n = 12), and m l = 5 with margin 0.062. The critical mass at r = 6, n = 16 lies between 4 and 4.5 (g_6 = 0.8562 and 0.8988 at m l = 4 and 4.5; interpolation: 4.12), and it rises with n (about 3.84 at n = 8, just below 4 at n = 12). If the logarithmic slope seen at n <= 16 persisted (a stress test, not a prediction), the m l = 5 value would cross 0.8660 near n = 270 and the m l = 6 value near n = 6e4.
4. **Split angles (closed form, checked against a dense canonical correlation to 1e-15).** The twelve-split product for side 8 exceeds 0.605146 at m l >= 4 for n = 2, 4, at m l >= 5 for n = 8, and at m l >= 6 for every n from 16 to 1024 (0.7194 at n = 16, 0.6234 at n = 1024: the mesh limit passes at m l = 6 by 0.018 and fails at m l = 5, 0.468). For side 6 the product passes from m l = 6 (n = 2), 8 (n = 4, 8), and 9 in the mesh limit (0.895 against 0.866; m l = 8 gives 0.835). Every split-tree value is below the certified gate, as the bound g >= prod (1 - rho) requires (45 of 45 cases of the registered grid; the extensions have no split angles computed at their n), so R552bi (4) is consistent with these Gaussian data; the split route is far from sharp (m l = 5, n = 8: tree 0.657, gate 0.944).
5. **No gate was certified for any law other than the lattice Gaussian.** Nothing here concerns the Wilson, induced or native law, and no mass-gap claim is made.

## Labels

- Items 1 and 2 (gate values, verdicts, brackets): **computed**, **certified** as brackets of lambda_min(B Q) of the exact matrix with diagonal fl(8 + (m l / n)^2), modulo double-precision evaluation of explicit margins (no directed rounding, no interval library), by two implementations of the same method (engine 1 with full-grid arrays, engine 2 with orbit-only storage) that agree on 45 cases; one author; **not verified by another model family**. The identification of lambda_min(B Q) with the gate of Theorem 4.1 (linear-test constant equals gate constant for a Gaussian law, R552ir Section 4.1) is **inherited and unreviewed**; the gate over all bounded tests is at most this value (D2), so a pass is a statement about the linear-test constant.
- Item 2, the slopes in ln n and the statement "not reached and not determined": **computed** differences of certified midpoints; the readings (decline continues, local effect, stress-test crossings near n = 270 and 6e4) are **estimates / conjectured**. The fits g_inf + a/n + b/n^2 (reducer output) give 0.90 (m l = 5, r = 6) and 0.81 (m l = 4): **estimates**, with the log-like slopes arguing against trusting a 1/n fit.
- Item 3: the table is **computed**; "robust" is a statement about margins at n <= 16 and carries no continuum claim.
- Item 4: the angles are exact formulas (**computed** in double precision; the formula is **reproduced** by a dense computation on eight small boxes); the product bound is **conjectured** (R552bi (4), unreviewed); the consistency check against the certified gates is **computed**.
- The sector statement (the lowest eigenvalue of B Q is attained in the invariant sector): **certified in every case** by the lower bound over the full cube, and **reproduced** by full-space Lanczos from a random start at seven small cases.
- No statement is verified by another model family. Nothing is proved about the Wilson, induced or native law. No mass-gap claim.

## Evidence

All commands from the repository root of this branch; outputs and timings in `docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R552g6/`. Build: `rustc -O --edition 2021 -C codegen-units=1 Rust/exact-transfer/examples/ym_r552g6_cubes.rs -o ym_g6` (and `ym_r552g6_decide.rs`), output directory outside the repository. Every run under `ulimit -v 500000`, `nice -n 19`, one core.

```sh
ym_g6 --selftest      > selftest-output.txt     # dense checks, 2 min
ym_g6 --controls      > controls-output.txt     # D1 and D2 controls, 7 s
ym_g6 --sector        > sector-output.txt       # symmetric sector against full space, 7 s
ym_g6 --grid          > grid-output.txt         # registered main grid, split angles, massless, 259 s, 378 MB
ym_g6 --ext           > ext-output.txt          # n = 6 (E1) and small-r mesh study; CRASHED at n = 12 (see below)
ym_g6_v2 --grid2      > grid2-output.txt        # engine 2 repeat of the main grid, 105 s, 37 MB
awk -f x1-compare.awk grid-output.txt grid2-output.txt   # x1-compare-output.txt
ym_g6_v2 --ext2       > ext2-output.txt         # n = 12 (r = 6), n = 8, 12 (r = 7, 8): stopped by hand
ym_g6_v2 --tag2 ...   > ext3-output.txt         # priority job (addendum 3)
ym_g6_v2 --tag2 ...   > ext5-output.txt         # m l = 4.5 (addendum 4)
ym_g6_v4 --tag2 ...   > ext6-output.txt         # slope study (addendum 5)
ym_g6_v3 --splits-limit > splits-limit-output.txt   # closed form, n up to 1024 (addendum 2)
ym_g6_v4 --check-ii   > check-ii-output.txt
ym_g6_decide grid-output.txt ext-output.txt ext2-output.txt ext3-output.txt ext5-output.txt ext6-output.txt > decide-output.txt
```

Order of commits: registration fa1e43227; program 176c9f0cf; outputs of the registered grid, sector, controls and addendum 1 (engine 2) 86a9cae0c; addendum 2 292366784; addendum 3 and engine 2 outputs 60e865e8b; addendum 4 a50c03e51; addendum 5 149e48b57 and later outputs. CPU claim recorded in the coordination file before the first computation and released at the end.

### 1. Method (registration Section 2, summary)

g = lambda_min(B Q), Q = d0 Id - Adj on the cube {0..N-1}^4, N = r n + h, B = sum of block inverses (sine transform of side s = n + h). M = Q B has diagonal m_j (blocks containing j) and nonpositive off-diagonal entries. For c > 0: min_j rho_j <= g <= max_{support} rho_j, rho_j = m_j - S_j(c) / c_j, S_j(c) = sum of the block solves y = Q_VV^{-1} c_V at the neighbors of j in blocks that do not contain j. Lower bound: minimum over all sites for c = Q w, w the Lanczos Ritz vector. Upper bound: minimum of the maximum of rho_j and of the Rayleigh quotient (exact residual correction). Block-solve error: additive margin ((s+1)^2/8)(||r||_inf + 12 u |Q||y|_max), summation inflated by (1 + 24 u), bounds widened by 1e-13. The search for w is in the sector invariant under the hyperoctahedral group (orbit-reduced Lanczos, 100 to 150 steps per cycle, residual target 1e-12); the bracket is evaluated for the full operator on the full cube (engine 1) or at the orbit representatives (engine 2; rho_j is invariant). A pass is declared only for g_lb > g_0.

### 2. Validation and controls

- Self-test (all PASS; `selftest-output.txt`): closed-form split angle against the dense canonical correlation on eight boxes (n = 2, 3, 4; mu^2 = 0 to 4; unequal cut 3 = 2 + 1; coordinates 0, 1, 2), differences at most 1.7e-15; block solve against the dense operator (residual 5e-15); dense lambda_min(B Q) at r = 2, n = 2 (N = 625), m l = 0, 4: 0.710505002086, 0.952457574330, inside the brackets of both modes.
- Sector test (all 7 PASS): symmetric-sector and full-space Lanczos agree to 7e-15 at (r, n, m l) = (2,2,0), (2,2,4), (3,2,0), (3,2,4), (4,2,4), (3,4,4), (3,4,0), and the full-space Ritz value is not below the symmetric Collatz-Wielandt lower bound.
- D2 controls (all 11 PASS): g_4 at n = 2, 4, 6 (m l = 0, 4, 8, 16) reproduces D2's published values within their widths (for example 0.928362672, 0.9208888, 0.9069545 at m l = 4).
- D1 controls: 10 of 15 PASS and **5 FAIL by the registered strict-inclusion rule** (r = 2, m l = 0; r = 4, m l = 0, 1, 2, 8). In each failing case the computed value exceeds the printed upper bound of D1 by at most 2.1e-8, below the rounding unit of D1's seven-decimal table (the printed bracket is rounded), so the failures are rounding of the printed bracket; they are recorded as failures and not repaired. The computed values equal D1's Ritz values to the printed digits.
- Cross-check of the two engines (`x1-compare-output.txt`): 45 cases (the whole main grid and the massless cases), Ritz values equal to 1e-12, brackets overlap, verdicts equal.
- Check (ii) (`check-ii-output.txt`): rho <= exp(-kappa_0 (h + 1)) with kappa_0 = 2 arcsinh(mu/2) for 2520 angles (all boxes of the trees of sides 6, 7, 8; n = 2 to 1024; m l = 2 to 9); no violation, largest ratio 0.992 at n = 2, m l = 9.
- Check (i): g_lb >= split-tree value in 45 of 45 cases (`decide-output.txt`).

### 3. The gates (certified brackets; widths at most 3.2e-7)

Midpoints of the certified brackets (the brackets and verdicts are in `grid-output.txt`, `ext-output.txt`, `ext2-output.txt`, `ext3-output.txt`, `ext5-output.txt`, `ext6-output.txt`; `decide-output.txt` collects them). Bold: certified PASS (g_lb > g_0); unbolded: certified FAIL. No case is INDETERMINATE.

**r = 6**, threshold 0.866020.

| m l | n = 2 | n = 4 | n = 6 | n = 8 | n = 12 | n = 16 |
|---|---|---|---|---|---|---|
| 3 | 0.8578 | 0.8213 | 0.7857 | 0.7603 | 0.7289 | - |
| 4 | **0.9216** | **0.9150** | **0.8997** | **0.8865** | **0.8679** | 0.8562 |
| 4.5 | - | - | - | **0.9209** | **0.9076** | **0.8988** |
| 5 | **0.9528** | **0.9557** | **0.9501** | **0.9440** | **0.9346** | **0.9282** |
| 6 | **0.9699** | **0.9752** | **0.9735** | **0.9708** | **0.9661** | **0.9626** |
| 8 | **0.9864** | **0.9909** | **0.9915** | **0.9911** | **0.9898** | - |
| 9 | **0.9904** | **0.9942** | **0.9949** | **0.9948** | **0.9942** | - |

**r = 7**, threshold 0.719474.

| m l | n = 2 | n = 4 | n = 6 | n = 8 | n = 12 | n = 16 |
|---|---|---|---|---|---|---|
| 2 | 0.6952 | 0.5983 | 0.5439 | 0.5122 | 0.4775 | - |
| 3 | **0.8540** | **0.8161** | **0.7794** | **0.7534** | **0.7213** | - |
| 4 | **0.9199** | **0.9135** | **0.8977** | **0.8842** | **0.8652** | - |
| 5 | **0.9518** | **0.9551** | **0.9495** | **0.9433** | - | - |
| 6 | **0.9693** | **0.9749** | **0.9733** | **0.9706** | - | - |

**r = 8**, threshold 0.605146.

| m l | n = 2 | n = 4 | n = 6 | n = 8 | n = 12 | n = 16 |
|---|---|---|---|---|---|---|
| 2 | **0.6862** | 0.5872 | 0.5326 | 0.5009 | - | - |
| 3 | **0.8513** | **0.8125** | **0.7749** | **0.7485** | **0.7160** | - |
| 4 | **0.9186** | **0.9124** | **0.8964** | **0.8826** | **0.8633** | - |
| 5 | **0.9511** | **0.9547** | **0.9490** | **0.9428** | - | - |
| 6 | **0.9688** | **0.9747** | **0.9731** | **0.9704** | - | - |

**Massless control (m l = 0), midpoints:**

| r | n = 2 | n = 4 | n = 6 | n = 8 | n = 12 |
|---|---|---|---|---|---|
| 6 | 0.2153 | 0.1636 | 0.1435 | 0.1329 | 0.1221 |
| 7 | 0.1691 | 0.1265 | 0.1103 | 0.1019 | - |
| 8 | 0.1360 | 0.1005 | 0.0873 | 0.0805 | - |


### 4. Mesh dependence

Slope per unit ln n of the certified midpoints, s = (g(n_a) - g(n_b)) / ln(n_b / n_a), consecutive meshes (positive: g falls with n). From `decide-output.txt`.

| r, m l | 2-4 | 4-6 | 6-8 | 8-12 | 12-16 |
|---|---|---|---|---|---|
| 6, 3 | 0.053 | 0.088 | 0.088 | 0.078 | - |
| 6, 4 | 0.010 | 0.038 | 0.046 | 0.046 | 0.041 |
| 6, 4.5 | - | - | - | 0.033 | 0.031 |
| 6, 5 | -0.004 | 0.014 | 0.021 | 0.023 | 0.022 |
| 6, 6 | -0.008 | 0.004 | 0.009 | 0.012 | 0.012 |
| 6, 8 | -0.007 | -0.001 | 0.002 | 0.003 | - |
| 7, 3 | 0.055 | 0.091 | 0.090 | 0.079 | - |
| 7, 4 | 0.009 | 0.039 | 0.047 | 0.047 | - |
| 8, 3 | 0.056 | 0.093 | 0.092 | 0.080 | - |
| 8, 4 | 0.009 | 0.039 | 0.048 | 0.048 | - |

The values for r = 6, 7, 8 coincide to about 3 percent at equal (n, m l): the mesh dependence is a local effect of the blocks and not a size effect. The slope rises from small n (where the lattice mass mu = m l / n is large and g still rises) to a plateau that has not yet died out at the largest meshes (m l = 4: 0.046 then 0.041; m l = 5: 0.023 then 0.022; m l = 6: 0.012 then 0.012). The plateau height roughly halves per unit of m l (0.046, 0.023, 0.012, 0.003).

Small cubes (certified midpoints; engine 1 for n <= 8, engine 2 beyond):

| r, m l | n = 2 | 4 | 6 | 8 | 12 | 16 | 24 |
|---|---|---|---|---|---|---|---|
| 2, 0 | 0.7105 | 0.6524 | 0.6185 | 0.5974 | 0.5729 | 0.5593 | 0.5445 |
| 2, 4 | 0.9525 | 0.9411 | 0.9303 | 0.9217 | 0.9097 | 0.9022 | 0.8932 |
| 2, 5 | - | - | - | - | 0.9497 | 0.9450 | 0.9393 |
| 2, 6 | - | - | - | - | 0.9718 | 0.9690 | 0.9654 |
| 3, 4 | - | - | - | - | 0.8890 | 0.8794 | 0.8681 |
| 4, 4 | - | - | - | - | 0.8782 | 0.8675 | - |

Slopes per ln n at r = 2, m l = 4: 0.016, 0.027, 0.030, 0.029, 0.026, 0.022 (2-4, ..., 16-24); at m l = 5: 0.016 (12-16), 0.014 (16-24); at m l = 6: 0.0099, 0.0087. At r = 3, m l = 4: 0.033, 0.028. At r = 2, m l = 0: 0.084, 0.084, 0.073, 0.060, 0.048, 0.036. The small-cube slopes decline slowly (by 0.83 to 0.89 per step of n by 1.33 to 1.5), more slowly than a 1/n law would (a 1/n law has slope proportional to 1/n, hence a decline by 0.67 to 0.75 per step), and are consistent with a decline that is logarithmic over this range.

The gates also fall with r at fixed (n, m l) and saturate: at n = 12, m l = 4: 0.9097, 0.8890, 0.8782, 0.8679, 0.8633 for r = 2, 3, 4, 6, 8.

Critical mass (smallest m l with g > g_0, linear interpolation in m l between computed values, **estimate**): r = 6: about 3.84 (n = 8, between m l = 3 and 4), just below 4 (n = 12; g(4) = 0.8679 passes by 0.0019), 4.12 (n = 16, between m l = 4 and 4.5: g = 0.8562, 0.8988 at 4, 4.5), rising by about 0.14 for each step n = 8, 12, 16.

Fits g_inf + a/n + b/n^2 through the three largest computed n (estimates, `decide-output.txt`): r = 6: m l = 4: 0.811 (linear fit through the two largest n: 0.821); 4.5: 0.864 (0.873); 5: 0.902 (0.909); 6: 0.948 (0.952). r = 7: m l = 3: 0.639; m l = 4: 0.811. r = 8: m l = 3: 0.633; m l = 4: 0.808. Read with the log-like slopes in mind: a model with slope held constant in ln n (stress test) puts the crossing of g_0 at n = 16 exp((g(16) - g_0)/s): about 260 for m l = 5, about 5e4 for m l = 6 (r = 6); and for r = 7, m l = 3 and r = 8, m l = 3 at n = 12 exp((g(12) - g_0)/s): about 12 for r = 7 (g - g_0 = 0.0019, s = 0.079) and about 50 for r = 8 (g - g_0 = 0.111, s = 0.080). None of these crossings is a prediction.


### 5. Split angles

**Side 6**, threshold 0.866020 (tree value; bold: above the threshold).

| m l | n = 2 | n = 4 | n = 8 | n = 16 | n = 64 | n = 1024 |
|---|---|---|---|---|---|---|
| 3 | 0.5979 | 0.4150 | 0.2871 | 0.2177 | 0.1663 | 0.1508 |
| 4 | 0.7645 | 0.6184 | 0.4855 | 0.3983 | 0.3252 | 0.3014 |
| 5 | 0.8624 | 0.7664 | 0.6596 | 0.5769 | 0.4985 | 0.4711 |
| 6 | **0.9175** | 0.8604 | 0.7868 | 0.7211 | 0.6515 | 0.6254 |
| 8 | **0.9668** | **0.9494** | **0.9223** | **0.8917** | 0.8520 | 0.8352 |
| 9 | **0.9778** | **0.9687** | **0.9535** | **0.9344** | **0.9072** | **0.8950** |

**Side 7**, threshold 0.719474 (tree value; bold: above the threshold).

| m l | n = 2 | n = 4 | n = 8 | n = 16 | n = 64 | n = 1024 |
|---|---|---|---|---|---|---|
| 3 | 0.5946 | 0.4110 | 0.2834 | 0.2144 | 0.1635 | 0.1482 |
| 4 | **0.7631** | 0.6162 | 0.4829 | 0.3958 | 0.3228 | 0.2991 |
| 5 | **0.8618** | **0.7653** | 0.6581 | 0.5752 | 0.4967 | 0.4693 |
| 6 | **0.9172** | **0.8598** | **0.7860** | **0.7201** | 0.6503 | 0.6242 |
| 8 | **0.9668** | **0.9492** | **0.9220** | **0.8913** | **0.8516** | **0.8348** |
| 9 | **0.9778** | **0.9686** | **0.9534** | **0.9342** | **0.9069** | **0.8947** |

**Side 8**, threshold 0.605146 (tree value; bold: above the threshold).

| m l | n = 2 | n = 4 | n = 8 | n = 16 | n = 64 | n = 1024 |
|---|---|---|---|---|---|---|
| 3 | 0.5924 | 0.4083 | 0.2810 | 0.2123 | 0.1617 | 0.1465 |
| 4 | **0.7622** | **0.6147** | 0.4812 | 0.3941 | 0.3212 | 0.2975 |
| 5 | **0.8614** | **0.7645** | **0.6571** | 0.5740 | 0.4955 | 0.4681 |
| 6 | **0.9170** | **0.8594** | **0.7854** | **0.7194** | **0.6495** | **0.6234** |
| 8 | **0.9667** | **0.9491** | **0.9219** | **0.8911** | **0.8513** | **0.8345** |
| 9 | **0.9778** | **0.9686** | **0.9533** | **0.9341** | **0.9068** | **0.8945** |

For comparison, the certified gate at the same (r, n, m l) is far larger than the tree value: for example side 8, n = 8, m l = 5: tree 0.657, gate 0.943; side 6, n = 16, m l = 6: tree 0.721, gate 0.963. The tree values were evaluated in closed form for n up to 1024 (`splits-limit-output.txt`). The twelve angles are in the SPLIT lines of `grid-output.txt`. Example, side 8, n = 4 (h = 2), m l = 5: the splits 8 -> 4, 4 -> 2, 2 -> 1 in coordinate 0 (box 8 x 8 x 8 x 8, then 4 x 8 x 8 x 8, then 2 x 8 x 8 x 8) have the angles 0.028288, 0.028288, 0.028286; the same three splits in coordinates 1, 2, 3 (with the earlier coordinates of side 1) have 0.023522, 0.019804, 0.016854 (three equal values each, to 1e-6). The product is 0.7645 against 0.6051. For side 6, n = 8, m l = 9: 0.004588 (coordinate 0), 0.004135, 0.003737, 0.003386, three equal values each; product 0.9535. So an angle depends on the cut level only in the sixth digit, and on the transverse sides (the lowest transverse mode) through the coordinate; the largest angle belongs to the first coordinate.

### 6. Prediction scorecard (registration Section 6 and addenda 1 to 5)

Held means inside the registered interval or equal to the registered outcome.

| Prediction | Outcome |
|---|---|
| P1 self-test, D2 controls, D1 controls, sector test all PASS | held for self-test (13 of 13), D2 (11 of 11), sector (7 of 7); **failed** for D1: 5 of 15 by rounding of the printed bracket (Section 2) |
| P2 massless fails; g_6, g_7, g_8 at n = 2 in [0.18, 0.30], [0.13, 0.24], [0.10, 0.20] | held (0.215, 0.169, 0.136); the n = 4 over n = 2 factor in [0.75, 0.97]: held at r = 6 (0.760), **failed** at r = 7 (0.748) and r = 8 (0.739) |
| P3 r = 6 interval predictions (n = 2: m l = 3 to 9; n = 4: m l = 3, 4; n = 8: m l = 3, 4, 5) | held in 10 of 11; **failed** at n = 2, m l = 6 (0.96994, below the interval [0.97, 0.985] by 6e-5); m l_min(6) = 4 held at n = 2, 4, 8 |
| P4, P5 r = 7, 8 intervals and m l_min(7) = 3, m l_min(8, n) = 2 (n = 2), 3 (n = 4) | held (all 8 intervals; m l_min(7) = 3 and m l_min(8) = 3) |
| P6 smallest passing m l is 3 over the sides; 4 where all three pass at every n | held |
| P7 d_2 > d_1 at r = 6, m l = 4 (0.0285 against 0.0066); n = 6 value in [0.893, 0.910]; fit limit in [0.82, 0.87] | held (n = 6: 0.8997; fit 0.8247); "g decreases with n" **failed** at m l >= 5 for n = 2 to 4 (g rises) |
| P8 split tree below the gate; check (ii) holds | held (45 of 45; 2520 of 2520); the split-pass thresholds (side 8: n = 4 from m l = 6, n = 8 from 8; side 6: from 9) **failed**: the tree passes earlier (side 8: m l >= 4 at n = 4, >= 5 at n = 8; side 6: >= 8 at n = 4, 8) |
| P9 widths below 1e-7 (n <= 4) and 1e-6 (n = 6, 8), no WIDE | the 1e-6 bound and "no WIDE" held (largest width of all runs 3.2e-7, at r = 2, n = 24); the 1e-7 bound for n <= 4 **failed** (largest 2.4e-7, at n = 4, m l = 9) |
| P10 memory below 400 MB, grid below 30 min | held (378 MB, 259 s) |
| Y1 engine 2 agrees with engine 1 | held (45 of 45, difference below 1e-12) |
| Y2 r = 6, m l = 4: n = 16 in [0.835, 0.862], FAIL; fit limit in [0.79, 0.85] | held (0.8562, certified FAIL; fit 0.811) |
| Y3 r = 6, m l = 5: n = 12 in [0.925, 0.945], n = 16 in [0.915, 0.94], fit above 0.88; m l = 3 fails at n = 12 | held (0.9346, 0.9282, fit 0.902; 0.7289) |
| Y4 r = 7: m l = 3 at n = 8 in [0.72, 0.78], at n = 12 in [0.66, 0.74] and verdict FAIL or INDETERMINATE (probability 0.6); m l_min(7) = 4 (probability 0.6); m l = 4 in [0.84, 0.9] | intervals held (0.7534, 0.7213, 0.8842, 0.8652); the verdict **failed**: PASS at n = 12 (by 0.0018), so m l_min(7) over the computed n is 3 |
| Y5 r = 8: m l = 3 at n = 8 in [0.70, 0.78], n = 12 in [0.64, 0.74]; m l = 2 fails at n = 8 | held (0.7485, 0.7160, 0.5009) |
| Y6 massless fails at n >= 6 | held (n = 6, 8, 12 computed) |
| Y7 r = 2, m l = 4: g(24) in [0.89, 0.915], decreasing gaps | held (0.8932; slopes per ln n 0.029, 0.026, 0.022); "g_inf near 0.88" is not testable |
| Y8 resources: n = 16 within the plan, under 10 min | held at m = 60 (the plan with m = 100 exceeds 420 MB); 8.2 min for m l = 5, 10.7 min for m l = 6 (**the 10 min bound failed** for m l = 6) |
| S1 split tree: n = 256 and 1024 differ by less than 0.002 | **failed** (0.0056 at m l = 5; the tree converges like 1/n or slower) |
| S2 side 8, m l = 5: n = 16 in [0.62, 0.66], limit in [0.60, 0.65]; m l = 6 above 0.74 in the limit; m l = 4 fails | **failed** at m l = 5 (0.574, limit 0.468) and m l = 6 (limit 0.623, passes); m l = 4 held |
| S3 side 6 passes from m l = 8 at n >= 8 and in the limit | **failed** in the limit (0.835 at m l = 8; passes at m l = 9) |
| Z1 r = 6, n = 16: m l = 4 in [0.835, 0.862] FAIL; m l = 5 in [0.915, 0.935] | held (0.8562, 0.9282) |
| Z2 r = 8, n = 12: m l = 3 in [0.68, 0.72], m l = 4 in [0.84, 0.86] | held for m l = 3 (0.7160); **failed** for m l = 4 (0.8633) |
| Z3 r = 2, m l = 4: g(12), g(16), g(24) in [0.905, 0.915], [0.898, 0.908], [0.89, 0.90] | held (0.9097, 0.9022, 0.8932) |
| Z4 massless: g_7(n = 8) in [0.085, 0.10], g_8(n = 8) in [0.065, 0.08], g_6(n = 12) in [0.085, 0.10] | **failed**, slightly high (0.1019, 0.0805, 0.1221) |
| W1 r = 6, m l = 4.5: n = 8, 12, 16 in [0.917, 0.926], [0.905, 0.915], [0.885, 0.905] | held (0.9209, 0.9076, 0.8988) |
| W2 g(n = 16, m l = 4.5) above the interpolated 0.8922 | held (0.8988) |
| V1 r = 6, n = 16, m l = 6 in [0.955, 0.965], slope in [0.010, 0.016] | held (0.9626, 0.0120) |
| V2 r = 2, m l = 5 slopes in [0.012, 0.024] and at least 0.7 times the r = 6 slope (0.0156) | held for the interval (0.0163, 0.0141); the ratio condition **failed** at 16 to 24 (0.0141 against 0.0156) |


## Not done / not checked

- **No independent reduction by another model family**, and no review. A reader should rerun the commands above (the whole registered grid takes 4 minutes) and reduce `decide-output.txt` independently.
- **The continuum limit is not reached.** The largest meshes are n = 16 (r = 6, and r = 2 to 4 up to n = 24), n = 12 (r = 7, 8). n = 20 and above (r = 6) and n = 16 (r = 7, 8) exceed the memory plan. Whether the gate converges, saturates or keeps falling logarithmically is not decided. A mesh-uniform lower bound exists (R552star (b2), weak: 1/(1 + 4 eps) = 0.18 at m l = 5), and none is certified above the threshold.
- Not run (time): r = 7 at n = 12 for m l = 5, 6; r = 8 at n = 12 for m l = 2, 5, 6; r = 6 at n = 16 for m l = 3, 8, 9 (and m l = 6 unless listed in the table); massless controls at n = 12 for r = 7, 8 and n = 16 for r = 6; the critical-mass bisection (`--crit2`); r = 7, 8 at n = 8 massless are done. The registered extension E2 (mesh study at r = 3, 4 up to n = 16) crashed in engine 1 at n = 12 (assertion on the block side) and was redone with engine 2 for the cases listed in addendum 3; r = 4 at n = 24 and r = 3 at n = 24 massless were not run.
- One overlap only (h = floor(n/2), w = 1/2 exactly; for odd n the overlap is rounded down); no other w. No vector (Maxwell, Proca) field and no non-Dirichlet pins.
- Floating-point margins are explicit but evaluated in double precision, with no directed rounding; the lower bounds are not machine-checked interval proofs.
- The gate constant over all bounded tests may be below the linear-test constant computed here (R552ir Section 4.1, unreviewed); a pass is then at most a pass for the linear-test constant.
- Nothing here establishes the criterion for the native law, the hypotheses (P) of R552bh, or the mass gap.

## Questions for the strategist

1. The gates fall with n at a rate per unit ln n that is nearly independent of r and shrinks roughly by a factor 2 per unit of m l (0.046, 0.023, 0.012, 0.003 at m l = 4, 5, 6, 8). Is a Gaussian continuum calibration meaningful at fixed m l, or must the criterion be restated at the lattice scale m l / n (as D2 concluded for the corner pairs)? The data say that a pass table at n <= 8 overstates the margin.
2. Should the split form (R552star (7.1)) be preferred for a mesh-uniform statement? Its closed-form products converge in n (side 8 at m l = 6: 0.7194 at n = 16, 0.6234 at n = 1024) and give m l >= 6 for side 8, m l >= 9 for side 6, without any lattice solve, but they rely on R552bi (4), unreviewed.

## Resume here

**Done.** Registration, program, validation, controls, sector test, the registered main grid (engine 1), its repeat with engine 2, meshes up to n = 16 (r = 6), n = 12 (r = 7, 8), the small-r mesh study to n = 24, m l = 4.5 and 5, 6 slope study, the closed-form split products up to n = 1024.

**Next command.** From the repository root, after building as in Evidence: `ym_g6_v2 --crit2 6 16` (critical mass at n = 16, about 8 minutes per bisection step; plan the memory with m = 60 by editing the basis size in `crit2`), or the independent reduction `ym_g6_decide grid-output.txt ext-output.txt ext2-output.txt ext3-output.txt ext5-output.txt ext6-output.txt` compared with `decide-output.txt`. All registered runs are finished; none was interrupted, except `--ext2`, stopped by hand (addendum 3), and the registered `--ext` E2 crash at n = 12.

**Next concrete step.** (a) An independent reduction of `decide-output.txt` and a rerun of `--grid` by another model family. (b) Decide the limit: either a continuum calculation of the Gaussian cube gate (the H^1 problem with the same blocks) or a lattice computation at n = 24 to 32 for r = 2, 3 with a leaner solver (a fast sine transform in place of the s^5 product) to see whether the slope per ln n at m l = 4, 5 dies out. (c) The missing cases listed above, and `--crit2` for the critical mass at n = 12, 16. (d) If the criterion is kept, choose m l with margin: r = 8 at m l = 4 and r = 6 at m l >= 6 are the passes with margin above 0.1 at the finest meshes computed.
