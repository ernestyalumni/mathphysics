# YM-R552ir D1. Exact separation window for the R552bi block gate on four-dimensional lattice Gaussians

Implementer: `claude-sonnet55-d1` (Sonnet). Design: section 6 of `notes/YM-R552ir-root-variance.md`, written by another worker. This note reports the registered run; it adds no mathematics beyond the quoted decision rule. Registration: `ledger/evidence/YM-R552ir-d1/registration.md`, committed in bb4af2e36 before any compilation or run.

## Result

1. **Decision under the registered rule: W >= 1.5 is reached.** For the pinned four-dimensional lattice Gaussian with R552bi blocks (n = 2), the certified ratio W(r, m l) = g(r, m l)_lower / g(r, 0)_upper is at least 1.5 at r = 3 (m l = 2: 1.523; m l = 4: 1.807) and at r = 4 (m l = 2: 1.985; m l = 4: 2.457). The best value with m l <= 4 is W(4, 4) = 2.457. By the registered rule, an optimized finite-size criterion at that r is not excluded by calibration, and the next step is the paper task of Section 6 of the design, not the multiscale redirection.
2. **Certified table.** Every case was bracketed, from above by the Rayleigh quotient of a Lanczos Ritz vector and from below by a banded-Cholesky inertia certificate; the bracket has relative width 1.0e-3 in every case, including the massless ones. The ratio table is below. At r = 2 the rule is not met for any m l (W <= 1.395, including m l = 8).
3. **Where the separation comes from.** The massive controls reach g close to 1 (g(4, 4) >= 0.927, g(4, 8) >= 0.987; the bound g <= 1 of Lemma 3.1 of the note is respected in every case), while the massless control stays near 0.38 at r = 4. The massless values decrease with r (0.7105, 0.5174, 0.3775 at r = 2, 3, 4), but more slowly than r^-2 over this range: r^2 g(r, 0) is at most 2.84, 4.66, 6.04.
4. **Two registered expectations of the design.** The design's expectation D-b (W(4, 4) in [2, 10]) holds (2.457). The design's expectation D-a (g(r, 0) r^2 in [0.5, 5] for each r) fails at r = 4: the certified bracket gives r^2 g in [6.03, 6.04]. The one-dimensional scaling r^2 g about 2 does not carry over to the coarse n = 2 lattice at r = 4.
5. **What this does not show.** The window is for Gaussian controls at n = 2 (mesh side one half of the cell side), where g is the exact Gaussian block constant. It says nothing about the induced law, the Wilson law or SU(2), and nothing about the constant such a criterion would have to certify there (for these controls at r = 4 a separating threshold must lie between about 0.378, the massless value, and 0.927, the m l = 4 value; Lemma 3.1 of the note bounds every law with nondegenerate cores by 1). The lattice with n = 2 is far from the continuum: in d = 2 the corresponding ratio grows as n increases (Section 3, check C7), so n = 2 is not a conservative choice for W, but that is a two-dimensional observation.

## Labels

- Items 1 to 3 (the values of g and W): **computed, certified by the registered rounding-margin test (the margins are evaluated in double precision with safety factors, see Evidence), not verified**: no second model family has recomputed them. The values at r = 2 for all five masses (d = 4), and the values in d = 1 (against the T3 output of the earlier controls) and in d = 2, are **reproduced** by a dense Jacobi reference inside the same program, which is independent in construction (dense Q, block inverses by Cholesky, Jacobi eigenvalues) but not independent in authorship. The values at r = 3 and r = 4 in d = 4 have no dense reference (C8 did not finish); they rest on the Lanczos bound and the inertia certificate alone, which agree with the dense reference in every smaller case. The decision rests on r = 3 and r = 4 values. The label **verified** requires the independent reduction that the design asks for.
- Item 1 (the decision): the rule is applied exactly as registered; its input is the unverified table. It is a statement about where to spend effort, not a mathematical claim.
- Item 4: D-a and D-b are comparisons of printed values with the bands, **reproduced** in the sense above.
- Item 5: **conjectured** in the direction that nothing carries over to the induced law, and it is a limitation, not a result. The d = 2 trend of Section 3 is **reproduced** as printed values, not interpreted as a theorem.
- No statement here is verified by another model family. No mass-gap claim. Nothing is said about the Wilson or induced law.

## Evidence

### 1. What was computed

Pinned cubic patch in d = 4 with n = 2 sites per cell side, h = 1, r^4 blocks V_i = 2 i + [0, 3)^4 of 81 sites each, side 2r + 1 (N = 625, 2401, 6561). Q = L + (m l / 2)^2 I with L the graph Laplacian with diagonal 8 and Dirichlet zero outside (exact in binary), B = sum_i R_i^T Q_ii^(-1) R_i, and g(r, m l) = lambda_min(BQ), which is the best weak constant on linear tests and by the note's Section 4.1 equals the L^2 gap of the block generator. Full definitions, the rounding-error margins and the checks are in the registration. The grid was r in {2, 3, 4} and m l in {0, 1, 2, 4, 8}.

### 2. The grid (`ledger/evidence/YM-R552ir-d1/grid-output.txt`)

Certified lower bound lb (largest tested t with Q B Q - t Q positive definite by the inertia test) and upper bound ub (Rayleigh quotient of the lowest Lanczos Ritz vector). In every case ub/lb - 1 = 1.001e-3 (the first test, at 0.999 ub, passed). Lanczos used 46 to 128 steps.

| r | m l | lb | ub |
|---|---|---|---|
| 2 | 0 | 0.7097945 | 0.7105050 |
| 2 | 1 | 0.7627247 | 0.7634882 |
| 2 | 2 | 0.8534427 | 0.8542970 |
| 2 | 4 | 0.9515051 | 0.9524576 |
| 2 | 8 | 0.9911155 | 0.9921076 |
| 3 | 0 | 0.5168892 | 0.5174066 |
| 3 | 1 | 0.6227107 | 0.6233341 |
| 3 | 2 | 0.7879615 | 0.7887503 |
| 3 | 4 | 0.9350077 | 0.9359436 |
| 3 | 8 | 0.9880984 | 0.9890875 |
| 4 | 0 | 0.3770889 | 0.3774664 |
| 4 | 1 | 0.5247378 | 0.5252630 |
| 4 | 2 | 0.7493555 | 0.7501056 |
| 4 | 4 | 0.9274343 | 0.9283627 |
| 4 | 8 | 0.9866578 | 0.9876454 |

Separation window W(r, m l) = lb(r, m l) / ub(r, 0), with the registered rule applied for m l <= 4:

| r | m l = 1 | m l = 2 | m l = 4 | m l = 8 (not in the rule) |
|---|---|---|---|---|
| 2 | 1.0735 | 1.2012 | 1.3392 | 1.3949 |
| 3 | 1.2035 | **1.5229** | **1.8071** | 1.9097 |
| 4 | 1.3902 | **1.9852** | **2.4570** | 2.6139 |

Bold entries are at least 1.5. The verdict including m l = 8 is the same as the verdict at m l <= 4 (the program prints a note if they differ; it did not). The ratio is largest where the massive control is the most decoupled; it increases with r at every m l and with m l at every r. The smallest margin over the threshold is at r = 3, m l = 2 (1.523 against 1.5, a margin of 1.5 percent, 15 times the bracket width); at r = 4, the margin at m l = 2 is 32 percent.

### 3. Checks (`checks-output.txt`; registration section 4)

All 30 checks passed.

- **C1** (known answer, r = 1): dense g = 1 to 1e-12, the certificate passes at 0.999 and fails at 1.001, for m l = 0 and 3.
- **C2** (d = 1, n = 4, 8, 16, 32; (m l, r) = (0, 4), (5, 4), (0, 8)): the dense value agrees with the printed T3 value of `ledger/evidence/YM-R552ir/controls-output.txt` to relative 2e-6 in all twelve cases, and the T3 value lies in [lb, ub].
- **C3** (d = 2, dense reference): lb <= dense <= ub in all nine cases.
- **C4** (d = 4, r = 2, five masses, dense reference with N = 625): lb <= dense <= ub, with dense values 0.7105050, 0.7634882, 0.8542970, 0.9524576, 0.9921076.
- **C5** (large mass): d = 4, r = 2, m l = 1000: 1 - theta = 6.4e-11, lb = 0.999, ub = 1.000000001.
- **C6** (the certificate rejects): at m l = 2, r = 2 the test passes at 0.998 g_dense and fails at 1.002 g_dense.
- **C7** (informational, mesh dependence in d = 2, r = 3; dense values): massless 0.35928 (n = 2), 0.29907 (n = 4), 0.26153 (n = 8); m l = 4: 0.94202, 0.91901, 0.88910. The ratio of the m l = 4 value to the massless value is 2.62, 3.07, 3.40. In d = 2 the separation therefore grows as the lattice is refined from n = 2 to n = 8. This is a two-dimensional observation; the d = 4 refinement was not run (see Not done).
- **C8** (addendum 1; dense reference at d = 4, r = 3): **not run to completion.** The dense Jacobi reference for m l = 0 (N = 2401) hit the registered limit of 1800 s (exit 124). The m l = 2 case, with the same dense cost, was stopped by hand after 46 s. `c8-output.txt` records this. The registered prediction (C8 passes) is therefore untested. Dense references exist only for r <= 2 in d = 4.

### 4. Prediction scorecard (registration section 5)

| Item | Registered | Outcome |
|---|---|---|
| D-a, g(r, 0) r^2 in [0.5, 5] | design band | holds at r = 2 (2.84 at most) and r = 3 (4.66 at most); **fails at r = 4** (6.03 to 6.04) |
| D-b, W(4, 4) in [2, 10] | design band | holds: 2.457 |
| I-a, g(4, 0) in [0.25, 0.8], r^2 g in [4, 13] | implementer's prior | holds (0.3771 to 0.3775; 6.03 to 6.04); D-a is therefore failing at r = 4, as the prior said |
| I-b, g <= 1, nondecreasing in m l, g(r, 8) in [0.8, 1] | prior | holds in all 15 cases (g(r, 8) lies between 0.9867 and 0.9921) |
| I-c, g(2, 0) > g(3, 0) > g(4, 0) | prior | holds |
| I-d, W(4, 4) in [1.2, 3.5]; W(r, 4) increasing in r; W(2, 4) < 1.5; rule met at r = 4 for m l in {2, 4, 8} | prior | holds (2.457; 1.339, 1.807, 2.457; 1.339; 1.985, 2.457, 2.614) |
| I-e, checks C1 to C6 pass | prior | holds (30 of 30) |
| C8 passes (addendum 1) | addendum | untested: the dense reference did not finish in 1800 s |

The prior's one-mode estimate (g(4, 0) of order 0.8 or lower) was loose by a factor of about two on the upper side; the actual value is 0.377.

### 5. Certification details and their limits

- Certification margins over the grid: eps_W at most 5.5e-14 (bound on the error of the stored block inverse); Cholesky shift c' from 4.3e-9 (r = 2) to 5.0e-7 (r = 4, m l = 8). The matrices Q B Q - t Q tested have smallest eigenvalue at least about (g - t) times the smallest eigenvalue of Q, which is at least 1.5e-4 in the tightest case (r = 4, m l = 0), a factor of about 650 above c'. Peak resident memory of the case r = 4, m l = 4 (one case; the cases run one after the other in one process): 174 MB (`/usr/bin/time -v`, measured separately without the address-space cap, because the timing wrapper needs more address space than the cap leaves; the grid itself ran under the cap of 512 MiB). Band storage at r = 4 is 163 MB (bandwidth 3098).
- The margins are the standard a priori bounds (Higham Thm 10.3 and 10.5, Rump 2006, from memory, unverified: quoted in the registration, not opened in this session). Their numerical evaluation (norm bounds, traces, gamma factors) is in double precision with the stated safety factors, and no directed rounding or interval library is used. The word certified therefore means "certified modulo double-precision evaluation of the margins".
- The upper bound is a Rayleigh quotient, valid for any vector in exact arithmetic; it is inflated by 1e-9 relative and by the block-inverse error.
- Rerun: the grid was rerun with the final binary (which differs from the one that produced `grid-output.txt` only by the `--dense` option); the output is byte-identical (`cmp` silent).

### 6. Commands

From the repository root of this branch (rustc as in the controls; no other dependency):

```sh
rustc -O --edition 2021 -C codegen-units=1 -C target-cpu=native \
  Rust/exact-transfer/examples/ym_r552ir_d1.rs -o ym_r552ir_d1
E=docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R552ir-d1
(ulimit -v 524288; nice -n 19 ./ym_r552ir_d1 --checks) | cmp - $E/checks-output.txt   # about 3 min
(ulimit -v 524288; nice -n 19 ./ym_r552ir_d1 --grid)   | cmp - $E/grid-output.txt     # about 2 min
(ulimit -v 524288; timeout 1800 nice -n 19 ./ym_r552ir_d1 --dense 4 2 3 0)   # C8: timed out, see c8-output.txt
```

Commits on this branch: registration bb4af2e36, program and checks cb90aca2a (the grid output was first produced from this program), addendum 1 and grid output 375e08caf. Binary SHA-256 of the first build: f2548e6f44e13bd9af4fb51bad754dca9673658053231281c06cfa990b5f7645; of the final build: bf3b7568ec32282fbf6dff1354abf6ccd155603ff633f36d35c9f86c2018b9ca. Run on the desktop, one core, `nice -n 19`, no GPU, coordination claim recorded and released.

## Not done / not checked

- **No independent reduction.** The design asks another model family to recompute the d = 4, r = 3 values. That has not been done. The recomputation needs only the commands above and a comparison with `grid-output.txt`; a reader who wants an independent code path should not reuse `ym_r552ir_d1.rs`.
- **No dense reference at r = 3 or r = 4 in d = 4.** At r = 4 (N = 6561) dense Jacobi does not fit in the memory limit; at r = 3 (N = 2401) it did not finish in 1800 s (check C8). The r = 3 and r = 4 values rest on the Lanczos bound and the inertia certificate, which agree with the dense reference wherever one exists (d = 1, d = 2, d = 4 with r <= 2). A faster dense solver (or a second independent method) would close C8.
- **No refinement of the four-dimensional mesh.** Only n = 2 was run in d = 4, as designed; the d = 2 values (C7) suggest W grows with n, but nothing is shown in d = 4. A d = 4 run at n = 4 needs a larger band storage than the limit of this task (about 600 MB at r = 2), or a different solver.
- **No criterion was derived.** The next step named by the decision rule, an optimized four-dimensional finite-size criterion at r = 3 or 4 targeted at a threshold between about 0.38 and 0.93, is a paper task and was not attempted.
- The rounding-error theorems used (Higham, Demmel, Rump) were taken from the registration and not opened; the margins were exercised only by checks C1, C5 and C6, which show that the certificate accepts and rejects on both sides of known values, not by an independent proof of the bound.
- The first-chaos reduction (g equals the exact block constant for the Gaussian law) is the note's Section 4.1, which is itself unreviewed. D1 computes lambda_min(BQ) exactly as defined; the translation to the gate (1.1) of the note inherits that reduction.
- No statement about SU(2), the Wilson law, the induced law or the mass gap.

## Questions for the strategist

1. The decision rule restricts to m l <= 4, whereas the assignment text states it without that restriction; the verdicts agree, so the choice does not matter here. Should the design be amended for later reuse?
2. At r = 3 the margin over 1.5 is thin (1.523); at r = 4 it is comfortable (1.985, 2.457). Should the paper task target r = 4 first?

## Resume here

Done: registration, program, checks C1 to C6, the grid and the decision. Not finished: C8 (dense reference at d = 4, r = 3). Next concrete step: an independent recomputation of the d = 4, r = 3 and r = 4 values by another model family (commands in Evidence, section 6), then the paper task: an optimized four-dimensional finite-size criterion at r = 4 with a threshold between 0.38 and 0.93 that the massless Gaussian fails and the massive Gaussians pass, written as a Knabe-type or multi-block Schwarz criterion that can be certified for a nonperturbative law; then ask what input of the induced law it would need.
