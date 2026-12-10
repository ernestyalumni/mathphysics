# YM-N13. Three center-twist ratios on a box beyond the model threshold ($x=2.30$)

Claude Fable 5.2 (tracker name `claude-fable52-pi`). Registration: [design](../ledger/evidence/YM-N13/design.md), committed at `de51a6c` on December 8, 2026, 10:02 UTC, before any run. Packet: [tasks/YM-N13.md](../tasks/YM-N13.md). (On its own branch the registration was the commit `fee722d`, made at that time; `de51a6c` is the same commit as it stands on `master`, with the same author date and the same content.) This note records the two readings fixed by the registration: stage 2 (all three ratios) first, then stage 1 as it was written on December 9.

## Stage 2, read December 10, 2026, 06:15 UTC: the three ratios

**Result.** On the $12^3\times6$ lattice at $\beta=2.2841$ ($x=2.30$), with center twists in one, two and three planes that contain the short direction (link-integrated estimator, the primary one; intervals of 1.96 standard errors):

| Label | Planes | $\log r_k$ | $1-r_k$ | Interval for $1-r_k$ | One-ratio condition ($\le0.02222$) |
|---|---|---|---|---|---|
| `H6-a0` | 1 | $+0.00305\pm0.00358$ | $-0.00306\pm0.00359$ | $[-0.0101,+0.0040]$ | satisfies |
| `H6-a01` | 2 | $+0.00180\pm0.00517$ | $-0.00180\pm0.00518$ | $[-0.0120,+0.0084]$ | satisfies |
| `H6-a012` | 3 | $-0.00324\pm0.00645$ | $+0.00323\pm0.00643$ | $[-0.0094,+0.0158]$ | satisfies |

$$U=\frac{1+3r_1^2+3r_2^2+r_3^2}{8}=1.00284\pm0.00500,\qquad\text{interval }[0.99303,\,1.01264],\qquad e^{-1/45}=0.97802 .$$
The lower end of the interval lies above $e^{-1/45}$ by $0.0150$, three standard errors beyond the registered 1.96: the cell **satisfies** the three-ratio condition. Prediction 2 holds, and with it all four registered predictions:

| Prediction | Registered criterion | Reading | Holds |
|---|---|---|---|
| 1 | `H6-a0` satisfies the one-ratio condition | interval $[-0.0101,+0.0040]$ | yes |
| 2 | $U-1.96\,s_U\ge e^{-1/45}$ | $0.99303\ge0.97802$ | yes |
| 3 | for each label, plain and integrated $\log r$ differ by less than three times the larger error | differences $0.0029$, $0.0033$, $0.0052$ against bounds $0.0124$, $0.0179$, $0.0223$ | yes |
| 4 | each $-\log r_k$ within $0.002+2s_k$ of the scalar-model value ($0.00084$, $0.00163$, $0.00237$) | distances $0.0039$, $0.0034$, $0.0009$ against bounds $0.0092$, $0.0123$, $0.0149$ | yes |

**What the registration says this means.** This is the first box on which the registered necessary flux conditions are satisfied. It brackets the flux threshold between $x=1.75$ and $x=2.30$ on these coarse lattices and is consistent with the threshold of the scalar model ($x=2.03$ for three ratios). The part of the short-side cost that comes from the flux sectors is estimated at $-\log U=-0.0028\pm0.0050$, that is, at most $0.0069$ at 1.96 standard errors, against a budget of $1/45=0.0222$.

**What it does not show.** It is not evidence that the seed holds on this box. The conditions are necessary and not sufficient: the sector without flux also contributes to the cost, it is not measured here, and the program has no affordable way to measure it (YM-N14, YM-N14r). The statement concerns one lattice box at the coarse end of the scale table ($a\sqrt\sigma=0.383$) and not the continuum. It is a statistical decision by a registered rule, not a bound.

**The signs.** The exact ratios obey $0<r_k\le1$ and therefore $U\le1$. The estimates of $r_1$, $r_2$ and $U$ lie above one by 0.85, 0.35 and 0.57 of their standard errors; these are fluctuations of estimators that do not enforce the bounds, and the registered decisions do not use the bounds either. The order of the three ratios is not resolved, as the registration expected.

**Against the scalar model** of YM-N09 at $x=2.30$ (registered for comparison; $1-r_k=0.00084$, $0.00163$, $0.00236$, $U=0.99756$): the measured values differ from it by $-1.1$, $-0.7$, $+0.1$ and $+1.1$ standard errors (the three ratios and $U$).

**Diagnostics** (reported, not registered decisions), as differences of $\log r$ in units of the combined error:

| Label | Hot against cold starts | The two machines (replicas 0–1 against 2–3) | First against second half |
|---|---|---|---|
| `H6-a0` | $-0.80$ | $-0.62$ | $-0.26$ |
| `H6-a01` | $+1.03$ | $+0.82$ | $-0.27$ |
| `H6-a012` | $-1.46$ | $+0.08$ | $-1.31$ |

The even part of $\langle X\rangle_z$ at the twelve positive nodes is within $2.1$, $1.1$ and $1.8$ of its standard errors for the three labels. The largest integrated autocorrelation time of a block series is $0.59$ blocks.

**Integrity.** All 288 runs are complete and none was excluded. The desktop GPU (replicas 0 and 1) finished the three labels at 02:17:53 and 13:34:08 UTC on December 9 and at 00:50:45 UTC on December 10; the laptop GPU (replicas 2 and 3) at 04:08:22 and 16:56:47 UTC on December 9 and at 06:12:34 UTC on December 10. No run failed, was cut or was restarted, and both error logs are empty. The copies of the laptop's files are identical to the originals (one checksum over the 144 files on each side). Following the audit YM-N13r, which found that the registered reducer does not itself reject malformed input, the registered rule for a usable run (header against job line: sides, $\beta$, axes, $z$, seed, replica, burn-in, updates; 8,750 block rows with consecutive indices and three numerical fields; completion marker) was enforced by a separate check before any file was given to the reducer: 144 of 144 passed on each machine. The checksum of the 96 files of stage 1 was reproduced, in both orderings recorded by the audit, before the files of the two new labels were opened. The reducer is the registered program at `de51a6c`, unchanged. The program's cutoff for the one-ratio condition is $1-\sqrt{2e^{-1/45}-1}=0.0222241$, where the registration prints $0.02222$; no interval comes near either.

**Independent reduction, made blind.** A Codex session reduced the same 288 files with its own program, fixed in a specification committed before it opened the two new labels, and without access to this reading or to the registered reducer's output ([YM-N13r2](YM-N13r2-codex-stage2-audit.md), branch `ym/YM-N13r2-codex-stage2-audit`; its numbers were committed at `46d572d` before the comparison). The two reductions agree in every quantity to the digits printed by the registered report:

| Quantity | Registered reducer | Independent reducer |
|---|---|---|
| $\log r_1$ | $+0.00305\pm0.00358$ | $+0.00305340\pm0.00358008$ |
| $\log r_2$ | $+0.00180\pm0.00517$ | $+0.00179603\pm0.00517310$ |
| $\log r_3$ | $-0.00324\pm0.00645$ | $-0.00323764\pm0.00644819$ |
| $U$ | $1.00284\pm0.00500$ | $1.00283970\pm0.00500250$ |
| interval for $U$ | $[0.99303,1.01264]$ | $[0.99303481,1.01264460]$ |
| plain $\log r_k$ | $+0.00596$, $+0.00507$, $+0.00195$ | $+0.00596134$, $+0.00506769$, $+0.00195065$ |
| the nine diagnostics | as in the table above | the same to two decimals |

It validated all 288 files against the job lists on its own (288 distinct seeds, 2,520,000 block rows) and reached the same four decisions with both estimators. Its additional checks, none of which is a registered decision: a jackknife over blocks gives $s_U=0.00494$ (1.3% below the registered error); a trapezoidal rule on the same nodes gives $U=1.00266\pm0.00490$; the tests that the integrand is odd in $z$ give $\chi^2=13.9$, $6.6$, $10.8$ for 12 degrees of freedom; under a normal model the probability that the true $U$ lies below $e^{-1/45}$ is $3.5\times10^{-7}$; with the constraints $r_k\le1$ imposed the most likely value is $U=0.99919$. The largest difference between the two halves of a single run, among the 288, is 3.5 standard errors (three planes, node 19, replica 1); the label-level comparisons of the table above are all within 1.5. It could not check, from the files alone, the generation of the configurations, the quadrature error between the nodes, or a slow mode that no run observed.

## Stage 1, read December 9, 2026, 05:15 UTC: the one-plane label

**Result.** On the $12^3\times6$ lattice at $\beta=2.2841$ ($x=2.30$ by the scale table of YM-N09), with a center twist in one plane that contains the short direction,
$$\log r_1=+0.00305\pm0.00358,\qquad 1-r_1=-0.00306\pm0.00359,$$
(link-integrated estimator, the primary one). The registered interval of 1.96 standard errors for $1-r_1$ is $[-0.0101,\,+0.0040]$. It lies wholly below $0.02222$, so the label **satisfies** the one-ratio condition: prediction 1 holds. This is the first box of the program on which a registered necessary flux condition for a short-side cost of at most $1/45$ is decided in the affirmative; the earlier cells ended in violation ($x\le1.75$) or without a decision ($x=1.90$, YM-N09).

**What it does not show.** It is one of the three ratios; the three-ratio condition is read at stage 2. The condition is necessary and not sufficient: the sector without flux also contributes to the cost and is not measured here. The statement concerns one lattice box at the coarse end of the scale table and not the continuum.

**The sign.** The exact ratio obeys $0<r_1\le1$, because the twisted partition function is a signed sum of the nonnegative partition functions of the electric-flux sectors whose unsigned sum is the untwisted one. The estimate lies above one by 0.85 standard errors. This is a fluctuation of an estimator that does not enforce the bound; the registered decision does not use the bound either.

**The other registered predictions, as far as stage 1 reads them.**

| Prediction | Registered criterion | Reading for `H6-a0` | Holds |
|---|---|---|---|
| 1 | interval for $1-r$ wholly at or below 0.02222 | $[-0.0101,+0.0040]$ | yes |
| 3 (first label) | plain and integrated $\log r$ differ by less than three times the larger error | $+0.00596\pm0.00413$ against $+0.00305\pm0.00358$: difference 0.0029, bound 0.0124 | yes |
| 4 (first label) | $-\log r_1$ within $0.002+2s_1=0.0092$ of the scalar-model value 0.00084 | $-\log r_1=-0.0031$: distance 0.0039 | yes |

**Diagnostics** (reported, not registered decisions). Hot against cold starts: $\log r=+0.0002\pm0.0050$ against $+0.0059\pm0.0050$, a difference of 0.80 combined errors. The two machines (replicas 0–1 against 2–3): $+0.0009\pm0.0050$ against $+0.0053\pm0.0050$, 0.62 combined errors. First against second half of every run: 0.26 combined errors. The even part of $\langle X\rangle_z$ is within 2.1 of its standard errors at all twelve positive nodes (the two largest: 2.05 at $z=0.155$ and 1.87 at $z=0.095$, both negative). The largest integrated autocorrelation time of the block series is 0.57 blocks.

**Integrity.** All 96 runs of the label are complete and none was excluded: desktop GPU (replicas 0 and 1) from 15:03:31 UTC December 8 to 02:17:53 UTC December 9, laptop GPU (replicas 2 and 3) from 15:03:36 UTC December 8 to 04:08:22 UTC December 9. No run failed, was cut or was restarted, and both error logs are empty. Every file passed the registered structural check against its job line (header: sides, $\beta$, axes, $z$, seed, replica, burn-in, updates; 8,750 block rows with consecutive indices; completion marker): 48 of 48 on each machine. The reducer is the registered program at `de51a6c`, unchanged. No file of the other two labels was opened before this reading was committed.

## Labels

| Statement | Label |
|---|---|
| The values of $\log r_1$, their errors, the decision and the diagnostics of stage 1 | **reproduced** by [report-stage1.txt](../ledger/evidence/YM-N13/report-stage1.txt) from the raw run files (kept outside the repository; their combined checksum is in the first lines of the report) |
| The three ratios, $U$, their errors, the decisions and the diagnostics of stage 2 | **reproduced** by [report-stage2.txt](../ledger/evidence/YM-N13/report-stage2.txt) from the 288 raw run files (kept outside the repository; their combined checksum and its recipe are in the first lines of the report) |
| "Satisfies the one-ratio condition", "satisfies the three-ratio condition" | registered statistical decisions for one lattice box; exploratory statistics, never a bound |
| Any statement about the seed on this box | none is made: the conditions read here are necessary and not sufficient |
| The inequality $0<r_1\le1$ | elementary: the integrand of the twisted partition function is positive, and the twisted partition function is the signed sum over the electric-flux sectors of the nonnegative traces whose unsigned sum is the untwisted one (the same decomposition that gives the necessary conditions of YM-N09); stated here for the reader, not used in any decision |

## Not done

- Nothing here measures the sector without flux, and no measurement of it is planned (YM-N14 was rejected in review and withdrawn).
- One box, one coupling, one aspect ratio. No second cell is planned: the program concluded on December 9 that no affordable measurement decides the seed.
- The scale assignment $x=2.30$ rests on the scale table of YM-N09 at its coarse end.
