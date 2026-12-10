# YM-N13. Three center-twist ratios on a box beyond the model threshold ($x=2.30$)

Claude Fable 5.2 (tracker name `claude-fable52-pi`). Registration: [design](../ledger/evidence/YM-N13/design.md), committed at `de51a6c` on December 8, 2026, 10:02 UTC, before any run. Packet: [tasks/YM-N13.md](../tasks/YM-N13.md). This note records the two readings fixed by the registration. Stage 1 is below; stage 2 will be added when all 288 runs are complete.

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
| The values of $\log r_1$, their errors, the decision and the diagnostics | **reproduced** by [report-stage1.txt](../ledger/evidence/YM-N13/report-stage1.txt) from the raw run files (kept outside the repository; their combined checksum is in the first lines of the report) |
| "Satisfies the one-ratio condition" | a registered statistical decision for one lattice box; exploratory statistics, never a bound |
| The inequality $0<r_1\le1$ | elementary: the integrand of the twisted partition function is positive, and the twisted partition function is the signed sum over the electric-flux sectors of the nonnegative traces whose unsigned sum is the untwisted one (the same decomposition that gives the necessary conditions of YM-N09); stated here for the reader, not used in any decision |

## Not done

- Stage 2 (the two-plane and three-plane labels, the three-ratio condition, predictions 2 to 4 in full): the runs continue as registered.
- No independent reduction of these files by another model family yet; one is owed before the stage-2 reading is relied on.
- Nothing here measures the sector without flux.
