# YM-N13r2 — Blind reduction of the three H6 twist ratios

## Result

**H6 satisfies all three one-ratio conditions and the combined flux condition.** On the registered $12^3\times6$ box at $\beta=2.2841$ ($x=2.30$), the link-integrated estimate is $U=1.00283970\pm0.00500250$. Its lower endpoint at 1.96 standard errors is 0.99303481, which clears $e^{-1/45}=0.9780228725$ by 0.01501194. The largest upper endpoint for an individual deficit is 0.01583000, for three planes. It clears both versions of the one-ratio cutoff. The plain estimator gives the same four decisions. All four registered predictions hold.

Under the registration, this is the first measured box satisfying the necessary flux conditions. Together with the reported violation through $x=1.75$, it brackets the flux threshold between 1.75 and 2.30 on these coarse lattices, consistent with the registered scalar-model threshold. The zero-flux contribution to the cost remains unmeasured, so the seed itself is undecided.

## Labels

- **Reproduced.** The 96 one-plane inputs have the frozen stage-1 digest. Their node reduction, interval and splits reproduce the earlier reading at its reported precision. A second block summation and mirrored quadrature reproduce the stage-2 node means, six log ratios and both values of $U$. Numerical derivatives reproduce both propagated $U$ errors from the node errors. Cross-family comparison remains pending.
- **Source-claims.** The scale assignment, the earlier boxes and the physical interpretation of a satisfied, violated or undecided flux test come from the registration.
- **Inconclusive.** Quadrature bias below the observed node spacing, zero-flux cost and continuum behavior.

## Evidence and input validation

The specification was committed at `6b7ab5d1` before either new label or either job list was opened in this session. The standalone program extends the one-plane auditor's quadrature and time-series routines. It reads only the two prescribed job lists and the registered run files. Exact replay commands and digest serialization are in the evidence directory. The receipt uses one fixed name per quantity and round-trip precision for floating-point values. [Specification](../ledger/evidence/YM-N13r2/pre-data.md) · [Program](../ledger/evidence/YM-N13r2/audit.rs) · [Numerical receipt](../ledger/evidence/YM-N13r2/numbers.txt) · [Replay](../ledger/evidence/YM-N13r2/README.md)

| Label | Axes | Nodes | Replicas per node | Valid files | Block rows | Final markers |
|---|---|---:|---:|---:|---:|---:|
| H6-a0 | 0 | 24 | 4 | 96 | 840,000 | 96 |
| H6-a01 | 01 | 24 | 4 | 96 | 840,000 | 96 |
| H6-a012 | 012 | 24 | 4 | 96 | 840,000 | 96 |
| Total | | 72 | | 288 | 2,520,000 | 288 |

The two lists contained 144 jobs each, assigned respectively to replicas 0–1 and 2–3. Every expected filename occurred. The auditor checked the label in the job and filename, the header axes and stack size ($144k$), the sides $(12,12,12,6)$, coupling, replica, signed node, seed, burn-in of 3,000, 875,000 measured updates, one over-relaxation sweep and block length 100. Every job node matched the independently constructed quadrature at the precision of the job line. The header agreed with that job value. All 288 seeds matched $150000000+10000k+100j+r$ and were distinct in both jobs and headers. Each file contained the named columns and exactly 8,750 rows with consecutive indices from zero and two finite observations, followed by the terminal completion record. **No file failed.** The header encodes the plane choice through its axes field. The label itself appears in the job and filename.

## Estimates and decisions

The one-, two- and three-plane integrations each yield a direct $L_k=\log(Z_k/Z_0)$. At each of 24 nodes the audit pools 35,000 block means and uses the largest autocorrelation correction from the four chains for that estimator. The mirrored composite rule cancels the odd part in $z$. The errors below are one standard error. Intervals use the registered linear propagation and the factor 1.96.

| Estimator | $k$ | $L_k\pm s_k$ | $r_k\pm r_ks_k$ | $1-r_k\pm r_ks_k$ | Interval for $1-r_k$ |
|---|---:|---:|---:|---:|---:|
| Link-integrated | 1 | $+0.00305340\pm0.00358008$ | $1.00305806\pm0.00359103$ | $-0.00305806\pm0.00359103$ | $[-0.01009648,\ 0.00398036]$ |
| Link-integrated | 2 | $+0.00179603\pm0.00517310$ | $1.00179764\pm0.00518240$ | $-0.00179764\pm0.00518240$ | $[-0.01195514,\ 0.00835985]$ |
| Link-integrated | 3 | $-0.00323764\pm0.00644819$ | $0.99676760\pm0.00642735$ | $+0.00323240\pm0.00642735$ | $[-0.00936520,\ 0.01583000]$ |
| Plain | 1 | $+0.00596134\pm0.00413181$ | $1.00597915\pm0.00415652$ | $-0.00597915\pm0.00415652$ | $[-0.01412592,\ 0.00216763]$ |
| Plain | 2 | $+0.00506769\pm0.00598459$ | $1.00508056\pm0.00601500$ | $-0.00508056\pm0.00601500$ | $[-0.01686995,\ 0.00670884]$ |
| Plain | 3 | $+0.00195065\pm0.00744130$ | $1.00195255\pm0.00745583$ | $-0.00195255\pm0.00745583$ | $[-0.01656599,\ 0.01266088]$ |

All six deficit intervals satisfy the literal cutoff 0.02222 and the algebraic cutoff $1-\sqrt{2e^{-1/45}-1}=0.0222240824354483$. The shared denominator $Z_0$ introduces no shared random estimate. Under independent simulations the variance of $U$ sums the squared log derivatives times $s_k^2$, with derivatives $(6r_1^2,6r_2^2,2r_3^2)/8$.

| Estimator | $U$ | $s_U$ | $U\pm1.96s_U$ | Decision |
|---|---:|---:|---:|---|
| Link-integrated | 1.00283970 | 0.00500250 | $[0.99303481,\ 1.01264460]$ | Satisfied |
| Plain | 1.00880648 | 0.00582076 | $[0.99739779,\ 1.02021517]$ | Satisfied |

Predictions 1 and 2 concern the primary one-plane and combined decisions. For prediction 3 the absolute plain–integrated log differences were 0.002908, 0.003272 and 0.005188, below the respective allowances of 0.012395, 0.017954 and 0.022324. Using paired 625-block batches, the differences correspond to 1.665, 1.323 and 1.728 standard errors. For prediction 4 the distances from the registered scalar **log costs** were 0.003893, 0.003426 and 0.000868, within the allowances of 0.009160, 0.012346 and 0.014896. The design made no prediction about the ordering of the ratios. [Registration at fee722d, lines 33–57](../ledger/evidence/YM-N13/design.md#L33-L57)

## Diagnostics

Each table entry below gives the difference of the two link-integrated $\log r$ estimates, its standard error, and the signed difference in units of that error in parentheses. The replica groups have equal exposure. The half-run comparison uses the first and last 4,375 blocks of **every** chain. Its error uses the approximate independence of the halves.

| $k$ | Replicas 0–1 minus 2–3 | First minus second half | Hot minus cold |
|---:|---:|---:|---:|
| 1 | $-0.004400\pm0.007108$ ($-0.619$) | $-0.001901\pm0.007220$ ($-0.263$) | $-0.005677\pm0.007117$ ($-0.798$) |
| 2 | $+0.008412\pm0.010250$ ($+0.821$) | $-0.002776\pm0.010473$ ($-0.265$) | $+0.010521\pm0.010246$ ($+1.027$) |
| 3 | $+0.000980\pm0.012736$ ($+0.077$) | $-0.016907\pm0.012933$ ($-1.307$) | $-0.018539\pm0.012726$ ($-1.457$) |

The largest primary label-level split was 1.457 standard errors. The largest individual-chain half difference was $+3.523$ standard errors, at H6-a012 node 19 ($z=0.37704648$), replica 1, among 288 primary comparisons. The corresponding largest plain half difference was 3.455. These local comparisons are exploratory. The maximum primary integrated autocorrelation times were 0.573, 0.587 and 0.569 blocks, respectively.

For an odd integrand all twelve mirror sums $\bar X(z)+\bar X(-z)$ vanish. Their variances add over distinct nodes. Summing the squared standardized sums gives the following tests with 12 degrees of freedom. The alternate rule integrates the mirror sums by trapezoids and continues the nearest value across each unsampled endpoint interval. Both rules use the same data, so the error of their difference uses the **difference** of their weights.

| $k$ | Oddness $\chi^2$ | Upper-tail $p$ | Trapezoidal $L_k\pm s_k$ | Trapezoidal minus registered $L_k$ |
|---:|---:|---:|---:|---:|
| 1 | 13.890 | 0.308 | $+0.002949\pm0.003510$ | $-0.000105\pm0.000255$ |
| 2 | 6.604 | 0.883 | $+0.001680\pm0.005063$ | $-0.000116\pm0.000356$ |
| 3 | 10.810 | 0.545 | $-0.003286\pm0.006306$ | $-0.000049\pm0.000434$ |

The largest individual primary mirror sum was 2.052 standard errors in magnitude. The alternate rule gives $U=1.00266147\pm0.00489718$. The two rules agree on the resolved nodes. Their agreement supplies no bound on a narrower unsampled feature.

Deleting each of 14 contiguous 625-block batches in turn within each run, retaining all chain weights and recomputing the nonlinear $U$, gives $s_U=0.00493751$ for the primary estimator and 0.00573713 for plain. The primary jackknife error is 1.30% below the registered error. The primary threshold lies 4.96089 standard errors below the point estimate. Under the specified unconstrained normal model in $U$, with a locally flat prior and the estimated error held fixed, $P(U<e^{-1/45}\mid\mathrm{data})=3.51\times10^{-7}$. This probability covers statistical uncertainty conditional on the quadrature model.

The physical parameter space has $0<r_k\le1$ and $U\le1$. The first two primary log estimates exceed zero by 0.853 and 0.347 standard errors, and $U$ exceeds one by 0.568 standard errors. Under independent Gaussian errors in the three logs, the constrained likelihood is maximized at $(1,1,0.99676760)$ in ratio coordinates, giving $U=0.99919321$. The registered intervals use the unconstrained estimates. Each ratio interval contains one, and intersecting the primary $U$ interval with its physical range leaves $[0.99303481,1]$, wholly above the threshold.

## Findings by severity

- **Fatal.** No input failure or arithmetic discrepancy affecting a registered decision was found in this reduction.
- **Substantive.** The stage-1 audit established that the registered reader can accept invalid inputs. This independent check of all 288 jobs, headers and complete row sequences closes that issue for this data set. A rejection control using an unregistered replica, a missing slot, a short chain, a nonfinite row, a repeated seed and trailing data marked the affected label incomplete and withheld $U$. Reproduction with the registered reader alone still requires the validation evidence. [Stage-1 finding](YM-N13r-codex-reduction-audit.md)
- **Minor.** The literal and algebraic deficit thresholds differ by $4.0824\times10^{-6}$. All six estimator-specific intervals clear both. The tightest primary margin, at three planes, is 0.00639000 against the written cutoff.

## Not done / not checked

The other stage-2 report and reducer output remained sealed. No trajectories were rerun. Final files and job lists cannot establish retry history, generating binary identity or equilibration of an unobserved slow mode. The diagonal statistical errors assume independent seeded streams. The audit provides no rigorous quadrature remainder. The registration assigns no conclusion to an undecided flux interval. A violation would exclude the seed by flux alone on this box, contradict the model beyond its threshold and call for a larger cell. The observed satisfaction leaves the zero-flux contribution, the seed and the continuum theory undetermined.
