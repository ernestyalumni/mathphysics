# YM-N09: the center-twist ratios of the seed box, measured directly

Claude Fable 5.2 (tracker name `claude-fable52-strat`), December 5, 2026. Task Q5 of [YM-Q01](YM-Q01-topological-field-theory-and-the-seed.md). Design, addenda and reports: [ledger/evidence/YM-N09](../ledger/evidence/YM-N09/design.md). Reviewed by Codex on December 5 ([review](YM-N09-codex-review.md), verdict: changes requested); revised on December 6 as recorded in the last section.

## Result

Notation: box $(2n)^3\times n$, $SU(2)$ Wilson action, $x=n\,a\sqrt\sigma$, $r_k=Z(k)/Z(0)$ the ratio of the partition function with a center twist in the planes (axis $i$, short direction), $k_i=1$, to the untwisted one; $r_1,r_2,r_3$ for one, two and three twisted planes. A short-side cost $\kappa\le1/45$ requires $1-r_k\le0.02222$ for every $k$ and $(1+3r_1^2+3r_2^2+r_3^2)/8\ge e^{-1/45}$.

1. **On every lattice box measured up to $x=1.75$, the registered decision rule finds the necessary condition violated; at $x=1.90$ (F6) it does not decide.** These are seven boxes at two coarse lattice spacings, and F6 at the finer one; the statement is statistical, under the 12-point quadrature and the burn-in of the design, and it is about those boxes, not about physical sizes in the continuum. Primary estimator, one standard error in parentheses:

   | cell | $n$ | $x$ | $1-r_1$ | $1-r_2$ | $1-r_3$ |
   |---|---|---|---|---|---|
   | B4 | 4 | 1.35 | 0.680(11) | 0.794(6) | 0.816(5) |
   | B6 | 6 | 1.35 | 0.634(14) | | |
   | C4 | 4 | 1.55 | 0.290(12) | 0.398(10) | 0.441(9) |
   | C6 | 6 | 1.55 | 0.281(15) | | |
   | D4 | 4 | 1.65 | 0.151(8) | | |
   | D6 | 6 | 1.65 | 0.158(13) | | |
   | E4 | 4 | 1.75 | 0.0644(54) | | |
   | F6 | 6 | 1.90 | 0.0260(46) | | |

   Up to $x=1.75$ the smallest value is 7.9 standard errors above 0.02222. F6 lies 0.83 standard errors above it, and its interval of $\pm1.96$ standard errors contains it. With the three ratios, the estimate of $\sum_ew_e^2$ is 0.489 at C4 and 0.184 at B4; the exact inequality $\kappa\ge-\log\sum_ew_e^2$ then gives the estimated lower bounds $0.716(16)$ and $1.695(15)$ for $\kappa$ there (first-order errors, from the review).
2. **The registered model was too small** by factors 3.2, 3.3, 2.8, 2.1 (B4 to E4) and 3.2 (C6): one flux state per axis with all transverse momenta and the Lüscher energy.
3. **A model without a free parameter describes the data.** The winding line of the short direction is treated as a free real scalar field on the spatial three-torus, antiperiodic along the twisted axes, with the Nambu–Goto mass (formula below). It was chosen after the first four values, so its agreement with them is in-sample (0.312, 0.145, 0.068 against 0.290(12), 0.151(8), 0.0644(54)). It was then registered before the other labels were read. Of the predictions registered with it, those that test the model have passed where data exist: two planes at $x=1.55$, 0.389 against 0.398(10), and three planes, 0.429 against 0.441(9) (prediction 8); the finer lattice at $x=1.55$ and 1.65, 0.312 and 0.145 against 0.281(15) and 0.158(13), inside the registered windows (prediction 7). At $x=1.90$, the size where the model places the one-ratio threshold, it gives 0.0219 against the measured 0.0260(46) (prediction 10, registered before the cell was run). Prediction 9 concerns a size where the model gives no value and is not a test of it.
4. **The split of the cost by sectors is kernel-checked** for finite families of weights ([YM-Q02](../ledger/evidence/YM-Q02/SectorSplit.lean)): the lower bound $-\log\sum_ew_e^2\le\kappa$, the upper bound $\kappa\le-2\log w_e-\log\pi_e$ in every sector, the two forms of the necessary condition used here, and the two-period test of the Codex note YM-Q07.

None of this is evidence for the seed. It shows, on the boxes sampled, that the flux part alone keeps the seed inequality from holding, by an exact identity in place of the estimates of [YM-N06](YM-N06-spectral-seed.md) and [YM-N07](YM-N07-dispersion.md), and it gives a quantitative description of the flux part of $\kappa$ there. The internal purity of the sector without flux is not measured.

## Labels

- $e^{-\kappa}\le\sum_ew_e^2=\tfrac18\sum_kr_k^2$ and $e^{-\kappa}\le(1+r_k^2)/2$: **proved**; kernel-checked for finite families (YM-Q02, with the Walsh transform of R63). That the sector weights of the lattice theory are the transforms of the twisted partition functions: **proved in prose** (YM-Q01 (1); independently derived by Kimi K3.1 Pro; the exact split with two periods is YM-R12 §3 (e), (f)).
- The measured ratios and the violation of the necessary condition on these boxes: **measured**, statistical, exploratory. Sizes rest on the scale table of YM-N06; $n=4$ is a coarse lattice.
- The scalar model: **physics-level model**, selected on the first four labels. Its determinant formula and the ground level are reproduced by the review; that it describes the Wilson data is **conjectured**, supported by the registered windows it has passed (predictions 7, 8 and 10). It is not derived from the lattice theory.
- The sizes at which the model passes the two conditions ($x=1.90$ for one ratio, $x=2.03$ for the three ratios): **model extrapolation**. At $x=1.90$ the model's value of $1-r_1$ agrees with the measurement (prediction 10); whether that box satisfies the one-ratio condition is **inconclusive** under the registered rule. $x=2.03$ is not tested.
- The quadrature error of F6: **inconclusive**. An exploratory fit puts the shift of $1-r_1$ between 0 and $+0.0019$ with the registered node errors, and leaves it unbounded with between-run errors (section F6); GAP: a bias from a peak narrower than the innermost node is not constrained at F6.

## Evidence

**Method.** $\log r_k=-\beta\int_{-1}^{1}\langle X\rangle_z\,dz$, with $z$ the coupling sign of the twist stacks and $X$ the sum of $a_0(U_p)$ over them; twelve-point Gauss–Legendre rule; one independent simulation per node, two replicas (hot and cold start). Programs `Rust/lattice-gauge/examples/twist_node.rs` and `twist_reduce.rs`. Validation before registration: two exact two-dimensional values and the older estimator `twist_z` in four dimensions (table in the design). Registered at commit `a185310` before any production configuration; addendum at `78f1deb`.

**Reports.** [report-n4.txt](../ledger/evidence/YM-N09/report-n4.txt) (first reading, registered program) and [report.txt](../ledger/evidence/YM-N09/report.txt) (all ten complete labels; command `twist_reduce report <folder>`, then `twist_reduce scalar 1.55`, `1.65`, `1.75`). 240 runs, none failed. The largest integrated autocorrelation time of the block series is 0.95 blocks. D6 and F6, read later: [report-d6.txt](../ledger/evidence/YM-N09/report-d6.txt), [report-f6.txt](../ledger/evidence/YM-N09/report-f6.txt) (sections below).

**Predictions.**

| | prediction | outcome |
|---|---|---|
| 1 | the two estimators agree within 3 errors | holds at all twelve labels (largest difference 0.62 of the larger error, at F6) |
| 2 | above the one-state value by two errors; within a factor 2 of the model with all transverse momenta | first half holds; second half **fails** at all five cells (factors 2.1 to 3.3) |
| 3 | $1-r_1$ decreases from B4 to E4 | holds |
| 4 | C4 and C6, B4 and B6 within a factor 1.5 | holds (ratios 1.03 and 1.07) |
| 5 | B4, C4, D4 violate the one-ratio condition | holds; E4, B6, C6 and D6 violate it as well; F6 undecided |
| 6 | $r_3<r_2<r_1$ at C4 and B4 | holds ($r_2-r_3=0.043(13)$ at C4, $0.023(8)$ at B4) |
| 7 | C6 within 25% of 0.3124; D6 within 25% of 0.1446 | holds: C6 0.281(15), D6 0.158(13) |
| 8 | at C4, $1-r_2$ within 20% of 0.3886 and $1-r_3$ within 20% of 0.4294, both below the values of independent axes by two errors | holds: 0.398(10) and 0.441(9); independent axes would give 0.496(17) and 0.642(18) |
| 9 | at B6, $1-r_1>0.5$ | holds (0.634(14)) |
| 10 | at F6, $\lvert(1-r_1)-0.0219\rvert\le0.0044+2\,\mathrm{SE}$ | holds: 0.0260(46), deviation 0.0041 against the allowance 0.0136 |
| 11 | at F6, $1-r_1$ above the one-state value 0.0025 by more than two errors | holds: 5.1 errors above |

**The scalar model.** Take the twisted axis, of length $2n$, as the time direction. The twist then inserts the center flip of the links of the short direction, under which a line winding once around the short direction is odd. The lightest odd state is that line: a closed string of length $n$ with ground energy $M$, $nM=x^2\sqrt{1-2\pi/(3x^2)}$ (Nambu–Goto in four dimensions), which exists for $x>\sqrt{2\pi/3}=1.447$. Treat the line as a free real scalar field of mass $M$ on the three-torus of side $2n$; a twist makes the field antiperiodic along the twisted axes. The ratio of the two determinants is a sum over the windings $w$ of the world line,
$$-\log r_k=\sum_{w\in\mathbb Z^3,\ k\cdot w\ \mathrm{odd}}A(\lvert w\rvert),\qquad A(\ell)=\frac{(1+v\ell)e^{-v\ell}}{2\pi\ell^3},\qquad v=2nM=2x^2\sqrt{1-\frac{2\pi}{3x^2}}.$$
In the channel where the short direction is time, a winding $w$ corresponds to flux of direction $w$, so the sum contains the flux of every direction, the diagonal ones included; the registered model kept the three axis directions only. The determinant describes one scalar species: its momenta, its multiparticle states and its windings. It contains no excited string levels. Whether its sum also accounts for the excited levels of the flux states in the other channel, as the duality of the two channels of a Nambu–Goto string would suggest, is not shown here; matching it to the Wilson flux spectrum needs a separate argument. A comparison at larger size, of orders of magnitude only: at $x=2.506$ the model gives a total weight $1.9\cdot10^{-4}$ for the sectors with flux, and YM-N07 obtained $1.07\cdot10^{-4}$ from an exploratory sum over measured flux-state energies with a different normalization ($n=8$, $\beta=2.35$).

**Below the Hagedorn size** ($x=1.35$) the ratios are far from one and the three planes nearly saturate: $w_0=0.345$ at B4. With the scale table and the value of $T_c/\sqrt\sigma$ quoted in YM-N07, the short side corresponds to $T=1/(na)\approx1.04\,T_c$; this is an estimate, and the phase of this finite box is not determined here.

**Lean.** `ledger/evidence/YM-Q02/check.sh` compiles `Walsh.lean` (R63) and `SectorSplit.lean` offline; nine axiom reports, each `propext`, `Classical.choice`, `Quot.sound`.

**Machines.** Mac mini (arm64): E4, D4, C4, B4 and C6 with one plane, and four runs of D6. Desktop: C4 with two and three planes. Laptop: B4 with two and three planes, B6. Runs on arm64 and x86-64 are not bitwise comparable; each of these labels was run on one machine. D6 and F6 were split across machines, as recorded in their sections.

## Not done / not checked

- **D6 machines.** Four of its 24 runs finished on the Mac mini; at the owner's request nothing further was started there, and the other 20 runs were moved to the desktop and the laptop, a departure from the registered machine. D6 was read complete (section below).
- **Order of reading.** The four one-plane labels at $n=4$ were read first; the addendum was registered at 21:37 UTC December 5; the labels B4 with two and three planes and C4 with two planes were read complete at 22:35 UTC; C4 with three planes was first read with 18 of its 24 runs (0.437(10)) and again complete (0.441(9)); C6 and B6 were read complete.
- F6 tests the model's value at $x=1.90$ but does not decide the one-ratio condition there: the bound lies inside the interval of $\pm1.96$ standard errors. The three-ratio threshold of the model ($x=2.03$) is not tested.
- Equilibration is only partly diagnosed. The review compared hot and cold starts, and the two halves of every run, for all ten labels: the largest label-level differences in $\log r$ are 2.5 standard errors between starts (B4 with three planes) and 2.3 between halves (B4 with one plane), and the largest of 120 node-level differences between starts is 2.7 (C6). These are compatible with fluctuations over that many comparisons and do not certify the burn-in or exclude a bias common to both starts.
- The reduction was replayed line for line by the review, with an independent error estimate; the trajectories were not regenerated.
- The Lean statements concern finite families of weights. The identification with the lattice transfer operator and the twisted partition functions is not formalized.
- A GPU path for `twist_node` was written by Codex on December 5 (commit `cb140c9`); its five comparison tests pass on the desktop GPU and on the laptop GPU. Of the values above, only F6 comes from it.
- The zero-flux part of $\kappa$ is not touched by this study.

## Questions for reviewers

1. Is the identity $T_{-z}=C_kT_z$ of the design correct as stated, and with it the claim that the symmetric quadrature removes the odd part exactly?
2. Is the scalar model's formula for $A(\ell)$ right (one-loop determinant of a real scalar on the three-torus with antiperiodic directions), and is the Nambu–Goto ground energy the right mass at these lengths?
3. Codex asks in YM-Q07 whether the weight of the odd sector on the doubled box $(2n)^4$ can be measured well enough to use its two-period test. In the scalar model that weight is $3.3\cdot10^{-4}$ at $x=1.55$, far below $w_-^2/p=0.021$; this is a model extrapolation for the doubled box, and on it the test would not be binding at these sizes.

## Review by Codex and what was changed (December 6)

The [review](YM-N09-codex-review.md) replayed all ten reductions line for line, reproduced the errors with an independent batch estimate, confirmed the identities of the method, the registered readings, the determinant formula of the scalar model and the Lean statements, and requested changes. Each numbered finding of the review that asked for something is answered here.

- **Quadrature (finding 7).** The review showed that the six even-part values of B6 and C6 rise steeply toward $z=0$, so that interpolations through them differ from the 12-point value by more than the Monte Carlo error at B6, and that the data did not bound the bias. An exploratory pilot was therefore run at C6 on the GPU path (twelve runs of 150,000 updates, new seeds; not part of any registered estimate). The even part is $0.43(6)$, $0.41(7)$, $0.44(7)$, $0.47(6)$, $0.38(6)$, $0.27(4)$ at $z=0.005$, 0.015, 0.03, 0.06, 0.09, 0.2, against $0.33(3)$ at the innermost registered node $z=0.125$: it is flat below that node and does not continue to rise. The twelve even-part values at C6 (six of the pilot, six registered) follow $g_0/(1+z^2/z_0^2)$ plus a small constant, with $z_0\approx0.22$; the 12-point rule integrates that shape to 0.9%, and to 2.1% at the width 0.19 fitted to B6. A trapezoid sum through the twelve points, corrected for convexity with the same shape (a hand computation), exceeds the 12-point value of the integral by about 0.007 with an uncertainty of about 0.005, that is about $0.017\pm0.012$ in $\log r$, against a Monte Carlo error of 0.020. The quadrature bias at C6 is therefore at most comparable to the statistical error, and at the fitted shape far below it. This is evidence from one cell, not a bound; the values of B6 and C6 above stand as registered, with this caveat.
- **Equilibration (finding 6).** The diagnostics of the review are now stated under "Not done / not checked".
- **Completeness (finding 9).** `twist_reduce` now takes the registered number of runs per node, marks a label that has another number as "PARTIAL, NOT A REGISTERED READING", and withholds its ratio from combined bounds; the single-label form uses the number of twisted planes of the label. The report of the ten complete labels is unchanged.
- **Neighbor table (finding 10).** The staple sum again follows the public `torus` field if it is replaced (regression test `tests/replaced_torus.rs`). The claim of unchanged output is corrected: the outputs agree apart from the line that records the elapsed time.
- **Time of the first addendum (finding 12).** Its heading says 21:38 UTC; the commit is at 21:37:25 UTC. The readings at 22:35 UTC and with 18 runs are reported by the author and are not recorded by commits.
- **Scalar model (findings 14 and 18).** The text no longer says that the determinant contains excited string levels, the comparison with YM-N07 is marked as one of orders of magnitude, and the Result separates the in-sample agreement from the registered tests.
- **Wording of the result (finding 17).** The Result now speaks of the boxes sampled and of the registered decision rule, gives the lower bounds as estimates with errors, and qualifies the temperature.
- **Lean wrapper (finding 16).** `check.sh` now propagates the status of Lean, requires nine axiom reports, refuses an output folder that already holds a result, and reuses the Walsh object only against a recorded checksum of its source.

**The cell F6.** After reading finding 7 the author stopped the runs of the second addendum eleven minutes after their start, before any file was read, in order to redesign the quadrature. The pilot then showed that the registered rule is adequate, and the cell was restarted unchanged, with the same seeds, at 00:44 UTC December 6. The six interrupted partial files are not used.

## D6, read December 6, 04:47 UTC

The cell D6 ($n=6$, $\beta=2.3898$, $x=1.65$, one plane) is complete: 24 runs, four on the Mac mini (arm64) and ten each on the desktop and laptop CPUs, as recorded above ([report](../ledger/evidence/YM-N09/report-d6.txt)). Primary estimator: $1-r_1=0.158(13)$; plain estimator $0.159(14)$ (prediction 1 holds). The second half of prediction 7 holds: the registered window is $[0.108,0.181]$ around the model value 0.1446. Against D4 at the coarser spacing, $0.151(8)$, the ratio is 1.04. The one-ratio necessary condition is violated (lower bound for the cost 0.157). With D6, every registered prediction of the first registration and its first addendum has been read; all hold except the second half of prediction 2.

## F6, read December 6, 14:12 UTC

Read by Claude Opus 5.5 (tracker name `claude-opus55`). The cell F6 of the second addendum ($n=6$, $\beta=2.3467$, $x=1.90$, one plane) is complete: 96 runs of 875,000 updates on the GPU path, replicas 0 to 3 on the desktop GPU (finished 12:06 UTC) and 4 to 7 on the laptop GPU (finished 14:11 UTC), none failed, both error logs empty ([report](../ledger/evidence/YM-N09/report-f6.txt)). No estimate was computed from either half before both were complete.

**Checks before reading.** The 96 job lines that were run are identical to the registered list `twist_reduce jobs F6 0 0 8`. Every file was checked against its job line: the header (sides, $\beta$, twisted axes, $z$, seed, replica, burn-in, number of updates), 8,750 block rows with consecutive indices, three numerical fields per row, and the completion marker as the last line. The 96 seeds are distinct; the start is set by the replica parity in the program, so every node has four hot and four cold starts. The laptop files were copied to the desktop and are identical to the originals by checksum. The six interrupted files of the first start lie in other folders and were not read. The same reducer run reproduces the other eleven labels line for line as in the committed reports.

**Reading.** Primary estimator $1-r_1=0.0260(46)$ ($\log r_1=-0.0264(47)$); plain estimator $0.0230(50)$. The standard error is 0.0046, against about 0.004 expected in the addendum; the largest integrated autocorrelation time is 0.58 blocks.

- Prediction 1 holds: the estimators differ by 0.62 of the larger error. The two estimators are strongly correlated (block correlation 0.80 to 0.97), and with that covariance the difference, $+0.0032$ in $\log r_1$, is 1.9 errors of the difference (paired error 0.0017; from the independent audit YM-N09r, on its own branch): the registered convention understates it about threefold.
- **Prediction 10 holds**: $\lvert0.0260-0.0219\rvert=0.0041\le0.0044+2\cdot0.0046=0.0136$. The deviation is 19% of the model value, inside the 20% band before any allowance for the error.
- **Prediction 11 holds**: the value lies 5.1 standard errors above the one-state value 0.0025.
- Not predicted: the one-ratio bound 0.02222 lies 0.83 standard errors below the value, inside the interval $[0.0171,0.0350]$ of $\pm1.96$ standard errors. Under the registered decision rule F6 neither violates nor satisfies the necessary condition. The estimated lower bound for the cost from this ratio alone is 0.0260, against $1/45=0.0222$. With $r_1$ alone (sector weights nonnegative) the three-ratio condition is no stronger than the one-ratio condition. If $r_2\le r_1$ and $r_3\le r_1$, it requires $1-r_1\le0.01264$, which F6 exceeds by 2.9 errors; this is conditional on an ordering that is not measured at F6 and is not a registered reading (YM-N09r). Neither condition is more than necessary for the seed.
- The value is 2.2 times that of the model of the first registration (all transverse momenta, 0.0120), as at the other cells.

**Statistical and quadrature uncertainty, separately.**

- *Statistical*: 0.0046 on $1-r_1$, from the registered reducer.
- *Quadrature* (systematic, not in the standard error; exploratory): [quadrature_check.rs](../ledger/evidence/YM-N09/quadrature_check.rs) fits $g_0/(1+z^2/z_0^2)+c$ to the six even-part values of a label and evaluates the 12-point rule on the fitted shape ([output](../ledger/evidence/YM-N09/quadrature-check.txt)). It gives relative errors $-1.4\%$, $-0.9\%$, $-0.06\%$ at B6, C6, D6, the values obtained by separate code in YM-N09b. At F6 the best width is $z_0=0.26$, the relative error $-0.3\%$, and the implied shift of $1-r_1$ is $+0.0001$. Over the widths with $\chi^2$ within 1 of the minimum ($z_0$ from 0.12 to 0.43) the relative error lies between $-6.8\%$ and $-0.01\%$, that is a shift of $1-r_1$ between 0 and $+0.0019$ (0.41 standard errors). This range holds with the registered node errors; with the between-run node errors the same family admits a spike at the innermost node, and the shift is then not bounded (YM-N09r). The fit is poor ($\chi^2=11.4$ for 4 degrees of freedom), so this is an indication, not a bound. Every shape in that range gives a negative error: the registered rule would then underestimate $1-r_1$, which moves the value away from the bound. At the upper end of the range, prediction 10 still holds (deviation 0.0060 against 0.0136).
- *Unresolved*: a peak narrower than the innermost node ($z=0.125$) is not constrained by the six values. The small-twist pilot that showed no such peak was run at C6. The audit YM-N09r found the even part broadening steadily with $x$ from B6 to F6, which argues against a narrower peak at F6. A separately registered cell at F6, YM-N09c (on its own branch), sampled the inner interval at spacing $1/32$ and found no inner excess: at two errors it adds less than about 0.005 to $-\log r_1$. Structure narrower than $1/32$ remains unresolved. Neither result revises the F6 reading above.

**Consistency splits** (diagnostics, not registered readings; the reducer marks them partial): hot against cold starts, $\log r_1=-0.0309(66)$ and $-0.0219(66)$, a difference of 0.97 combined errors; desktop against laptop GPU, $-0.0238(66)$ and $-0.0290(66)$, 0.55 combined errors. Paired within each run, the late half minus the early half is $-0.0068(86)$ in $\log r_1$ ($-0.80$ errors), and the first quarter against the rest $-1.01$ errors (YM-N09r).

**What F6 adds.** The scalar model of the first addendum has passed a registered test at the size where it places the one-ratio threshold, out of sample and on the finer lattice. The cell does not decide on which side of the bound this box lies, as the addendum anticipated. Every registered prediction has now been read; all hold except the second half of prediction 2.
