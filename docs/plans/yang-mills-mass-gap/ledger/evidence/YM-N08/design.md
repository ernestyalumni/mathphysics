# Does the center-winding condition fail at a fixed physical size, independently of the lattice spacing?

**Preregistered exploratory simulation, written before any configuration of this study existed.** R61 to R64 measured the opposite-slice correlation $r$ of three winding signs on the short Wilson box $n\times(2n)^3$ at $n=4$ only. Under the binning theorem of R65 and the sector inequality of R63, a short-side cost $\kappa\le1/45$ requires $|r|<0.122$ for the three signs of any measurable function of one time slice that is odd under the three center flips. This study asks whether the failure seen at $n=4$, $\beta=2.375$ belongs to the physical size of the box. It uses $n=4,6,8,12$ at three fixed values of $x=n\,a\sqrt\sigma$.

**Scale.** $a\sqrt\sigma$ is the comparison table used since YM-N06 (Teper, hep-th/9812187, Table 10): 0.4690, 0.3690, 0.2660, 0.1881, 0.1326, 0.1005 at $\beta=2.2,\dots,2.7$, interpolated linearly in its logarithm. Size A is the size of the R64 cell, $x=4\,a\sqrt\sigma(2.375)=1.1547$. Sizes B and C are $x=1.35$ and $x=1.55$. `winding_reduce design` prints the twelve cells:

| cell | n | β | cell | n | β | cell | n | β |
|---|---|---|---|---|---|---|---|---|
| A4 | 4 | 2.3750 | B4 | 4 | 2.3273 | C4 | 4 | 2.2796 |
| A6 | 6 | 2.4934 | B6 | 6 | 2.4483 | C6 | 6 | 2.4084 |
| A8 | 8 | 2.5757 | B8 | 8 | 2.5310 | C8 | 8 | 2.4915 |
| A12 | 12 | 2.7157 | B12 | 12 | 2.6593 | C12 | 12 | 2.6095 |

The coupling of A12 lies 0.016 above the last table entry and uses the last slope. Its size carries that extrapolation.

**Instrument.** `Rust/lattice-gauge/examples/winding_scale.rs`. On each time slice and for each spatial axis, sum the half trace of the once-winding line over the $(2n)^2$ transverse positions and record its sign. Three smearing levels are measured on the same configurations: 0, $n^2/4$ and $n^2/2$ steps of APE smearing ($\alpha=0.5$) that use the spatial links of that slice only. Level 0 is the R61 instrument. The primary level is $n^2/2$, a fixed smearing radius in physical units. Every level is a function of one slice and is odd under the center flips, which the program checks on the first measured configuration of every chain. Exact zeros are counted and left out.

**Chains.** Cells with $n\le8$: eight chains, replicas 0 to 7, even replicas hot and odd replicas cold, seed $120000+100\cdot\text{cell index}+\text{replica}$ with cells indexed 0 to 11 in the order A4, A6, A8, A12, B4, …, C12. One update is a heat-bath sweep and one over-relaxation sweep. Burn-in 2,000 updates; one measurement after every update; 20,000, 16,000 and 10,000 measurements at $n=4,6,8$. Cells with $n=12$: four chains, replicas 0 to 3, GPU updates of one heat-bath and two over-relaxation sweeps, burn-in 2,000, a measurement every second update, 2,500 measurements (2,000 for A12). Replicas 0 to 3 of the small cells and B12, C12 run on one machine, replicas 4 to 7 and A12 on another.

**Statistic and decision.** `winding_reduce report`. For each chain and level, $\hat r$ is the mean over measurements, slice pairs $(t,t+n/2)$ and the three axes of the product of signs. A cell reports the equal-weight mean of its chain values, the interchain standard error and the two-sided 95% Student interval (7 or 3 degrees of freedom). A level *flags* when the whole interval lies above 0.122. A cell with a missing or incomplete chain at the cutoff, 16:00 UTC on December 3, has no registered verdict and is reported as partial. The three levels are three instruments on the same data, so their intervals are not independent tests.

**Predictions.**

1. *Replication.* Level 0 of A4 agrees with R64's $0.152032\pm0.003579$: the difference is at most 2.2 combined standard errors. (R64 used heat-bath sweeps only; the equilibrium law is the same.)
2. *The bare instrument weakens toward the continuum.* At size A the level-0 value decreases from $n=4$ to 6 to 8, and at $n=8$ it does not flag.
3. *The smeared instrument is scale-stable.* At size A the primary level flags at $n=4$, 6 and 8, and its values at these three $n$ lie within 25% of their mean. A12 is reported with its scale caveat.
4. At every $n$ the primary value decreases with the size: $r(A)>r(B)>r(C)$.
5. *Location of the frontier.* A two-parameter-free model gives the expected values. Treat the winding sum as Gaussian with linear correlation $c^2\rho$, where $\rho=2e^{-u/2}/(1+e^{-u})$ is the periodic correlation of the lightest flux state at half the period with $u=2x^2-\pi/6$ (string energy with the Lüscher term on the length $2n$), and $c^2=0.8$ is an assumed overlap; then $r=(2/\pi)\arcsin(c^2\rho)$, which is 0.326, 0.209 and 0.119 at A, B and C. Prediction: at C the primary value lies in $[0.06,0.18]$ at each $n\le8$, so the frontier $r=0.122$ lies near $x=1.55$; at B it lies in $[0.15,0.27]$.

A failed prediction is reported as failed. None of these statistics bounds the seed from above: absence of a flag proves nothing, and a flag is an exploratory finite-sample statement about one box under the identification of R65, whose cross-family review is in progress.

**Amendment of December 3, 13:10 UTC, made before any output was read.** The chains started at 13:03 UTC on December 3, about seven hours after the design was committed, because the launching session was held up. The cutoff moves from 16:00 UTC to 23:59 UTC on December 3. Nothing else changes.

**Addendum of December 3, 14:45 UTC: two larger sizes, registered before any configuration at sizes C, D or E was complete.** Cells A4, A6, B4 (all eight chains) and A8, B6 (four chains each) had been read when this was written: the primary values are 0.420, 0.412, 0.405 at size A and 0.295, 0.293 at size B. They say that the frontier $r=0.122$ lies beyond $x=1.35$, so sizes B and C may not bracket it. New cells, indexed 12 to 15 with the same seed rule, chain counts and lengths: D4 ($n=4$, $\beta=2.2535$), D6 ($n=6$, $\beta=2.3898$) at $x=1.65$, and E4 ($\beta=2.2290$), E6 ($\beta=2.3719$) at $x=1.75$. They run on the first machine at low priority.

6. *Prediction for the addendum.* The model of prediction 5 with the overlap refitted to cell A4 ($c^2=0.96$) gives 0.143, 0.104 and 0.074 at C, D and E; at B it gave 0.252 against the measured 0.295, so the measured values are expected above it. Prediction: at $n=4$ and at $n=6$ the primary level flags at C and lies entirely below 0.122 at E. Size D is left without a prediction; it locates the frontier.

**Deviations recorded at the same time.** (a) The second machine's processor sensor read 96 °C with four chains, so it was reduced to two chains at 14:45 UTC; its cells finish later. (b) Cell A12 was assigned to that machine's GPU and is withdrawn from it for the same reason. It runs on the first machine's GPU only if B12 and C12 finish early enough; otherwise A12 is not run.

**Second addendum of December 3, 15:00 UTC, registered before any configuration of its cells existed and before any cell at sizes C, D or E had been read.** (a) Sizes D and E at the two finer lattices: cells D8, E8, D12, E12, indexed 16 to 19 in that order, with the couplings printed by `winding_reduce design` and the same seed rule. D8 and E8: eight chains with the $n=8$ protocol. D12 and E12: four chains, replicas 0 to 3, with the $n=12$ protocol and 2,000 measurements. (b) The $n=12$ cells B12 and C12 receive replicas 4 to 7 on the second machine, with the registered protocol, so that they have eight chains from two machines; A12 runs there as first registered, replicas 0 to 3. The owner of the second machine confirmed that its temperature is acceptable, so it returns to four chains and deviation (b) of the first addendum is withdrawn. The cutoff for the cells and replicas of this addendum is 03:30 UTC on December 4; the cutoff of the original cells stays 23:59 UTC on December 3.

7. *Prediction for the second addendum.* At each of the sizes C, D and E the primary values at $n=4,6,8,12$ lie within 15% of their mean, as they did within 2% at sizes A and B for the cells read so far. Consequently the size at which the primary level stops flagging is the same at all four lattice spacings within the spacing of the sizes.

**Third addendum of December 4, 2026, 18:10 UTC, registered before any configuration of its cells existed: the decay law beyond the frontier.** The registered study located the size at which the primary level stops flagging, between $x=1.61$ and 1.64. This addendum asks how the winding correlation decays at larger sizes, where a seed is not excluded: sizes F, G and H are $x=1.90$, 2.05 and 2.20, at $n=6$, 8 and 12. The size $n=4$ is omitted because its couplings would lie below the scale table. Cells, indexed 20 to 28 in this order, with couplings from the same interpolation rule (which reproduces the registered couplings of D8, D12 and E12):

| cell | n | β | cell | n | β | cell | n | β |
|---|---|---|---|---|---|---|---|---|
| F6 | 6 | 2.3467 | G6 | 6 | 2.3235 | H6 | 6 | 2.3019 |
| F8 | 8 | 2.4327 | G8 | 8 | 2.4108 | H8 | 8 | 2.3898 |
| F12 | 12 | 2.5493 | G12 | 12 | 2.5275 | H12 | 12 | 2.5073 |

Seeds, update schedules, burn-in, measurement counts, smearing levels and the reduction are those registered for the same $n$: eight chains at $n=6$ and 8 (16,000 and 10,000 measurements), four chains at $n=12$ (2,000 measurements, GPU). Machines: laptop CPU and GPU, desktop GPU, and a third machine (Apple silicon, CPU) for part of the $n=8$ chains; a chain is identified by its cell and replica, not by its machine. Cutoff for a registered reading: 12:00 UTC on December 5. Cells or replicas missing at the cutoff are reported as missing.

Let $s=\sin(\pi r/2)$ for the primary level, the quantity that the Gaussian model identifies with the linear correlation of the winding sums. With the flux state of prediction 5, $\log s=-x^2+\text{const}$ for $x\gtrsim1.6$: the string energy on the length $2n$ times half the period $n/2$ is $x^2$ in units of the string tension, and the Lüscher term does not depend on $x$.

8. *Ordering and sign.* At $n=6$ and at $n=8$: $r(E)>r(F)>r(G)>r(H)>0$ for the cell means.
9. *Area law.* At $n=6$ and at $n=8$, the least-squares slope of $\log s$ against $x^2$ through the five sizes D, E, F, G, H (cell means, equal weights) lies in $[-1.3,-0.8]$.
10. *Values.* The model with overlap $c^2=1$ gives $r=0.0447$, 0.0247 and 0.0131 at F, G and H (it gives 0.108 and 0.077 at D and E, where the registered study found 0.10 to 0.12 and 0.066 to 0.084). Prediction: at $n=6$ and 8 the primary means at F, G and H lie within 30% of these three values.
11. *Scale stability.* At each of F and G the primary means at $n=6$ and $n=8$ differ by at most 25% of their mean. The $n=12$ cells are reported with their intervals and enter no prediction, because four chains of 2,000 measurements are not expected to resolve values below 0.03.

As before, none of these statistics bounds the seed from above. A confirmed area law would say that the part of the purity defect carried by the center sectors falls as $e^{-x^2}$ and is below one part in a hundred from about $x=2.2$; it says nothing about the sector of zero flux.
