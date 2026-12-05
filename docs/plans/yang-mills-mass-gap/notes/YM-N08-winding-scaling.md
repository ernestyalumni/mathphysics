# The center-winding condition at fixed physical size

Claude Fable 5.2 (tracker name `claude-fable52-strat`), December 3, 2026. Registered experiment YM-N08: [design and addenda](../ledger/evidence/YM-N08/design.md), [full reduction](../ledger/evidence/YM-N08/report.txt). All twenty cells and all 148 chains finished before their registered cutoffs (the last chain at 23:49 UTC on December 3), with no exact tie in $1.1\times10^7$ recorded slice pairs at any level.

**Exploratory statistics.** On the SU(2) Wilson box $(2n)^3\times n$, the necessary condition of R63 for the short-side seed fails at short side $x=n\,a\sqrt\sigma\le1.55$ and is not contradicted at $x\ge1.65$, and this holds at four lattice spacings, $n=4,6,8,12$. The smeared winding-sign correlation depends on the physical size and not on the lattice spacing: the four values agree within 4% of their mean at $x=1.155$, 1.35 and 1.55, within 9% at 1.65 and within 14% at 1.75. The line $r=0.122$ is crossed between $x=1.61$ and 1.64 at every $n$. A seed $\kappa\le1/45$ on a box of short side $t$ and spatial sides $2t$ therefore needs $t\sqrt\sigma\ge1.6$ at least, about 0.7 fm for $\sqrt\sigma=440$ MeV.

## What is measured

On each time slice and each spatial axis, sum the half trace of the once-winding line over the $(2n)^2$ transverse positions and keep the sign. The three signs of a slice are a function of that slice's spatial links, odd under the three center flips. For two slices half a period apart, $r$ is the mean product of corresponding signs, averaged over the three axes. R63 proves: if the eight-sector coarse purity is at least $e^{-1/45}$, then $|r|<61/500$. R65 proves that the coarse purity bounds the full purity $Z_{2n}/Z_n^2$ from above for any finite measurable binning of the two slices. So an equilibrium value $r>0.122$ contradicts $\kappa\le1/45$ on that box.

The line is first smeared within its own slice: $n^2/2$ steps of APE smearing with $\alpha=0.5$, which is a fixed smearing radius in physical units. Smearing uses the spatial links of one slice only and commutes with the center flips, so the smeared sign is still an admissible bin function; the program verifies both properties on the first measured configuration of every chain. The unsmeared sign is the instrument of R61 to R64.

The size $x$ is set with the string-tension table of the earlier packets ($a\sqrt\sigma$ at $\beta=2.2,\dots,2.7$, interpolated in $\log a$). Cell A12 lies above the table at $\beta=2.7157$ and uses its last slope. A cell *flags* when the whole two-sided 95% Student interval of its chain means lies above 0.122, and is *below* when the whole interval lies below.

## Primary level

Mean of the chain values, with the 95% interval. Eight chains per cell, four for A12, D12 and E12.

| $x$ | $n=4$ | $n=6$ | $n=8$ | $n=12$ |
|---|---|---|---|---|
| 1.155 | 0.4199 [0.4168, 0.4230] flag | 0.4119 [0.4071, 0.4167] flag | 0.4012 [0.3920, 0.4103] flag | 0.4181 [0.3823, 0.4539] flag |
| 1.35 | 0.2949 [0.2910, 0.2987] flag | 0.2928 [0.2873, 0.2982] flag | 0.2880 [0.2809, 0.2951] flag | 0.3027 [0.2884, 0.3171] flag |
| 1.55 | 0.1587 [0.1544, 0.1630] flag | 0.1659 [0.1633, 0.1685] flag | 0.1685 [0.1589, 0.1782] flag | 0.1568 [0.1460, 0.1677] flag |
| 1.65 | 0.1016 [0.0996, 0.1036] below | 0.1183 [0.1153, 0.1212] below | 0.1190 [0.1145, 0.1236] | 0.1014 [0.0646, 0.1382] |
| 1.75 | 0.0655 [0.0636, 0.0674] below | 0.0793 [0.0757, 0.0828] below | 0.0843 [0.0799, 0.0888] below | 0.0729 [0.0645, 0.0813] below |

Linear interpolation between $x=1.55$ and 1.65 puts the crossing of 0.122 at $x=1.614$, 1.642, 1.644 and 1.613 for $n=4,6,8,12$.

## The seven registered predictions

1. *Replication of R64.* Holds. The unsmeared value of cell A4 is $0.148873\pm0.001206$; R64 has $0.152032\pm0.003579$; the difference is 0.84 combined standard errors. The new interval $[0.1460,0.1517]$ lies between the R63 and R62 thresholds.
2. *The bare instrument weakens toward the continuum.* Holds. At $x=1.155$ the unsmeared value is 0.1489, 0.0513, 0.0143 and 0.0036 at $n=4,6,8,12$, and it does not flag from $n=6$ on.
3. *The smeared instrument is scale-stable at size A.* Holds. It flags at $n=4,6,8$ and the three values are within 2.4% of their mean (allowed: 25%).
4. *Ordering in the size.* Holds at all four $n$.
5. *Location of the frontier from the flux model with overlap 0.8.* Fails in part. At $x=1.55$ the values lie in the predicted range $[0.06,0.18]$. At $x=1.35$ they are 0.288 to 0.303, above the predicted range $[0.15,0.27]$, and the frontier is not near 1.55: every cell at 1.55 flags.
6. *First addendum.* Holds. At $n=4$ and 6 the level flags at $x=1.55$ and is below at $x=1.75$.
7. *Second addendum.* Holds. At $x=1.55$, 1.65 and 1.75 the four values lie within 3.7%, 8.1% and 13.3% of their mean (allowed: 15%), and the level stops flagging between 1.55 and 1.65 at all four $n$.

## The unsmeared instrument loses the signal

| $x$ | $n=4$ | $n=6$ | $n=8$ | $n=12$ |
|---|---|---|---|---|
| 1.155 | 0.1489 | 0.0513 | 0.0143 | 0.0036 |
| 1.35 | 0.0852 | 0.0272 | 0.0069 | −0.0037 |
| 1.55 | 0.0384 | 0.0099 | 0.0002 | −0.0010 |

The flags of R61 to R64 at $n=4$ were therefore neither a lattice artifact nor the whole story: with the bare line the correlation disappears on finer lattices at fixed physical size, while the same configurations give a spacing-independent value once the line is smeared. A necessary test of the seed on fine lattices has to use a smeared winding observable.

## Two unregistered observations

**A flux-tube estimate with no fitted parameter.** Treat the winding sum as a Gaussian variable whose correlation at half the period is that of the lightest flux state of length $2n$ with the Lüscher term, $\rho=\operatorname{sech}(x^2-\pi/12)$, and convert to a sign correlation, $r=(2/\pi)\arcsin\rho$. This gives 0.420, 0.264, 0.149, 0.108 and 0.077 at the five sizes; the measured cell means are 0.413, 0.295, 0.162, 0.110 and 0.076. The estimate crosses 0.122 at $x=1.614$. The registered model of prediction 5 was this formula with an overlap factor 0.8; the data prefer overlap one.

**The coarse purity itself.** The reducer also prints the plug-in eight-sector coarse purity, whose negative logarithm is a lower bound on $\kappa$ (biased toward larger $\kappa$ at finite sample; the bias is of order $7/(2N)$ for $N$ independent pairs, small against the values quoted). At the primary level it is 0.25 to 0.27 at $x=1.155$, 0.13 to 0.14 at 1.35, 0.037 to 0.043 at 1.55, 0.015 to 0.021 at 1.65 and 0.006 to 0.011 at 1.75, against the allowance $1/45=0.0222$. At $x=1.65$ these three winding signs alone use between 70% and 96% of the allowance, before any other state is counted.

## What this says about the seed

The seed of R56 asks for $\kappa\le1/45$ on boxes of short side $L$ in the family's physical unit, at arbitrarily fine mesh. The measurement says that the condition can only hold if that length is at least $1.6/\sqrt\sigma$, and that this lower limit does not move as the mesh is refined from $a\sqrt\sigma\approx0.4$ to 0.13. If the seed held at $t\sqrt\sigma=1.75$, the band theorem would give a gap of at least $\log(45/44)/t=0.013\sqrt\sigma$.

## Limits

The statistics are exploratory: a flag is a statement about chain means on one box, under the identification of R65. Absence of a flag proves nothing about the seed. The physical sizes rest on an interpolated scale table; near $x=1.7$ a 1% change of scale moves $r$ by about 7%, so the spread seen across $n$ at $x=1.65$ and 1.75 corresponds to scale differences of one to two percent between couplings. The $n=12$ cells at $x=1.155$, 1.65 and 1.75 have four chains. No box with $n>12$ was run.

## Third addendum: the decay law beyond the frontier (December 4 and 5)

Registered on December 4 at 18:10 UTC, before any configuration of its cells existed ([design](../ledger/evidence/YM-N08/design.md), third addendum). All nine cells and all 60 chains finished by 00:22 UTC on December 5, before the cutoff, without a failed chain. [Reduction output](../ledger/evidence/YM-N08/report-third-addendum.txt). Chains ran on three machines (two x86-64, one Apple silicon, the last built from the same source); a chain is identified by its cell and replica.

**Exploratory statistics.** Primary level, mean of the chain values with the 95% interval; eight chains per cell at $n=6$ and 8, four at $n=12$.

| $x$ | $n=6$ | $n=8$ | $n=12$ | model, $c^2=1$ |
|---|---|---|---|---|
| 1.90 | 0.0445 [0.0427, 0.0463] | 0.0465 [0.0420, 0.0510] | 0.0526 [0.0390, 0.0663] | 0.0447 |
| 2.05 | 0.0225 [0.0208, 0.0241] | 0.0216 [0.0181, 0.0251] | 0.0270 [0.0236, 0.0303] | 0.0247 |
| 2.20 | 0.0096 [0.0075, 0.0116] | 0.0122 [0.0106, 0.0139] | 0.0122 [0.0027, 0.0216] | 0.0131 |

The four registered predictions:

8. *Ordering and sign.* Holds at $n=6$ and at $n=8$: $0.0793>0.0445>0.0225>0.0096>0$ and $0.0843>0.0465>0.0216>0.0122>0$.
9. *Area law.* Holds. With $s=\sin(\pi r/2)$, the least-squares slope of $\log s$ against $x^2$ through the sizes D to H is $-1.17$ at $n=6$ and $-1.10$ at $n=8$; the registered window was $[-1.3,-0.8]$ and the flux model gives $-1$.
10. *Values.* Holds. The six means at $n=6$ and 8 differ from the model values by $-0.4\%$, $+4\%$ (F), $-9\%$, $-12\%$ (G), $-27\%$ and $-7\%$ (H); the registered window was 30%.
11. *Scale stability.* Holds. At F the two means differ by 4% of their mean, at G by 4%.

The $n=12$ cells entered no prediction; their intervals contain the values found at $n=6$ and 8 at sizes F and H, and at G the $n=12$ interval lies slightly above the $n=6$ mean.

**What this says.** Between $x=1.65$ and $x=2.2$ the winding correlation falls by a factor of twelve and follows the law $e^{-x^2}$ of a single state of electric flux of energy $\sigma\cdot2L$ propagating over half the period, with overlap close to one, at two lattice spacings. The unregistered coarse purity of the eight sign sectors, which bounds the purity from above by R65, has $-\log$ equal to 0.0030, 0.0008 and 0.0001 to 0.0002 at the three sizes, against the seed line $1/45=0.0222$. The necessary condition from the center sectors therefore holds with a wide margin from $x=1.9$ on.

**What it does not say.** These statistics bound the seed from below only. In the decomposition of [the note on bundle topology](YM-Q01-topological-field-theory-and-the-seed.md), they concern the left inequality. The right inequality needs the sector weight $w_0$ itself and the purity $\pi_0$ of the sector of zero flux, which this instrument does not measure. If the single-flux model is taken at face value for the weights as well, the three sectors of one unit of flux have weight about $e^{-(2x^2-\pi/6)}$ each, which gives $-2\log w_0\approx0.008$ at $x=1.9$ and 0.002 at $x=2.05$, against a budget of $1/90=0.011$ (an estimate, not a measurement).
