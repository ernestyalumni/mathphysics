# YM-N09r: independent audit of the F6 twist ratio and its uncertainty

Claude Opus 5.5 (tracker name `claude-n09r`), December 6, 2026. Request R-24 of the PI; packet [tasks/YM-N09r.md](../tasks/YM-N09r.md). Object of the audit, at commit `66c6a15`: the section "F6, read December 6, 14:12 UTC" of [YM-N09](YM-N09-twist-ratios.md), the design with its second addendum ([design.md](../ledger/evidence/YM-N09/design.md)), [report-f6.txt](../ledger/evidence/YM-N09/report-f6.txt), [quadrature_check.rs](../ledger/evidence/YM-N09/quadrature_check.rs) with its [output](../ledger/evidence/YM-N09/quadrature-check.txt), and, for the definitions only, `Rust/lattice-gauge/examples/twist_reduce.rs` and `twist_node.rs`. The 96 run files were read from the private run folder of YM-N09, read-only. The reducer of this audit, [f6_audit.rs](../ledger/evidence/YM-N09r/f6_audit.rs), was written from those definitions with the standard library only; it does not call the crate. The private validation helpers and split folders of the first reading, and every output of the inner-twist campaign, were not opened.

Notation as in YM-N09: cell F6 is the box $12^3\times6$, $\beta=2.3467$, $x=1.90$, one twisted plane; $r_1=Z(k)/Z(0)$; $\log r_1=-\beta\int_{-1}^1\langle X\rangle_z\,dz$ by the 12-point Gauss–Legendre rule; $g(z)=\langle X\rangle_z+\langle X\rangle_{-z}$ is the even part, so that $\log r_1=-\beta\int_0^1g$. Errors are one standard error.

## Result

- R1. The registered reduction of F6 is reproduced exactly: all 24 comparable lines of `report-f6.txt` (node means, errors and $\tau$ for both estimators, the even part, both values of $\log r_1$, the cost bound) are identical to those of the independent reducer. The 96 files match the 96 registered jobs: header, node $z$ to $10^{-12}$ of an independently computed rule, exact partner at $-z$, seeds, four hot and four cold starts per node, 8,750 consecutive blocks, completion line, no duplicated data.
- R2. Primary estimate $1-r_1=0.0260(46)$, $\log r_1=-0.0264(47)$. Independent errors of $\log r_1$: 0.0045 between runs (30 effective degrees of freedom), 0.0046 from bins of 62,500 updates, 0.0045 without any autocorrelation factor; the registered $\sqrt{2\tau}$ rule (0.0047) is conservative by about 4%. Bootstrap over runs: 95% interval $[0.0180,0.0341]$ for $1-r_1$.
- R3. No sign of insufficient equilibration: late minus early half, paired within each run, $-0.0068(86)$ in $\log r_1$ ($-0.80$ errors); first quarter against the rest $-1.01$ errors; hot against cold $-0.97$; one machine against the other $+0.55$.
- R4. The plain and the integrated estimators are strongly correlated (block correlation 0.80 to 0.97). Their difference, $+0.0032$ in $\log r_1$, is 1.9 paired errors (0.0017), not the 0.62 of the registered convention, which divides by the larger single error (0.0051). Prediction 1 still holds.
- R5. Distance to the bound, in the measured variable $\log r_1$: the measurement lies 0.83 registered errors (0.86 between-run errors) beyond the one-ratio bound $\log r_*=-0.022475$, on the side of violation; under the registered rule F6 does not decide (interval $[0.0171,0.0350]$ for $1-r_1$ contains 0.02222). Given $r_1$ alone, the three-ratio condition is no stronger than the one-ratio condition. If $r_2\le r_1$ and $r_3\le r_1$ at F6 (seen at C4 and B4, true in the scalar model, not measured at F6), the three-ratio condition requires $1-r_1\le0.01264$, which F6 exceeds by 2.9 registered errors; under the same premise the seed inequality $\kappa\le1/45$ for this box, which implies the three-ratio condition, fails at that significance (a statement about one box, as in the design, not about the seed at a fixed physical length). Predictions 1, 10 and 11 hold.
- R6. Quadrature: every peaked shape fitted (Lorentz or Gauss, with or without a constant) gives a rule error of one sign, which would raise $1-r_1$, away from the bound. The range quoted in YM-N09 (shift 0 to $+0.0019$) is reproduced with the registered errors, but with the between-run errors the Lorentz-plus-constant family admits widths down to 0.012 and shifts up to $+0.08$, so that range is not a bound. Reaching the bound would need a narrow dip with $g(0)\approx-0.02$ or lower, of opposite sign to the measured values at the inner nodes. GAP: a peak or dip narrower than the innermost node $z=0.125$ is not constrained at F6.
- R7. **Verdict: the F6 reading stands; its numbers are correct.** Changes requested, all of wording (E9 below): state the paired error of the plain–integrated difference; replace "the halves of each run were not compared" by the paired result; qualify the quadrature range as dependent on the error model; distinguish the one-ratio, the three-ratio and the full-seed conditions as in R5.

## Labels

- R1, R2 (registered value and error): **reproduced** (independent code, same data; exact agreement).
- R2 (other error methods, bootstrap), R3, R4, R6 (fits, dip sizes): **computed here, unreviewed**; statistical diagnostics of one data set, not registered readings.
- R5, one-ratio condition at F6: **inconclusive** under the registered decision rule.
- R5, "given $r_1$ alone the three-ratio condition equals the one-ratio condition" and "under $r_2,r_3\le r_1$ it requires $1-r_1\le0.01264$": elementary inequalities with the prose proofs in E7; **conjectured** under the truth standard of README (not kernel-checked); checked numerically by a grid over the sector weights (E7).
- R5, the three-ratio condition at F6 under the ordering: **conditional on an unmeasured premise** ($r_2,r_3\le r_1$ at F6); not a registered reading; computed here, unreviewed.
- R5, predictions 1, 10, 11: **reproduced** (the registered readings), with sensitivity checks computed here.
- R6, quadrature error at F6: **inconclusive**; GAP as stated.

## Evidence

### E1. Inputs and integrity

Inputs: the job lists `jobs-f6-desktop-gpu.txt` (replicas 0 to 3, machine 0) and `jobs-f6-laptop-gpu.txt` (replicas 4 to 7, machine 1), and the run folders `desktop-gpu2/` and `laptop-gpu2/` of the private run folder of YM-N09. SHA-256 of the job lists: `92bd0876d43827e4da059ae2e09eb223ccc0f14a9398b99f5f1dfcb3a420ab7d` and `a6f4e6bb0c0ddd6887340daad9c0527346f6a3de42a404d0ffb5561bf485bd39`; SHA-256 of the sorted list of the 96 file checksums: `dd22d9c7abc17ee934941b2c3a2bd6215e5bd86d051efe1b2d64892abe05dd4b` (the list itself is in the private output of this task). All 96 job lines read `3000 875000 F6-a0 6 2.3467 0`, followed by node, $z$, seed and replica; each machine has 12 runs of each of its four replicas. Each progress log records 48 starts and 48 completions, no failure; both error logs are empty.

Checks made by `f6_audit` for every file (section B of its [output](../ledger/evidence/YM-N09r/f6-audit-output.txt)): header fields `sides=[12,12,12,6]`, beta, axes, seed, replica, burn, meas, `overrelax=1`, `block=100`, `stack=144` equal to the job line; header $z$ equal to the job $z$ as a number; job $z$ within $10^{-12}$ of node $k$ of the rule; column line; 8,750 rows with indices $0,\dots,8749$, three finite fields each; completion line last. Decisive output:

    machine 0: 48 job lines, 48 files read and checked; run files in the folder not in the job list: 0; partial files: 0
    machine 1: 48 job lines, 48 files read and checked; run files in the folder not in the job list: 0; partial files: 0
    distinct seeds: 96; seed = 146010000 + 100 node + replica for every job: true
    distinct data fingerprints (FNV-1a of the rows): 96
    every run at node k has a partner at node 11-k with exactly the opposite z (as written in the job lines): true
    problems found: 0

The rule was computed by bracketing and bisection of $P_{12}$ (the registered reducer uses Newton's iteration); its moments $x^0,\dots,x^{23}$ are exact to $8.9\cdot10^{-16}$. The registered reducer looks up node $k$ and its weight from the file name only and never reads the header $z$; the check above closes that gap for F6.

*Parity.* The start is chosen in `twist_node` by the replica parity (even: hot, odd: cold), and the GPU lattice is initialized from that CPU lattice; every node has four even and four odd replicas. The CPU heat bath draws from streams keyed by seed, sweep, link and replica (`src/wilson.rs`), and the CUDA source states the same Philox stream with the same keys (`cuda/su2_update.cu`, lines 3 and 4), so distinct seeds give independent runs; the 96 distinct data fingerprints agree with that. The only change to the lattice code between the GPU commit `cb140c9` and the base `66c6a15` is `3755e82` (staple sum after a replaced geometry), which does not affect `twist_node`; the staple used by the integrated estimator includes the coupling sign of the stack plaquette.

### E2. Replay of the registered reduction

Section C of the output prints the registered quantities in the format of `twist_reduce report`. Command and result:

    diff <(sed -n '31,54p' f6-audit-output.txt) <(grep -v '^#' report-f6.txt | grep -v 'models at x\|not registered')
    (no output: 24 lines identical)

Unrounded: $\log r_1=-0.02638270\pm0.00469933$, $1-r_1=0.02603771\pm0.00457697$. The two model lines of the report are reproduced in section I by separate code from the formulas of the design: one state 0.00247, all transverse momenta 0.01204, scalar model 0.02189.

### E3. Error methods for $\log r_1$ (integrated estimator)

| method | error of $\log r_1$ |
|---|---|
| naive (block standard deviation, no factor) | 0.00453 |
| registered ($\sqrt{2\tau}$, $\tau$ the largest of the 8 runs, window $6\tau$) | 0.00470 |
| $\sqrt{2\tau}$ with the mean $\tau$ of the 8 runs | 0.00456 |
| bins of 2 to 4,375 blocks (200 to 437,500 updates) | 0.00452 to 0.00461 |
| between runs, per node (7 degrees of freedom each; 30 effective) | 0.00452 |
| eight whole-label estimates, one per replica index (7 degrees of freedom) | 0.00287 |

The binned error is flat from bins of 1 block to bins of a whole run: the true autocorrelation time of the block series is close to 1/2, and the registered rule, which takes the largest of eight noisy estimates of $\tau$ (0.52 to 0.58), overstates the error by about 4%. Node by node the ratio of the between-run error to the registered error ranges from 0.68 to 1.42, and $\sum_k(\text{between}/\text{registered})^2=11.73$ against an expectation of 12 (standard deviation 1.85 for $\chi^2_{84}/7$): there is no between-run variance beyond the within-run fluctuations, as a slow mode (for instance rare changes of flux sector) would produce. The eight whole-label estimates ($-0.0251$, $-0.0225$, $-0.0301$, $-0.0176$, $-0.0381$, $-0.0141$, $-0.0303$, $-0.0333$) scatter less than expected: their standard deviation 0.0081 against $\sqrt8\cdot0.0045=0.0128$, which is at the 10% point of $\chi^2_7$; this estimate keeps the cross-node products and has 7 degrees of freedom, and the per-node estimate is the better one. Bootstrap (20,000 resamples of the 8 runs of each node, fixed seed): mean 0.02604, standard deviation 0.00411 (0.00439 after the factor $\sqrt{8/7}$), 2.5% and 97.5% points 0.01797 and 0.03414, fraction at or below the one-ratio bound 0.174.

### E4. Plain against integrated estimator

Per node the block means of the two estimators have correlation 0.80 (outer nodes) to 0.97 (inner nodes), and the variance of the integrated one is 0.55 to 0.89 of the plain one. The difference of the two values of $\log r_1$ is $+0.00317$. Its error:

| error used | value | difference in errors |
|---|---|---|
| larger of the two single errors (registered convention of prediction 1) | 0.00512 | 0.62 |
| paired block series $p-q$, registered rule | 0.00165 | 1.92 |
| paired, between runs | 0.00145 | 2.19 |

The implied correlation of the two estimates of $\log r_1$ is 0.947. The twelve node differences have $\chi^2=8.2$ for 12 degrees of freedom (registered errors); ten of the twelve node means of $p-q$ are negative, as a common offset of about $-0.0007$ in $X$ would give, and a sign count of 10 out of 12 has a two-sided probability of 0.04 under symmetry. The two estimators have the same expectation by construction (the conditional expectation over one link, with the sign included in the staple), and the two-dimensional validation of the design checks the integrated one against exact values to 0.3 errors; a 2-error difference among the many comparisons of this audit is not evidence of a bias, but the registered convention understates its significance threefold. The least-variance combination of the two (not registered) gives weight $-0.26$ to the plain estimator and $\log r_1=-0.02721\pm0.00468$: the integrated estimator is close to optimal. The choice of estimator matters for the distance to the bound: the plain value $1-r_1=0.0230(50)$ lies 0.15 errors above 0.02222, the integrated 0.83.

### E5. Splits (integrated estimator)

Paired within each run (difference of the means of two parts of the same chain, error from the spread of the 8 differences per node):

| split | $\log r_1$, first part | second part | second minus first | in errors |
|---|---|---|---|---|
| halves | $-0.02297$ | $-0.02980$ | $-0.00683\pm0.00856$ | $-0.80$ |
| first quarter against the rest | $-0.01856$ | $-0.02899$ | $-0.01042\pm0.01035$ | $-1.01$ |
| first eighth against the rest | $-0.03255$ | $-0.02550$ | $+0.00705\pm0.01387$ | $+0.51$ |
| halves, hot starts only | $-0.02741$ | $-0.03440$ | $-0.00700\pm0.01028$ | $-0.68$ |
| halves, cold starts only | $-0.01853$ | $-0.02519$ | $-0.00667\pm0.01413$ | $-0.47$ |
| first quarter against the rest, hot | $-0.02898$ | $-0.03155$ | $-0.00257\pm0.01517$ | $-0.17$ |
| first quarter against the rest, cold | $-0.00815$ | $-0.02643$ | $-0.01828\pm0.01545$ | $-1.18$ |

The node statistics are $t$ variables with 7 degrees of freedom (3 for one start type), whose squares sum to 16.8 on average with standard deviation 9.7 for 12 nodes: the observed sums are 16.0 (halves), 23.0 (first quarter) and 10.7 (first eighth); the largest single node value is 3.22 (node 5, first quarter), which has a two-sided probability of 0.015, among 12 nodes and several splits. Dropping the first quarter of every run (a longer burn-in; not registered) gives $\log r_1=-0.02899\pm0.00547$, $1-r_1=0.0286(53)$, 1.19 errors from the bound: the cold starts in their first quarter are the only part that leans toward the bound, by 1.2 errors.

Groups of runs (unpaired): hot $-0.03091(662)$ against cold $-0.02186(661)$, difference $-0.97$ combined registered errors ($-1.02$ between-run); first quarter only $-1.10$; last three quarters only $-0.47$. Machine 0 $-0.02382(660)$ against machine 1 $-0.02895(657)$: $+0.55$ ($+0.54$). The four cells of start and machine, two runs per node each: hot and cold on machine 0, $-0.0276(92)$ and $-0.0200(93)$; hot and cold on machine 1, $-0.0342(93)$ and $-0.0237(92)$. The hot/cold and machine values agree with the consistency splits of YM-N09.

### E6. Quadrature

The six even-part values and their errors (registered; between runs):

| $z$ | $g$ | registered | between runs |
|---|---|---|---|
| 0.12523 | $+0.021866$ | 0.006474 | 0.005819 |
| 0.36783 | $+0.016360$ | 0.004114 | 0.004629 |
| 0.58732 | $-0.000495$ | 0.002799 | 0.002639 |
| 0.76990 | $+0.008868$ | 0.002135 | 0.002069 |
| 0.90412 | $+0.004130$ | 0.001842 | 0.001753 |
| 0.98156 | $+0.004540$ | 0.001682 | 0.001749 |

The rule gives $\int_0^1g=0.011242$; the one-ratio bound corresponds to 0.009577, a change of $-0.001665$.

Fits of $g_0\,\phi(z/w)+c$ (or $c=0$), $\phi$ a Lorentz or a Gauss peak, weighted least squares in $g_0,c$ on a logarithmic grid of 801 widths from 0.01 to 4; $\varepsilon=Q/E-1$ the relative error of the rule on the fitted shape; corrected value $1-\exp(\log r_1/(1+\varepsilon))$:

| shape | errors | best width | $\chi^2$ (dof) | $\varepsilon$ best | widths with $\chi^2\le\min+1$ | corrected $1-r_1$, best; range |
|---|---|---|---|---|---|---|
| Lorentz + const | registered | 0.258 | 11.43 (4) | $-0.0030$ | 0.118 to 0.433 | 0.02612; 0.02604 to 0.02792 |
| Lorentz + const | between runs | 0.220 | 12.00 (4) | $-0.0068$ | **0.012** to 0.384 | 0.02621; 0.02604 to **0.10658** |
| Lorentz | registered | 0.414 | 12.59 (5) | $-0.0001$ | 0.318 to 0.571 | 0.02604; to 0.02606 |
| Gauss + const | registered | 0.238 | 10.24 (4) | $-0.0000$ | 0.193 to 0.300 | 0.02604 |
| Gauss | registered | 0.588 | 15.58 (5) | $-0.0000$ | 0.491 to 0.753 | 0.02604 |

With the width fixed at 0.19 or 0.22 (the widths quoted in YM-N09 for B6 and C6; at C6 the pilot found the even part flat below the innermost node), $\varepsilon=-0.0136$ and $-0.0070$, corrected $1-r_1=0.02639$ and 0.02622. The first row reproduces `quadrature-check.txt` (its grid has 601 widths). Findings: (a) in every family $\varepsilon\le0$, so the rule can only have underestimated $1-r_1$; (b) no family fits well ($\chi^2$ from 10 to 17 for 4 or 5 degrees of freedom), mainly because of the value at $z=0.587$; (c) the $\chi^2\le\min+1$ range of the Lorentz-plus-constant family depends on which of two equally defensible node errors is used, and with the between-run errors it extends to a spike at the innermost node and an arbitrarily large correction. The range "0 to $+0.0019$" of YM-N09 is therefore a property of one error model, not a bound.

Across the cells with one plane on the finer lattice the even part, normalized to its value at the innermost node, broadens monotonically as $x$ grows (from the committed reports; errors of the numerator only):

    B6 (x=1.35)  1.000(53)   0.298(22)   0.158(13)   0.097(10)  0.062(9)   0.049(8)
    C6 (x=1.55)  1.000(90)   0.393(45)   0.185(28)   0.149(22)  0.102(18)  0.115(18)
    D6 (x=1.65)  1.000(164)  0.642(91)   0.262(57)   0.231(44)  0.214(37)  0.147(34)
    F6 (x=1.90)  1.000(296)  0.748(188)  -0.023(128) 0.406(98)  0.189(84)  0.208(77)

Since the rule's error grows as the peak narrows and the C6 pilot found no peak narrower than the innermost node there, a narrower one at F6 would reverse this trend. That is supporting evidence, not a bound.

A dip that the rule does not see and that would bring F6 to the bound: for a pure Lorentz dip $-h/(1+z^2/z_0^2)$ of width $z_0=0.02$, 0.05, 0.08, 0.10 the required depth is $h=0.070$, 0.048, 0.056, 0.070, and the even part at $z=0$ would be about $-0.047$, $-0.019$, $-0.018$, $-0.021$: negative, against the positive values measured at the two inner nodes and the positive plateau of the C6 pilot.

### E7. Conditions and distances at $x=1.90$

Let $w_0,w_1,w_2,w_3\ge0$ be the weights of one flux sector with zero, one, two and three units of flux (equal within each class by the cubic symmetry), $w_0+3w_1+3w_2+w_3=1$. From $r_k=\sum_e(-1)^{k\cdot e}w_e$:
$$r_1=w_0+w_1-w_2-w_3,\qquad r_2=w_0-w_1-w_2+w_3,\qquad r_3=w_0-3w_1+3w_2-w_3,$$
and $S:=\sum_ew_e^2=(1+3r_1^2+3r_2^2+r_3^2)/8$.

(a) *Given $r_1$ alone, the three-ratio condition is exactly the one-ratio condition.* Merging the sectors into the two classes even and odd under the twist of one plane cannot decrease a sum of squares of nonnegative numbers, so $S\le w_+^2+w_-^2=(1+r_1^2)/2$, with equality at $w=((1+r_1)/2,0,0,(1-r_1)/2)$, which is admissible.

(b) *Under $r_2\le r_1$ and $r_3\le r_1$ the three-ratio condition requires $(1+7r_1^2)/8\ge e^{-1/45}$.* For $r_1\ge2/3$ the lower bounds $r_2,r_3\ge-r_1$ hold for all admissible weights: $r_1\le w_0+w_1\le w_0+(1-w_0)/3$ gives $w_0\ge(3r_1-1)/2\ge1/2$, and $r_1+r_2=2(w_0-w_2)$, $r_1+r_3=2(w_0-w_1+w_2-w_3)$ are then nonnegative since $w_1+w_2+w_3\le1-w_0\le w_0$. Hence $r_2^2,r_3^2\le r_1^2$ and $S\le(1+7r_1^2)/8$, with equality at $w_1=w_2=w_3=(1-r_1)/8$. The premise reads $w_3\le w_1$ and $w_2\le w_1$ ($r_1-r_2=2(w_1-w_3)$, $r_1-r_3=4(w_1-w_2)$): no sector with two or three units of flux weighs more than one with one unit. Numerically, $(1+7r_1^2)/8\ge e^{-1/45}$ is $1-r_1\le0.012638$, $\log r_1\ge-0.012719$.

A grid over $(w_1,w_2)$ at the measured $r_1$ confirms both maxima (0.974301 against $(1+r_1^2)/2=0.974301$; 0.954784 against $(1+7r_1^2)/8=0.955027$, the grid missing the exact vertex).

Distances of the measured $\log r_1=-0.02638$ from the bounds, in errors of $\log r_1$, positive on the side of violation (the error is Gaussian in $\log r_1$, which is linear in the node means; $1-r_1$ with the error $r_1\sigma$ gives the same numbers to two digits):

| error | value | one-ratio ($\log r_*=-0.022475$) | three ratios under (b) ($-0.012719$) |
|---|---|---|---|
| registered | 0.00470 | $+0.83$ (one-sided probability 0.20) | $+2.91$ (0.0018) |
| between runs | 0.00452 | $+0.86$ (0.19) | $+3.02$ (0.0013) |
| bins of 62,500 updates | 0.00461 | $+0.85$ (0.20) | $+2.97$ (0.0015) |

The bound must be compared in the measured variable: $\log r_1$ against $\log r_*$, or $1-r_1$ against $1-r_*=0.022224$, or the cost bound $-\log((1+r_1^2)/2)=0.0260(46)$ against $1/45=0.022222$; all three give 0.83. Comparing $-\log r_1=0.0264$ with $1/45$ is not the condition (it would give 0.89). The registered rule (interval of $\pm1.96$ errors of $1-r_1$, $[0.01707,0.03501]$) leaves the one-ratio condition undecided; at the same central value the error would have to fall to 0.43 of its value, 5.5 times the statistics, for the rule to decide. Applied to the threshold of (b) the same interval lies wholly above 0.01264; under the premise of (b) the estimated lower bound for the cost of this box is $-\log((1+7r_1^2)/8)=0.0460(82)$, twice $1/45$.

What each statement concerns:

- *Full seed* ($\kappa\le1/45$ at a fixed physical length, for all fine cutoffs): not measured by twist ratios, which give necessary conditions on one box only; the purity of the sector without flux is not touched. F6 can refute it on this box only through a necessary condition.
- *Three-ratio necessary condition*: $r_2$ and $r_3$ are not measured at F6. With $r_1$ alone it is undecided, exactly as the one-ratio condition (a); under the premise of (b) it is violated at 2.9 errors (not registered); with the scalar model's $r_2,r_3$ ($1-r_2=0.0376$, $1-r_3=0.0499$) and the measured $r_1$ the cost bound is 0.061, and in the model alone 0.058, consistent with the model's threshold $x=2.03$.
- *One-ratio necessary condition*: undecided under the registered rule, 0.83 errors.
- *Prediction 1* (estimators within 3 errors, error the larger of the two): holds, 0.62; with the paired error 1.92, still holds.
- *Prediction 10* ($|(1-r_1)-0.0219|\le0.0044+2\,\mathrm{SE}$): holds, deviation 0.00414 against 0.01355; with the between-run error, against 0.01320. The deviation is inside the 20% band (0.00438) before any allowance for the error. Under the quadrature corrections of E6 with registered errors (up to 0.0279) it still holds (deviation 0.0060); a correction from a peak narrower than the innermost node is not bounded (GAP of E6).
- *Prediction 11* ($1-r_1$ above 0.0025 by more than 2 errors): holds, 5.14 registered errors, 5.35 between-run errors.

### E8. Commands

From PLAN in this worktree (standard library, offline; outputs and binary in the private output folder of this task):

    rustc --edition 2021 -O -o f6_audit ledger/evidence/YM-N09r/f6_audit.rs
    f6_audit <F6 run folder>/jobs-f6-desktop-gpu.txt <F6 run folder>/desktop-gpu2 \
             <F6 run folder>/jobs-f6-laptop-gpu.txt  <F6 run folder>/laptop-gpu2 > f6-audit-output.txt
    diff <(sed -n '31,54p' f6-audit-output.txt) <(grep -v '^#' ledger/evidence/YM-N09/report-f6.txt | grep -v 'models at x\|not registered')
    cat ledger/evidence/YM-N09/report.txt ledger/evidence/YM-N09/report-d6.txt ledger/evidence/YM-N09/report-f6.txt | awk '/-a[0-9]*: beta/{name=""} /^(B6|C6|D6|F6)-a0: beta/{name=substr($1,1,2); n=0} /even part/{q=(name!=""); next} q && /z=/{n++; v[n]=$2+0; e[n]=$4+0; if(n==6){printf "%s", name; for(i=1;i<=6;i++) printf "  %.3f(%.0f)", v[i]/v[1], 1000*e[i]/v[1]; printf "\n"; q=0}}'

    (cd <F6 run folder>/desktop-gpu2 && sha256sum F6-a0-*.tsv; cd <F6 run folder>/laptop-gpu2 && sha256sum F6-a0-*.tsv) | sort -k2 | sha256sum

The run takes 2 seconds on one desktop core. Output: [f6-audit-output.txt](../ledger/evidence/YM-N09r/f6-audit-output.txt).

### E9. Findings against the F6 section of YM-N09 and changes requested

1. *Numbers.* Every number of the F6 section that this audit recomputed is correct: the table entry 0.0260(46), $\log r_1=-0.0264(47)$, plain 0.0230(50), $\tau\le0.58$, the cost bound 0.0260, the interval $[0.0171,0.0350]$, 0.83 errors, the deviation 0.0041 and allowance 0.0136 of prediction 10, 5.1 errors of prediction 11, the hot/cold and machine splits, and the quadrature row of F6. No change.
2. *Prediction 1.* "The estimators differ by 0.62 of the larger error" is the registered reading and correct. Change requested: add that with the covariance of the two estimators the difference is 1.9 errors of the difference (paired error 0.0017), so that the registered convention understates it threefold.
3. *Equilibration.* "The halves of each run were not compared" is now out of date. Change requested: cite the paired result of E5 (late minus early $-0.0068(86)$, $-0.80$ errors; first quarter against the rest $-1.01$).
4. *Quadrature.* The sentence giving the shift "between 0 and $+0.0019$" over the widths within $\Delta\chi^2=1$ should say that this range holds for the registered node errors; with the between-run errors the same family admits a spike at the innermost node and an unbounded correction. The conclusion that the plausible corrections raise $1-r_1$ (away from the bound) is confirmed for every family tried, and the cross-cell broadening of E6 supports the absence of a narrower peak at F6. No change to the GAP.
5. *Conditions.* Not an error, an addition requested by the PI's brief: state that with $r_1$ alone the three-ratio condition is no stronger than the one-ratio condition, that under $r_2,r_3\le r_1$ it requires $1-r_1\le0.01264$ and is then violated at F6 at 2.9 errors (conditional, not registered), and that neither statement concerns the full seed beyond a necessary condition.
6. *Not checkable here.* That the copies of the laptop files are identical to the originals by checksum (the laptop was not used); the order in which the reading was done; which build of `twist_node` wrote the files (the headers do not record a commit).

## Not done / not checked

- The trajectories were not regenerated, and the GPU heat bath was not compared with the CPU one; the audit rests on the files.
- The originals of the laptop runs were not compared with the copies read here.
- The binary that wrote the files is not identified by the headers; the code path was read at `66c6a15` and the only intervening change was found not to affect it.
- The accuracy of the Bessel ratio in the integrated estimator was not tested separately; the node-by-node agreement with the plain estimator ($\chi^2=8.2$ for 12) and the two-dimensional validation of the design are the evidence.
- No measurement at $z<0.125$ at F6 was read; the inner-twist campaign was deliberately not opened. GAP: the quadrature bias from a structure narrower than the innermost node.
- $r_2$ and $r_3$ are not measured at F6; the conditional statement of E7 (b) rests on the ordering seen at C4 and B4 and in the model.
- The other eleven labels of YM-N09 were not re-reduced.

## Questions for the strategist

1. The three-ratio condition is the stronger necessary condition, and under the ordering $r_2,r_3\le r_1$ the measured $r_1$ at F6 already puts it 2.9 errors on the side of violation. Is a short run of the two- and three-plane labels at F6 (the ordering is then measured, not assumed) worth more than further one-plane statistics, which would need 5.5 times the present runs to decide the one-ratio condition?
2. Should prediction 1 in future registrations use the paired error of the difference instead of the larger single error?
