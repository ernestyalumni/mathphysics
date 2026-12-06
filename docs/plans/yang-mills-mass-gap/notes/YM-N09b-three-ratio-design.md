# YM-N09b: resolving power of a three-ratio study at x = 2.05 (proposal)

Claude Opus 5.5 (tracker name `claude-opus55-n09b`), December 6, 2026. Request R-8 of the PI. **This is a proposal: design and costing only.** No pilot, sampling, reservation or production run is authorized by it, and none was made. Every number below comes from the completed YM-N09 data (ten complete labels, D6, and the exploratory C6 pilot) and from the scalar model; the registered cell F6 was not read. If the PI later releases a run, a new addendum with the final numbers must be committed before any configuration of a new target cell exists.

Notation as in [YM-N09](YM-N09-twist-ratios.md): box $(2n)^3\times n$, $l_j=-\log r_j$ for $j=1,2,3$ twisted planes, $U=(1+3r_1^2+3r_2^2+r_3^2)/8=\sum_ew_e^2$, threshold $e^{-1/45}=0.978023$. Target cell G6: $n=6$, $\beta=2.3235$, $x=2.05$ (coupling of the YM-N08 third addendum and of `twist_reduce`).

## Result

1. **Cost of resolving the inequality at G6.** The scalar model gives $U-e^{-1/45}=+0.003444$ there, 18.6% of $1-U=0.01853$. With updates allocated in proportion to (weight × standard deviation) over nodes and labels, the three-ratio estimate has $\sigma(U)\sqrt N=75.3$ ($N$ = updates in all three labels; 103 with equal updates per node, a factor 1.87 in cost). Power 0.8 at the model margin, after a coherent quadrature allowance of 2% of every $l_j$, needs $\sigma(U)\le0.0011$, that is $4.7\times10^9$ updates: **about 520 card-hours of the RTX 3060** at the rate supplied with the request (1,250 at the rate measured in the C6 pilot), or 15 days of both GPUs. Two planes with the positivity bracket cost 1.6 times as much, one plane 8.6 times.
2. **Realistic allocation against no run.** One week of both GPUs ($2.2\times10^9$ updates) gives $\sigma(U)=0.0016$ and power 0.49 at the model margin. Under the model with an 8% normalization error and a 1% scale error, the outcome probabilities are: satisfies 0.49, violates 0.04, undecided 0.47. With no run the box stays undecided; the model alone puts $P(U<e^{-1/45})$ at 0.16 with $\mathrm{sd}(U)=0.0033$. The F6 reading, once made, would reduce the relative error of the predicted $1-U$ at G6 from 0.18 to 0.13 if the two cells share their scale error (projection).
3. **What fewer planes decide (exact, given positivity and cubic symmetry).** $r_1$ alone gives $((3r_1-1)^2+3(1-r_1)^2)/4\le U\le(1+r_1^2)/2$, so it decides $U\ge e^{-1/45}$ only if $1-r_1\le0.00738$ (model: 0.00676), and $U<e^{-1/45}$ only if $1-r_1>0.02222$. $r_1$ and $r_2$ confine $r_3$ to $[r_1+r_2-1,\ \min(1+r_1-r_2,\,1-3r_1+3r_2)]$, a band of width 0.00057 in $U$ at the model.
4. **When perfect flux data leave the purity undecided.** Always when $U\ge e^{-1/45}$: then $\kappa\le1/45$ still needs the purity $\pi_0$ of the zero-flux sector, which flux data do not touch; at the model it must satisfy $-\log\pi_0\le0.0035$, since the flux part already takes $-\log U=0.0187$ of the budget $1/45=0.0222$. Also when $|U-e^{-1/45}|$ is below the coherent systematic floor (probability about 0.05 under the model), and, for a statement about the physical length rather than the box, whenever the scale error exceeds about 1%: the model crosses the threshold at $x=2.0276$, 1.1% below the nominal size.
5. **Resolving the inequality is not testing the model.** The decision at the box does not depend on $x$; the model's prediction does, with $d\log l_j/d\log x\approx-16$, so 1% in scale is 16% in every $l_j$. A week of data tests the model only to a window of about 35%, weaker than the C4 tests already passed. The scale-free signature of the model, $l_2/l_1=1.835$ against 2 for independent axes, needs about 25 times the data of that week. F6 (registered prediction 10) is the better model test.
6. **Quadrature.** Peaked shapes fitted to the even part give a 12-point bias of $-1.4\%$, $-0.9\%$, $-0.06\%$ of $l_1$ at B6, C6, D6. The bias falls with $x$, and its sign favors the call "satisfies". A composite rule with dense nodes near $z=0$ has the same statistical cost (within 1%) and an error below 0.1% for peak widths $z_0\ge0.03$.
7. **Feasibility call.** The study is feasible with the existing programs, but expensive for what it can decide: about a 50% chance of a decision with one week of both GPUs, and a decision in the likely direction ("satisfies") still leaves the seed open. I recommend no confirmatory run now. The cheap pilots below cost 2.3 card-hours. A G6 study becomes informative chiefly if F6 reads $1-r_1\ge0.026$: the model rescaled by F6 then puts G6 at or below the threshold, and the run would test a predicted violation.

## Labels

- Item 1, inputs: **reproduced** (the program re-reduces the registered files; $\log r$ and its error agree with `report.txt` and `report-d6.txt` to every printed digit for all eleven labels, and the even parts of the C6 pilot agree with the values quoted in the YM-N09 note). Costs, powers and card-hours: **conjectured**, as projections under the stated assumptions: the D6 variance profile carried to G6, the C4 plane-count ratios carried to $n=6$, and the update rates.
- Item 2: **conjectured** (projection). The no-run probabilities are model-based. The normalization uncertainty of 0.05 to 0.08 comes from the scatter of the completed data about the model (rms of $\log(\text{measured}/\text{model})$ 0.076, of which 0.062 is statistical).
- Item 3: the two-sided one-ratio bound $\sum_ew_e^2\le(1+r_k^2)/2$ and Parseval are **kernel-checked** for finite families (YM-Q02 `one_twist_bound`, `sum_sq_weights_eq_twists`). The lower bound from $r_1$ and the $r_3$ band are **conjectured**, with an elementary proof below; the lower bound was checked numerically on a $2001^2$ grid (closed form 0.9798589, grid 0.9798589).
- Item 4: the decomposition $e^{-\kappa}=\sum_e\pi_ew_e^2$ is **kernel-checked** for finite families (YM-Q02 `purity_eq_sum_sectors`, `sectorSquare_eq`). Its identification with the lattice theory is proved in prose (YM-Q01), not formally. The model numbers are a **physics-level model** evaluation.
- Item 5: **conjectured** (model evaluation and projection).
- Item 6: the fitted-shape biases are **inconclusive** as bounds: they are descriptive, conditional on the Lorentzian shape family. The composite-rule errors are exact for that family.
- Item 7: a recommendation, not a truth claim.

## Evidence

**Program.** `Rust/lattice-gauge/examples/three_ratio_budget.rs` (committed at `7cc9585` on this branch). It reads the completed per-run files of the ten YM-N09 labels and D6, and the twelve runs of the C6 pilot. It replicates the registered reducer and prints sections 1 to 10 of [budget.txt](../ledger/evidence/YM-N09b/budget.txt). It starts no simulation. `twist_reduce` is unchanged, because F6 is read with it. Commands (in `Rust/lattice-gauge`; the three folders are the private completed-label folder and the two pilot folders):

    cargo build --release --offline --example three_ratio_budget
    target/release/examples/three_ratio_budget <complete labels> <pilot, desktop> <pilot, laptop> > budget.txt
    target/release/examples/twist_reduce scalar 2.05      # U = 0.98147, as in section 4

Below, "§k" refers to section k of `budget.txt`.

### 1. Inputs from completed data (§1, §2, §3)

For one label with node means $m_k$, standard errors $e_k$ and $N_k$ updates at node $k$, $s_k=e_k\sqrt{N_k}$ is the standard deviation per update; it includes the autocorrelation within a block of 100 through the factor $\sqrt{2\tau}$ of the reducer. The largest block autocorrelation time at $n=6$ is 0.60. With 12-point weights $w_k$, the error of $l$ for $N$ updates in all is $K/\sqrt N$, with
$$K_{\rm eq}=\beta\Big(12\sum_kw_k^2s_k^2\Big)^{1/2}\ \text{(equal updates per node)},\qquad K_{\rm ney}=\beta\sum_kw_ks_k\ \text{(updates}\ \propto w_ks_k).$$

| label | $x$ | $l$ | $K_{\rm eq}$ | $K_{\rm ney}$ | cost ratio $(K_{\rm ney}/K_{\rm eq})^2$ |
|---|---|---|---|---|---|
| B6-a0 | 1.35 | 1.006(39) | 60.4 | 40.6 | 0.45 |
| C6-a0 | 1.55 | 0.330(20) | 51.0 | 36.3 | 0.51 |
| D6-a0 | 1.65 | 0.172(16) | 48.0 | 35.1 | 0.53 |
| C4-a0, a01, a012 | 1.55 | 0.343, 0.508, 0.582 | 26.2, 34.9, 41.1 | 21.0, 28.9, 35.1 | 0.64, 0.69, 0.73 |
| D4-a0, E4-a0 | 1.65, 1.75 | 0.164, 0.067 | 22.7, 21.7 | 18.8, 18.1 | 0.68, 0.70 |

$K$ falls slowly with $x$ at both spacings. The planning value for G6 is the D6 value, $K_1=35.05$ (upper), and $0.9\times$D6 (lower; costs times 0.81). Per update, two and three planes have $K_{\rm ney}^2$ ratios 1.70, 2.50 (B4) and 1.89, 2.79 (C4); the larger, $K_2/K_1=1.374$ and $K_3/K_1=1.671$, are used. No multi-plane label exists at $n=6$ (GAP below). The per-update deviation is largest at the innermost node (14.0 at $z=0.125$ for D6, 2.9 at $z=0.98$). The C6 pilot shows it 10% larger again below $z=0.2$ (§1b), so the inner nodes take 47% of the updates of a label under the allocation in proportion to $w_ks_k$ (§10). Autocorrelation enters only through $s_k$: if the block autocorrelation time at G6 were 1.0 instead of the 0.5 to 0.6 seen at $n=6$, every cost below would double. The variance pilot measures it.

**Rates.** Supplied with the request: 1.2 ms per update per run with three runs sharing the RTX 3060 at $n=6$, that is 2,500 updates per second per card, and 2.6 ms on the laptop RTX 3070 (1,154 per second). The figure was not found in the notes. Measured in the desktop runs of the C6 pilot (three at a time, as the pilot's progress log shows): 2.87 ms, that is 1,046 per second per card (§1b). The laptop runs of the pilot took 3.9 to 4.0 ms; their concurrency is not recorded. The GPU path measures $X$ on the CPU after every update; ym-mon showed each running GPU job of `twist_node` using one full CPU thread. The cause of the factor 2.4 between the two desktop figures is not established. Card-hours are given at both rates.

**Model against data** (§3). $\log(\text{measured}/\text{model})$ at C4 (three labels), D4, E4, C6, D6: $-0.090$, $+0.032$, $+0.036$, $+0.049$, $-0.060$, $-0.125$, $+0.094$. The rms is 0.076, of which 0.062 is statistical, leaving an excess of 0.044. The normalization uncertainty of the model is therefore taken as $s_\eta=0.05$ to 0.08 (0.15 as a stress value).

### 2. Decision statistics and the exact brackets (§4)

At G6 the model gives $l=(0.00678,\,0.01244,\,0.01735)$, $1-r=(0.00676,\,0.01237,\,0.01720)$, $U=0.981467$, and sector weights $w_0=0.990678$, $w_1=2.85\times10^{-3}$, $w_2=2.41\times10^{-4}$, $w_3=4.77\times10^{-5}$ (multiplicities 1, 3, 3, 1).

*Weights from the ratios.* Under cubic symmetry the inverse Walsh transform is $w_0=(1+3r_1+3r_2+r_3)/8$, $w_1=(1+r_1-r_2-r_3)/8$, $w_2=(1-r_1-r_2+r_3)/8$, $w_3=(1-3r_1+3r_2-r_3)/8$. All four are nonnegative.

*One plane.* From $r_1$ and the normalization, $w_1+2w_2+w_3=(1-r_1)/2$, and with $w_1$ eliminated $w_0=(3r_1-1)/2+3w_2+2w_3$. On the feasible triangle in $(w_2,w_3)$, $\partial U/\partial w_2=6w_0-12w_1+6w_2$ and $\partial U/\partial w_3=4w_0-6w_1+2w_3$. Both are positive when $w_0\ge2w_1$, which holds when $r_1\ge3/5$ because $w_0-2w_1\ge(5r_1-3)/2$. The minimum is therefore at $w_2=w_3=0$:
$$U\ge U_1^-(r_1)=\tfrac14\big[(3r_1-1)^2+3(1-r_1)^2\big]\qquad(r_1\ge3/5).$$
The maximum $(1+r_1^2)/2$ (kernel-checked) is attained at $w_1=w_2=0$. Hence $r_1$ alone decides $U\ge e^{-1/45}$ if and only if $1-r_1\le0.00738$, and $U<e^{-1/45}$ if and only if $1-r_1>0.02222$; in between it decides nothing.

*Two planes.* $w_2\ge0$ gives $r_3\ge r_1+r_2-1$; $w_1\ge0$ and $w_3\ge0$ give $r_3\le\min(1+r_1-r_2,\,1-3r_1+3r_2)$. At the model, $r_3\in[0.98087,0.98318]$ (model value 0.98280) and $U\in[0.980995,\,0.981561]$.

| statistic | value | margin | $\lvert\partial/\partial l_j\rvert$ | model crossing $x$ |
|---|---|---|---|---|
| one plane, lower bound $U_1^-$ | 0.979859 | +0.001836 | 2.94, –, – | 2.0390 |
| one plane, upper bound (one-ratio condition) | 0.993263 | +0.015241 | 0.99, –, – | 1.8980 |
| two planes, lower bound | 0.980995 | +0.002972 | 0.98, 0.97, – | 2.0311 |
| two planes, upper bound | 0.981561 | +0.003538 | 0.01, 1.46, – | 2.0268 |
| three planes, $U$ | 0.981467 | +0.003444 | 0.74, 0.73, 0.24 | 2.0276 |

The three labels are independent simulations: their seeds differ by the label term of the seed rule. Their statistical covariance is therefore zero, and $\sigma^2(U)=\sum_jc_j^2\sigma^2(l_j)$ with $c_j=m_jr_j^2/4$ and multiplicities $m=(3,3,1)$. Common random numbers across labels would make the errors positively correlated, and every $c_j$ enters $U$ with the same sign, so they would increase $\sigma(U)$; they are not proposed. The systematic errors are coherent across labels and add linearly: the quadrature bias (the same shape in all labels), any burn-in bias common to both starts, and the scale. For updates allocated over the labels in proportion to $c_jK_j$, $\sigma=\sum_jc_jK_j/\sqrt N$. This gives update fractions 0.344, 0.468, 0.188 for one, two and three planes.

### 3. Budget (§6)

Required updates for a "satisfies" call at G6: the 95% interval, plus the allowance $\varepsilon\sum_jc_jl_j$, must clear the threshold. Planning constant D6; the model is taken as the truth.

| design | $\varepsilon$ | power | $\sigma$ needed | updates | 3060 card-h (nominal / pilot rate) | days, both GPUs |
|---|---|---|---|---|---|---|
| three planes | 0 | 0.8 | 0.00123 | $3.75\times10^9$ | 417 / 997 | 11.9 |
| three planes | 0.02 | 0.5 | 0.00157 | $2.30\times10^9$ | 256 / 611 | 7.3 |
| three planes | 0.02 | 0.8 | 0.00110 | $4.70\times10^9$ | 522 / 1248 | 14.9 |
| three planes | 0.02 | 0.9 | 0.00095 | $6.29\times10^9$ | 699 / 1670 | 19.9 |
| three planes | 0.05 | 0.8 | 0.00090 | $6.96\times10^9$ | 774 / 1849 | 22.1 |
| two planes (bracket) | 0.02 | 0.8 | 0.00093 | $7.71\times10^9$ | 857 / 2047 | 24.4 |
| one plane (bracket) | 0.02 | 0.8 | 0.00051 | $4.03\times10^{10}$ | 4482 / 10710 | 128 |

With equal updates per node, as registered for YM-N09, every three-plane cost is 1.87 times larger. Burn-in of 3,000 to 10,000 updates per run is negligible at these lengths.

### 4. Allocations against no run (§7, §8, §8b)

| allocation | updates | $\sigma(U)$ | $\sigma(l_1,l_2,l_3)$ | power at the model ($\varepsilon=0.02$) |
|---|---|---|---|---|
| one RTX 3060, 3 days | $6.5\times10^8$ | 0.0030 | 0.0024, 0.0028, 0.0053 | 0.18 |
| one RTX 3060, 7 days | $1.5\times10^9$ | 0.0019 | 0.0015, 0.0018, 0.0035 | 0.36 |
| both GPUs, 7 days | $2.2\times10^9$ | 0.0016 | 0.0013, 0.0015, 0.0029 | 0.49 |
| both GPUs, 14 days | $4.4\times10^9$ | 0.0011 | 0.0009, 0.0011, 0.0020 | 0.78 |
| both GPUs, 7 days, pilot rate | $9.2\times10^8$ | 0.0025 | 0.0020, 0.0023, 0.0044 | 0.24 |

**Uncertain truth.** Write $l_j=l_j^{\rm model}(x(1+\delta))(1+\eta)$, with $\eta\sim N(0,s_\eta^2)$ common to the three ratios and $\delta\sim N(0,s_x^2)$, and integrate over both on a grid (§8). Selected rows:

| $s_\eta$ | $s_x$ | sd$(U)$ | no run: $P(U<e^{-1/45})$ | one week, both GPUs: satisfies / violates / undecided | perfect flux data inside the 2% floor |
|---|---|---|---|---|---|
| 0.05 | 0.5% | 0.0017 | 0.03 | 0.49 / 0.00 / 0.51 | 0.03 |
| 0.08 | 1% | 0.0033 | 0.16 | 0.49 / 0.04 / 0.47 | 0.06 |
| 0.08 | 2% | 0.0064 | 0.30 | 0.50 / 0.16 / 0.34 | 0.04 |
| 0.15 | 1% | 0.0041 | 0.20 | 0.50 / 0.07 / 0.43 | 0.06 |

**F6 as a calibration (projection; F6 not read).** F6 measures $l_1$ at $x=1.90$ with an expected relative error of 0.18 (error 0.004 on $1-r_1=0.0219$). Linearized, with $d\log l_1/d\log x=-14.8$ at 1.90 and $d\log(1-U)/d\log x=-15.7$ at 2.05, the relative error of the predicted $1-U$ at G6 for $s_\eta=0.08$ and $s_x=1\%$ is 0.18 before F6 and 0.13 after it, if both cells carry the same scale error (both couplings lie in the interpolation segment 2.3 to 2.4). If their scale errors were independent it would stay at 0.17. The F6 value at which the model rescaled by F6 puts G6 exactly at the threshold is $1-r_1=0.0259$ (model 0.0219).

### 5. Scale (§4, §4b)

$x=n\,a\sqrt\sigma$ with $a\sqrt\sigma$ interpolated linearly in its logarithm from the table quoted in the [YM-N08 design](../ledger/evidence/YM-N08/design.md) (line 5; Teper, hep-th/9812187, Table 10, not opened here). Quadratic interpolation in the logarithm gives, at G6, $x=2.0663$ (+0.79%, through 2.2 to 2.4) or 2.0536 (+0.17%, through 2.3 to 2.5); at F6, +1.09% and +0.24%. Under the model, a 1% scale error moves $U$ at G6 to 0.97834 or 0.98417, so its own margin of 0.0034 corresponds to a scale shift of 1.1%. The box reading is free of this error. A statement "at $x=2.05$" inherits it in full.

### 6. Quadrature near $z=0$ (§1c, §1d, §9, §10)

Fits of $g_0/(1+z^2/z_0^2)+c$ to the even part give $z_0=0.20$ (B6), 0.22 (C6; also 0.22 with the twelve points of the C6 pilot), 0.34 (D6). The 12-point error for the fitted shape is $-1.4\%$ (range $-2.2\%$ to $-1.0\%$ for $\chi^2$ within 1 of the minimum), $-0.9\%$ ($-1.4\%$ to $-0.5\%$ with the pilot), and $-0.06\%$ ($-0.29\%$ to $-0.01\%$). The ratio $g(0.368)/g(0.125)$ at $n=6$ rises with $x$: 0.30, 0.39, 0.64. At $n=4$ with one plane the fitted widths are 0.30 to 0.68 and the errors below 0.6%. The fits for two and three planes are poor ($\chi^2$ up to 210 at B4-a012, where the even part is not monotone) and are not used. As the review stated, no fit of this kind bounds the bias, since an even polynomial vanishing at the nodes is invisible. These numbers give a trend, not a bound.

For a pure peak $1/(1+z^2/z_0^2)$ on $[0,1]$, the relative error of three rules is:

| rule (pairs of nodes $\pm z$) | $z_0=0.02$ | 0.03 | 0.05 | 0.1 | 0.2 | 0.36 |
|---|---|---|---|---|---|---|
| Gauss–Legendre 12 on $[-1,1]$ (registered, 6 pairs) | $-0.76$ | $-0.65$ | $-0.46$ | $-0.16$ | $-0.016$ | $-0.0004$ |
| GL6 on $[0,0.25]$ and $[0.25,1]$ (12 pairs) | +0.019 | +0.0005 | $-0.0008$ | 0.0000 | 0.0000 | 0.0000 |
| GL4 on $[0,0.1]$, $[0.1,0.35]$, $[0.35,1]$ (12 pairs) | +0.008 | $-0.0008$ | $-0.0003$ | 0.0000 | 0.0000 | 0.0000 |

Under the allocation in proportion to $w_ks_k$, the statistical cost of the composite rules is 1.008 and 1.007 times that of the 12-point rule (§1d). A composite rule needs a reducer for its nodes, which `twist_reduce` does not have.

**Small-twist pilot** (§9). Resolving the even part at small $z$ to a quarter of its expected size $g(0)\approx2l/\beta$ costs, per value of $z$ (two nodes): 21.5 card-hours at G6 with three planes, 50 card-hours at G6 with one plane, 4.8 at the coupling of F6, and 0.5 at E6. At G6 the even part is about 50 times smaller than at C6 while the noise is the same. A shape pilot at G6 itself is therefore too costly for what it resolves. The proposal uses D6 instead, where the registered nodes already exist: four values $z=0.01$, 0.03, 0.06, 0.09, an error of 0.015 on $g$ against the registered $g(0.125)=0.138(23)$, $2.1\times10^6$ updates per node, 1.9 card-hours nominal (4.6 at the pilot rate).

## Not done / not checked

- No run of any kind. F6 and its folders were not read. The F6 numbers above are the registered expectations (error 0.004) and model values.
- GAP: no two- or three-plane label exists at $n=6$; the plane-count variance ratios are carried over from B4 and C4. The planning constant at G6 is carried over from D6 ($x=1.65$, $\beta=2.3898$). The variance pilot below measures both.
- GAP: the errors of the scale table itself (Teper's Table 10) were not opened in this session; only the interpolation ambiguity is quantified. The values $s_x=0.5\%$, 1%, 2% are scenarios, not measurements.
- The update rates are uncertain by a factor 2.4: the figure supplied with the request against the one measured in the C6 pilot. The laptop rate is the figure supplied. Whether measuring $X$ on the GPU, or less often, would raise the rate was not examined.
- The predictive model assumes one normalization factor common to $l_1,l_2,l_3$ and to the sizes 1.90 and 2.05, and Gaussian errors. A model error that grows with $x$ would weaken the F6 calibration.
- The positivity brackets assume exact cubic symmetry of the sector weights, which holds for the lattice expectation values, and nonnegative weights. Their proofs are elementary and given above, not kernel-checked.
- Burn-in: no allowance is budgeted. The review's hot/cold and half-run diagnostics (largest 2.5 errors) do not exclude a common bias. The proposal requires the same diagnostics at G6.
- $n=8$ (G8, $\beta=2.4108$) was not costed from data: no twist data exist at $n=8$. Scaling the stack area and the update time suggests roughly six to seven times the $n=6$ cost for the same $\sigma(U)$ (rough estimate, unverified).
- Not reviewed by a second model family.

## Questions for the strategist

1. Is a probability of about one half of reaching any decision at G6, mostly in the direction that leaves the seed open, worth one week of both GPUs? If not, should the program's next measurement target the purity of the zero-flux sector instead, since that is the undecided half at every size where the flux part passes?
2. Should the errors of the scale table be opened and propagated (a reading task), or the scale at $\beta=2.3235$ measured directly? With $d\log(1-U)/d\log x\approx-16$, the scale is the limiting error for any statement about the physical length.
3. Should the release of any G6 work wait for the F6 reading and use the rule of step 0 below?

## Appendix: candidate preregistration (proposal, not registered)

To be committed as an addendum, with the final numbers filled in, before any configuration of G6 exists, and only if the PI releases a run.

**Step 0, gate (no GPU work).** After the executor's registered reading of F6: if F6 gives $1-r_1\ge0.026$, the model rescaled by F6 puts G6 at or below the threshold, and a G6 run tests a predicted violation; recommend release. If F6 gives $1-r_1\le0.018$, a G6 run would most likely only confirm "satisfies"; recommend no run unless the PI wants that confirmation at the stated power. In between, the PI decides from the tables above.

**Step 1, pilots (exploratory; their data never enter the confirmatory estimate).**
- P1, small twist at D6: $n=6$, $\beta=2.3898$, one plane, nodes $z=\pm0.01,\pm0.03,\pm0.06,\pm0.09$, one run per node, $2.1\times10^6$ updates after a burn-in of 3,000, new seeds. Cost 1.9 card-hours (4.6 at the pilot rate).
- P2, variance at G6: labels G6-a0, G6-a01, G6-a012 at the 12 registered nodes, replicas 0 and 1 (hot and cold start), 50,000 updates after 3,000, seeds from `twist_reduce jobs G6 <axes> 0 2`. Cost 0.4 card-hours (1.0). It measures $s_k$, $\tau$, the update rate and the hot/cold differences.
- Thresholds, fixed now:
  - T1, quadrature. If any $g(z)$ of P1 exceeds 0.138 by more than three combined errors, the confirmatory run uses the three-panel GL4 rule with $\varepsilon=0.01$, after a reducer for it has been written and validated on the two-dimensional exact cases of the YM-N09 design. Otherwise it uses the registered 12-point rule with $\varepsilon=0.02$.
  - T2, variance. If P2 gives $K_1$ outside $[0.8,1.2]\times35.05$, or plane ratios more than 1.2 times 1.374 and 1.671, the allocation is recomputed from P2 before the addendum.
  - T3, power. With the budget $B$ the PI releases, the confirmatory run goes ahead only if (margin minus allowance)/$\sigma_{\rm proj}(U)\ge1.96$, where the margin is that of the model rescaled by F6 and $\sigma_{\rm proj}$ comes from P2. This is a power of at least one half.
  - T4, equilibration. In every label of P2, the hot and cold starts agree within three standard errors.

**Step 2, confirmatory cell.**
- Cell and labels: G6, $n=6$, $\beta=2.3235$, $x=2.05$; labels G6-a0, G6-a01, G6-a012. These are twist labels; the winding cell G6 of YM-N08 shares only the coupling.
- Runs: eight replicas per node (even replicas hot start, odd replicas cold start), burn-in 10,000 updates, blocks of 100. One update is one heat-bath sweep and one over-relaxation sweep, as registered. GPU path of `twist_node`.
- Seeds: `twist_reduce jobs G6 <axes> 0 8`.
- Allocation of $B$: to the labels in the fractions 0.344, 0.468, 0.188, or as recomputed under T2. Within a label, to the node pairs $|z|=0.125$, 0.368, 0.587, 0.770, 0.904, 0.982 in the shares 0.474, 0.246, 0.134, 0.082, 0.046, 0.019, realized through the run length. For one week of both GPUs this gives $\sigma(U)\approx0.0016$.
- Reading: once, when every run is complete. `twist_reduce report <folder> G6-a<axes> 2.3235 2.05 8` for each label; then $\hat U$ and $\sigma_U$ by first-order propagation over the independent labels; and $\delta=\varepsilon\sum_jc_j\hat l_j$.

**Decisions at the box.**
- *Violates:* $\hat U+1.96\sigma_U+\delta<e^{-1/45}$. Then $\kappa>1/45$ on this box by YM-Q02 `seed_requires_twists`, statistically.
- *Satisfies the necessary condition:* $\hat U-1.96\sigma_U-\delta>e^{-1/45}$. The seed stays undecided; the note must state the bound $-\log\pi_0\le-\log\big[(e^{-1/45}-\sum_{e\ne0}\hat w_e^2)/\hat w_0^2\big]$ that the zero-flux sector would have to meet.
- *Undecided:* otherwise.
- If a label is incomplete at the end, the reading uses the two-plane or one-plane bracket of section 2 above in place of $\hat U$, and says so.

**Physical length.** The result is stated for the box. It is attributed to $x=2.05$ with the scale caveat of section 5.

**Model, secondary and separate from the decision.**
- M1: each $\hat l_j$ lies within 35% of 0.00678, 0.01244, 0.01735, after two standard errors are allowed. The window covers a 1% scale error and the model's 8% normalization at about two standard deviations.
- Not predicted: $l_2/l_1$ and $l_3/l_1$, which this budget cannot resolve.
