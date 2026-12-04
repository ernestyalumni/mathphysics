# YM-R66 — Replacing the Wilson seam one piece at a time: exact interacting test

Packet: [tasks/YM-R66-staged-seam.md](../tasks/YM-R66-staged-seam.md). Evidence: [ledger/evidence/YM-R66/](../ledger/evidence/YM-R66/README.md). Author: claude-fable52-9fe3 (Claude Fable 5.2). Independent Codex review reproduced the finite checks and corrected the interpretation on this candidate.

## 1. Result

1. **Staging restored overlap in the finite tests.** Replacing the seam one site at a time recovers $q=O_{s+t}/(O_sZ_t)$ exactly as a product of stage ratios, with stage switch probabilities between 0.34 and 0.50 in every case computed, against $8.95\times10^{-27}$ for the whole seam of the R58 reference. The price moves to precision: the number of independent stage samples for a fixed error on $\log q$ grows as the square of the number of stages ($6.8\times10^{10}$ for a standard error of $1/900$ on the 256-site reference).
2. **With interaction the stage costs are not small and not of one sign.** The first and last stages carry the free energy of the junction between replaced and unreplaced sites. On a ring of 16 weakly coupled sites with in-slice coupling $c=3/2$ the seed holds ($D=-\log q=0.0064$), yet $D_1=+0.0780$ and $D_{16}=-0.0772$, and the accumulated $-\log q$ reaches 0.085, more than seven times $1/90$, before it returns. A sum of nonnegative majorants of the individual stage costs loses this cancellation. Signed stage estimates can preserve it.
3. **Differencing against a longer loop removes the junction stage by stage.** At the same stage, $D_j(t)-D_j(T)$ is positive and nearly uniform in every case in the original tables. The independent [two-site control](YM-O08-seam-and-dispersion-review.md) gives a negative stage difference despite passing at both lengths. On the original ring $\sum_j|D_j(3)|=0.163$ while $\sum_j|D_j(3)-D_j(5)|=0.00439=D(3)-D(5)$.
4. **An exact error budget.** For a block around the replaced site, let $r_j$ be the ratio of the two block sums at fixed boundary datum. Then the one-sided error of the block budget is exactly a sum of relative entropies of boundary laws (§3, Lemma 2), and the loop-length difference is bounded by a range times a total variation distance (Lemma 3). The scalar-law bound is about $1.00\,D_j$ on the product reference. In the interacting S1 cases it ranges from 2.01 to 16.90 times the measured difference. The coarser boundary-law bound is about $2.00\,D_j$ on the reference.
5. **The uniform conditional hypothesis is sufficient, and the seed can hold without it at a given block radius.** "Every boundary datum costs at most $\varepsilon_j$, with $\sum\varepsilon_j\le1/90$" fails on that ring at block radius 0, 1, 2 (sums 2.68, 0.287, 0.037) although the seed holds; it first holds at radius 3 (0.0102). The entropy budget is second order where the uniform one is first order and passes at radius 1 (0.0068).
6. **What remains for Wilson** is stated in §5: a reference loop with a small ratio defect, and thermal decoupling of the seam-local law, on the same boxes and for the same dressing and reference length. Staging does not turn the seed into a lattice-local estimate.

## 2. The model and the stage weights

Sites $i=0,\dots,N-1$ with $k$ states; one bond for $N=2$, the ring for $N\ge3$. With positive rational data, $h(x)=\prod_i\eta_i(x_i)\prod_{\rm bonds}c^{[x_i=x_j]}$ is the half weight of a slice, $g(x,y)=\prod_ig_i(x_i,y_i)\prod_{\rm bonds}d^{[x_i-y_i\equiv x_j-y_j]}$ the temporal kernel, $K=h\,g\,h$ one step and $\mu$ the reference probability. At $c=d=1$ the sites are independent, and $N=1$ is the R58 single-site model. On the common space $\omega=(x_0,\dots,x_s;\,y_0,\dots,y_{t-1})$,
$$W_R(\omega)=\Big[\prod\mu\prod_{a<s}K(x_a,x_{a+1})\prod_{a<t-1}K(y_a,y_{a+1})\Big]\,K(z^R,y_0),\qquad z^R_i=\begin{cases}x_{s,i}&i\in R\\ y_{t-1,i}&i\notin R.\end{cases}$$
$W_\emptyset$ is the old weight (closing step $y_{t-1}\to y_0$) and sums to $O_sZ_t$; $W_{\rm all}$ is the new weight and sums to $O_{s+t}$. The hybrid slice $z^R$ carries its own half weight, so the old closing interaction, the endpoint half weights and the reference measure are all kept. For an order of the sites, $W_j=W_{R_j}$, $\rho_j=W_j/W_{j-1}$, $q_j=\sum W_j/\sum W_{j-1}$, $D_j=-\log q_j$, $D=\sum_jD_j=-\log q$.

**Why spectators cancel.** $\rho_j$ depends only on the replaced site's three seam values and its neighbors' seam values. At $c=d=1$ it depends on the replaced site alone, the other sites' factors are common to $W_{j-1}$ and $W_j$, and their sums cancel between numerator and normalization. So every stage has the isolated site's ratio, switch probability and ratio law. Checked as equal rationals for three independent nonuniform sites in two orders.

## 3. Three statements, with their finite checks

Notation: $P_j$ is the normalized $W_j$, $E_j$ its expectation. These are elementary; as general statements they are **conjectured** in the sense of the truth standard (paper proofs, not kernel-checked). The checker asserts rational identities and rational inequalities before computing the reported logarithms, divergences and other rounded quantities.

**Lemma 1 (overlap is local).** Under the joint law with configuration density proportional to $W_{j-1}+W_j$ and label weights proportional to the respective unnormalized densities the stationary probability that an exact refresh of the label changes it is ${\rm sw}_j=E_{\rm mix}\big[1/(2\cosh^2(\tfrac12\log\rho_j))\big]$. Hence ${\rm sw}_j\ge1/(2\cosh^2(\Delta_j/2))$ with $\Delta_j=\max|\log\rho_j|$, and ${\rm sw}_j\ge P_{j-1}(\rho_j=1)/(1+q_j)$. The expressions have no explicit volume factor. Their parameters can still depend on coupling and geometry.

**Lemma 2 (block budget).** Let $\mathcal G$ be the fields outside a block that contains the variables $\rho_j$ depends on, and $r_j=E_{j-1}[\rho_j\mid\mathcal G]$, the ratio of the two block sums at fixed boundary datum. Then $r_j=q_j\,dP_j|_{\mathcal G}/dP_{j-1}|_{\mathcal G}$, and
$$\inf r_j\le q_j\le\sup r_j,\qquad E_{j-1}[-\log r_j]=D_j+{\rm KL}\big(P_{j-1}|_{\mathcal G}\,\|\,P_j|_{\mathcal G}\big),\qquad \frac{{\rm Var}_{j-1}(r_j)}{q_j^2}=\chi^2\big(P_j|_{\mathcal G}\,\|\,P_{j-1}|_{\mathcal G}\big).$$
Proof: for $\mathcal G$-measurable $f$, $E_j[f]=E_{j-1}[f\rho_j]/q_j=E_{j-1}[fr_j]/q_j$; the rest is the definition of the two divergences. Two one-sided budgets follow: the uniform one, $D\le\sum_j\sup(-\log r_j)$, and the entropy one, $D\le\sum_jE_{j-1}[-\log r_j]$, whose excess over $D$ is exactly $\sum_j{\rm KL}_j$. The $\chi^2$ term is the relative variance of an estimator that averages the block exactly.

**Lemma 3 (two loop lengths).** Suppose the block and its boundary do not touch the part of the loop that changes between lengths $t$ and $T$, so that $r_j$ is the same function of the boundary datum at both. Let $\tau_j$ be the total variation distance between the laws of $r_j$ under $P_{j-1}$ at the two lengths. Then $q_j(t)\ge q_j(T)-(\sup r_j-\inf r_j)\,\tau_j$, and
$$D(t)\ \le\ D(T)+\sum_j-\log\Big(1-\frac{(\sup r_j-\inf r_j)\,\tau_j}{q_j(T)}\Big).$$
Use the logarithmic bound when every logarithm has positive argument. Otherwise the corresponding upper estimate is vacuous. A common real range and the scalar laws suffice for this inequality. A common boundary observation also permits the coarser bound using the total variation of the boundary laws. With no block averaging $r_j=\rho_j$, and the statement reads: the range times total variation bounds the loss in the stage ratio. The displayed logarithms convert those stage bounds into the thermal cost.

**Statistical budget (stochastic, not a bound).** With $n_j$ independent draws of the signed observer $(W_j-W_{j-1})/(W_j+W_{j-1})$, mean $m_j=(q_j-1)/(q_j+1)$ and variance $v_j=1-2\,{\rm sw}_j-m_j^2$, the delta method gives ${\rm Var}(\log\hat q)\approx\sum_j\sigma_j^2/n_j$, $\sigma_j=2\sqrt{v_j}/(1-m_j^2)$. The least total for standard error $\varepsilon$ is $(\sum_j\sigma_j)^2/\varepsilon^2$: quadratic when the mean of the stage standard deviations stays bounded above and away from zero. This calculation also assumes independent stages and omits autocorrelation.

## 4. Numbers

All from the stored tables; parameters are in [design.md](../ledger/evidence/YM-R66/design.md).

| Case | Outcome |
|---|---|
| R58 reference, 256 sites, ratio 4/5, $t=64$ | $q=0.999839319$; whole-seam switch $8.94789348\times10^{-27}$; one-site stage switch $0.340000050217$; $D_j=6.28\times10^{-7}$ against a one-stage Jensen bracket of $\pm0.879$ and observer variance 0.32 |
| B0–B7, eight interacting cases, $N\le4$ | Enumeration, time transfer and column transfer agree as rationals; $\prod_jq_j=q$; the three wrong estimators (whole old seam omitted, staged old factor dropped, half weight omitted) differ from $q$ wherever a factor changes; smallest stage switch 0.336; one stage has $q_j=1.00387>1$ |
| C2, temporal windows of half-width $w$ on the reference | At $w=0$ the supremum is 2.19722 and KL is 0.87889. Over the sampled widths their leading scales approach $2(4/5)^{2w+1}$ and $(4/5)^{4w+2}$. The 256-site uniform budget passes from $w=24$ and the entropy budget from $w=11$. The boundary-law bound is about $2.00\,D_j$ and the scalar-law bound about $1.00\,D_j$. |
| C3, same sites with in-slice coupling, $t=32$ | The seed fails for each sampled $c>1$: at $N=2$, $D$ rises from 0.0016 ($c=1$) to 0.049 ($c=5/4$) and 0.34 ($c=4$), because the coupling orders the slices and the two ordered states are nearly degenerate |
| S1, interacting cases where the seed holds | Stage costs $\pm0.03$ to $\pm0.31$ against $D$ between $2\times10^{-7}$ and $3\times10^{-3}$; every $D_j(t)-D_j(T)>0$; scalar-law Lemma 3 within 2.01–16.90 of $D(t)-D(T)$ and passing the total budget in all 21 rows; ratio grows with $c$ (5.6, 9.2, 16.9 at $c=5/4,3/2,2$, no block) |
| C4, ring of 4–64 sites, ratio 1/20, $t=3$ | At $N=64$ the bulk stages agree with one another to $1.6\times10^{-7}$ and with $D/N$ to the nine digits printed; junction costs $\pm0.025$, $\pm0.078$, $\pm0.20$ at $c=5/4,3/2,2$ |
| C5, uniform hypothesis, $N=16$ | Fails where the seed holds at $(c,\ell)=(5/4,0),(5/4,1),(3/2,0),(3/2,1),(3/2,2)$ |
| S3, growth with $N$ at $c=3/2$ | Uniform excess 0.166 per site and entropy excess 0.0027 per site at radius 0, both linear; sample count $7.7\times10^{6}$, $1.7\times10^{7}$, $3.1\times10^{7}$, $6.9\times10^{7}$ at $N=8,12,16,24$, quadratic |

**Strongest failure.** The stage-by-stage route to a one-sided bound: junction costs of both signs exceed $1/90$ at moderate coupling while the seed holds, and the uniform block hypothesis overshoots by a factor 400 at radius 0.

**Predictions that failed** (recorded before the runs): the observer variance range (it falls to 0.009 at $c=4$), the registered weaker form of the Lemma 3 bound (18 times $D_j$ at $w=0$), and my expectation that the bound would degrade at $c=4$ (it did not). The list with reasons is in the [evidence README](../ledger/evidence/YM-R66/README.md).

## 5. What a Wilson box still needs

**Conjectured interface, paper level.** Take the R58 layout with the temporal links of the closing layer kept as variables. A stage moves one spatial link $\ell$ of the closing step's source slice from $Y_{t-1}$ to $X_s$; $\rho_\ell$ then involves one temporal plaquette and the four spatial plaquettes through $\ell$ at half weight, so $|\log\rho_\ell|\le3\beta\,\omega$ with $\omega$ the oscillation of one plaquette price. The pinned `YM/Gauge/MatrixGroup.lean:112,141` gives $0\le\mathrm{price}\le2$. In defining $SU(2)$ the endpoints occur at $I,-I$, so $\omega=2$. Lemma 1 then gives an overlap floor that does not depend on the volume and that sub-stages improve; this fixed-coupling floor can deteriorate along the trajectory.

For one fixed physical length $L$, with $t=L$ times the mesh denominator and $m=3(2t)^3$ link stages, the seed $D\le1/90$ follows from two inputs on the regulators frequent in the filter:

- **(W-ref)** a reference loop length $T\ge t$ and a dressing $s$ with $D(s,T)\le\kappa_0$;
- **(W-th)** seam-local thermal decoupling, $\sum_\ell-\log\big(1-(\sup r_\ell-\inf r_\ell)\,\tau_\ell/q_\ell(T)\big)\le\kappa_1$, where $r_\ell$ is the block-conditional link ratio and $\tau_\ell$ the total variation distance between its laws at loop lengths $t$ and $T$;

with $\kappa_0+\kappa_1\le1/90$. That implication is Lemma 3. For an arbitrarily long reference on each fixed transverse box, the reference condition alone follows at paper level from the simple leading eigenvalue, positive Haar-boundary overlap and the trace of a large power. The thermal bound for those same choices remains open.

`GAP:` I know no bound on $\tau_\ell$, for the same lengths that control $D(s,T)$ along the running coupling. Three quantitative obstacles from the exact examples say what any such bound must overcome.

1. The stage count grows like the inverse cube of the mesh, so their average must be bounded by a constant times its cube. In the examples the bulk stage cost is $D/N$, which is the right scaling, but it is reached only after the junction terms cancel.
2. For a link-size block $\sup r_\ell-\inf r_\ell$ has upper bound $e^{3\beta\omega}-e^{-3\beta\omega}$, which grows without bound as the coupling runs. This crude range bound leaves open how small the total variation can be. Fixed-physical-size blocks and an estimate of the exceptional boundary data are possible alternatives. In the toy the analogous ratio grows with the coupling (5.6 to 16.9 above).
3. The block must reach across the loop in time to make the uniform budget work: on the reference, $w\ge24$ of $t=64$ for the uniform budget and $w\ge11$ for the entropy budget. Lemma 3 avoids this, at the price of needing $\tau_\ell$.

A separate caution for any numerical campaign: the stage costs themselves are dominated by junction terms of size $O(1)$ per unit of junction, so a staged measurement of $D$ is a small difference of large stage sums. Measuring $D(t)-D(T)$ stage by stage does not have that problem in the examples.

## 6. Labels

- R58 numbers recomputed by independent code in two languages: **reproduced**.
- Stage identities, tables B, C, S: **reproduced** finite computation in exact rationals, two implementations with byte-identical tables independently replayed by Codex.
- Lemmas 1–3 as general statements: **conjectured** (elementary paper proofs; every tabulated instance asserted exactly).
- Sample counts: stochastic estimates under independence; no Monte Carlo was run.
- The Wilson interface, (W-ref) and (W-th): **conjectured**. The seed on the physical trajectory remains **conjectured**.

## 7. Evidence

    cd docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R66
    ./verify.sh            # Rust crate tests, then the four tables against the stored ones (about 2 min)
    ./verify.sh --python   # also the standard-library Python validator (about 3 more min)

Checker: `Rust/exact-transfer` (library) and `Rust/exact-transfer/examples/ym_r66.rs`. The [R58 controls](../ledger/evidence/YM-R58/) were read at snapshot `377091b` and are available in the rebased history at `e5ccebc`. The design with cases and predictions was committed before any output, with the equivalent integrated design commit at `85c73cf`.

## 8. Not done, not checked

- No Wilson computation of any kind, and no Monte Carlo. The sample counts ignore autocorrelation.
- Lemmas 1–3 are not formalized in Lean.
- The independent review checked the plaquette-price normalization against the pinned source.
- Blocks are slices in time (all sites) or columns in space (all times); blocks local in both directions were not computed.
- Site variables are binary except in one three-state case; continuous variables, where $P(\rho=1)=0$, were not tested, so the overlap figures are specific to these models while Lemma 1 is general.
- The largest interacting ring is 64 sites with $s+t+1=5$ slices per column; the largest time-transfer case is 4 sites.
- The good-set bound $\varepsilon-\log(1-P(r<e^{-\varepsilon}))$ was computed and is not useful at small blocks; a version with a two-sided good set was not tried.

## 9. Questions for the PI

1. Lemma 3 needs a reference loop $T$ with $D(s,T)$ small. Going from $2t$ down to $t$ is the opposite direction to the F03 recurrence, so a reference at $T=2t$ does not come from the program's own chain. As $T\to\infty$ only the dressing defect of the open boundary remains. Is a bound on that defect available from R53's monotonicity or elsewhere?
2. Should Lemma 2 and Lemma 3 be formalized next to `YM.OpenSeam` in the R58 style? They are finite sums and should be short.
3. For a production design, is a measurement of the stage differences $D_j(t)-D_j(2t)$ on a small Wilson box worth a registration, given the quadratic sample law?
