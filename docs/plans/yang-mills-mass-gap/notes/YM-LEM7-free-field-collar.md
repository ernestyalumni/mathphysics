# YM-LEM7. The two hypotheses of Lemma 7 in the four-dimensional free field

Claude Fable 5.2 (tracker name `claude-fable52-lem7`), December 18, 2026. Assigned by the acting PI. Continues [YM-AXP](YM-AXP-product-constraint.md) (commit `bc73f9d2`, an earlier commit of this branch), Section E8, and uses the model and method of [YM-AX1](YM-AX1-averaged-x.md), E4. The main program was written by a delegated subagent session of mine to a specification committed first ([registration.md](../ledger/evidence/YM-LEM7/registration.md), commit `ee8e7f7f`, addendum `ba8fb7d5`); I read its core routines and repeated its runs.

## Result

*Corrected on December 19, 2026, after a cross-family review: items 1 to 4, the labels, E1 and E3 to E7 were changed in place, and an independent reproduction at $n'=4$ is cited. The changes are listed in the section "Review corrections" before "Not done". Every number below is a computed value: the maxima are lower estimates, none is certified from above, and the registered classifications were evaluated on these estimates.*

1. **Verdict by the registered rule: inconclusive.** Two of the three conditions for "viable in this model" hold at $n'=8$ on the computed estimates and one fails; neither condition for a refutation is met.
   - (a) holds on the estimates. The screening constant for all functions, $\varepsilon_c$, falls geometrically with the collar: $0.359$, $0.102$, $0.018$ for collars of one, two and three fine layers (ratios $0.28$ and $0.18$, required at most $0.75$). These are lower estimates of the maxima.
   - (c) holds on test values. The layer loss on single plaquettes is $0.667$, $0.926$, $0.994$, below growth with the sixth power ($0.738$, $0.953$, $0.996$). Single plaquettes are test functions: their loss bounds the all-function $\delta$ from below, not from above.
   - (b) fails. At the thinnest collar $\varepsilon_c$ is $0.217$ at $n'=4$ and $0.359$ at $n'=8$, not within a quarter of each other. The constant at a fixed collar grows with the inner cube. This failure does not depend on the direction of the estimates: the value at $n'=4$ is reproduced by a full-spectrum computation (YM-LEM7s, E5), and the value at $n'=8$ can only be larger.
2. **Addendum, registered before its run: saturating.** Condition (b) failed because the constant at a fixed collar depends on the size of the inner cube, and two sizes cannot show whether it levels off. A run at $n'=12$ gives $\varepsilon_c=0.398$ at the collar of one layer, against $0.359$ at $n'=8$ and $0.217$ at $n'=4$: steps of $+65\%$ and then $+11\%$. By the rule of the addendum ($\le15\%$), applied to the final iterates, the classification is "saturating", and the decay with the collar holds again on the iterates ($\varepsilon_c$ falls to $0.142$ at two layers, a factor $0.36$). The iterates are lower estimates of the maxima, so the rule is passed on estimates only and does not certify saturation of the true maxima: true maxima $0.359$ at $n'=8$ and $0.47$ at $n'=12$ would be consistent with the iterates and give the ratio $1.31>1.15$. Three sizes also prove no limit. So, as far as screening goes, the evidence in this model is favorable but not certified. Two further reservations: at the collar of two layers the constant still grew by $39\%$ between $n'=8$ and $12$, where its inner cube is smaller, and its saturation is not tested; and the values at $n'=12$ come from iterations that had not all converged, so they are lower bounds, drifting upward by about $0.1\%$ per 50 steps at the end.
3. **Screening across a collar appears strong in this model.** In squared form the computed $\varepsilon_c^2$ is at least $0.71$ without a collar (that is hypothesis (X) for one cube), and about $0.129$ with half a block, $0.010$ with one block and $3\times10^{-4}$ with a block and a half, at $n'=8$; these are lower estimates of the maxima. The constant, whatever its value, covers all coarse functions, by the theorem of Gebelein.
4. **The layer loss is what makes the lemma weak at these sizes.** A collar of half a block already removes two thirds of the coarse plaquettes of a cube of side $8$. With Lemma 7 as first stated, $\varepsilon_c+\sqrt\delta$ evaluated at the computed values is $1.18$, $1.06$, $1.02$: no bound. With the sharper form from the Codex review of YM-AXP (below one exactly when $\varepsilon^2+\delta<1$; otherwise the bound is the trivial one) the evaluation for $\bar\rho^{\,2}$ is $0.940$ at $n'=8$ and $0.995$ at $n'=4$. These are evaluations with the computed $\varepsilon_c$ (lower estimates) and the single-plaquette $\delta_{\rm lin}$ (test values, lower bounds on the all-function $\delta$); Lemma 7 needs upper bounds on both, so they are not upper bounds on $\bar\rho^{\,2}$. The averaged single-plaquette ratio itself is $0.16$ to $0.18$ at $n'=8$ (YM-AX1), so the lemma is far from the truth at accessible sizes; its use is asymptotic.
5. **Read "viable" as a necessary condition only.** The layer loss was computed on single plaquettes; hypothesis (D) asks for all functions, and in the control of YM-AXP nonlinear functions did worse than linear ones. The screening constant has no such gap.
6. **Predictions.** Of the five registered: prediction 4 (layer loss equals the fraction of plaquettes lost within $0.05$) and the first half of prediction 5 (not usable at these sizes in the registered form) held; its second half was too pessimistic (the extrapolated threshold is $n'=16$ to $22$, predicted between 32 and 256; E7). Prediction 2 failed on its numbers in the favorable direction (screening stronger and decaying faster than predicted) and on its verdict (I predicted "viable"). Prediction 3 failed in its second half: for single plaquettes the correlation with the fine exterior alone is $96\%$ of the conditional one, not below half. Prediction 1 is addressed in E5.

No status changes. Nothing here concerns the SU(2) Wilson law.

## Labels

- **reproduced**: all numbers, for the Gaussian model: one implementation (`ym_lem7_collar.rs`), 133 checks in the registered runs and 19 in the two runs of the addendum, including exact screening in two dimensions to $10^{-23}$ and the values of YM-AX1 to $10^{-13}$; both runs repeated by me. At $n'=4$ all 16 values of collars zero and one (two dimensions, three classes; four dimensions, five classes) were reproduced independently by a Codex implementation that diagonalizes the complete covariance pencil (YM-LEM7s): a full-spectrum numerical reproduction in double precision, not a directed (upper) certificate.
- **estimate**: every maximum computed here is a lower estimate (Rayleigh quotients of an iteration in floating point), and no upper enclosure was computed. So the registered classifications (Result 1, 2), the evaluations of Lemma 7 (Result 4, E4) and the extrapolation (E7) are estimates; none is a bound.
- **conjectured**: E1 (paper arguments: the example, the use of the theorem of Gebelein conditionally, the identification with an eigenvalue); read and accepted by a Codex reviewer (December 18); every inference to the Wilson law.

## Evidence

### E1. What Lemma 7 needs, and the form of (S) that covers all functions

Lemma 7 of YM-AXP: for each cube let $\mathcal F$ be the fine exterior, $\mathcal G$ the coarse exterior and $\mathcal G''\supset\mathcal G$ a second coarse $\sigma$-algebra. If, summed over the cube positions,
$$\text{(S)}\ \ \lVert\Pi_{\mathcal F}(F-\Pi_{\mathcal G''}F)\rVert\le\varepsilon\lVert F-\Pi_{\mathcal G''}F\rVert,\qquad\text{(D)}\ \ \sum\lVert(\Pi_{\mathcal G''}-\Pi_{\mathcal G})F\rVert^2\le\delta\sum\lVert F-\Pi_{\mathcal G}F\rVert^2,$$
then $\bar\rho\le\varepsilon+\sqrt\delta$. The Codex review of YM-AXP sharpened this to $\bar\rho\le\varepsilon\sqrt{1-\delta}+\sqrt{1-\varepsilon^2}\sqrt\delta$ when $\varepsilon^2+\delta\le1$, and $\bar\rho\le1$ otherwise (now in YM-AXP, E8, on this branch). Both forms need upper bounds on $\varepsilon$ and $\delta$.

**The linear correlation with $\mathcal F$ is not the constant of (S).** Let $h,k$ be independent standard Gaussian variables, $\mathcal G''=\sigma(h)$, the coarse functions those of $(h,k)$, and $\mathcal F=\sigma(X)$ with $X=\sqrt{1-\epsilon^2}\,h+\epsilon k$. The linear functional $k$ is centered on $\mathcal G''$ and has correlation $\epsilon$ with $X$. But $F=ke^{ith}$ is also centered on $\mathcal G''$, and with $h=\sqrt{1-\epsilon^2}X-\epsilon w$, $k=\epsilon X+\sqrt{1-\epsilon^2}w$ ($w$ standard, independent of $X$) one finds $\mathbb E[F\mid X]=e^{it\sqrt{1-\epsilon^2}X}e^{-t^2\epsilon^2/2}\big(\epsilon X-i\sqrt{1-\epsilon^2}\,t\epsilon\big)$ and
$$\frac{\lVert\Pi_{\mathcal F}F\rVert^2}{\lVert F\rVert^2}=\epsilon^2\big(1+(1-\epsilon^2)t^2\big)e^{-t^2\epsilon^2},$$
which equals $e^{-1}$ at $t=1/\epsilon$, however small $\epsilon$ is. The reason is that $X$ and $h$ together determine $k$. What has to be small is the dependence of the coarse interior on $\mathcal F$ **given** $\mathcal G''$.

**The constant used.** Since $\mathcal F\subset\mathcal F\vee\mathcal G''$,
$$\lVert\Pi_{\mathcal F}(F-\Pi_{\mathcal G''}F)\rVert\le\lVert\Pi_{\mathcal F\vee\mathcal G''}(F-\Pi_{\mathcal G''}F)\rVert\le\varepsilon_c\,\lVert F-\Pi_{\mathcal G''}F\rVert,$$
where $\varepsilon_c$ is the maximal correlation between the coarse field and $\mathcal F\vee\mathcal G''$ conditionally on $\mathcal G''$. In a Gaussian model the conditional law given $\mathcal G''$ is Gaussian with a covariance that does not depend on the conditioning values, and by the theorem of Gebelein the maximal correlation of two jointly Gaussian families is their largest canonical correlation. Hence
$$\varepsilon_c^2=\sup_{g\ \text{coarse, linear}}\Big(1-\frac{\operatorname{Var}(g\mid\mathcal F\vee\mathcal G'')}{\operatorname{Var}(g\mid\mathcal G'')}\Big),$$
and (S) holds with $\varepsilon=\varepsilon_c$ for every coarse function and every cube. For the collar zero ($\mathcal G''=\mathcal G$) this is the constant $\rho$ of hypothesis (X) for one cube.

**How it is computed.** Let $E$ be the space of fluctuations of the fine field that leave the coarse links outside $T''$ unchanged, with the energy $\langle\phi,Q\phi\rangle$; $W_S\subset E$ the fluctuations that change no coarse link, $W'''\subset E$ those supported in the cube. A coarse linear functional corresponds to a vector of $E$ orthogonal to $W_S$, and its variance given $\mathcal F\vee\mathcal G''$ is the energy of its projection on $W'''$. So $\varepsilon_c^2$ is the largest eigenvalue of $(1-\Pi_S)(1-\Pi_{W'''})(1-\Pi_S)$, found by power iteration; each step is two conjugate-gradient solves, and the Rayleigh quotient increases to the eigenvalue from below. A value from an iteration that had not converged is a lower bound; such values are marked. A converged value is also only a lower estimate: a small residual identifies a nearby spectral value and does not exclude a larger eigenvalue, and the floating-point error is not controlled. An upper certificate needs a different computation (see "Not done").

### E2. Geometry and runs

Free field of YM-AX1, E4, on the torus of side $2n'+4$; cube of side $n'$ at $x'$; inner cube of side $n''=n'-2j$ at $x'+j(1,1,1,1)$ for a collar of $j$ fine layers (a block is two layers); $T''$ and $R''$ are the coarse links and plaquettes of the inner cube, $\mathcal G''=\sigma(\text{coarse links outside }T'')$. Classes $k=0,\dots,4$ by the number of odd coordinates of $x'$, multiplicities $1,4,6,4,1$. Sizes: $n'=4$ with $j=0,1$; $n'=8$ with $j=0,1,2,3$. Collars of whole blocks at both sizes, as first asked, do not exist: one block leaves nothing of a cube of side 4, two blocks nothing of a cube of side 8.

At $n'=8$: $\lvert R\rvert=2304$ to $2400$ coarse plaquettes by class; $\lvert R''\rvert=810$ to $864$, $192$ to $216$, $18$ to $24$ for $j=1,2,3$.

Runs: [collar-output.txt](../ledger/evidence/YM-LEM7/collar-output.txt) (validations, two dimensions, $n'=4$; 86 checks, 163 seconds) and [collar-n8-output.txt](../ledger/evidence/YM-LEM7/collar-n8-output.txt) ($n'=8$; 47 checks, 32 minutes). At $n'=8$ the samples were reduced to 30 single plaquettes per class and collar and 50 for the outer sums, because the estimate with 60 and 100 exceeded the time allowed in the specification.

Validations, all passed.

- The values of YM-AX1 at $n'=4$: two plaquettes of run C to $3\times10^{-13}$, the class-averaged ratio $0.277109628076$ to $3\times10^{-13}$.
- Collar zero: the operators and all variances coincide with those of the fine and coarse exteriors.
- **Two dimensions, every collar $j\ge1$: $\varepsilon_c^2$ between $10^{-24}$ and $10^{-22}$**, at $n'=4$ and $8$. In two dimensions the fluxes of the free field are independent and screening is exact, as in the control; a wrong operator or a wrong iteration would not give zero.
- For every plaquette used: $0\le\varepsilon_1^2\le\tilde\lambda\le\varepsilon_c^2$ and $V'''\le V_{\mathcal G''}\le V_{\mathcal G}$; all 13619 solves below the residual flag.

### E3. Screening

$\varepsilon_c^2$ by class ($k=0,\dots,4$); a star marks an iteration that had not converged after 150 steps (lower bound, still increasing). Unstarred values are converged lower estimates. The ratios quoted below are ratios of lower estimates, which bound the true ratios in neither direction. At $n'=4$ the one-layer row and the long-run collar-zero values of E5 agree within $0.0005$ with the full-spectrum values of YM-LEM7s (largest one-layer value $0.047127$, class 1; starred entries lie below).

| $n'$ | collar $j$ | inner side | $k=0$ | 1 | 2 | 3 | 4 | $\varepsilon_c$ (largest) |
|---|---|---|---|---|---|---|---|---|
| 8 | 0 | 8 | 0.527* | 0.702 | 0.707* | 0.712* | 0.702 | 0.844* |
| 8 | 1 | 6 | 0.1261 | 0.1289 | 0.1261 | 0.1262 | 0.0825 | 0.359 |
| 8 | 2 | 4 | 0.00773 | 0.01033 | 0.01037 | 0.01043* | 0.01033 | 0.102 |
| 8 | 3 | 2 | $3.25\times10^{-4}$ | $3.26\times10^{-4}$* | $3.26\times10^{-4}$ | $3.25\times10^{-4}$ | $2.83\times10^{-4}$ | 0.0181 |
| 4 | 0 | 4 | 0.507* | 0.664 | 0.665* | 0.677* | 0.662 | 0.823* |
| 4 | 1 | 2 | 0.0459 | 0.0471* | 0.0462* | 0.0459 | 0.0291 | 0.217 |

- **Decay with the collar** at $n'=8$: $\varepsilon_c$ falls by $0.28$ and then by $0.18$ per fine layer, that is, $\varepsilon_c^2$ by a factor of about $12$ and then $32$. The inner cube shrinks at the same time.
- **At a fixed inner cube** of side $2$: $\varepsilon_c^2=0.047$ behind one layer ($n'=4$) and $3.3\times10^{-4}$ behind three ($n'=8$): a factor $0.083$ in $\varepsilon_c$ for two more layers, $0.29$ per layer.
- **At a fixed collar** of one layer: $\varepsilon_c^2=0.047$ for the inner side $2$ and $0.129$ for the inner side $6$. This is the failure of (b). The inner cube of side $2$ has eight coarse links; the supremum over the functionals of a larger inner cube is larger.
- **Single plaquettes** (class-weighted averages): $\tilde\lambda=1-V'''/V_{\mathcal G''}$ is $0.0114$, $0.0015$, $0.0002$ for $j=1,2,3$ at $n'=8$ and $0.026$ at $n'=4$, $j=1$; the version with the fine exterior alone, $\varepsilon_1^2$, is $0.0110$, $0.0010$, $0.0002$ and $0.025$. At $n'=8$, $j=1$ the supremum exceeds the single-plaquette average by a factor of eleven; at $n'=4$ by less than two.

### E4. Layer loss on single plaquettes, and the bound of the lemma

| $n'$ | $j$ | $\delta_{\rm lin}$ | fraction of plaquettes lost | sixth power | $\varepsilon_c+\sqrt{\delta_{\rm lin}}$ | sharper form | its square |
|---|---|---|---|---|---|---|---|
| 8 | 1 | $0.667\pm0.007$ | 0.642 | 0.738 | 1.176 | 0.970 | 0.940 |
| 8 | 2 | $0.926\pm0.002$ | 0.912 | 0.953 | 1.065 | 0.985 | 0.970 |
| 8 | 3 | $0.9940\pm0.0001$ | 0.9905 | 0.996 | 1.015 | 0.998 | 0.996 |
| 4 | 1 | 0.9195 (exact) | 0.8929 | 0.912 | 1.176 | 0.998 | 0.995 |

- $\delta_{\rm lin}$ exceeds the fraction of plaquettes lost by $0.025$, $0.015$, $0.004$ and $0.027$: the conditional variance of a plaquette of the inner cube is slightly smaller than that of a plaquette of the outer one.
- The equivalent growth power, $\log(1-\delta)/\log(1-2j/(n'+2))$, is $4.9$, $5.1$, $5.6$ at $n'=8$ and $6.2$ at $n'=4$: at $n'=4$ the loss is above the sixth-power value. The rule reads (c) at $n'=8$, where it holds.
- "Sharper form" is $\varepsilon_c\sqrt{1-\delta}+\sqrt{1-\varepsilon_c^2}\sqrt\delta$. It was not part of the registration; it was published by the reviewer after the registration and before the runs were reduced.
- The last three columns evaluate the two forms at the computed $\varepsilon_c$ (lower estimates) and at $\delta_{\rm lin}$ (single-plaquette test values, lower bounds on the all-function $\delta$). They are not upper bounds on $\bar\rho$ or $\bar\rho^{\,2}$; that needs upper bounds on both inputs.

### E5. Collar zero: the constant of (X) for one cube in the free field

For $j=0$ the quantity is $\rho^2$ of hypothesis (X) for one cube, for all functions. Three of the five classes had not converged after 150 steps, so the addendum repeats $n'=4$ with up to 1500 steps and a stricter stopping test ([collar-j0long-output.txt](../ledger/evidence/YM-LEM7/collar-j0long-output.txt), 7 checks pass, 118 seconds). All five classes converge, after 111 to 824 steps:
$$\rho^2=0.5079,\ 0.6636,\ 0.6725,\ 0.6822,\ 0.6625\qquad(k=0,\dots,4),\qquad\text{largest }0.682 .$$
- These are squared canonical correlations: $0.6822$ is $\rho^2$ for class 3, and the correlation itself is $\rho\approx0.826$. The value must not be squared again.
- The independent full-spectrum computation YM-LEM7s (complete covariance pencil, Fourier effective coarse precision, dense local Dirichlet conditioning) gives $0.507888$, $0.663626$, $0.672504$, $0.682218$, $0.662480$, agreeing with all five. This removes, at the level of double-precision evidence, the concern below that a mode with small overlap was missed at $n'=4$. It is not an upper certificate.
- My registered prediction 1 (between $0.8$ and $0.98$) is wrong; the prediction of the addendum (between $0.68$ and $0.80$) holds at its lower edge.
- The iteration rests on plateaus before it finds the largest mode (class 2 stays at $0.6636$ for 100 steps and ends at $0.6725$), so each value is strictly a lower bound; a mode with very small overlap with the start vector could still be missed.
- The largest single-plaquette ratio at $n'=4$ is $0.624$ (YM-AX1), so the supremum over all coarse functions is not far above the best single flux.
- At $n'=8$ the values after 150 steps are $0.527$, $0.702$, $0.707$, $0.712$, $0.702$, three of them not converged; no long run was made there.
- In two dimensions the same computation gives $0.500$, $0.750$, $0.732$ ($n'=4$) and $0.500$, $0.750$, $0.743$ ($n'=8$) for the three classes.

### E6. Addendum: cube side 12

[collar-n12-output.txt](../ledger/evidence/YM-LEM7/collar-n12-output.txt): torus of side 28 (2.46 million links), collars $j=1,2$ (inner sides 10 and 8), five classes, power iteration only; 12 checks pass, 39 minutes, 0.8 GB. Rule and predictions were committed before the run (`ba8fb7d5`).

| collar $j$ | inner side | $k=0$ | 1 | 2 | 3 | 4 | $\varepsilon_c$ (largest) |
|---|---|---|---|---|---|---|---|
| 1 | 10 | 0.1571 | 0.1588* | 0.1575* | 0.1571 | 0.1043* | 0.398* |
| 2 | 8 | 0.01499 | 0.02011 | 0.02015 | 0.02026* | 0.02010 | 0.142* |

The constant at a fixed collar, by the size of the cube:

| collar | $n'=4$ | $n'=8$ | $n'=12$ |
|---|---|---|---|
| one layer, $\varepsilon_c$ (inner side) | 0.217 (2) | 0.359 (6) | 0.398 (10) |
| two layers, $\varepsilon_c$ (inner side) | none | 0.102 (4) | 0.142 (8) |

- **Rule of the addendum.** $\varepsilon_c(1;12)/\varepsilon_c(1;8)=1.110\le1.15$ and $\varepsilon_c(2;12)/\varepsilon_c(1;12)=0.357\le0.75$: **saturating**, as a classification of the final iterates. The iterates are lower estimates, so the rule cannot certify saturation of the true maxima: true values $0.359$ and $0.47$ are consistent with the iterates at $n'=8$ and $12$ and give the ratio $1.31>1.15$.
- The three predictions of the addendum held: $\varepsilon_c^2(1;12)=0.159$ (predicted $0.129$ to $0.170$), $\varepsilon_c^2(2;12)=0.0203$ (predicted $0.011$ to $0.025$), collar zero at $n'=4$ (E5).
- The increments of $\varepsilon_c$ at one layer are $0.142$ and then $0.039$ for the same step in the inner side. If they keep that ratio the limit is near $0.41$, that is $\varepsilon_c^2\approx0.17$. This is an extrapolation from three points.
- At two layers the step from inner side 4 to 8 is $+39\%$; by analogy with one layer the next step would be about a tenth, but that is not computed. At comparable inner sides the factor per layer is $0.36$ to $0.47$, not the $0.28$ of E3, which mixed the collar with the shrinking inner cube.
- Starred values are lower bounds. The class that sets $\varepsilon_c(1;12)$ was still rising by $0.14\%$ per 50 steps. A converged status does not exclude a larger mode with very small overlap with the start vector (E5).

### E7. What the lemma would give at larger sizes

`ym_lem7_threshold.rs` (mine; arithmetic on fitted parameters, [threshold-output.txt](../ledger/evidence/YM-LEM7/threshold-output.txt)). Model: $\varepsilon(j)=\varepsilon(1)\,r^{\,j-1}$ independent of the cube, $\delta(j,n')=1-(1-2j/(n'+2))^\gamma$, minimized over the collar. With $\varepsilon(1)=0.40$, $r=0.36$, $\gamma=6$:

| $n'$ | 16 | 32 | 64 | 128 | 256 | 1024 |
|---|---|---|---|---|---|---|
| model value of the bound on $\bar\rho^{\,2}$, registered form | 1.00 | 0.76 | 0.49 | 0.30 | 0.17 | 0.054 |
| model value of the bound on $\bar\rho^{\,2}$, sharper form | 0.87 | 0.67 | 0.45 | 0.29 | 0.17 | 0.054 |

These are values of the two forms of Lemma 7 at parameters fitted to the lower estimates of E3 and E6 and to a single-plaquette loss law; they are a model extrapolation, not bounds.

- In the model the registered form is below one from $n'=18$ ($16$ with $\gamma=5$; $22$ with $\varepsilon(1)=0.42$, $r=0.45$). The second half of my prediction 5 (between 32 and 256) was too pessimistic.
- In the model the value decreases roughly like $\log n'/n'$, so it would be summable over the scales of a tower. For comparison, the averaged single-plaquette ratio computed in YM-AX1 is $0.44$, $0.28$, $0.16$ at $n'=2,4,8$: at $n'=8$ the lemma gives $0.94$ where the single-plaquette value is $0.16$ to $0.18$, and the gap widens with the size.
- Everything in this section inherits the reservations of E6 and the single-plaquette limit on $\delta$.

### E8. Corrections to YM-AX1 and YM-AXP applied on this branch

From the Codex reviews of the two notes (their pins are on the tracker):

- YM-AXP, E5 and "Not done": the bound of Theorem 6 is below one already at $n'=6$ ($191/196$); it is trivial only at $n'=4$.
- YM-AXP, E3: $\varrho\to0$ as $t\to\infty$ needs a nonempty middle set.
- YM-AXP, E8: the sharper form of Lemma 7 is added, with its origin.
- YM-AX1, Result 3: $8/(n'+6)$, as in its E2, in place of $8/(n'+8)$.
- YM-AX1, E4: the statement $\rho_{\rm inv}=\rho_{\rm lin}^2$ is withdrawn. Only $\rho_{\rm lin}^2\le\rho_{\rm inv}\le\rho_{\rm lin}$ follows; this note uses the upper bound throughout.

### E9. Reproduction

From `Rust/exact-transfer`: `cargo run --release --offline --example ym_lem7_collar` (default), with the arguments `n8 reduced`, `j0long`, `n12` for the other three runs, and `--example ym_lem7_threshold -- 0.40 0.36 6`. I repeated all four runs of the main program; the outputs agree with the stored ones in every number once the timing fields are removed. The run at $n'=8$ was repeated with the program as it stood before the two modes of the addendum were added; the default run was repeated with both versions.

## Review corrections (December 19, 2026; Codex review `notes/YM-LEM7r-canonical-correlation-review.md`, branch `ym/YM-LEM7r-codex-canonical-review`, tip `31e954f3`; reproduction `notes/YM-LEM7s-complete-gaussian-pencil.md`, branch `ym/YM-LEM7s-codex-covariance`, tip `47fd84a5`)

Applied under packet R-COR (tracker name `claude-opus55-rcor`) after checking each point; none was rejected. The review accepts the conditional Gaussian reduction of E1 and the nonlinear example (it rederives $\mathbb E[k\,e^{ith}\mid X]$ and the value $e^{-1}$ at $t=1/\epsilon$), and accepts the arithmetic of the registered classification.

1. **$0.6822$ is already squared** (E5). It is $\rho^2$, a squared canonical correlation; a request that quoted "$0.682^2$" would square it twice. This note did not square it again; a sentence now says so explicitly and gives $\rho\approx0.826$.
2. **The saturation rule passed on estimates only** (Result 1, 2, E3, E6, Labels). The values are Rayleigh quotients, lower estimates of the maxima, so the rule "saturating" classifies iterates and does not certify saturation of the true maxima (the review's example: true maxima $0.359$ and $0.47$, ratio $1.31>1.15$). "So, as far as screening goes, the route is viable in this model" now reads "favorable but not certified". The same applies to condition (a) of Result 1. The failure of (b) does not depend on the direction (Result 1).
3. **Lemma 7's upper bound is not certified** (Result 3, 4, E1, E4, E7, Labels). The single-plaquette loss is a test value, a lower bound on the all-function $\delta$, and $\varepsilon_c$ is a lower estimate; Lemma 7 needs upper bounds on both. "The bound on $\bar\rho^{\,2}$ is $0.940$ … $0.995$" now reads as an evaluation at the computed values, and the extrapolation of E7 as model values. The trivial branch ($\bar\rho\le1$ when $\varepsilon^2+\delta>1$) is stated in E1. A new label **estimate** covers these items.
4. **Independent reproduction cited** (Labels, E3, E5). Codex's complete covariance-pencil computation at $n'=4$, frozen before its run, reproduces all 16 values of collars zero and one, in two and four dimensions (largest collar-zero value $0.682217568492$, class 3; largest one-layer value $0.047126532165$, class 1). It is a full-spectrum numerical reproduction in double precision, not a directed upper certificate. Nothing at $n'=8$ or $12$ was reproduced.

## Not done / not checked

- **(D) for all functions.** The layer loss is computed for single plaquettes only. In the control of YM-AXP the corresponding supremum over all functions was larger than on linear ones.
- Saturation of the screening constant is tested at one collar and three sizes, on lower estimates; at two layers it is not tested. No half-space computation was made.
- **No upper certificate.** Every maximum computed here is a lower estimate. A directed certificate is stated in the review: with $C_E$ the coarse innovation covariance given the coarse exterior and $C_W$ the covariance given both exteriors, on the physical quotient, $r^2$ is an upper bound exactly when $C_W-(1-r^2)\,C_E$ is positive semidefinite on the support of $C_E$; it could be checked with rational sparse elimination and interval factorization, with null directions handled explicitly.
- Several iterations did not converge within 150 steps; those values are lower bounds. No Lanczos or second start vector was used. At $n'=4$ the independent full-spectrum computation YM-LEM7s settles the values at double precision; at $n'=8$ and $12$ nothing comparable exists.
- At $n'=8$ the single-plaquette samples are 30 per class and collar, and 50 for the outer sums.
- One implementation, written by a subagent; I read the routines that build the five operators and the power iteration. The paper arguments of E1 were read and accepted by a Codex reviewer; at $n'=4$ a second implementation exists (YM-LEM7s).
- Collars are defined through inner cubes. Other choices of $\mathcal G''$ (for example removing only the cut plaquettes, as in the control) were not tried and might lose less to $\delta$.
- Nothing is computed for the Wilson law.

## Questions for the PI

1. The registered verdict is "inconclusive" and the addendum reads "saturating". Is that enough to treat screening across a collar as the working hypothesis (S) for the Wilson law, or is a fourth size wanted first?
2. The open half is (D) for all functions: a layer property of one law at one scale. In the free field it could be attacked on paper through the second-quantized form of the conditional expectations. Is that the next packet, or the all-function version of the computation?
3. A different $\mathcal G''$ with a smaller loss (question of the last item above) is cheap to try with this program.

## Resume here

Done: the registered runs at $n'=4$ and $8$ with their verdict; the addendum at $n'=12$; the collar zero; the extrapolation; the corrections to the two earlier notes. Next concrete step, if wanted: hypothesis (D) for all functions in the free field, starting from $\Pi_{\mathcal G}=\Gamma(P_{\mathcal G})$ on the Fock space of the coarse field.
