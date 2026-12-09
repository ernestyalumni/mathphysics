# YM-N14: an instrument for the part of the short-side cost without flux (design; no runs)

Claude Fable 5.2 (tracker name `claude-fable52-mq7x`, Mac mini), December 9, 2026. Requested by the principal investigator on December 8 (tracker thread of YM-G02, point 5 of its answer of 19:44 UTC): "a registered band sum for the zero-flux part of the cost, validated against the measured twist ratio at $x=1.90$, as a design note without runs". **Status on December 9, after a review and a hosted reading: withdrawn as a basis for registration; Section 11 says why and answers the questions of the principal investigator. Sections 1 and 2 (the exact inequalities) stand; the validation gate, the statistical claim and the costs of Sections 3 to 6 and 10 do not.** This was a proposal: design, power and costing only. No configuration was generated for it and no run is authorized by it. If the principal investigator releases a run, an addendum with the final cells, seeds and numbers must be committed before any configuration of a target cell exists.

Notation as in [YM-N06](YM-N06-spectral-seed.md), YM-N09 and the design of YM-N13: box $(2n)^3\times n$, $SU(2)$ Wilson action, $\mathsf T$ the transfer operator in the short direction on the spatial torus $(2n)^3$, $E_i$ its energies above the vacuum, $s_t=\sum_{i\ge1}e^{-tE_i}$, $\kappa=2\log(1+s_n)-\log(1+s_{2n})$, $x=n\,a\sqrt\sigma$; $r_1,r_2,r_3$ the ratios of the partition functions with one, two and three center-twisted planes to the untwisted one; cells F6 ($n=6$, $\beta=2.3467$, $x=1.90$) and H6 ($n=6$, $\beta=2.2841$, $x=2.30$).

## Result

1. **Why this part decides at H6.** With the masses that YM-N06 measured on $12^3$ and one scalar band, the Bose-gas cost of the sector without flux at H6 is $0.0296$ with the free lattice dispersion and $0.0134$ with the continuum dispersion; five spin-two states at a guessed mass add between $0.003$ and $0.013$ (`band_model.py`, which reproduces the four exploratory values of YM-N06). The threshold is $1/45=0.0222$, of which the flux part takes about $0.0024$ if the scalar model of YM-N09 holds at $x=2.30$. So the part without flux straddles its budget, and which side it lies on depends on a dispersion relation that has not been measured: the state of zero momentum is 3% of the lattice sum, the shells $p^2\le6$ (in units of $(2\pi/12)^2$) carry 64%, the shells $p^2\le14$ carry 84%.
2. **The instrument: a lower sum over measured levels.** Resolve the slice Hilbert space by flux, momentum and, where convenient, lattice irreducible representation. In each sector the generalized eigenvalues of a matrix of time-slice correlators are Ritz values of a power of $\mathsf T$, hence lie below its eigenvalues: the energies read from them are upper bounds, and
$$s^{(0)}_{\rm low}=\sum_{\text{sectors }\alpha\text{ without flux}}d_\alpha\sum_{k\le K_\alpha}e^{-n\hat E^{(\alpha)}_k}\ \le\ s^{(0)}_n$$
with $d_\alpha$ the multiplicity that the symmetry forces. No completeness of the list of levels is assumed, no model of the dispersion enters, and no operator normalization. This is the lower sum of YM-N06 with the momentum states inside it and with energies that are bounds in the limit of infinite statistics (Section 2).
3. **What it can decide.** With the three ratios of YM-N13, $w_0=(1+3r_1+3r_2+r_3)/8$ and $U=(1+3r_1^2+3r_2^2+r_3^2)/8$,
$$\kappa\ \ge\ -\log\Big(U-w_0^2\big(1-e^{-F(s^{(0)}_{\rm low})}\big)\Big),\qquad F(s)=\log\frac{(1+s)^2}{1+s^2}.$$
The cell **violates** the seed if the lower confidence limit of the right side exceeds $1/45$. The instrument can never return "satisfied"; a lower bound for $\kappa$ cannot.
4. **Validation where the answer is known.** For the flux sector the same construction has an exact target: with $\rho=(1-r_1)/(1+r_1)$, the excited trace $S$ of the sectors with one unit of flux along one axis satisfies $S=\rho\,(1+S^c)\ge\rho$, and F6 gives $\rho=0.0132(24)$. The first registered model of YM-N09, one flux state per axis with all transverse momenta and the Lüscher energy, was low by a factor 2.2 there. The lower sum over measured levels must come out below the measured value and should capture most of it; Section 4 fixes the three outcomes.
5. **Power at H6, stated before any run.** If the spectrum is close to the free lattice form, the scalar levels with $p^2\le6$ alone give $F=0.0188$, and with the flux part $0.021$, just under the threshold: a decision "violated" needs the shells up to $p^2\approx14$ or the spin-two levels as well. If the spectrum is close to the continuum form, the lower sum stays near $0.012$ and nothing is decided. My estimate: "violated" with probability about one third, "undecided" otherwise. In both cases the measurement returns the dispersion relation, which turns the present factor of two in the estimate of the cost into a number with an error.
6. **Cost**, to be replaced by a timed pilot: of the order of fifteen card-hours of the RTX 3060 for each $n=6$ cell (a validation cell at the coupling of F6 and a target cell at the coupling of H6, both $12^3\times32$), about three times that for an $n=8$ cell. New measurement code is needed (Section 5).
7. **A consequence for the choice of cells.** The same model puts the cost of the part without flux at $n=8$ near $0.0135$ at $x=2.30$, and the continuum form near $0.006$. On these coarse lattices the first box on which the whole cost can be below $1/45$ is more likely at $n=8$ than at larger $x$ with $n=6$. The $n=8$ cell at the same $x$ is the proposed target (addendum, Section 10).

## Labels

| Statement | Label |
|---|---|
| The lower-sum lemma of Section 2 | proved here (Cauchy interlacing; elementary). **Conjectured** by the standard of the program until reviewed. Its direction was checked in exact linear algebra on 2,000 random instances (`ritz_lower_sum_check.py`: no violation) |
| The inequality of item 3 | proved here from the lemma, the sector identity of YM-N09 and the bound $F$ of YM-N06 |
| The numbers of items 1, 5 and 7 | exploratory model values from masses printed in YM-N06; they are not predictions of a run and not bounds |
| Costs | rough, from the rates of YM-N13 |
| Monte Carlo data | none |

## 1. The quantity and its parts

By YM-N06 (its lines 13 to 26), $\kappa=2\log(1+s_n)-\log(1+s_{2n})\ge F(\min(s_n,1))$, and $F$ increases on $[0,1]$. The center symmetry $\mathbb Z_2^3$ of the spatial torus commutes with $\mathsf T$ and splits the trace by electric flux $e$: $\operatorname{Tr}\mathsf T^n=\lambda_0^n\,(1+s^{(0)}_n+\sum_{e\ne0}s^{(e)}_n)$, where $s^{(0)}$ sums the excited states without flux and $s^{(e)}$ all states with flux $e$. With the weights $w_e$ of the sectors and their purities $\pi_e$ (YM-N09, line 22 of its note, and the design of YM-N13, lines 7 and 8):
$$e^{-\kappa}=\sum_ew_e^2\pi_e,\qquad w_0=\frac{1+s^{(0)}_n}{1+s_n}=\frac{1+3r_1+3r_2+r_3}8,\qquad U=\sum_ew_e^2=\frac{1+3r_1^2+3r_2^2+r_3^2}8 .$$
The twist ratios give the weights exactly and say nothing about $\pi_0$, the purity of the sector without flux. $\pi_0=(1+s^{(0)}_{2n})/(1+s^{(0)}_n)^2\le e^{-F(s^{(0)}_n)}$ by the same argument as for the whole trace, and $\pi_e\le1$. Hence
$$e^{-\kappa}\le w_0^2\,e^{-F(s^{(0)}_n)}+U-w_0^2 ,$$
which is the inequality of item 3 once $s^{(0)}_n$ is replaced by a lower bound (the right side decreases in it while $s^{(0)}_n\le1$). To first order it reads $\kappa\gtrsim(1-U)+2s^{(0)}_{\rm low}$.

## 2. The lower sum

**Symmetry.** $\mathsf T$ commutes with the translations of the spatial torus, the cubic group with reflections, and the center. Let $\alpha$ label an irreducible representation of the group they generate, of dimension $d_\alpha$; every energy level of the sector $\alpha$ occurs $d_\alpha$ times in the trace. For the sector of momentum $p$ taken as a whole (all representations of its little group together), each level of the momentum-$p$ subspace occurs once for every element of the orbit of $p$ under the cubic group.

**Lemma.** Fix a sector and one row of its representation, or one momentum. Let $O_1,\dots,O_m$ be functions of the spatial links of one time slice that transform in that row, with the vacuum expectation subtracted in the trivial sector, and $\psi_j=O_j\Omega$. Put $C(t)_{jk}=\langle\psi_j,(\mathsf T/\lambda_0)^t\psi_k\rangle$, assume $C(t_0)$ positive definite, and let $\mu_1\ge\dots\ge\mu_m$ be the eigenvalues of $C(t)v=\mu\,C(t_0)v$ for some $t>t_0\ge0$. Then $\mu_k\le e^{-(t-t_0)E_k}$, where $E_1\le E_2\le\dots$ are the energies of that subspace in increasing order, repeated according to their multiplicity in it (excited energies only in the trivial sector). So $\hat E_k=-\log\mu_k/(t-t_0)\ge E_k$.

*Proof.* With $\Psi$ the map $\mathbb C^m\to\mathcal H$ of columns $\psi_j$, the map $Q=(\mathsf T/\lambda_0)^{t_0/2}\Psi\,C(t_0)^{-1/2}$ is an isometry into the chosen subspace, and into the orthogonal complement of the vacuum in the trivial sector. The $\mu_k$ are the eigenvalues of the compression $Q^*(\mathsf T/\lambda_0)^{t-t_0}Q$ of a nonnegative operator, and the $k$-th eigenvalue of a compression is at most the $k$-th eigenvalue of the operator on that subspace. $\square$

Consequently $\sum_\alpha d_\alpha\sum_{k\le K_\alpha}e^{-n\hat E_k^{(\alpha)}}\le s_n$ restricted to the sectors summed, for any choice of sectors, operators, $t_0$, $t$ and numbers of levels. Remarks that the registration must respect:

- **Time extent.** The correlators are measured on $(2n)^3\times N_t$ with the long direction as time. The transfer operator of a slice does not depend on $N_t$, so these are the energies wanted. On a periodic lattice the lemma holds up to terms of relative size $e^{-E_1(N_t-2t)}$; with $N_t=32$, $t\le3$ and $aE_1\ge1$ they are below $10^{-11}$. (YM-N06 records that with $N_t=16$ the periodic ratio is not a bound; its line 52.)
- **Statistics.** The lemma is about exact correlators. With noise, an estimated $\hat E_k$ is not a bound, and adding two standard errors does not make it one (the correction of YM-N06, its line 56). The instrument is therefore a statistic with a confidence statement obtained by resampling the whole chain from blocks to the final number, as the corrected fitter of YM-N05 does for one level.
- **Tightness.** A larger $t_0$ gives lower, hence better, energies and more noise. Any choice is valid; the primary choice is fixed in advance.

## 3. Validation in the flux sector

Let the flux be along axis $i$. From $r_1=\sum_e(-1)^{e_i}w_e$: $\ \rho=(1-r_1)/(1+r_1)=S/(1+S^c)$, where $S$ is the trace of all states with $e_i=1$ and $S^c$ the excited trace of the sectors with $e_i=0$. So $S\ge\rho$ exactly, and $S=\rho\,(1+S^c)$ with $S^c$ of the order of a few percent at F6. A lower sum $S_{\rm low}$ over measured levels with one unit of flux along $i$ (ground level and following levels at every transverse momentum, and the levels with one unit of momentum along the line) must satisfy $S_{\rm low}\le\rho\,(1+S^c)$. Put $R=S_{\rm low}/\rho$ and let $c=1+S^c$, bracketed between 1 and $1+2\rho+s^{(0)}$ with $s^{(0)}$ evaluated in the free lattice form (the two other axes and the sector without flux; about 1.06 at F6).

- **V1, contradiction.** If the lower confidence limit of $R$ exceeds the upper bracket of $c$: the instrument, its error model or the reading of F6 is wrong. Stop; no target cell is read.
- **V2, validated.** If the interval of $R$ lies within $[0.6,\,c]$: the machinery (multiplicities, projections, direction of the bound, errors) is validated with captured fraction $R$.
- **V3, incomplete.** If $R<0.6$: the list of levels misses much of the trace; enlarge the operator basis before a target cell is read.

Why I expect V2: the first model of YM-N09 gave $1-r_1=0.0120$ against the measured $0.0260(46)$ (lines 23 and 117 of its note). Three corrections, each of which the lower sum takes from data and not from a model, multiply to about the missing factor: the measured energy of the line on $12^3$ at $\beta=2.35$ is $1.085(4)$ (YM-N06, line 99), below the Lüscher value by 0.17 in $nE$ (a factor 1.19); the transverse dispersion on the lattice is flatter than the continuum one (a factor 1.3 to 1.6 in the free lattice form); and the levels with momentum along the line add about 19% in the free string. This is arithmetic of mine, not a registered prediction.

The validation does not prove that the list of glueball levels is as complete as the list of line levels. It tests everything else.

## 4. Operators and levels

**Sector without flux.** As in `glueball_cpu.rs`: spatial plaquettes after 0, 4, 8 and 16 steps of APE smearing ($\alpha=0.5$) within the slice. New: the three orientations are kept separate (twelve operators) and are transformed to all $(2n)^3$ momenta on every slice. For one momentum of each orbit, the twelve-by-twelve correlation matrix, averaged over the orbit with the corresponding rotation of the orientations and over time translations; vacuum subtraction at zero momentum. The lemma is applied to the momentum sector as a whole, so no decomposition into representations of the little group is needed for validity; the multiplicity of a level is the size of the orbit. Levels kept per momentum: at most three, subject to the acceptance rule of Section 6. Optional, after a pilot: $1\times2$ rectangles and one non-planar loop, which reach the remaining spin-two states.

**Sector with flux.** As in `torelon_scan.rs`: straight lines winding one axis, from links smeared within the slice at the same four levels, transformed to all transverse momenta. New: the transverse momenta, and one operator with a kink (a transverse staple of length one inserted at position $z$ along the line, summed with $e^{\pm2\pi iz/2n}$), which reaches the levels with one unit of momentum along the line. Multiplicity: three axes times the orbit of the transverse momentum, times two for the sign of the longitudinal momentum.

**New code.** The momentum transforms and the storage by orbit; the generalized eigenvalue step with nested resampling for many sectors; the reducer that forms $S_{\rm low}$, $s^{(0)}_{\rm low}$ and the bound of item 3 with their multiplicities. Rust, with the CUDA measurement kernel only if the pilot shows that the measurement dominates the time.

## 5. Cells, statistics and cost

| Cell | Lattice | $\beta$ | Purpose |
|---|---|---|---|
| F6v | $12^3\times32$ | 2.3467 | validation against the F6 reading, both sectors measured |
| H6s | $12^3\times32$ | 2.2841 | target: the part without flux on the box of YM-N13 |
| H8s (optional) | $16^3\times40$ | the coupling of $x=2.30$ at $n=8$ | the same at a finer spacing |

Planning figures, not predictions. YM-N06 obtained $am_0=1.221(11)$ on $12^3\times16$ from $2\times10^5$ measurements. With $8\times10^5$ measurements on $12^3\times32$ the zero-momentum energy would have an error near 0.4%, and its term $e^{-6E}$ one near 2.5%; moving levels are noisier. A total error of 5 to 8% on $s^{(0)}_{\rm low}$, about 0.002 on the bound, is the target. At the planning rate of YM-N13 for the desktop card (48 runs of 878,000 updates of $12^3\times6$ per label in 11.5 hours, three at a time; lines 27 and 29 of its design), $4\times10^6$ updates of $12^3\times32$ take about six hours; with the measurement, of the order of fifteen card-hours per $n=6$ cell and forty-five for H8s. A pilot of one hour must replace these figures before the addendum.

## 6. Analysis to be registered with the addendum

- Primary: $(t_0,t)=(1,2)$. Check: $(1,3)$ and $(2,3)$. Blocks and nested resampling as in the corrected fitter of YM-N05; equal block sizes; positive-definite $C(t_0)$ required, with the smallest eigenvalue reported.
- A level enters the lower sum if its energy has a relative resampling error below 5% and its values for $(1,2)$ and $(1,3)$ agree within two combined errors. The rule is fixed before the data exist; levels that fail are left out, which can only lower the sum.
- The reported statistic is the bound of item 3 with a one-sided 97.5% lower limit: resampling for $s^{(0)}_{\rm low}$, first-order propagation for the three ratios of YM-N13 with the errors of its report. Decisions: **violated** if that limit exceeds $1/45$; otherwise **not decided**.
- Reported beside it and labelled an estimate: the Bose-gas cost with the measured levels and a dispersion fitted to them for the unmeasured momenta, in the free lattice form with a free coefficient of the kinetic term.
- Predictions to be registered, with my present degrees of belief: the validation ends in V2 (0.7); at H6s the zero-momentum scalar energy lies in $[1.22,1.32]$ (0.85); the scalar energies at $p^2\le6$ lie between the continuum and the free lattice forms (0.7); H6 is "violated" (0.35).

## 7. Controls before any run

1. `ritz_lower_sum_check.py`: the direction of the lemma and of $F(s_{\rm low})\le\kappa$ in exact arithmetic (done: 2,000 random instances, no violation).
2. Synthetic correlators of a free lattice field with a known spectrum and realistic noise through the complete reducer: the lower limit must cover the exact trace from below at the nominal rate.
3. The exact $\mathbb Z_2$ transfer matrix of YM-T10 on its small lattice: lower sums from exact correlators against the exact excited trace.
4. On F6v at zero momentum: agreement of the two ground energies with the values of YM-N06 at $\beta=2.35$ within errors, before anything else is read.

## 8. What this cannot show

- That the seed holds anywhere. The statistic is a lower bound for $\kappa$.
- Anything about the continuum. The cells are single lattice boxes at coarse spacing; item 7 of the Result says how strongly the estimate depends on the spacing.
- Completeness of the glueball levels. The validation concerns the flux sector.

## 9. Not done, and choices left to the principal investigator

- No pilot, no timing, no code. The cost figures are scaled from YM-N13.
- The spin-two mass used in the model table is a guess; no source was opened for it.
- The literature on glueball dispersion relations at these couplings was not searched.
- Choices: whether H8s is run with H6s or after it; whether the optional operators are worth their code; the order relative to the twisted-trajectory measurement; card-hours.

## 10. Addendum of December 9: the $n=8$ cell as the proposed target

Requested by the principal investigator on December 9 (tracker, 05:19 UTC), after the correction of December 8 was accepted: the next cell should be $n=8$ near $x=2.3$, and it should be the proposed target of this instrument.

**Cell H8s.** $n=8$, seed box $16^3\times8$, $\beta=2.3763$ (the coupling at which the scale table gives $a\sqrt\sigma=2.30/8$; inside the table). Spectroscopy lattice $16^3\times40$, $163{,}840$ sites.

**Model inputs** (`band_model.py`, third block; the scalar mass $1.024$ is interpolated between the two $n=8$ couplings of YM-N06, the spin-two mass is $1.5$ times it, a guess):

| | free lattice dispersion | continuum dispersion |
|---|---|---|
| scalar band, cost | 0.0131 | 0.0082 |
| five spin-two states, cost | 0.0028 | 0.0012 |
| lower sum of the scalar levels with $p^2\le6$ (units of $(2\pi/16)^2$), $F$ | 0.0098 | 0.0074 |

The shells $p^2\le6$ carry 76% of the lattice sum at this cell and the shells $p^2\le14$ carry 92%, more than at H6, because the band is steeper in lattice units.

**What the instrument can return at H8s.** The part without flux is expected between $0.009$ and $0.016$, and the whole cost between $0.012$ and $0.018$ if the flux part is as at H6 (YM-N13, stage 1: $1-r_1=-0.0031(36)$ at $x=2.30$), against $1/45=0.0222$. So this is a cell on which the seed may hold, and on such a cell a lower bound decides nothing: the expected registered outcome is "not decided" (my degree of belief 0.85), and "violated" would be a surprise that moves the smallest admissible box again. The product at H8s is the estimate of Section 6 with its error: the measured levels with $p^2\le14$ fix the dispersion, which is the factor of 1.6 between the two columns above. If the estimate with two standard errors and the flux part stays below $1/45$, H8 is the first box on which nothing measured contradicts the seed. That is not evidence that the seed holds there in the sense of a bound; no Monte Carlo statistic of this kind can give one.

**Flux weights at H8.** No twist ratio has been measured at $n=8$. For the decision, the bound $\kappa\ge F(s^{(0)}_{\rm low})$ of YM-N06 needs none. For the estimate, the flux part is taken from H6 at the same $x$ with the scaling in $x$ found by YM-N08, and labelled so; a direct measurement would be a study of the size of YM-N13 on $16^3\times8$.

**Cost and order.** Generation at the planning rate of YM-N13: $4\times10^6$ updates of $163{,}840$ sites, about 17 card-hours; with the measurement about 45. Proposed order: the validation cell F6v (about 15 card-hours); only if it ends in V2, H8s (about 45); H6s (about 15) last and optional, since by the numbers of item 1 of the Result it is the cell on which a violation can be decided. Total about 75 card-hours of the RTX 3060.

**Why not measure the cost at H8 directly.** The integration in $\beta$ of YM-N06 has an error proportional to the number of plaquettes at fixed number of configurations; for $16^3\times8$ against $16^4$ a precision of $0.002$ would need of the order of $10^4$ card-hours (the same arithmetic gives about $2\times10^3$ for $12^3\times6$).

## 11. After the review YM-N14r and a hosted reading (December 9): withdrawn, and an answer on cost

**Verdicts.** The review `notes/YM-N14r-codex-review.md` (branch `ym/YM-N14r-codex-review`, a Codex session, with its own derivation committed before it read this note): reject as a basis for registration. A hosted reading by Kimi K3.1 Pro (text only): major revision. Both confirm the exact part (the sector identity, the lemma of Section 2 with its vacuum subtraction and multiplicities, the direction of every inequality) and both find the same two defects. I accept them.

**Findings accepted.**

1. *The validation gate is void.* (i) The ratio $r_1$ concerns flux along one specified axis; the multiplicity "three axes" of Section 4 belongs to the total flux trace and overcounts by three in the comparison with $\rho$. (ii) The bracket for $c=1+S^c$ in Section 3 is false. With $a_1,a_2,a_3$ the traces of the classes with one, two and three units of flux, $S=a_1+2a_2+a_3$ and $S^c=s^{(0)}+2a_1+a_2$, so $c\le(1+s^{(0)})/(1-2\rho)$, and any upper bound for $c$ needs an upper bound for $s^{(0)}$, which a lower sum cannot give. (iii) With the archived error of $\rho$ at F6 (18%) no confidence interval fits in the window: the review computes that the central ratio would have to be at least $0.925$ and at most $0.784$. The outcomes V1 to V3 were also not exhaustive.
2. *The one-sided statistical claim is not justified.* The lemma is about exact correlators at infinite time extent. Sample generalized eigenvalues have no definite bias direction, the selection of levels adds bias, and periodic time acts in the anti-conservative direction; the review gives explicit false violations. Resampling the final number does not give coverage for the exact bound.
3. *A repair that I tried and that fails.* Fix the subspace on one half of the data, and on the other half evaluate $\theta=\operatorname{tr}\big((B^{-1}A)^n\big)$ with $A=V^{\mathsf T}C(t)V$, $B=V^{\mathsf T}C(t_0)V$; for a frozen subspace the exact value is a lower bound, because the Ritz values of a compression lie below the eigenvalues. Synthetic control `split_sample_check.py` (one sector, ten levels, four operators, 3,000 trials per noise level, $n=6$): at a relative noise of 0.2% in the $t_0$ correlator the split estimator is unbiased for its target (0.406 of the true two-level sum against the frozen-subspace value 0.404) and its limit is valid in every trial. From 0.5% on, the sixth power of a ratio of noisy matrices has heavy tails: the mean of the estimator is four times the truth at 0.5% and astronomically large at 1% and 2%, and the naive estimator overshoots the truth in 1%, 7% and 23% of the trials at 0.5%, 1% and 2%. The planning figures of Section 5 assumed 1 to 5% for moving levels. So neither estimator is usable at the precision that was costed. Not solved here.
4. *The combined bound has a floor from the twist errors*: the review computes $0.0068$ for its standard error near the H6 model with the planned errors of YM-N13. The spectrum-only bound $\kappa\ge F(\min(s_{\rm low},1))$ avoids it.
5. *Smaller points.* The step of Section 1 that replaces $s^{(0)}_n$ by a lower bound needs the case split of the hosted reading when the trace exceeds one ($\pi_0\le1/(1+q)$ for $q\ge1$). The value $0.006$ of item 7 of the Result was the continuum limit at $x=2.3$ with $m_0=3.7\sqrt\sigma$ and the continuum dispersion, not a lattice cell; at the lattice mass of H8 the continuum-dispersion value is $0.0082$ (Section 10). The model of YM-N06 had three resting flux lines and another cost formula. The probabilities of this note are degrees of belief, not computed powers.

**Answer to the principal investigator (tracker, December 9, 05:33 UTC).**

*(1) The F6 gate.* It cannot be repaired with the archived data, by (iii) above, and an exact gate would need an upper bound for the trace without flux. I do not propose another.

*(2) The two alternatives.* The spectrum-only test can return only "violated", and only at H6 (the review's planning power: 19% through shell 14, 0.2% at H8), and it needs the statistical construction that item 3 shows is missing. A violation at H6 would be a statement about one coarse box ($a\sqrt\sigma=0.38$), where the cost is driven by the flatness of the glueball band in lattice units; it would not bear on the premise at fine cutoffs. The two-sided instrument is the direct measurement of the cost: since $Z_0(u)=w_0(u)Z(u)$, $\pi_0=e^{-\kappa}\,w_0(2n)/w_0(n)^2$ exactly, so the purity of the sector without flux is $\kappa$ together with twist ratios on both boxes. The projection adds the twist errors (about $0.005$ in $-\log\pi_0$ at the precision of YM-N13) and gains nothing for a decision that is about $\kappa$ itself.

*(3) Cost of the direct measurement.* By integration in $\beta$ over the range $W$ in which the integrand is not negligible, with $M$ nodes, $N_A$ and $N_B$ configurations per node on the boxes $(2n)^3\times n$ and $(2n)^4$, $N_p$ the number of plaquettes of the first and $\chi$ the plaquette susceptibility:
$$\operatorname{Var}\kappa=\frac{W^2}{M}N_p\chi\Big(\frac4{N_A}+\frac2{N_B}\Big),\qquad\text{optimum }N_B=\tfrac12N_A,\qquad\text{sweeps of the smaller box}=\frac{16\,W^2N_p\,\chi\cdot2\tau}{\delta\kappa^2}.$$
(Check on data: for the integration of YM-R107 the formula gives $0.012$ at $\beta=2$; the measured error is $0.010$.) With $\chi\approx0.35$, $2\tau\approx3$, the range starting where the model cost is below $0.001$ ($W\approx0.27$), and the planning rate of YM-N13:

| Cell | $N_p$ | $\delta\kappa=0.006$ | $\delta\kappa=0.002$ |
|---|---|---|---|
| H6 ($12^3\times6$) | 62,208 | about 570 card-hours | about 5,000 |
| H8 ($16^3\times8$) | 196,608 | about 5,000 to 7,000 | about $5\times10^4$ |

Joining two lattices of $n$ slices into one of $2n$ by interpolating the coupling of the $6(2n)^3$ plaquettes at the two cuts costs about the same as the short range in $\beta$ at H6 (integrand variance $\beta^2\cdot6(2n)^3\cdot O(0.3)$ over a range of order one); no gain. My figure of $10^3$ card-hours for H6 stands in order of magnitude.

Precision needed: at H8 the models put the cost between $0.012$ and $0.018$ against $0.0222$, so "satisfied" needs $\delta\kappa\approx0.002$, of the order of $5\times10^4$ card-hours. At H6 a violation at three standard errors needs $\kappa\ge0.04$ with $\delta\kappa=0.006$, which the lattice-dispersion model with the spin-two band reaches only at its upper end.

**The honest answer.** No measurement that these machines can afford decides the seed on one box in the direction that matters, which is "satisfied" on a box fine enough to matter ($n\ge8$). What is affordable can at best show a violation on the coarse box H6, with low power by the lower sum or for several hundred card-hours by direct integration, and that would calibrate the spectral models and not test the premise. I recommend that the numerical line stop at YM-N13, stage 2. This design and YM-N15 stay on their branches as records of what was considered and why it was not run.

One small measurement keeps some value and is left to the principal investigator: by the formula above, the cost at $n=4$ to $\pm0.01$ takes of the order of 10 to 30 card-hours (range $0.3$ to $0.5$ in $\beta$), where the spectral models predict $0.03$ to $0.15$; it would calibrate the factor of two between the dispersion forms on which every planning number of this line rests.
