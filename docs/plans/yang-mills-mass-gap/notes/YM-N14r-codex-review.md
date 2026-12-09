# YM-N14r — Independent review of the zero-flux measurement design

**Verdict — reject as a basis for registration at `cd9df0c`.** Retain the spectral inequality. An incomplete list of genuine energy upper bounds gives a lower bound on the periodic Wilson cost. The proposed F6 release criterion compares different flux counts, uses a model as an upper bound, and at ordinary 95% precision cannot deliver its required outcome with the archived denominator. The proposed confidence limit also needs a coverage test at the seed boundary. These defects affect the allocation of production time. Both Python reports replayed exactly. Independent Rust sums give 0.029606 and 0.013396 for the two H6 scalar-gas costs.

## Findings and required repairs

| Severity | Finding | Repair before registration |
|---|---|---|
| Fatal to the F6 release gate | A single twist measures parity along one axis. The proposed three-axis numerator overcounts it. The denominator of the claimed captured fraction is unknown, its model bracket has no bound in the required direction, and the proposed pass interval is too narrow at 95%. | Fix the parity projector and normalization. Measure or bound the complementary trace, or make F6 a diagnostic of agreement with a model. Specify a feasible equivalence margin, confidence level and action for every interval. |
| Substantive | The Ritz theorem applies to vacuum correlators. Finite periodic time, an ill-conditioned metric and noisy, selected eigenvalues can each invalidate the claimed precision. | Bound or test the thermal systematic to a stated tolerance, fix the rank and selection protocol, and demonstrate joint coverage of the final decision under near-threshold spectra. |
| Substantive | The H6 power estimate omits a decisive source of uncertainty if 0.002 is taken as the total standard error. Neighboring measured bands also carry only about half the free-lattice weight. H8 lacks its own twist measurements. | Use the measured or planned joint errors and neighboring momentum data in a power curve. Choose cells according to whether the objective is to exclude the seed or to locate a box on which it could hold. Cost the missing H8 inputs. |
| Minor | The N06 column has a different definition, the H8 continuum figure has no reproducible input row, and the randomized check omits one range of the stated cost test. | Publish the two model definitions, the H8 mass and coupling prescription, and test the combined sector formula also at large excited trace. |

### Labels

**Reproduced** applies to the sector and Ritz derivations under the hypotheses below, both archived script outputs, and the numerical evaluations of the specified formulas. The periodic two-level example is an independent algebraic counterexample, reproduced numerically. **Source-claims** applies to the earlier Monte Carlo readings and planning rates. **Conjectured** applies to the spectral models as descriptions of Wilson data, to extrapolated precision and to the author's probabilities. **Inconclusive** applies to an actual seed violation or the achieved coverage on either target. There is no new kernel check.

## 1. Derivation from the seed definition

The derivation in `5b35a49` was committed before opening the YM-N14 note, packet or scripts. Fix the coupling and spatial slice $(2t)^3$, put $A=T^t$ and take the physical transfer operator to be nonnegative and self-adjoint with $0<\operatorname{Tr} A<\infty$. Use the same transfer normalization at both periods. The commuting spatial center flips for $SU(2)$ have characters $e\in(\mathbb Z_2)^3$. Their orthogonal projections $P_e$ commute with $A$. Put $A_e=P_e A$, $z_e=\operatorname{Tr} A_e$, $w_e=z_e/\operatorname{Tr} A$, and $\pi_e=\operatorname{Tr}(A_e^2)/z_e^2$ on occupied sectors. Empty sectors contribute zero. Periodic closing gives
$$
 e^{-\kappa}=\frac{Z_{(2t)^4}}{Z_{t\times(2t)^3}^2}
 =\frac{\operatorname{Tr}(A^2)}{(\operatorname{Tr} A)^2}
 =\sum_e w_e^2\pi_e .
$$
A twist $k$ inserts the character $(-1)^{k\cdot e}$ in sector $e$, so $r_k=\sum_e(-1)^{k\cdot e}w_e$, with $r_{k=0}=1$. Inversion, Parseval and cubic symmetry give
$$
 w_0=\frac{1+3r_1+3r_2+r_3}{8},\qquad
 U=\sum_e w_e^2=\frac{1+3r_1^2+3r_2^2+r_3^2}{8}.
$$
Here $r_j$ indexes the number of twisted axes. Since $0<\pi_e\le1$ on occupied sectors, $e^{-\kappa}\le U-w_0^2(1-\pi_0)\le U$.

In sector zero count one vacuum separately. With energies relative to it, put $b_j=e^{-tE_j}\in[0,1]$, $s=\sum_{j\ge1} b_j$, $q=\sum_{j\ge1}b_j^2$. Then
$$
 \pi_0=\frac{1+q}{(1+s)^2},\qquad q\le s^2,\qquad q\le s.
$$
For each retained level, $E'_j\ge E_j$ implies $e^{-tE'_j}\le b_j$. An injective assignment to distinct excited states, with each certified copy counted once, gives $\ell=s^{(0)}_{\rm low}=\sum_j d_j e^{-tE'_j}\le s$. A multiplicity must be a **lower bound on the number of available distinct states** at or below the asserted energy. Exact symmetry multiplicities suffice. An omitted state decreases the guaranteed sum. Reusing a state through two operator families can invalidate it.

For $F(u)=2\log(1+u)-\log(1+u^2)$, $F'(u)=2(1-u)/[(1+u)(1+u^2)]$. If $s\le1$, then $-\log\pi_0\ge F(s)\ge F(\ell)$. If $s\ge1$, then $\pi_0\le1/(1+s)\le1/2$, and $F(u)\le\log2$ for every $u\ge0$. Thus $-\log\pi_0\ge F(\min(\ell,1))\ge F(\ell)$ globally. In particular the headline formula of YM-N14 is valid even if the unknown trace exceeds one. Clamping the argument at one retains monotonicity. Substitution and the decreasing negative logarithm give the advertised direction
$$
 \kappa\ \ge\ B(r,\ell)
 =-\log\!\left[U-w_0^2\big(1-e^{-F(\ell)}\big)\right]
 \ \ge\ -\log U .
$$
A complete spectrum is unnecessary. The improvement over the twist-only bound is weighted by $w_0^2$. A lower confidence limit above $1/45$ can support a statistical exclusion on that box. A smaller lower limit leaves the seed undecided.

## 2. Variational theorem and measured correlators

Take $K=T/\lambda_0$, where $\lambda_0>0$ is the vacuum eigenvalue. On a reducing symmetry subspace order the eigenvalues of $K^{\Delta}$ decreasingly, including multiplicities. Nonnegative self-adjointness and a discrete top spectrum suffice for the eigenvalues used here, as holds for a compact transfer operator. Take $t_0\ge0$, integer $\Delta>0$, and columns $\psi_j=O_j\Omega$ in one row or one momentum, orthogonal to the vacuum whenever it belongs to the subspace. With exact vacuum correlators $C(u)=\Psi^*K^u\Psi$ assume $C(t_0)>0$ on the retained span. Then
$$
 Q=K^{t_0/2}\Psi C(t_0)^{-1/2},\qquad Q^*Q=I,\qquad
 C(t_0)^{-1/2}C(t_0+\Delta)C(t_0)^{-1/2}=Q^*K^\Delta Q .
$$
By the max–min principle the $k$-th largest eigenvalue is the maximum over $k$-dimensional spaces of the minimum Rayleigh quotient. Restricting that maximum to subspaces of $\operatorname{ran}Q$ can only decrease it. Thus the generalized eigenvalue of $C(t_0+\Delta)v=\mu C(t_0)v$ satisfies $0\le\mu_k\le e^{-\Delta E_k}$, and $-\log\mu_k/\Delta\ge E_k$. A zero Ritz value carries zero Boltzmann weight. This argument applies to exact compression of any smaller fixed span as well.

**Periodic time.** A periodic ensemble measures terms of the form $e^{-(N_t-u)E_a-uE_b}(O_i)_{ab}(O_j)_{ba}/Z$, summed over both indices with the appropriate vacuum normalization. Even connected subtraction leaves thermal transitions. The relative error $e^{-E_1(N_t-2u)}$ in YM-N14 line 49 describes a single backward image under overlap assumptions. The gap alone gives no such relative bound for every direction of a 12-dimensional matrix pencil. For an explicit control take energies $0,1$ and a Hermitian operator with diagonals $0,1$ and off-diagonal element $10^{-10}$. At $N_t=32$ its exact connected correlator is
$$
 C_N(u)=\frac{b}{(1+b)^2}+10^{-20}\frac{e^{-u}+e^{-(32-u)}}{1+b},\qquad b=e^{-32}.
$$
The vacuum effective energy is 1. The periodic $\log[C_N(1)/C_N(2)]$ is $1.84\times10^{-7}$. This example isolates an overlap problem even with a unit gap and exact data. On the target cells the gap lower bound and the necessary thermal-to-vacuum matrix-element ratios have yet to be established. Register a finite-period correction or systematic allowance justified for the retained span. A second extent, conditioning diagnostics and a tolerance relative to the decision margin can test its physical plausibility.

**Finite statistics.** YM-N14 lines 83–96 propose equal blocks, nested resampling, a positive metric, refitting and screening by relative error and time-window agreement. They combine the spectral uncertainty with first-order twist errors and report a one-sided 97.5% lower limit. These are sensible ingredients for an *estimated* lower confidence bound. The exact inequality holds for the population pencil. Coverage of the estimated bound requires more. Nearly singular metrics amplify noise, ordered near-degenerate eigenvalues are nonlinear, and the acceptance cut uses the same data as the sum. Dropping an exact positive term is conservative. Choosing among fluctuating terms does not establish coverage.

For example, take $t=6$, $w_0=1$ and one true excitation of energy 0.77. The exact cost is 0.019512. Let a single effective stream be trapped in either of two equally likely slow states throughout the measurement. For $u=1,2,3$, take the conditional block means to be $e^{-0.65u}$ and $2e^{-0.77u}-e^{-0.65u}$ respectively, with arbitrarily small within-state noise. Both means are positive and their average is the exact $e^{-0.77u}$. In the first state both windows yield 0.65, the metric is positive, the level passes both cuts, and the inferred cost is 0.039670. Even a nominal total error of 0.0071 leaves its lower endpoint above $1/45$. Resampling those blocks reproduces their common shift. The false-violation probability in this example is near one half. This is a failure of coverage compatible with a rule whose only outputs are “violated” and “undecided.”

Fix the basis and rank on independent pilot data, or repeat **all** adaptive steps and check their calibration. Specify the conditioning cutoff, negative generalized eigenvalues, tied levels and invalid resamples. Use paired time-window differences, independent streams long enough to resolve slow modes, and the same draw of each twist in $U$ and $w_0$. A conservative construction forms a joint confidence region for the vacuum matrices and physical twists, includes systematic allowances, then minimizes the bound on that region. On the event that the region covers, its minimum is a lower bound. For a resampling implementation, preregister a tolerable coverage error and test it on near-null, nearly degenerate, weak-overlap and slow-noise controls through the entire reducer. The noiseless random check and the proposed free-field and small exact-transfer controls each test only part of this requirement.

## 3. Numerical replay

The two original reports are byte-identical under the requested interpreter. The Ritz script used NumPy floating-point linear algebra on 2,000 fixed-seed vacuum pencils. It reported zero violations and a median captured fraction of 0.1276 (range, rounded, 0.0000 to 0.9809). Line 64 skips the $F$ test when $s_{\rm exact}>1$, and lines 28–50 test the full excited trace rather than the combined twist/zero-sector estimator. Its output line overstates its scope. The proof in Section 1 covers the omitted range.

For the independent Rust calculation, sum one representative of each signed-permutation orbit of $\boldsymbol p=\pi\boldsymbol k/n$, including the different stabilizers at zero and the Nyquist frequency. Use $E_L=2\operatorname{asinh}\sqrt{\sinh^2(m/2)+\sum_i\sin^2(p_i/2)}$ or $E_C=\sqrt{m^2+|\boldsymbol p|^2}$. Each oscillator of weight $b=e^{-nE}$ contributes $\log(1+b)-\log(1-b)$ to the free Bose cost. By contrast, the historical N06 statistic is $F(\sum_{\boldsymbol p} b_L+3e^{-nE_T})$. This distinction matters even when rounded entries look alike.

| $n$ | $\beta$ | $am_0$ | N06 note | Rust, N06 statistic | Rust, scalar Bose lattice | Rust, scalar Bose continuum at H6 |
|---:|---:|---:|---:|---:|---:|---:|
| 6 | 2.25 | 1.366 | 0.020 | 0.01951822 | 0.01969163 | |
| 6 | 2.30 | 1.221 | 0.036 | 0.03578027 | 0.03577153 | |
| 8 | 2.35 | 1.086 | 0.0090 | 0.00895003 | 0.00896274 | |
| 8 | 2.40 | 0.968 | 0.019 | 0.01933663 | 0.01829110 | |
| 6 | 2.2841 | 1.267110 | | | **0.0296058** | **0.0133957** |

The four Rust historical values agree with the archived five-decimal column. The separate scalar Bose column agrees with the N14 Python calculation. At $(8,2.40)$ even the two-significant-digit readings differ, 0.019 and 0.018. The H6 mass is the linear interpolation in $\beta$ between the first two rows. These costs are evaluations of models. A rest mass alone bounds neither dispersion. [N06 definitions](../ledger/evidence/YM-N06/analyze2.py) and [archived column](../ledger/evidence/YM-N06/crossings.txt).

## 4. What F6 validates

For one specified axis $i$, normalize all traces by the Boltzmann weight of the global vacuum. Let $S$ sum **every** state with $e_i=1$ and $S^c$ the excited states with $e_i=0$. The exact relation and the observed central value are
$$
 \rho=\frac{1-r_1}{1+r_1}=\frac{S}{1+S^c}=0.013171\pm0.002361 .
$$
Thus $S\ge\rho$ and $S_{\rm low}\le S$ give **no ordering** of $S_{\rm low}$ and $\rho$. The captured fraction is $S_{\rm low}/S=R/c$ with $R=S_{\rm low}/\rho$ and $c=1+S^c$. Even $R=0.60$ would mean only 56.6% captured at $c=1.06$. A single-axis line has flux $e=\hat i$ and omits the odd sectors with additional flux components. Omission is legitimate for a lower sum. Multiplying by three after averaging three equivalent axes, as prescribed in YM-N14 line 69, counts the two axes with $e_i=0$ against the same one-axis denominator. In a spectrum with one line of weight $a$ per axis, the correct numerator for axis $i$ is $a$, and the proposed all-axis count is $3a$. Use the average of three one-axis estimates, with their covariance. Count both longitudinal signs only for $k_\parallel=\pm1$ when distinct. The straight line has $k_\parallel=0$.

The suggested upper bracket $1+2\rho+s^{(0)}_{\rm model}$ lacks even an exact sector-counting justification. In the same three-line example give sector zero excited trace $b$. Then $\rho=a/(1+b+2a)$ and $c=(1+b)/(1-2\rho)>1+b+2\rho$ for $\rho>0$. The proposed bracket can undershoot even with $b$ known exactly. A rigorous contradiction would require a lower confidence limit for $S_{\rm low}$ above an independently justified upper limit for $\rho(1+S^c)$ with joint error control. Exceeding the proposed model envelope challenges the envelope or the measurement, without identifying a failure of the variational theorem.

YM-N14 lines 55–59 **propose in advance** V1 (lower limit above the upper bracket, stop), V2 (whole interval inside $[0.6,c]$, proceed), and V3 ($R<0.6$, enlarge the basis). The thresholds precede the proposed F6v run, but the bracket, interval construction and level, handling of boundary-straddling intervals, and retesting after basis changes remain open. Even if $c=1.06$ were given, with an independent *perfect* numerator the relative error from F6 is 17.93%. For a first-order symmetric 95% interval around $R$, V2 would require $R\ge0.925$ and $R\le0.784$ simultaneously. Inverting a 95% interval on the denominator also produces a wider ratio of endpoints than $1.06/0.6$. The proposed 0.7 probability of V2 has no support under this convention. Set an explicit inconclusive outcome and budget the precision on **both** sides of the comparison before using it as a release gate.

F6 can still test sector projection, momentum counting, common matrix and resampling code, and improvement over the original $1-r_1=0.0120$ prediction versus $0.0260(46)$ measured. The suggested corrections from a different rest energy, transverse dispersion and longitudinal modes are hypotheses about that factor of 2.2. Flux lines have a symmetry-forced zero mean. Scalar vacuum subtraction, multiglueball overlap, spin content, weak moving-mode signals and matrix conditioning can behave differently. F6 quadrature has its own systematic. The auxiliary rest-energy check compares $\beta=2.3467$ with 2.3500. Linear interpolation of the printed neighboring line energies suggests a change of about 0.029, several times the quoted 0.004 reference error. Use a matched coupling or an interpolation allowance. [F6 reading and quadrature limits](YM-N09-twist-ratios.md) and [rest masses](YM-N06-spectral-seed.md).

## 5. Observable, cost and power

**Operator content.** The zero-flux proposal keeps three spatial plaquette orientations at four within-slice APE smearings (0, 4, 8, 16 steps, $\alpha=0.5$), all spatial Fourier momenta, and up to three levels per orbit from a $12\times12$ pencil. It rotates the orientations when averaging equivalent momenta and subtracts the mean at rest. At rest the three plaquettes span $A_{1g}\oplus E_g$ in cubic symmetry. Continuum spin two subduces to $E_g\oplus T_{2g}$, whose energies may split at finite spacing. To count the other three rows requires appropriate operators and a measured $T_{2g}$ level. The proposed rectangle and nonplanar extensions should be tested for this overlap. At nonzero momentum the little group changes. A whole-momentum pencil can be used directly if each distinct retained eigenvector is counted once per star. An analysis of a single irrep row can instead multiply by its dimension. Applying both row factors to an already complete multiplet overcounts. Equal $|\boldsymbol k|^2$ need not mean the same star. The validation uses four smearings of straight winding lines at transverse momenta plus a kink with longitudinal Fourier momentum. The existing dispersion scan already constructs momentum orbits and their multiplicities. [Existing transform and orbit code](../../../../Rust/lattice-gauge/examples/dispersion_scan.rs).

**Precision and cost.** The primary time pair is $(1,2)$, with $(1,3)$ and $(2,3)$ checks. The proposed acceptance rule requires relative energy error below 5% and agreement of the first two pairs within two combined errors. Report acceptance by orbit and the covariance of measurements sharing trajectories. N06 measured $am_0=1.221(11)$ from 200,000 measurements at $\beta=2.30$. Four times the count at unchanged variance and autocorrelation would give $\sigma_E=0.0055$ (0.45%), hence $n\sigma_E\simeq3.3\%$ relative error on that one weight. The stated 0.4% and 2.5% are planning approximations. Neither the moving levels nor the uncertainty of their weighted, screened sum follows from this rest result. A 5% energy error at $nE=10$ corresponds to about 50% first-order error on that weight. Correlations across orbits matter.

Scaling the N13 throughput by four-volume gives $11.5\,\frac{4\times10^6}{48\times878000}\,\frac{32}{6}=5.82$ card-hours for H6 updates alone. The budget increases this to roughly 15 with measurements. At fixed update count the H8/H6 volume ratio is $(16/12)^3(40/32)=2.96$, hence roughly 45 card-hours for H8s, or 75 for F6v, H6s and H8s together. These are projections from twist updates. Measurement traffic, estimator variance per hour, autocorrelation and the attainable matrix rank need the proposed one-hour pilot. H8 three-ratio production would be an additional expense. The costed lattices are $12^3\times32$ for both F6v and H6s and $16^3\times40$ for H8s. The twist ratios belong on the corresponding short-period boxes.

**H6.** The N13 planning deficits $(0.00084,0.00163,0.00236)$ give $-\log U\simeq0.00244$ and a remaining cost near 0.0198. The available stage-1 source reports $1-r_1=-0.00306(359)$, whose interval satisfies the one-ratio necessary condition. The other two labels were pending in that source. The budget near 0.020 is therefore model dependent. In the H6 lattice model the scalar at rest carries 3.4% of the one-particle sum, shells through $|\boldsymbol k|^2=6$ carry 64.2%, and those through 14 carry 83.5%. Five putative spin-two states at guessed $am=1.85$ would add Bose cost about 0.0033 to 0.0129 across the two dispersions. That count and mass cannot be entered in the measured lower sum.

**Illustrative operating probabilities.** The table assumes the indicated true scalar energies are returned for *every* listed momentum, no variational loss, independent nuisance estimates, a Gaussian statistic, spectral contribution 0.002 to the bound's SE, and the N13 planning errors $\sigma(\log r_j)=0.005\sqrt j$. These explicit assumptions allow a power calculation without assigning a prior probability to either dispersion. For $D=1-e^{-F(\ell)}$, $P=U-w_0^2D$ and $m_j=(3,3,1)_j$,
$$
 \frac{\partial B}{\partial\log r_j}=-\frac{m_j r_j(r_j-w_0D)}{4P}.
$$
The twist contribution is 0.00684, or a total SE of 0.00713. Even the stage-1 error 0.00358 on $\log r_1$ alone contributes about 0.0027 near the model. A mean above the threshold can easily have a lower limit below it. The probability column is $\Phi[(B-1/45)/\sigma_B-1.96]$, conditional on reaching the target cell.

| Cell | Dispersion | Maximum squared momentum index | $F(s_{\rm low})$ | Mean combined bound $B$ | Probability of “violated” |
|---|---|---:|---:|---:|---:|
| H6 | lattice | 6 | 0.018832 | 0.021275 | 1.82% |
| H6 | lattice | 14 | 0.024417 | 0.026861 | 9.52% |
| H6 | lattice | all | 0.029170 | 0.031613 | 26.0% |
| H6 | continuum | all | 0.013306 | 0.015750 | 0.21% |
| H8 | lattice | all | 0.012961 | 0.015405 | 0.18% |
| H8 | continuum | all | 0.008146 | 0.010589 | 0.016% |

The continuum H6 shells through 6 give $F=0.012244$. The author's 0.35 chance of an H6 violation is a degree of belief, not calibrated power. Lattice dispersion, enough high-momentum acceptance, or additional measured levels can move the mean above the seed threshold. The registered-style limit has little power near that crossing. Under continuum dispersion, one complete scalar band alone leaves H6 undecided even with perfect inputs at their means. The **weakest empirical assumption for spending the time** is that the chosen basis and early time pairs recover enough moving scalar and tensor weight, to the claimed precision, to distinguish a violation. N07 already measured the single scalar band on both sides of H6. Its weights at $\beta=2.25,2.30$ were 0.471 and 0.508 of the free-lattice estimates, and the first moving energies followed continuum dispersion closely. These are finite-period exploratory statistics from a different estimator. They materially weaken the case for high H6 power and supply pilot comparators. [N07 reduction, tables 1 and 2](../ledger/evidence/YM-N07/reduction.txt).

**H8.** At $x=2.30$ the design quotes scalar costs about 0.0135 and 0.006 with no H8 input row in its script. Applying the N08 log-scale convention and the same linear-in-$\beta$ mass prescription as at H6 gives $\beta=2.37625$, $am_0=1.02404$, and full-band Bose costs **0.013046 and 0.008179**. The continuum 0.006 needs a different specified input. Both lie below the modeled budget. The last two rows assume H8 has its own three twist ratios with the same means and precision as the H6 planning values. H6 measurements cannot supply them at H8. No H8 probability is registered. H8 is a plausible candidate for a smaller cost, but the scalar-only test has almost no prospect of a positive violation decision under either model there. It cannot establish satisfaction. Specify the aim and run the pilot before giving H8 priority. [Scale convention](../ledger/evidence/YM-N08/design.md).

**Two design alternatives.** The total excited trace includes every zero-flux excitation. Thus $\kappa\ge F(\min(s^{(0)}_{\rm low},1))$ without any twist measurement. A prespecified spectrum-only test removes the twist-error floor and is immediately definable at H8. With the same illustrative 0.002 SE, H6 lattice power is about 19% through shell 14 or 93% for a perfectly recovered full band. If both tests can trigger a declaration, use a simultaneous region or allocate the false-positive budget. For a two-sided instrument, project the partition sums at both periods, $Z_0(u)=\tfrac18\sum_k Z(k,u)$, and estimate the *normalization ratio* $\pi_0=Z_0(2n)/Z_0(n)^2$, for example by staged replica joining with zero-flux projection. Then $w_0^2\pi_0\le e^{-\kappa}\le w_0^2\pi_0+U-w_0^2$. The lower end can support satisfaction and the upper end violation with suitable precision. Normalized twist fractions alone do not measure this ratio. Relative cost is open given the overlap and precision problems of direct gluing. [Earlier gluing control](YM-R15-direct-purity.md).

## Evidence and scope

The design, packet and original scripts were reviewed at `cd9df0c`. Specific checks used YM-N14 lines 33–50, 53–69 and 75–96, YM-N06 lines 13–32, 97–102 and 124–134, YM-N09 lines 111–123, and the N13 design lines 7–15 and 25–38 and stage-1 note lines 5–13. The evidence README identifies the N13 snapshots by Git blob and gives the replay commands. [Review evidence](../ledger/evidence/YM-N14r/README.md).

**Not done / not checked.** No new gauge configurations, production reducer, coverage calibration, timing pilot, or raw N09/N13 reanalysis. The proposed noisy free-field and exact small-lattice end-to-end controls remain outstanding. The calculations do not establish the finite-period bias or the spectrum of either Wilson cell, a continuum limit, or a mass gap. Registration can resume with a corrected F6 observable and release rule, a joint confidence construction and a target-specific power budget.
