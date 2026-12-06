# YM-R69b. Comparing the selected bare couplings across periods

## Result

The November period companion has a common coarsest coupling and two shared predictors for each RG step. Its constructor chooses the bare root separately for each cutoff and period. Its normalized insertions also use transfer maps chosen at each cutoff and period. We obtain an explicit upper bound on the bare-coupling difference and give a stronger comparison criterion in terms of the actual shooting curves and a normalized Wilson covariance. A finite periodic gauge model with the same insertion formula on every box has two different cutoff limits on alternating dyadic volumes. This identifies a missing estimate for the physical four-dimensional family. Its value there is open.

## Labels

**Source-claims** for the November declarations and the existing period companion. **Conjectured** under the program truth standard for the new paper arguments below, including the two-volume bound and the worked finite-model limit. **Reproduced** for the exact finite-link and parity-sum comparisons. **Inconclusive** for the actual continuum rows and their uniqueness.

## Evidence

### Selection of the actual family

November citations below are relative to `OpenAI-YM-20261104@c1bb5a5566b2bad9d593980d470439f815895317:lean/`. The local companion references use the program directory at `mathphysics@e762934`.

1. `ledger/evidence/YM-O10/ExistencePeriods.lean:30–49` chooses the run and identifies its public lattice family. `ledger/evidence/YM-O10/period_companion.py:46–89` retains the exact period by passing a further conjunct through the original choice. Compare `YM/Independent/ConstructionRun.lean:14–28` and `YM/Integration/PeriodSelection/Run.lean:65–70`. These witnesses concern the companion's selected family. Public `fundedRun` is a separate choice.
2. `YM/Integration/RG05Preconstruction/PeriodConstruction.lean:37–46` calls `FullVolume.rodB` and builds the run with its chosen history. In `YM/FullVolume/Stage/Rods.lean:26–47`, for each period index \(i\) and cutoff \(N\), the proof chooses an arc, then a root \(b_i\) of the level-zero response \(g_i(x)=(\mathrm{replay}_{i,N}(x,0)).\mathrm{beta}\) on its closed interval \(I_i\). The root satisfies \(g_i(b_i)=\bar\beta\). The field `Arc.top` makes \(b_i\) exactly the selected **bare** coupling at level \(N\). `YM/FullVolume/Arc.lean:58–73,95–117` uses continuity and interval coverage at this step. The constructor supplies neither an inverse modulus nor a common choice of preimage. The retained witness is accessible as `Run.tuning`, including its arcs, roots and histories. See `YM/FullVolume/Cross.lean:30–53` and `YM/FullVolume/Rods.lean:51–58`.
3. Write \(h^i_m=\beta(N,i,m)\), \(s_m=G.\mathrm{slopeConstant}\log L_m\). `YM/RG/History.lean:204–231` gives the same \(h^i_0=\bar\beta\), literal equality of the path dictionaries across periods at fixed \((N,m)\), \(|h^i_{m+1}-h^i_m-s_m|\le D_{m+1}\), and uniform relative running. `YM/Shoot/Race.lean:19–53` sums the drift costs and obtains an error little-o of the logarithmic scale uniformly in \(N,i\) for \(m\le N\). In addition, `Chosen.receipts` gives `Nest.held` on this very history. It states \(|h^i_m-h^i_{m+1}-\alpha_{N,m}|\le w_m\) with period-independent \(\alpha_{N,m}\) and \(w_m\). See `YM/PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Graces/Eagles.lean:29–31`, `YM/UVNext/COUPLING_RESET/Stability.lean:50–51`, `Advance.lean:42` and `Prices.lean:38–43` in the latter directory. Subtract either pair of increment estimates, use the tighter radius at each step, and telescope from the common initial value:
   \[
   |b_i-b_j|\le 2\sum_{m<N}\min(D_{m+1}, w_m).
   \]
   The right side is independent of the periods. For a more direct test, form the signed reset residual \(r^i_m=h^i_m-h^i_{m+1}-\alpha_{N,m}\) on the selected history. There is an exact identity \(b_i-b_j=\sum_{m<N}(r^j_m-r^i_m)\). A bound on this single summed difference avoids any uniqueness assumption on the shooting root.
4. `YM/FullVolume/Gables/Pillar.lean:43–50` constructs the transfer map for each \((d,N,i)\) from its branch and then chooses the family. With common frames, stencils and section, the actual bare insertion for label \(v\) is the initial cylinder evaluated on \(T_{d,N,i}^{-1}v\). `YM/Source/Construction.lean:24–46,61–70,99–113` and `YM/Source/Insertion.lean:73–114` give the same reference-level readout \(v\), unit, and rowwise transfer equations. They give no two-period modulus for the inverse matrices on a nonunit label. `YM/Extraction/LatticeFamily.lean:26,68–72` and `YangMills/PerturbativeMatching/NativeLattice.lean:12–22` identify these data with the public normalized moments. The reference projection reads the assigned coefficient after transport. The bare field uses the inverse transport.

A related extraction result, `YM/UVExt/BaseStep.lean:21–26,35–43`, has a common cutoff subsequence for effective betas at each fixed coarse level and period. Its limit \(b(m,p)\) retains the period argument. Its analytic interpolation keeps the insertion word fixed at a finite cutoff and period.

### A sufficient estimate on the actual shooting arcs

Fix \(N,i,j\). Project \(b_i\) onto \(I_j\), obtaining \(x\). Suppose an inverse modulus on the *retained* arc of \(j\) gives
\[
 |y-b_j|\le \omega_{N,j}(|g_j(y)-\bar\beta|)\quad(y\in I_j).
\]
Then \(|b_i-b_j|\le\operatorname{dist}(b_i,I_j)+\omega_{N,j}(|g_j(x)-\bar\beta|)\). This follows by the triangle inequality and requires no common interval. If \(b_i\in I_j\), the response residual at \(x=b_i\) is the difference between the two coarse responses at the *same* bare value. A lower slope bound \(|g_j(y)-g_j(b_j)|\ge\gamma|y-b_j|\) supplies \(\omega(t)=t/\gamma\). Continuity and coverage alone allow multiple separated preimages. The conditional one-step root lemma `YM/UVNext/COUPLING_RESET/Root.lean:27–50` uses an inverse slope for a different response. Applying it to the complete retained arc requires a new estimate. Here an inverse modulus means a nondecreasing function vanishing at zero and tending to zero at zero.

On box \(j\), fix the actual cutoff word \(F_j\), including its native insertion coefficients, while varying the scalar coupling. For energy \(S=\sum_f s_f\) write \(M_j(t)=\langle F_j\rangle_{j,t}\). Boundedness at finite cutoff permits differentiation under the compact Haar integral. Differentiating the numerator and denominator gives
\[
 M'_j(t)=-\langle F_j(S-\langle S\rangle_{j,t})\rangle_{j,t},
 \qquad
 |M_j(b_j)-M_j(b_i)|
 \le |b_j-b_i|\sup_{t\text{ between }b_i,b_j}|\operatorname{Cov}_{j,t}(F_j,S)|.
\]
Covariance here is bilinear for a complex word and real energy. The sum of connected word–plaquette correlations is the exact score. Source normalization is `YM/Wilson/Law.lean:29,55–59,82–99`. The elementary estimate \(\sqrt{\operatorname{Var}_{j,t} F_j}\,\operatorname{osc}(S)/2\) allows a factor proportional to \(6(P_j d_N)^4\) on a four-torus of physical period \(P_j\) and mesh denominator \(d_N\). This uses bounded plaquette costs and can also lose through the word variance. There is a test using only the links in the support of the word. For their sigma-algebra \(\mathcal D\), replace \(S\) inside the covariance by \(\mathbb E[S\mid\mathcal D]\), since \(F_j\) is measurable there. Cauchy–Schwarz gives \(|M'_j|\le\sqrt{\operatorname{Var}F_j}\sqrt{\operatorname{Var}(\mathbb E[S\mid\mathcal D])}\). The conditional-energy variance is a concrete local quantity whose cutoff and volume dependence still require an estimate.

In a comparison at physical period \(P_k\) and \(2P_k\), a sufficient target for this tuning contribution is \(\limsup_{N\to\infty}|M_j(b_j)-M_j(b_i)|\le e_k\), \(\sum_k e_k<\infty\). The cutoff threshold may depend on the volume pair and tolerance. The local word and anchor positions must represent the same physical insertions at each cutoff. One still needs the same-coupling box comparison and control of replacing the two sets of native inverse terminal coefficients. A shared reference readout gives neither charge. The covariance estimate only handles the coupling charge. It can be evaluated with both endpoints even when the two arcs have disjoint domains, since the finite Wilson measure exists at every real coupling.

### A normalized, nonconstant separated observable

On the four-dimensional periodic lattice take a \(\mathbb Z_2\) link variable and the Wilson weight \(\exp(\beta\sum_f\eta_f)\) for all plaquettes in the \(1,2\) orientation, where \(\eta_f\) is the link product around \(f\). The action separates into two-dimensional periodic layers indexed by coordinates 3 and 4. Other link directions integrate to one. In one active layer of \(A=(P d)^2\) plaquettes fix \(f,g\) at anchors 0 and \(d e_1\), distance one in physical units, and take the two-point word \(F=d^4(1-\eta_f)(1-\eta_g)\). This is an uncentered second moment of two nonconstant gauge-invariant local observables with identical normalization on every period.

Each layer's fluxes have product one. Conversely, each even set of negative fluxes can be made by pairing its faces and flipping shared links along connecting dual paths. The link-to-flux map is a group homomorphism, so all fibers have the same cardinality. Under normalized Wilson weight the fluxes have weight \(z^{\#\text{negative}}\), \(z=e^{-2\beta}\), conditioned on even parity. For the marked faces to be negative the remaining parity must be even. Dividing the two even-parity sums, with \(s=(1-z)/(1+z)\), gives
\[
 \langle F\rangle=4 d^4 \left(\frac{z}{1+z}\right)^2\frac{1+s^{A-2}}{1+s^A}.
\]
For \(z=\lambda/d^2\le1\) the last factor is \(1+\delta\), where \(0\le\delta=s^{A-2}(1-s^2)/(1+s^A)\le4z\). Hence
\[
 \left|\langle F\rangle-4\lambda^2\right|\le 8\lambda^3/d^2
\]
for every admissible period. Indeed \((1+\delta)/(1+z)^2\) lies between \(1/(1+z)^2\) and \((1+4z)/(1+z)^2\), each within \(2z\) of one.

Choose \(d_N=3^N\), \(P_i=4(i+1)\), and take \(\lambda_i=1/8\) or \(1/16\) according as the exponent of 2 dividing \(i+1\) is even or odd. Write \(c_i=-\tfrac12\log\lambda_i\). The scalar stages can share the same coarse value \(h^i_0=(\log 8+\log 16)/4>1\). Set \(h^i_m=\log d_m+c_i\) for \(1\le m\le N\) and use \(b_i=h^i_N\). The one-step increment is \(\log 3\) except for residual \(\pm(\log 2)/4\) at the first step. This meets a period-independent residual bound, a factor-two band around \(h_0+\log d_m\), and an error little-o of the logarithmic scale. Even a slope-one shooting map \(g_i(x)=h_0+x-b_i\) on \([b_i-r,b_i+r]\) can give these scalar roots with common coarse coverage for any \(r>0\).

On \(i_k=2^k-1\) the periods are \(4\cdot2^k\). The cutoff limits of this word alternate between \(1/16\) and \(1/64\). Thus the absolute difference of successive dyadic-row limits equals \(3/64\). The explicit cutoff error is independent of \(k\). This example distinguishes tuning offsets with a common unit, a common insertion prescription and a shared coarse scalar condition. Its scalar shooting maps model the numerical data only. No Wilson RG realization of those maps is assumed.

Run from the repository root:

```sh
python3 -B docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R69b/check.py
```

The script enumerates all 4096 link configurations of a periodic two-by-three active layer. It compares the mean and its signed energy covariance with the parity formula and its derivative using exact rationals at three couplings. It also checks the volume-uniform cutoff bound at both tuning offsets at twelve combinations of cutoff, period and offset. Output is in `ledger/evidence/YM-R69b/check.txt`. The all-volume limit above uses the algebraic bound.

## Not done / not checked

The example uses an anisotropic finite group and uncentered defects. It does not realize the simple compact Lie group, native tokens, or full trajectory data of the November construction. No discrepancy between two actual November limits is established. The audit follows the named construction and its retained certificates. Other source modules, the entire compiled closure and independent Lean replay were outside this check.

## Resume here

The companion note `YM-R69b-reset-tail.md` identifies the signed residual with the origin Hessian sum and controls its large-support tail uniformly through the UV cutoff.

For the actual run compare the two retained coarse responses at one projected bare root and look for an inverse modulus on that arc. In parallel, bound the integrated normalized covariance on the larger box for a fixed nonunit native word and compare its terminal inverse vectors. Either a direct moment comparison or an estimate on the product of sensitivity and tuning difference can pay the tuning part of a dyadic comparison.
