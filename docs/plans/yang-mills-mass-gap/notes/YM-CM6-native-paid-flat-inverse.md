# YM-CM6. Purchased principal inverse and weak-stage flat posterior

## Result and status

This paper/source deduction uses CM5 at `b3397cbbf`, the exact
R552al public issued Run identity, and the November source pin
`c1bb5a5566b2bad9d593980d470439f815895317`. It strengthens CM4–CM5
for that Run. The public producer includes an attached native
Gaussian component recipe and an exact support exponent 100.
Its purchased principal inverse has a weighted cover estimate at
the native fine scale. Periodizing it, retaining the actual
normalization, and perturbing by the separately bounded loop and
regular flat Hessians gives a positive weighted full flat
conditional inverse at all sufficiently fine levels of the
same schedule. This requires no separate subpower premise on
the direct clipping coefficient or the stage sizes.

As in CM5, this is a statement about the **linear Gaussian
conditional comparison** to the native compact posterior. The
source contracts and the new perturbation deduction require
independent review. No measurement or Lean replay. Nonflat
compact posterior estimates, chart exits, and the weak coarse
variance premise remain open.

## 1. The public issued Run has the needed receipts

Let \(E\) be the construction from the publication path of
R552al, and \(R=E.paths\) its literal original Run. Do not
substitute a different Run or an auxiliary Album family.
The following exact source chain gives the additional
receipts:

* `SignedWilsonExpansion/Public/World.lean:43–50` gives the
  construction's paths, campaign, pillars and `PaidP` receipt.
* `SignedWilsonExpansion/Warehouse/Election.lean:48–53`
  defines that paid object for the same \(R\), with the
  all-order course paid field. Lines 80–82 give
  `PaidP.receiptsP`, returning
  `FundedOriginalProperties` for its same pillars.
* `Integration/WilsonLimitConstruction/FundedOriginalRun.lean:36–47`
  defines `FundedOriginalProperties`. In particular line 40
  is `ActualRunNativeComponentRecipe.Attached R`, and line
  38 fixes the native kernel penalty to the published positive
  \(\varepsilon\).
* Independently, the support field in
  `Integration/WilsonOriginalAllOrderCourse.lean:68–90`
  fixes \((R.family.path.levels.budget\,i).supportExponent=100\)
  at **every** level (line 86).

This direct Run is the one specified by R552al; the earlier
Album variant of the replacement construction is unnecessary.
The conditional covariance identities below can be taken
on the same issued physical law.

The attached recipe in
`Integration/ActualRunNativeComponentRecipe.lean:56–69`
retains a Sheet \(s\), price table \(T\), supplier choice \(C\),
length election, the identities of the raised Sheet and
quote on \(R\), the paid numerical requests and the realized
component recipe. In particular
`Integration/NativeComponentRecipe.lean:117–128` gives the
`Yamen.Payment` and licensed Horizon at those same levels,
and `ActualRunNativeComponentRecipe.on_run` lines 34–54
identifies their stage and kernel with the original Run.
The attachment is not a claim that an arbitrary selected
history has these receipts.

## 2. Normalized principal inverse and its periodized weighted row

At native step \(k<N\), write \(A\) for the Run levels,
\(L=(A.S.block\,k).val\), \(j=A.clock.J(k+1)\), and
\(b_k=A.clock.hatBeta(k)\).
Use the canonical forest \(\mathrm{green}\) of the actual step;
its predecessor choices in
`RG08/Line/Pine.lean:17–51,53–79` move one coordinate
toward the embedded root, staying inside the centered
block. Its free bonds are a residual gauge slice as in
the root-tree coordinates of CM4–CM5. The particular
within-block order can vary; none of the incidence bounds
below needs a fixed order.

For the principal Hessian, the exact source germ
`PCalc/Chart.lean:24–32,78–84` is
`tested`: the unmasked direct and row-square action,
cubic and quartic atoms, plus `noiseTaylor`, with the
kernel penalty normalized by taking out the scalar beta.
The separately defined degree-two loop action is *not*
part of `mainTerm`. Nor is the regular or forced
activity included in `tested`.

At the all-flat identity the main masked action through
quadratic order agrees with this unmasked principal germ,
by CM4: \(\mathrm{chord}^2/2=\mathrm{price}\),
all masks and row gates are inactive, and cubic and quartic
second derivatives vanish. The actual noise has its
deterministic Min/Best branch there; its Hessian is the
actual predictor derivative square, by CM3–CM4. The free
matrix of the source germ on the forest is identified in
`Push/FREE_RESOLVENT/Flat.lean:80–83,124–125,168–181`
and `Push/FREE_RESOLVENT/Test.lean:32–36`. Equivalently,
`RG08/Line/Inversion.lean:17` names the principal matrix
\(K(\mathrm{metric})+\mathrm{kernel.penalty}\,\mathrm{probe}^*
\mathrm{probe}\) on full native coordinates. The exact germ
identity is important: the \(\mathrm{probe}\) in this free
form is the principal native prediction derivative, not a
substitute block averaging matrix. It matches the derivative
calculation of CM4 at the same flat input.

Use the actual formal chain `RunFormalChain.fromRun R`
(as in `Integration/OriginalMarkedHeatCovariance.lean:17–28`).
`Integration/ActualNativeKernelDictionary.lean:95–111,113–125`
gives the exact native finite-period matrix matches and
identifies the inverse Hessian on the canonical forest
as the principal submatrix of `NativeLine`. Denote this
normalized inverse on the independent free coordinates by
\(\Gamma_0\). It is positive definite through the
actual kernel's inverse theorem; see
`Comparison/RG02/Bulk/Admits.lean:49–58`.

The paid cover estimate in
`Integration/NativePaidCovarianceRows.lean:21–47`
is `market_paid` for the actual covariance kernel, with
price \(e^8(\log b_k)^5\). Apply it with the Run's same
Horizon and the attached `Yamen.Payment`. The definition
`RG08/Cell/Release.lean:37–47` gives both absolute
row and column cover costs at exponent
\(\sigma_k/L\), where
\[
       \sigma_k=\mathrm{PlanCurve}
                  (G,A.clock.kernel,R.metals.K,j)>0 .
\]
The distance at scale 1 is the lattice cover \(\ell^1\)
distance (`Pert/Bulk/Sites.lean:10–11,28`,
`Pert/Bulk/Tails.lean:11`).
There is no need for a new covariance localization estimate
to pass this cost to the periodic box. If
\(M_{uv}\) is the periodized row, `Matches` means each
entry is a sum of the corresponding cover fibers. Its
weighted absolute row at periodic max-distance satisfies
\[
 \sum_v |M_{uv}|e^{(\sigma_k/L)d_\infty(u,v)}
 \le \sum_{y\in{\rm cover}}
             |K(\mathrm{lift}\,u,y)|
                   e^{(\sigma_k/L)|\mathrm{lift}\,u-y|_1}.
\]
This follows by the triangle inequality and the fact that
periodic max-distance is at most the cover distance of
every representative. Sum separately over the finite
coordinate types. In fundamental SU(2) in four dimensions
there are \(4\cdot3=12\) positive-link and color types.
The forest compression is a submatrix, which cannot
increase an absolute row sum. Thus \(\Gamma_0\) obeys
the weighted row estimate
\[
  \|\Gamma_0\|_{\chi_0}\le 12e^8(\log b_k)^5,\qquad
                         \chi_0=\sigma_k/L.                    \tag{1}
\]
This is the weighted extension of the ordinary periodized row
estimate in `Integration/NativeFiniteMatrixCosts.lean:42–85`.
Neither that theorem's unweighted final statement nor the
present weighted estimate introduces a number-of-sites factor.

The physical Hessian of the prior principal plus aligned noise
is \(\beta\,\Gamma_0^{-1}\), where
\(\beta=R.family.path.\beta\,N\,p\,(k+1)\) is the actual
preceding-field scalar. In the negative log noise this is
precisely \(\rho=\beta\,\varepsilon\) times the prediction square.
The reference inverse for this part is therefore
\[
                              G_0=\Gamma_0/\beta ,
\]
not \(\Gamma_0\). By the band condition in
`RG/History.lean:209`, \(\beta\ge b_{k+1}/2\ge b_k/2\).

## 3. Width and finite-stage budgets on the same schedule

The same native attachment buys a lower bound on the
width in (1). Its `PaidRequests` condition for the
function `numeric s T C`,
`Integration/ActualRunNativeComponentRecipe.lean:56–69`,
is defined in
`Integration/NativeDiagonalClockRequest.lean:43–49`.
For each fixed \(n\), eventually every
\(i\le A.clock.J(k+1)\) is paid by
\(1+\log\log b_k\).
Use the fixed index \(n=0\) and \(i=j=A.clock.J(k+1)\).
The numerical function is the inverse of the positive width
`NativeComponentRecipe.width` in
`Integration/NativeComponentRecipe.lean:67–88`.
Follow that width, `Redo.reef`, to
`RG08/Redo/Pepper.lean:29–31`. It is at most
`Yamen.honesty`. The definitions
`RG08/Yamen/Peak.lean:14,36–49` give
\(\mathrm{honesty}(j,0)\le\mathrm{trod}(j)\),
and \(\mathrm{trod}(j)\le\mathrm{Supplies.Strip}(j)\).
The latter is
\(\min(\mathrm{PlanCurve}(j),\mathrm{curve}(j))\)
by `RG08/Supplies/Caps.lean:42–45\).
The attached identity of the actual quote and kernel
matches this \(\mathrm{PlanCurve}\) with \(\sigma_k\)
in (1). Therefore for all sufficiently fine native levels,
\[
                    \sigma_k\ge(1+\log\log b_k)^{-1}.           \tag{2}
\]
Also `Integration/NativePaidRootFieldColumns.lean:25–29`
gives \(L\le\log b_k\) on the attached payment. The
coupling schedule has
\(b_{k+1}=b_k+G.slopeConstant\,\log L\), so
\(b_{k+1}/b_k\to1\).

For the preceding path width \(\sigma_{\rm path}\), the
`Calendar.Fits.logCost` condition in
`RG/History.lean:106–109` implies both
\(\sigma_{\rm path}^{-1}\le L\) and \(C\le L\) for the
relevant level \(k+1\). The scalar \(C\) is its path
budget. The same level has support exponent
\(\kappa=100\) by the public receipt above and
\(B=\lceil(\log b_{k+1})^2\rceil\) by the source's actual
budget definition. The patch order \(j\) obeys
`stepSlow` (line 93 of `History`), so \(j\le J(0)+k+1\).
Since all odd block ratios are at least 3, the scale at
level \(k\) is at least \(k\log 3\); the gauge is simple
and its slope positive. Consequently \(j=O(b_k)\)
with fixed schedule-dependent constants. No extra stage
subpower assumption on \(j\) is needed here.

Use the weighted exponent
\[
 \chi=\min\{\chi_0,\sigma_{\rm path},\kappa/[4(2B+1)],
                          1/[2L(j+6)],1\}>0 .
\]
The bounds just obtained give a common positive schedule
constant \(c\) such that eventually
\[
                    \chi\ge\frac{c}{b_k(\log b_k)^2}.          \tag{3}
\]
This loose lower bound is ample on a physical cube whose
native side in cells grows like \(a_k^{-1}\).

## 4. Add the actual loop and regular flat Hessians

At identity on the fixed finite-regulator all-good
neighborhood, the full prior representative's forced gas
equals 1. The remaining difference between its full
conditional flat action Hessian and the principal plus
noise quadratic form is exactly the quadratic-loop
Hessian and the regular-additive Hessian. Denote their sum
by \(E_k\) on the same forest coordinates. In particular
the loop terms are not multiplied by \(\beta\) in this
difference: see `RG/PathActions.lean:223–229` and the
separate `PCalc/Chart.loop` definition.

The weighted loop row bound from CM5 §2 and the regular
row bound CM5 (3) apply unchanged to the chosen
\(\mathrm{green}\) forest submatrix:
\[
 \|E_k\|_\chi\le
       48e^{2\chi}\Lambda + M_R,\qquad
 M_R=\frac{12\delta_{\rm reg}}{t_0^2}
           (2B+1)^4\frac{2}{e\kappa}
             W\!\left(\frac{\kappa}{4(2B+1)}\right).             \tag{4}
\]
These are bounds on the actual full finite-regulator
Hessian terms, not inferred from the formal Gaussian
vertices. The assignments from `History.lean:70–77`
at level \(k+1\) give
\(\Lambda=2\,\mathrm{monitor}(k+1)^{\theta(J(k+1))}\),
\(\delta_{\rm reg}=b_{k+1}^{-11/10}\), and
\(t_0=b_{k+1}^{-1/2}\mathrm{monitor}(k+1)\).
The monitor is \(\exp[(\log\log b_{k+1})^2]\), and
\(\theta\le1\) by `Fits.thetaRange\).
Hence \(\Lambda=b_k^{o(1)}\) from above.
The shell estimate \(W(\gamma)=O(1+\gamma^{-4})\)
in CM4, the fixed \(\kappa=100\), and \(B=O((\log b_k)^2)\)
give \(M_R=O(b_k^{-1/10}(\log b_k)^{16})=o(1)\).
Thus \(\|E_k\|_\chi\le b_k^{o(1)}\) from above.

From (1),
\[
        \|G_0\|_\chi\le A_k :=
                    \frac{12e^8(\log b_k)^5}{\beta}.
\]
It follows that \(A_k\|E_k\|_\chi\to0\) uniformly in the
retained cutoff and period, in particular it is eventually
less than \(1/2\). Let \(H=G_0^{-1}+E_k\), the full
actual flat conditional Hessian on the independent
non-tree coordinates. Since both components are real
symmetric and \(G_0\) positive definite, the ordinary
operator-norm estimate
\(\|G_0^{1/2}E_k G_0^{1/2}\|\le
 \|G_0\|_\chi\|E_k\|_\chi<1\)
shows that \(H>0\). The weighted row norm is
submultiplicative, as in CM5. The inverse expansion
\[
   H^{-1}=(I+G_0E_k)^{-1}G_0
          =\sum_{n\ge0}(-G_0 E_k)^nG_0
\]
converges in that finite weighted norm. Thus
\[
        \boxed{\quad \|H^{-1}\|_\chi\le 2A_k \quad}              \tag{5}
\]
for all sufficiently fine native levels of the **issued**
Run, uniformly in \(N,p\) with \(k<N\). The finite matrix
inverse here is the actual flat conditional Hessian inverse,
including the loop and regular terms, with the source's
native forest coordinates. This argument does not require
the separate \(c_{\rm dir}^{-1}\) stage condition of CM4.

The dimension and gauge conventions in (5) are explicit:
the inherited \(\Gamma_0\) is compressed to its actual
free tree coordinates, and \(E_k\) is restricted to the
same coordinate subspace. No inversion of a singular
full-gauge matrix or change of volume normalization occurs.

## 5. Consequences for the flat Gaussian comparison

As in CM5 (1), define the real linear Gaussian conditional
family with this \(H\), the exact predictor derivative
\(P\) and any prescribed real full output cochain \(W\).
Its covariance is \(H^{-1}\) independent of \(W\),
even if its mean has escaped a nonlinear compact chart.
From (5) each covariance entry is bounded by
\(2A_k e^{-\chi d_f(i,j)}\).
The weighted direct Hessian bound (4) of CM5 grows at
most polynomially in \(b_k\): the paid \(C,L\) are at
most logarithmic, \(j=O(b_k)\), \(\rho=\beta\varepsilon\)
for the fixed positive published penalty, and the regular
and loop error just estimated is subpower. Thus the
principal covariance normalization and the Gaussian
maximal-correlation proof in CM5 §4 yield exponential
conditional covariance for bounded local functions, with
a numerical prefactor at most polynomial in \(b_k\) and
fine-lattice exponent \(\chi\).

The scores of the full observed linear Gaussian model
are \(S_e=\rho\langle X,(PA)_e-W_e\rangle\).
The exact linear \(\ell^1\) prediction row bound is
\(S_P=24r+L\) and its fine support radius is
\(h_1=L(j+6)\). As in CM5 §5, each unit color contributes
an \(\ell^1\) factor at most \(\sqrt3\).
Equation (5) then gives
\[
 |\operatorname{Cov}(S_e,S_f\mid W)|
       \le 6e\,\rho^2 S_P^2 A_k\,e^{-\chi Ld_c(e,f)},           \tag{6}
\]
since \(2\chi h_1\le1\). This is a bound at all fixed
full linear outputs, with no conditioning on missing
interiors. The prefactor is at most a polynomial in
\(b_k\), while \(\chi L\) is bounded below by the inverse
polynomial scale in (3). For cubes \(n_k\) of fixed
positive physical size, (6) thus meets the growth
condition CM1 (11) for its Gaussian counterpart.
Indeed \(\log n_k\) has order \(b_k\), while
\(n_k\chi L\) grows faster than any polynomial in
\(b_k\).

The remaining gap for this conditional route is now
outside the flat positive inverse: the compact posterior
at arbitrary fully observed coarse field, including
nonempty forced flags, possible fallback frame components,
and nonlinear deviations from the aligned reference.
The linear comparison has no uniform compact chart-tail
statement for arbitrary prescribed \(W\). Neither (5)
nor (6) establishes CM1 (6) for the actual compact law,
or R552an's weak block variance inequality for the
ordinary native output marginal. Those are separate
research targets.
