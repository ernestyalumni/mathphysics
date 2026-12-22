# YM-R552rareqb: independent paper review of the good-pin return and rare-pin obstruction

Target: `YM-R552rareqb-good-pin-return.md` at d29361cd2 and its base `YM-R552rareq-rare-pin-quantifiers.md` at efadffe8f. Reviewer: Codex (same model family, independent derivation).

## Result

1. **Accept the conditional joint-variance lemma and the base rare-pin counterexamples.** The projection and return formulas, weighted coefficient, weak defect bound, actual-marginal coverage estimate, and length-weighted directed edge comparison are correct under their stated hypotheses. A fixed nonzero local bad-pin charge alone does not supply the premise for absorption.
2. **Sharper weak-return estimate.** With the original notation, for any \(s\ge0\) with \(\lambda_++s>g\) and \(s<\lambda_-\), the bound is
   \[
   gB(f)+\gamma C(f)
   \ge(\lambda_--s)\operatorname{Var}f
    -\frac{g\gamma^2\delta_z}{(\lambda_++s-g)(\lambda_++s)}O_f^2.
   \tag{R1}
   \]
   In particular the full \(\lambda_-\) is available with a linear weak defect when \(0<c<1\), including with equal weights. At \(c=1,g=\gamma\), retaining the full coefficient uniformly with an \(O(\delta_z)\) error is false even for two correlated binary variables.
3. **Necessary coverage.** For a nonatomic interior marginal and zero defect, an exact return gap \(c\) requires \(p_G(x)\ge c\) almost everywhere. For a nonatomic marginal with weak defect, every \(t<c\) satisfies \(\pi_X\{p_G<t\}\le2\delta_z/(c-t)\) if \(\delta_z<(c-t)^2/(4c)\). Also \(q\ge c-4\delta_z\) whenever the marginal admits a balanced event. Thus near-unit requested coefficients constrain the permissible bad-pin mass.
4. **Actual finite-patch interface.** Enlarge an inner cube of block indices by one index layer and use its complement inside the enlarged patch as Y. The collar energy must pay the conditional variance of the entire collar at fixed X. It can do so via a weak gap for the truncated collar blocks and integrated conditional variance monotonicity, using each actual update index once. A bounded defect on the actual joint pinned law transfers directly to the trial law by prediction-error infima, without transferring conditional row minorizations or correlations individually.
5. The native return gap, conditional collar gap, outer mean defect, geometric threshold, downstream persistence, and free-root estimates remain open. The stronger abstract coefficient supplies no native-law estimate.

## Labels

All mathematical arguments here are **conjectured** under the repository's convention for paper proofs, with a same-family review of the two pinned notes. The finite examples and calculations are exact on paper. The native-law hypotheses cited from R552bg, R552bi, R552star and CMV7root are conditional inputs, not established by this audit. No measurements, numerical solver, or external model call.

## Evidence

### 1. Exact projection identities and the improved weak inequality

The fixed exterior is suppressed throughout this calculation. Let \(H=L^2(\pi_z)\), \(H_0\) its centered subspace, \(P=E[\cdot\mid X]\), \(P_Y=E[\cdot\mid Y]\), and \(M_G\) multiplication by \(1_G(Y)\). The commutation \(M_GP_Y=P_YM_G\) follows from Y-measurability. Thus \(Q=M_G(I-P_Y)\) is a self-adjoint idempotent, and so is \(R=I-Q\). Both \(P\) and \(R\) fix constants, commute with centering, and contract oscillation because they are conditional averages (R is the identity on bad Y). This validates Sec. 1, Eqs. (1)--(3) of the target.

On functions of X, \(K_G=PRP\) is positive, self-adjoint, contractive and Markov. Explicit conditioning gives
\[
(K_GF)(x)=(1-p_G(x))F(x)+
          \int_G\pi(dy\mid x)\int\pi(dx'\mid y)F(x').
\]
For centered F(X),
\[
D_G(F)=\langle F,(I-K_G)F\rangle
      =\|QF\|^2=\|F\|^2-\|RF\|^2.
\]
Reversibility also follows directly since the non-holding transition measure is \(\int_G\pi_Y(dy)\pi(dx\mid y)\pi(dx'\mid y)\), symmetric in x and x'. Therefore the ordered-edge identity in Eq. (3) uses the factor 1/2.

Center f and use \(W=\|f\|^2\), \(S=gR+\gamma P\), \(L=\langle f,Sf\rangle=g\|Rf\|^2+\gamma\|Pf\|^2\). The return hypothesis at \(F=Pf\) implies
\[
\|RPf\|^2\le (1-c)\|Pf\|^2+\delta_z O_f^2 .
\]
Write \(a=\|Rf\|\), \(b=\|Pf\|\). The crucial estimate is
\[
\|Sf\|^2\le g^2a^2+\gamma^2b^2+2g\gamma a
                  \sqrt{(1-c)b^2+\delta_zO_f^2}.
\tag{R2}
\]
For zero defect, the cross term gives the largest eigenvalue \(\lambda_+\) of the scalar matrix
\[
\begin{pmatrix}
 g&\sqrt{g\gamma(1-c)}\\ \sqrt{g\gamma(1-c)}&\gamma
\end{pmatrix}
\]
as in the target. The characteristic equation is
\((\lambda_+-g)(\lambda_+-\gamma)=g\gamma(1-c)\).
Hence \(L^2\le W\|Sf\|^2\le\lambda_+WL\), yielding \(L\le\lambda_+W\) and the claimed \(\lambda_-\) on subtraction. Since the roots sum to \(g+\gamma\) and have product \(g\gamma c>0\), \(0<\lambda_-\le\min(g,\gamma)\). Testing F(X) gives the exact converse \(D_G(F)\ge\lambda_-/g\operatorname{Var}F\) if the joint gate is at least \(\lambda_-\). More generally any joint coefficient \(\alpha\) and weak defect d imply the return inequality with coefficient \(\alpha/g\) (clipped at 1 if the variance sector is trivial) and defect d/g. These converses concern the abstract class of all bounded tests. When only gauge-invariant joint tests are admitted, they give a converse on the X-tests whose extensions are admissible.

For the stronger weak inequality let \(u=\lambda_++s>g\). Young's inequality in (R2) gives
\[
2g\gamma a\sqrt{(1-c)b^2+\delta_zO_f^2}
\le g(u-g)a^2+
    \frac{g\gamma^2}{u-g}[(1-c)b^2+\delta_zO_f^2].
\]
The characteristic equation and \(s\ge0\) imply
\((u-g)(u-\gamma)\ge g\gamma(1-c)\).
Consequently
\[
\|Sf\|^2\le uL+\frac{g\gamma^2}{u-g}\delta_zO_f^2.
\]
Cauchy--Schwarz now gives \(L^2\le W(uL+\frac{g\gamma^2}{u-g}\delta_zO_f^2)\). If \(L\le uW\) the conclusion is immediate. Otherwise divide by L and use \(W/L<1/u\). In either case,
\[
L\le uW+\frac{g\gamma^2}{u(u-g)}\delta_zO_f^2.
\]
Subtract from \((g+\gamma)W\) to obtain (R1). Since \(u-g=\lambda_+-g+s\ge s\), this also proves the target's Eq. (7) with a possibly smaller error. If \(c<1\), then \(\lambda_+>\max(g,\gamma)\); take s=0. At c=1 the same is possible when \(\gamma>g\). Otherwise choose positive s (or use the original Eq. (7)). Neither derivation requires assuming a common exact essential-infimum gap on the good pins.

**Exact sharpness and a limitation at c=1.** Let X,Y be symmetric signs with strictly positive joint probabilities \((1+rxy)/4\), \(0<r<1\), with G all Y. Then for every F(X), \(D_G(F)=(1-r^2)\operatorname{Var}F\). On the two-dimensional span of X,Y the two conditional projections have principal angle cosine r. In orthonormal coordinates their sum with weights g, gamma has eigenvalues \(\lambda_\pm\) above with \(c=1-r^2\). For g=gamma=1, the joint test f=X+Y has Var f=2(1+r) and B(f)+C(f)=2(1-r^2), so its quotient is exactly 1-r. For a claimed return coefficient c=1, the weak hypothesis holds for all F with \(\delta_z=r^2/4\), because \(\operatorname{Var}F\le O_F^2/4\). Yet the loss from the full joint coefficient 1 on f is \(2r(1+r)\), while \(\delta_z O_f^2=4r^2\). Their ratio diverges as r tends to zero. A universal loss-free O(\(\delta_z\)) bound at c=1 and equal weights is therefore impossible. The target's positive s is valid there.

For a target coefficient \(0<t<\min(g,\gamma)\), the strict inequality \(\lambda_->t\) is equivalent to
\[
g\gamma c>t(g+\gamma-t).
\tag{R3}
\]
This follows by evaluating the monic characteristic polynomial at t, where the larger eigenvalue exceeds t. The exact abstract positivity statement is not itself sufficient to pass a particular finite-size threshold.

### 2. Weighted good coverage and counterexamples to weaker conditions

The target's Eq. (10) follows from the conditional good law \(\nu=\pi(\cdot\mid G)\) with \(q=\pi(G)>0\):
\[
D_G(F)
=q\{\operatorname{Var}_\nu F-
          \operatorname{Var}_\nu(E_\nu[F\mid Y])\}.
\]
Let \(m=E_\nu F\). Then \(m\) lies in the closed interval between the essential bounds of F and
\[
q\operatorname{Var}_\nu F
=\int p_G(x)|F(x)-m|^2\pi_X(dx)
\ge p_*\big(\operatorname{Var}_{\pi_X}F-
                        \delta_{\rm cov}O_F^2\big).
\]
This uses precisely the marginal \(\pi_X\), not the good-law marginal, in the coverage exception. Combining with the good-law predictor bound proves Eq. (10). For the covariance-to-predictor step, put F in [0,1] by normalization, \(b=E_\nu[F\mid Y]\), and write \(V_b=\operatorname{Var}b=\operatorname{Cov}(F,b)\). The signed inequality gives \(V_b\le\rho_1(V_F+V_b)/2+\eta\), whence \(V_b\le\rho_1 V_F/(2-\rho_1)+2\eta/(2-\rho_1)\). Specify \(0\le\rho_1<1\) and \(0<p_*\le1\) (the intended ranges, as in R552bi).

The product coefficient \(p_*(1-\rho^2)\) is sharp for the exact information used here. For example, take uniform binary X, an independent good indicator with probability q, and at good pins observe a noisy binary sign of X of correlation \(\rho\). Then \(p_G=q\) everywhere, the good-law predictor has squared norm ratio \(\rho^2\), and \(D_G=q(1-\rho^2)\operatorname{Var}F\) for every F(X). In particular perfect coverage q=1 says nothing about a positive return gap uniformly in a family if the good-law angle can tend to one. Conversely a small marginal bad-pin probability is compatible with an interior region never returning, as the rare-pin obstruction suggests.

The target's minorization bound is valid: use
\(D_G(F)=\inf_h\int1_G|F(x)-h(y)|^2d\pi\)
and dominate the joint measure on G by \(c_0\pi_X\otimes\nu_z\). Its exact example of edge labels gives diagonal holding probability \(1-q/2\), off-diagonal probability \(q/[2(n-1)]\) and centered gap \(qn/[2(n-1)]\). Mixing with the product measure by \(\epsilon\) improves the guaranteed gap to \((1-\epsilon)c+\epsilon q\), and the common conditional overlap on good labels is exactly \(\epsilon q\). Thus positive good-pin return is strictly weaker than common row minorization.

**Tighter necessary conditions.** For any measurable A in X, F=1_A has
\[
D_G(1_A)\le \int_A p_G(x)\pi_X(dx)
\]
by nonnegativity of K_G on nonnegative functions and removal of the holding contribution. If A lies in \(A_t=\{p_G<t\}\) and \(a=\pi_X(A)\), the weak return condition gives
\[
\delta_z\ge a[c(1-a)-t].
\tag{R4}
\]
For arbitrary marginals take A=A_t and \(1-a\ge(q-t)/(1-t)\) for \(t<q\). If positive, the sharper denominator in the target's coverage conclusion is \(c(q-t)/(1-t)-t\); division bounds a by \(\delta_z\) over that denominator and implies the author's weaker bound for \(t<cq/4\).

If \(\pi_X\) is nonatomic, any set of positive measure admits subsets of arbitrary smaller positive measure. For delta=0, if any \(t<c\) had \(\pi_X(A_t)>0\), take a sufficiently small positive a in (R4), a contradiction. Thus \(p_G\ge c\) almost everywhere. For weak delta and \(t<c\), let \(a_0=(c-t)/(2c)\). If \(\pi_X(A_t)\ge a_0\), a subset of measure a_0 would force \(\delta_z\ge(c-t)^2/(4c)\). If delta is strictly below this, use A=A_t in (R4) with measure below a_0 to get \(\pi_X(A_t)\le2\delta_z/(c-t)\). In a discrete marginal, testing a single atom of mass a instead gives \(p_G(x)\ge c(1-a)-\delta_z/a\). These are necessary conditions on the return, not equivalent to (8)--(9).

If a measurable A of mass 1/2 exists, then \(D_G(1_A)\le q/4\) by the Bernoulli conditional-variance bound. Applying (4) gives
\[
q\ge c-4\delta_z.
\tag{R5}
\]
After outer averaging this gives a necessary surviving mean good-pin mass at least c when the defect vanishes. Use this on the actual interior marginal only if it has a balanced admissible event. For example if one can establish \(g=\gamma=1\), a threshold t requires \(c>2t-t^2\) by (R3), so even at perfect collar and good-inner coefficients, the return may need coverage close to one. At the side-six threshold approximately 0.86602 of R552star the required c exceeds 0.9820, and at the side-eight threshold approximately 0.60515 it exceeds 0.8440. These are conditional arithmetic illustrations. They do not assert either g or gamma on the native law, and use the final footprint's threshold.

### 3. Return powers and directed-edge incidence

The spectrum of K_G lies in [0,1] by its compression of R. Thus for one positive integer m, \(1-K_G^{2m}\le2m(1-K_G)\) by scalar functional calculus. The target's contraction criterion yields \(c=(1-a)/(2m)\) and \(\delta_z=b_z/(2m)\) for \(0\le a<1\) and \(b_z\ge0\). Conversely \(\|K_GF_0\|^2\le\|F_0\|^2-D_G(F_0)\), using \(1-t^2\ge1-t\). The return is Markov and contracts oscillation, so iterating gives \((1-c)^m\operatorname{Var}F+\delta_z O_F^2/c\), as stated.

For a route law with endpoint demand dominated by \(\pi_X\otimes\pi_X\) and omitted demand mass at most \(\epsilon_z\), Cauchy--Schwarz along a directed path of length l gives
\[
|F(x)-F(x')|^2\le l\sum_{k=1}^l|F(x_k)-F(x_{k-1})|^2.
\]
Integrate over paths with their demand weights. A directed edge's demand coefficient must count its crossings, weighted by l. The target's assumption bounds this edge measure by \(C\pi_X(du)K_G(u,dv)\). Both variance and Dirichlet form have an ordered-pair factor 1/2; the omitted demand has cost at most \(\epsilon_z O_F^2/2\). This proves Eq. (11) including the constants. For the measurable version explicitly require that the routed endpoint pushforward is a submeasure of \(\pi_X\otimes\pi_X\) (with the missing mass restriction), not merely a path measure of the same total mass. One obtains a weak return coefficient \(\min(1,1/C)\) when C>0 and defect \(\epsilon_z/(2C)\).

**Counterexample without length-weighted edge incidence.** On X uniform on vertices 1,...,N of a path graph, given X=x select each incident good edge label with probability 1/2; a missing edge at an endpoint is replaced by an individual bad hold label. Conditional X on a good edge is uniform on its two endpoints. Then the good return has probability 1/4 along each neighboring directed edge and holds otherwise. Its conductance is \(1/(4N)\) per oriented neighbor edge. Route each ordered independent pair by its unique path. The unweighted demand crossing \(i\to i+1\) is \(i(N-i)/N^2\), at most 1/4, so the unweighted congestion is at most N. But F(x)=x has \(\operatorname{Var}F=(N^2-1)/12\) and \(D_G(F)=(N-1)/(4N)\). The hypothetical inequality \(\operatorname{Var}F\le N D_G(F)\) is false for N>2. Length-weighted crossing demand is exactly \(i(N-i)/(2N)\), since the average difference of the two endpoint indices on that crossing event equals N/2. Its congestion is \(2i(N-i)\), of order N^2 as required. This is an exact counterexample within the class of good-pin returns. A count of good transitions or visited paths without the route demand and length control is insufficient.

### 4. Outer averaging and a precise local-law interface

At each outer z, all these projections and forms must be formed with the same joint law. Choose G_z as sections of one jointly measurable event G in (Y,Z) and the defects as measurable functions of the stated pins. Mean defect control must be uniform over admissible restricted functions. Equation (12) of the target integrates at fixed z because its coefficient and the weak-defect prefactor are common. By (R1), for c<1 it is possible to retain the full coefficient \(\lambda_-\) and the new fixed prefactor \(g\gamma^2/[(\lambda_+-g)\lambda_+]\) multiplying \(\delta_z\). With variable local coefficients the corresponding weaker usable condition is the following: if the local inequality has coefficient \(a(z)\) and defect \(D(z)\), then a desired common coefficient a is valid with defect
\[
D(z)+\frac{(a-a(z))_+}{4}
\tag{R6}
\]
because \(\operatorname{Var}_{\pi_z}f\le O_f^2/4\). Thus vanishing mean coefficient shortfall together with the original uniform mean defects is sufficient. Merely knowing the mean coefficient is large is insufficient. For instance take two equiprobable outer readings, with independent balanced X,Y at one reading and perfectly locked X=Y at the other, G all Y. The joint coefficient is positive on the first and zero on the second. A bounded test chosen to equal X on the locked reading and a constant on the independent one has positive mean conditional variance but zero energy. A strictly positive perturbation at the latter reading makes the ratio arbitrarily small.

Here is an explicit overlap-compatible geometry for R552bi Section 1. At stride n and overlap h<n, \(V_i=ni+[0,n+h)^4\). Take inner index cube \(I=\{1,\ldots,r\}^4\), outer cube \(J=\{0,\ldots,r+1\}^4\), \(X=D_I\), \(Y=D_J\setminus X\), and exterior Z. Since both patch unions are boxes, Y contains the full n-site collar of X. Local trial interactions of diameter \(d_k<n-h\) read within this collar when resampling X, and far physical update indices still have the separation used in R552bi. In particular conditional on Y,Z under the trial law the interior has its local pinned law with those inner collar pins.

Use inner indices i in I and outer-shell indices j in J minus I. Define \(W_j=V_j\cap Y=V_j\setminus X\). These cover Y because inner updates are subsets of X and V_j over J cover D_J. Suppose conditionally on X=x,Z=z the shell law satisfies a uniform bounded-test weak gate
\[
\gamma\operatorname{Var}(f\mid X=x,Z=z)
\le\sum_{j\in J\setminus I}E[\operatorname{Var}(f\mid X=x,Y\setminus W_j,Z=z)\mid X=x,Z=z]
  +\epsilon_Y(x,z)O_f^2.
\tag{R7}
\]
After integrating in x, the individual truncated update cost is no larger than the corresponding physical one:
\[
E_{\pi_z}\operatorname{Var}(f\mid X,Y\setminus W_j)
\le E_{\pi_z}\operatorname{Var}(f\mid D_J\setminus V_j).
\]
Indeed the complement of W_j in D_J is the complement of V_j enlarged by X; a larger conditioning sigma-field lowers the integrated conditional variance. This supplies \(\gamma C(f)\) with defect \(E[\epsilon_Y(X,z)\mid Z=z]\). Analogously each inner block i lies in X, so integrating its exact conditional residual at Y,z produces the physical block residual at outer z. The inequality requires full physical update support inside D_J. An update crossing its outer boundary cannot be counted as a full patch update merely by conditioning on its outside part.

The shell premise (R7) is substantive. For a finite strictly positive counterexample to automatic collar payment, let X be an independent balanced bit and let Y=(Y_1,Y_2) be balanced signs of correlation r tending to one. Let G=all Y. The return on X is exact with c=1 and the X gate is exact with g=1. Take f=Y_1+Y_2 and allow only the two one-coordinate Y updates in addition to X. Here \(C(f)=\operatorname{Var}f=2(1+r)\) but the sum of their residual variances is \(2(1-r^2)\); the X energy is zero. No common positive collar coefficient gamma follows from covering Y or from the exact return. The target correctly lists a shell gap or comparison as additional input. Neither the old inner good gate nor a favorable marginal good-pin probability implies (R7).

The index lists in this construction are disjoint, even though the physical blocks overlap. In a single enlarged patch each update index is counted at most once, so no multiplicity loss occurs. Any duplicate index with nonnegative energy weight contributes its total assigned weight; if every total weight is at most M, replacing the weighted sum by the unit-rate sum divides the gate and defect by M. Across translates of J in the interior, each update index appears in exactly |J| placements, already the normalization in R552bg and the R552star coefficient identity. Do not charge this again. Retaining the old I certificate after adding new index support would be invalid. The footprint J is a cube, and its own threshold, for example the side-eight threshold if r=6, is the one to use conditional on the corresponding R552star certificate. Boundary truncations are either separately covered by R552bg's shape hypotheses or omitted for R552bi's central interior tests.

For the actual (potentially nonlocal) induced law, a bound on the conditional X law given the standard inner collar alone need not hold after conditioning further on Z. For example, let the two inner signs A,B be independent and let a distant observation Z equal AB with probability 1-\(\epsilon\) and its opposite otherwise, with 0<\(\epsilon\)<1/2. When Y is constant the unconditioned inner law is product with unit gap for the two single-sign updates. At fixed Z=z the pair A,zB has correlation 1-2\(\epsilon\). Its balanced sign-sum test has conditional quotient 2\(\epsilon\), by the binary calculation in Section 1 above. Thus conditioning on additional exterior data can destroy a uniform inner gate even for strictly positive finite probabilities. The original note's fixed-joint-law stipulation is essential. A safe quantitative transfer is available without assuming this consistency for the actual law. Let \(\pi_z\) be the actual D_J law given the prescribed outer collar z, \(\widetilde\pi_z\) its trial conditional, and \(\tau_z\) their total variation (supremum of expectation differences for functions in [0,1]), with mean tau vanishing as in R552bg/bi. For normalized f, each integrated conditional variance, including B(f), is an infimum over squared prediction errors with predictors clipped to [0,1]. The errors, including those multiplied by the fixed good-event indicator, lie in [0,1]. Hence each of these forms and the variance changes by at most \(\tau_z\), uniformly in f and in the common G_z. The return inequality verified on \(\pi_z\) therefore transfers to \(\widetilde\pi_z\) at coefficient c with defect \(\delta_z+(1+c)\tau_z\). A direct collar inequality at gamma using L physical shell indices transfers at defect cost \((\gamma+L)\tau_z\). If using the original q_y^I inner bound of R552bi on the trial law, the (clipped) good-pin inner defect averaged over trial Y differs from that over actual Y by at most its uniform bound times \(\tau_z\). Thus all three ingredients can be combined on the same trial joint law; there is no need to transfer individual values \(p_G(x)\), conditional row measures, or their good-law angles. Alternatively if all ingredients and (12) are already proved on the actual joint law, transfer the entire combined inequality once, with cost \((a+|J|)\tau_z\) for unit weights and final gate a.

The outer collar z is averaged under the actual collar law. For a translated local patch inside a larger trial box, the resulting z distribution differs from its actual distribution by the larger-box mean TV cost (R552bg (2)--(3)). Clip the combined defect at a/4 before this last transfer, because the trivial variance/range inequality applies even without energy. This makes the bounded-cost averaging legitimate. The inner good-pin event, actual-law return, and shell-gap defect must be chosen measurably and uniformly over restricted bounded tests. For the gauge-invariant test class, restriction at pinned coordinates preserves invariance under the subgroup trivial at the pinned boundary vertices. For any use of a restricted return class, require that Pf lies in the class when f is admissible. A sufficient alternative is the original hypothesis for all bounded F(X). An independent return estimate with the correct coefficient and vanishing mean defect, plus (R7), is still missing.

### 5. Base rare-pin paper controls

The base pinned note's Section 1 quantifier example is exact: for pinned y=j, the two-coordinate coupling has uniform marginals, and the fixed-test covariance is c times the product of two first Walsh coefficients at j. Cauchy--Schwarz and the orthogonality of those coefficients give the 1/M uniform bound. A pin-adaptive choice of the two j-th coordinates gives covariance c/4 at each pin. The countable determining class on a standard Borel space can be constructed from a countable generating algebra and rational simple functions, dense for each pinned probability in L^2. This justifies measurability of the uniform bounded-test violation. This is consistent with R552bg Eq. (1) and R552bi Eq. (2), which use uniform bounded-test defects averaged over the actual collar law.

For the transfer example of Section 2, the upper 3x3 block is a perturbation of diag(1,1/2,1/2) with absolute row sum of the off-diagonal perturbation 2t^2. Hence its least eigenvalue is at least 1/2-2t^2. The Schur complement is at least \(8t^2-(2t^2+t^6)/(1/2-2t^2)>0\) for sufficiently small t. The positive eigenvalues and Perron vector give a stationary reversible positive Markov chain with nontrivial transfer eigenvalue ratio tending to 1/2. Three-leg bridge weights at (*,*) are t^2/2 for each same-sign path, t^4 for opposite signs, at most O(t^4) when a marker is inside, and smaller terms through state 0. Both residual variances of the sign-sum test tend to zero while its variance tends to four. At (0,0) the all-zero path has weight 1 and every other path O(t^4) or smaller. The stationary marginal tends to state 0 and all other pins can be charged a uniform trivial cost. Thus the claimed genuine mismatch between vanishing mean uniform bounded-test defect, nonuniform standardized pinned gates, and a positive transfer gap holds.

The rare-mode construction in Section 3 holds on its explicitly discrete fixed-site geometry. Its finite product transitions are positive and reflection positive by positivity of the reversible kernels. The infinite product is time mixing since each finite collection of modes mixes and cylinder approximation bounds every L^2 correlation. For moving bounded tests at fixed sites, the probability of any omitted mode being active is at most the site count times the summable tail mass. Truncation to the finite retained alphabet permits a diagonal subsequence and L^2 limit. Thus even the strengthened finite-support moving-test mixing assertion is valid in this model. The fast product comparison has variance controlled by any covering block list via its orthogonal coordinate expansion. Comparing each integrated conditional variance through clipped predictor infima under TV gives the stated (1+|I|) defect cost uniformly in all pin-adaptive bounded tests. The fixed patch defect can be arbitrarily small positive, but no size-independent window budget follows.

For the balanced slow tests choose mode j, separated spatial sites and the normalized sum S_M. Every relevant cube contains at most one selected site; an exterior same-column bit within bounded time separation predicts it with square error \(2p_j(1-p_j)(1-\lambda_j^d)\). The Lipschitz rescaling divides by \(M p_j(1-p_j)\), canceling the rarity factor. Summing the normalized update counts gives a bound independent of M, proportional to \(a_j\|\chi'\|_\infty^2\). Choose steeper profiles, then j sufficiently high, then M by the CLT, and finally the windows, each fixed before the regulator returns. This contradicts any R(omega,theta), omega>0, theta<1, in CMV7root Eq. (3.1) because the variance approaches 1/4 and the energy zero. These controls refute the abstract inference from a small fixed local charge plus mixing. They are not native-continuum models.

For the relative-cost amplifier of base Section 5, the displayed oscillation estimate follows by the mean-value theorem with Lipschitz derivative, since varying one cube can affect only one template copy. The error has size O(M^-1/2) relative to the squared normalized oscillation and there are O(M) normalized affected updates. The bounded local penalty density must be measurable and admitted into the reflected cylinder process of CMV7root along with the template and energy densities. If applying single-phase mixing to the template process alone, this still suffices under the root's relative mixing of the enlarged process: disintegrating over its invariant sigma-field yields the same template factor law almost surely, since that stationary factor is ergodic. The conditional separated-copy limit with one penalty or energy factor therefore averages to its mean times the product template law. The resulting coefficient is exactly for e+d rather than e. The relative premise d<=b Var(x)+A e(x) with b below the root improved coefficient then implies \(e\ge[\omega c_*(\theta)-b]/(1+A)\operatorname{Var}x\). It must hold on the returned evolved template limits used for propagation, with common constants. No assertion that the ordinary weak squared-generator defect has already furnished such a root inequality is justified; the base note explicitly does not make it.

## Requested clarifications

- State the jointly measurable good event, the common pinned-law requirement and the range \(0\le\rho_1<1\), \(0<p_*\le1\), \(0\le a<1\) for the normalized covariance, coverage, and power criteria. Clarify the endpoint demand submeasure in the measurable edge comparison.
- For a native application to overlapping physical blocks, instantiate the full enlarged patch and shell premise (R7), state the unit index incidence, and transfer forms rather than conditional rows through TV. The threshold corresponds to the enlarged patch. The original Section 5 already recognizes the need for a collar gap; this review makes that requirement explicit in the established geometry.
- For the base localized amplifier, require the bounded local cost density to be measurable and included with the reflected process under the root's native input, and require the relative estimate uniformly over the relevant returned template limits.

## Not done / not checked

The proofs here do not supply the good joint-law angle, conditional pin coverage, actual return contraction, shell gap or route congestion on the native SU(2) law. No native-law measurement, conditional pin sampling, source-Lemma certificate, verification of R552star's rational conic certificates, or full independent re-review of CMV7root's underlying infrared/native hypotheses is performed. R552star and CMV7root thresholds and geometry are used only as their stated conditional interfaces; the exact cited source locations are Sections 4 and 3--4, respectively, of the note versions and source pins already identified in the base review, Section 1. No master edit or integration.

## Resume here

The conditional paper lemma and base counterexamples survive. For a closer-to-threshold use of the good-pin route, (R1) removes the coefficient loss for c<1, and (R7) specifies an independently testable conditional shell gate. Establish the native hypotheses on one complete enlarged physical patch with the correct actual/trial conditioning. Keep the common threshold and vanishing averaged test-uniform costs explicit. Until a native estimate gives those quantities, the route is an abstract criterion.
