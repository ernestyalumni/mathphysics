# YM-R552rareqc: independent paper review of the weighted gate and weak dilation

Target: `YM-R552rareqc-weighted-gate.md` at dbcb8bf18, following the binary good-pin result at 6b3a15e5d. Reviewer: Codex (same model family, independent paper derivation).

## Result

1. **Accept the conditional weighted gate.** The positive-contraction dilation, direct proof, weighted return kernel, weak estimate (5), Gaussian taper obstruction and geometric threshold (10) are correct. The weak proof uses bounded physical functions only and pays for its stated slack. There is no unaccounted projection loss.
2. A stronger weak bound is available for \(0\le s<\lambda_-\) and \(\lambda_++s>g_{\max}\):
   \[
   B_w(f)+\gamma C(f)
   \ge(\lambda_--s)\operatorname{Var}f
       -\frac{\gamma^2\delta_z}
         {(\lambda_++s-g_{\max})(\lambda_++s)} O_f^2.
   \tag{W1}
   \]
   This keeps the full \(\lambda_-\) for \(0<c<g_{\max}\), or \(c=g_{\max}\) and \(\gamma>g_{\max}\). At \(c=g_{\max},\ 0<\gamma\le g_{\max}\), a strictly positive rare binary law disproves any uniform loss-free \(O(\delta_z)\) bound, including unequal weights.
3. The coefficient is sharp even for genuinely varying binary weights on an independent product law. A balanced X-event forces \(Ew\ge c-4\delta_z\), so a near-unit finite-size threshold constrains the mean available weight as well as its return angle.
4. On the same fixed measurable w, the weighted return and integrated conditional gate transfer through joint-law TV. If changing w across the two laws, a one-sided mean weight deficit is additionally required. A close-TV pair of strictly positive inner laws can have exact pinned gate weights differing by nearly one. A flexible truncation-level version of the target's (7) gives exponentially small weak defect for a widening Gaussian taper at any fixed fraction of the unweighted return coefficient.
5. This is an abstract finite-patch criterion. The native weighted return, collar comparison, actual/trial mean costs and downstream persistence remain open.

## Labels

**Conjectured** under the repository's convention for natural-language proofs. The conditional lemma is accepted by a same-family independent paper review, with exact finite counterexamples and sharper paper inequalities. No measurement, simulation, model call, or hardware claim.

## Evidence

### 1. Projection dilation and its weak use

Write \(g=g_{\max}\), \(P=P_X\), and \(Q=Q_w/g\). Since w(Y,z) commutes with \(P_Y\),
\[
Q=(w/g)(I-P_Y),\qquad 0\le Q\le I,qquad Q1=0.
\]
Thus Q preserves the centered space \(H_0\). The return hypothesis (target Eq. (1)) for centered F(X) is
\[
\langle F,(I-Q)F\rangle
\le (1-c/g)\|F\|^2+(\delta_z/g)O_F^2.
\tag{W2}
\]
For exact hypotheses, bounded functions of X are dense in the X-subspace of \(L^2\), and all operators are bounded, so the inequality extends to that subspace.

On \(H_0\oplus H_0\), use the target's dilation
\[
Q'=\begin{pmatrix}
Q&D\\D&I-Q
\end{pmatrix},\quad D=[Q(I-Q)]^{1/2},\qquad P'=P\oplus0.
\]
The spectral calculus gives \(QD=DQ\) and \(D^2=Q-Q^2\). Squaring the matrix gives diagonal blocks \(Q^2+D^2=Q\), \(D^2+(I-Q)^2=I-Q\) and off-diagonal block \(QD+D(I-Q)=D\). Therefore Q' is an orthogonal projection. Set \(R'=I-Q'\). For the physical embedding \(j(f)=(f,0)\),
\[
\begin{split}
g\|Q'j(f)\|^2&=g\langle j(f),Q'j(f)\rangle=\langle f,Q_w f\rangle=B_w(f),\\
\|(I-P')j(f)\|^2&=\|(I-P)f\|^2=C(f),\\
\|R'P'j(f)\|^2&=\langle Pf,(I-Q)Pf\rangle.
\end{split}
\]
These are exact equalities. In particular, dilating a positive contraction preserves the physical energy as a quadratic form and introduces no further error. For the last identity only \(Pf\), a bounded physical function with \(O_{Pf}\le O_f\), enters (W2). The square-root block of Q' need not preserve boundedness. Neither (W2) nor an oscillation inequality is required on arbitrary auxiliary doubled vectors. In the full space the vector (1,0) is a null mode of both residual terms, so the restriction to \(H_0\oplus H_0\) is essential for the exact angle argument.

Let \(u=j(f)\) for centered bounded f and \(S'=gR'+\gamma P'\). Put
\[
a=\|R'u\|,\quad b=\|P'u\|,\quad
L=\langle u,S'u\rangle=ga^2+\gamma b^2,\quad W=\|f\|^2.
\]
Since R' is a projection,
\[
\|S'u\|^2\le g^2a^2+\gamma^2b^2+
      2g\gamma a\sqrt{(1-c/g)b^2+(\delta_z/g)O_f^2}.
\tag{W3}
\]
For zero defect, the scalar symmetric matrix on \((\sqrt{g}a,\sqrt{\gamma}b)\) has diagonals g, gamma, off-diagonal \(\sqrt{g\gamma(1-c/g)}\). Its larger eigenvalue is \(\lambda_+\) in Eq. (2), since its trace is \(g+\gamma\) and determinant \(\gamma c\). Thus \(L^2\le W\|S'u\|^2\le\lambda_+ WL\), and subtracting \(L\le\lambda_+W\) from \((g+\gamma)W\) proves (3).

For weak return, the extra cross term obtained by separating the root in (W3) is at most \(2\gamma\sqrt{\delta_z}\,O_f\sqrt L\). For s>0, Young's inequality bounds it by \(s L+\gamma^2\delta_z O_f^2/s\). If \(L>(\lambda_++s)W\), divide the Cauchy--Schwarz inequality for the excess by L and apply \(W/L<1/(\lambda_++s)\). Otherwise the bound is immediate. The result is exactly (5), including the dimensions of the penalty. On the original space the target's direct proof sets \(R=(I-Q)^{1/2}\) and uses \(\|R^2 f\|\le\|Rf\|\). More precisely,
\[
g^2\big(\|Rf\|^2-\|R^2f\|^2\big)
=g^2\langle f,Q(I-Q)f\rangle
=E[w(g-w)\operatorname{Var}(f\mid Y)]\ge0.
\]
Discarding that nonnegative term is a conservative bound on the square of the auxiliary operator. It entails no unpaid defect, and vanishes for binary weights. The dilation and direct arguments therefore give the same guaranteed estimate.

### 2. Stronger weak bound and optimality limits

In (W3) instead set \(v=\lambda_++s>g\). Young's inequality gives
\[
2g\gamma a\sqrt{(1-c/g)b^2+(\delta_z/g)O_f^2}
\le g(v-g)a^2+
\frac{g\gamma^2}{v-g}
       [(1-c/g)b^2+(\delta_z/g)O_f^2].
\]
Because \((\lambda_+-g)(\lambda_+-\gamma)=g\gamma(1-c/g)\) and s>=0,
\((v-g)(v-\gamma)\ge g\gamma(1-c/g)\). Hence
\[
\|S'u\|^2\le vL+\frac{\gamma^2}{v-g}\delta_z O_f^2 .
\]
The preceding Cauchy--Schwarz split implies
\[
 L\le vW+\frac{\gamma^2}{v(v-g)}\delta_zO_f^2 .
\]
Subtract to obtain (W1). Its denominator is at least that of (5) for every positive s. If c<g, then \(\lambda_+>\max(g,\gamma)\) and s=0 is permitted even at equal weights. At c=g the same works when \(\gamma>g\). The formula is uniform in the law, but the prefactor diverges as \(\lambda_+-g\) tends to zero. A fixed choice of c,g,gamma with strict parameter margin, or a uniform upper bound on that prefactor times the actual defect, is needed for averaging.

**Exact sharpness.** The constant-weight correlated sign example in the target is correct. Sharpness also occurs for genuinely varying weights without X-Y dependence. Let X be a fair sign independent of Y, let Y have good probability p in (0,1), and take \(w(Y)=g1_{\{Y\text{ good}\}}\). Then \(B_w(F)=gp\operatorname{Var}F\) for F(X), so c=gp. On the invariant two-dimensional subspace of f=X times a function of Y, use the orthonormal Y basis of the good and bad indicators. In the order bad, good, the joint energy operator is
\[
\begin{pmatrix}
\gamma p&-\gamma\sqrt{p(1-p)}\\
-\gamma\sqrt{p(1-p)}&g+\gamma(1-p)
\end{pmatrix}.
\]
Indeed \(P_Yf=0\), the weighted inner term is multiplication by \(w\), and \(P_X\) on this subspace is the rank-one orthogonal projection with vector \((\sqrt{1-p},\sqrt p)\). The matrix has trace g+gamma and determinant gamma gp, so its lower eigenvalue is exactly \(\lambda_-\). All other nonconstant Y-only functions have joint energy coefficient gamma. This gives equality with truly variable w on a strictly positive product probability.

**Counterexample to uniform loss-free weak estimates at c=g, gamma<=g.** Let Y=+1,-1 fair, X a zero-one bit with
\[
P(X=1\mid Y)=p(1+rY),\qquad 0<r<1,\quad 0<p<1/(1+r).
\]
Every joint probability is strictly positive. Set w=g constant. For any F(X), \(F=a+bX\) and \(O_F=|b|\) unless b=0. Its predictor variance is
\(\operatorname{Var}(E[F\mid Y])=b^2p^2 r^2\). Thus the target return hypothesis holds for all bounded F with c=g and \(\delta_z=gp^2r^2\). Take f=Y. Then B_w(f)=0, \(\operatorname{Var}f=1\), \(O_f=2\), and Bayes' rule gives
\[
E[Y\mid X=1]=r,\qquad E[Y\mid X=0]=-pr/(1-p),\qquad
\operatorname{Var}(E[Y\mid X])=pr^2/(1-p).
\]
The joint energy of f equals \(\gamma[1-pr^2/(1-p)]\).
At c=g and gamma<=g the full target coefficient would be \(\lambda_-=\gamma\). The loss \(\gamma pr^2/(1-p)\) divided by \(\delta_zO_f^2=4gp^2r^2\) is \(\gamma/[4gp(1-p)]\), unbounded as p tends to zero. This counterexample applies also when gamma is strictly smaller than g. The original weak s and its loss in coefficient, or a different defect scaling/hypothesis, cannot in general be dispensed with at this endpoint. For c=g and gamma>g the loss-free (W1) is valid.

### 3. The weighted return on the actual law

The operator \(I-Q=(1-w/g)I+(w/g)P_Y\) is Markov, positive and self-adjoint. Compressing to the X-functions gives K in target Section 2. Writing m(x)=E[w(Y)|X=x], its holding probability is 1-m(x)/g and its transition measure away from this holding term is
\[
\int (w(y)/g)\pi(dy\mid x)\pi(dx'\mid y).
\]
The reversible measure of the non-holding term is symmetric in x,x' since it equals \(\int (w(y)/g)\pi_Y(dy)\pi(dx|y)\pi(dx'|y)\). Its Dirichlet form is \(B_w(F)/g\), so the binary good-return contraction and length-weighted directed edge transport results apply by scaling c and delta by g. The converse from the joint gate is immediate for F(X), because C(F)=0. If only gauge-invariant tests are admitted, the necessary converse concerns the admissible X-functions. The sufficient weighted return hypothesis for all bounded F(X) avoids any issue about that restriction.

For \(W=Ew>0\), the tilted law \(\nu=w\pi/W\) changes only the Y-marginal and preserves the X conditional given Y on its support. Consequently
\[
B_w(F)=W\{\operatorname{Var}_\nu F-
             \operatorname{Var}_\nu(E_\nu[F\mid Y])\}.
\]
Put \(a=E_\nu F\), lying between the essential bounds of F. On the original \(\pi_X\) marginal, the omitted coverage exception \(\{m<w_*\}\) costs at most \(\delta_{\rm cov} O_F^2\). This gives
\[
W\operatorname{Var}_\nu F\ge w_*(\operatorname{Var}_{\pi_X}F-
                                 \delta_{\rm cov}O_F^2).
\]
Combining with the good weighted-law angle verifies Eq. (6), coefficient \(c=w_*(1-\rho_w^2)\), defect \(c\delta_{\rm cov}+W\delta_{\rm ang}\). Specify \(0\le \rho_w<1,\ 0<w_*\le g\), nonnegative defects and a jointly measurable w(Y,z) independent of the test being optimized. If W=0 on exceptional outer pins, the target's trivial range defect c/4 handles those pins; averaging it requires vanishing exceptional mass unless further structure pays it.

The necessary coverage estimate in target Section 2 follows by testing A contained in \(\{m<t\}\):
\[
B_w(1_A)\le \int_A m(x)\pi_X(dx)\le t\pi_X(A),\qquad
\delta_z\ge\pi_X(A)[c(1-\pi_X(A))-t].
\tag{W4}
\]
For arbitrary marginals, using A=\(\{m<t\}\) and \(m\le g\) bounds the complementary probability below by \((W-t)/(g-t)\) when t<W. For nonatomic interior marginals, exact positive c implies \(m(x)\ge c\) almost everywhere, since a non-null set with m<t<c admits an arbitrarily small positive-measure subset contradicting (W4) at delta=0. For weak delta, if \(\delta_z<(c-t)^2/(4c)\), the same subset argument at measure \((c-t)/(2c)\) gives \(\pi_X\{m<t\}\le2\delta_z/(c-t)\). In either law, if a balanced admissible event A of mass 1/2 exists, then \(B_w(1_A)\le W/4\) and the return test gives
\[
W\ge c-4\delta_z.
\tag{W5}
\]
Thus a vanishing averaged defect and a required near-unit c also require a correspondingly large mean available pinned gate. These inequalities are qualitative necessary conditions in addition to the sufficient weighted angle/coverage premises.

### 4. Taper calculation and a flexible lower-weight comparison

For a centered standard Gaussian pair of correlation rho in (0,1), conditional expectation sends the Hermite generating function to that of rho times the parameter, so the centered predictor squared norm is rho^2. The scalar OU transfer eigenvalues and gap stated in the target follow. If w(y) is bounded and tends to zero in both tails, \(m(x)\to0\) as x tends to +infinity (split the conditional Gaussian integral into a bounded y-region, whose probability vanishes under the shifting mean rho x, and its complement, where w is uniformly small). For \(F_R=1_{\{X>R\}}\),
\[
\frac{B_w(F_R)}{\operatorname{Var}F_R}
\le\frac{\sup_{x>R}m(x)}{1-P(X>R)}\to0.
\]
For any fixed proposed c>0 choose R large so \(P(X>R)\le1/2\) and the supremum is at most c/4. Then the weak defect for that fixed law must satisfy \(\delta_z\ge cP(X>R)/4>0\). Thus the exact all-state gap is zero despite the positive OU transfer gap. This also validates the distinction between an arbitrarily small fixed defect and a genuinely vanishing defect along a widening taper.

For the smooth taper \(w_L(y)=g\exp[-y^2/(2L^2)]\), completing the Gaussian square gives
\[
m_L(x)=\frac{gL}{\sqrt{L^2+1-\rho^2}}
 \exp[-\rho^2x^2/(2(L^2+1-\rho^2))],\qquad
Ew_L=g(1+L^{-2})^{-1/2}.
\]
By convexity, \(E(g-w_L)\le g/(2L^2)\). Conditional variance is bounded by one fourth of squared oscillation, so the unweighted conditional-variance gate yields the target's (9), with coefficient \(g(1-\rho^2)\) and defect \(g/(8L^2)\). A floor w0>0 gives the exact lower return coefficient \(w_0(1-\rho^2)\) and the tail indicator test bounds it above by w0 because m(x) tends to w0. All three Gaussian claims hold.

The target's Eq. (7) has a useful lower-level variant. For arbitrary constant \(a\in(0,g]\), if the unweighted return has coefficient \(\kappa_0\) and defect \(d_0\), then
\[
\begin{split}
B_w(F)&\ge a E\operatorname{Var}(F\mid Y)
                 -\tfrac14 E[(a-w)_+]O_F^2\\
&\ge a\kappa_0\operatorname{Var}F-
          [a d_0+\tfrac14 E(a-w)_+]O_F^2.
\end{split}
\tag{W6}
\]
Here only the one-sided shortfall from the chosen level a matters, not the shortfall from the absolute cap g. For the widening Gaussian taper, choose a=alpha g with fixed \(0<\alpha<1\). The deficit is supported on \(|Y|>L\sqrt{2\log(1/\alpha)}\); hence
\[
\tfrac14 E(a-w_L)_+
\le \tfrac a4 P(|Y|>L\sqrt{2\log(1/\alpha)})
\le \tfrac a2 e^{-L^2\log(1/\alpha)} .
\]
Thus any fixed fraction alpha of the full unweighted g-scaled coefficient is available with an exponentially small weak defect. The target's full coefficient and O(L^-2) defect remain valid. This is an alternative quantitative tradeoff, with no exact gap asserted at finite L.

### 5. Transfer and geometry in the finite-size application

The target's Section 4 is conditional on one pinned joint law at each outer z. At fixed w(Y,z) with \(0\le w\le g\) and f normalized to [0,1],
\[
B_w^\pi(f)=\inf_h E_\pi[w(Y,z)(f-h(Y))^2]
\]
where predictors h can be clipped to [0,1]. Every integrand takes values in [0,g]. If actual joint law pi_z and trial joint law \(\widetilde\pi_z\) given the same outer pins differ in TV by \(\tau_z\), the variational infima imply
\[
|B_w^\pi(f)-B_w^{\widetilde\pi}(f)|\le g\tau_z,
\qquad|\operatorname{Var}_\pi f-\operatorname{Var}_{\widetilde\pi}f|\le\tau_z.
\]
Each physical conditional residual energy changes by at most tau_z using the same clipped-predictor principle. Therefore the actual weighted return (1) transfers at the same c to the trial law with defect \(\delta_z+(c+g)\tau_z\). An actual integrated weighted-inner payment transfers with added cost \((g+|I_X|)\tau_z\), where \(|I_X|\) is the number of listed unit-rate inner updates. The analogous shell comparison transfers with added cost \((\gamma+|I_Y|)\tau_z\). If all three actual ingredients are proved together, it is cheaper to transfer the resulting combined gate of coefficient a once at cost \((a+|J|)\tau_z\) for the final unit-rate family J. If instead inner pinned bounds are already available for the local trial law, the actual return and collar forms can be transferred first to that law, with the same measurable w used in the inner bound and return. These steps do not require total variation control of individual conditional rows of the return. Use the actual distribution of outer pins and the paid larger-box pin comparison of R552bg (2)--(3), with all errors test-uniform and bounded before projection.

A trial weight \(\widetilde w\) different from the actual w requires its own control. In the trial joint law,
\[
B_{\widetilde w}^{\widetilde\pi}(F)
\ge B_w^{\widetilde\pi}(F)-
       \tfrac14 E_{\widetilde\pi}[(w-\widetilde w)_+]O_F^2 .
\]
Thus the transferred return hypothesis costs additionally this one-sided mean weight shortfall. A TV comparison of the joint laws alone does not guarantee this if w and \(\widetilde w\) are defined separately as exact pinned gaps.

**Counterexample to changing weights for free.** On two interior bits define a strictly positive law \(q_p\) by probabilities q(11)=p, q(10)=q(01)=p^2, q(00)=1-p-2p^2 for small p>0. Let \(\pi_p\) be the independent product with the same marginal m=p+p^2. The covariance under q is \(d=p-m^2>0\). The TV distance is 2d<=2p because the two diagonal entries differ by +d and the off-diagonals by -d. The correlation under q is \(1-p^2/[m(1-m)]\), tending to one, so the exact two-single-bit-update gate is \(1-|\operatorname{Corr}|=p^2/[m(1-m)]\), by the two-projection angle calculation. Under the product law it is 1. With a constant outer pin these two exact weights differ by nearly one despite TV tending to zero. The transfer of the fixed weight form with an additive TV defect remains valid; changing the weight to the separately optimized pinned value can instead lose its full coefficient.

For the actual overlapping geometry of R552bi, take an inner cube I of block indices and enlarge it by one index layer to a complete outer cube J. Let X=D_I, Y=D_J minus X, and use the full local collar of D_J as outer pins. At stride n and overlap h<n, the n-thick inner shell lies inside Y and each intended physical block of J is contained in D_J. At fixed X, truncated shell updates \(W_j=V_j\setminus X\) for j in J minus I cover Y. If the pinned shell admits a uniform weak conditional variance gate at coefficient gamma over those W_j, integrating over X and using conditional variance monotonicity pays the physical V_j cost. This requires a shell gap/comparison and is not implied by cover multiplicity or by a positive weighted return. The local trial interaction diameter bound ensures the inner conditional is the pinned local law under this nesting. On the potentially nonlocal actual law the extra outer conditioning may alter an inner law given just its collar; use the same joint conditioned law or pay the actual/trial comparison as above.

If lists of physical update indices overlap or carry weights, let M bound the total weight per index within the final patch, uniformly over the returns. Then
\[
 (\lambda_--s)\operatorname{Var}f\le M E_{\rm single}(f)+d_zO_f^2
\]
supplies gate \((\lambda_--s)/M\) and defect \(d_z/M\). Clip the final defect by its trivial value \((\lambda_--s)/(4M)\) before outer averaging. The inner weighted defect may already be clipped at \(w(y,z)/4\), and the return defect at c/4. Translation multiplicity of the final patch is already paid by its finite-size normalization; do not count it twice through M. If geometry changes, replace the finite-size certificate by one for the final family, with fixed shape and actual interaction separation.

The threshold algebra is exact. The characteristic polynomial is \(\lambda^2-(g+\gamma)\lambda+\gamma c\). Both eigenvalues are positive, \(\lambda_-\le\min(g,\gamma)\) and \(\lambda_+\ge\max(g,\gamma)\). For a positive threshold t and fixed M, \(\lambda_-/M>t\) holds if and only if
\[
Mt<\min(g,\gamma),\qquad
c> Mt(g+\gamma-Mt)/\gamma .
\]
For weak loss s the exact target replaces Mt by Mt+s. If c<g, (W1) permits s=0 with a fixed finite penalty, so no extra coefficient margin is needed beyond strict threshold positivity for a vanishing returned defect. At c=g with gamma<=g, the rare-bit example shows why a fixed positive slack generally remains necessary for a linear-in-defect bound. The target's side-six and side-sixteen illustration table, including M=1 through 4 and gamma=1/2, agrees algebraically with the exact formula as applied to the threshold values stated in the target. The thresholds themselves come from R552star Section 4 and are treated as inherited conditional constants.

For instance at side six, g=gamma=M=1, the target requires c>0.98205 approximately. If the X marginal admits a balanced event, (W5) constrains the mean available weight to be at least c in the returned limit. At side sixteen with M=4 and both coefficients one the analogous requirement is c>0.97790 approximately. This necessary condition is useful before attempting a strong return angle estimate. It does not establish any native weight or shell strength.

## Requested clarifications

- State the intended weight and angle ranges and measurability in z, and handle W=0 with the bounded trivial defect. The weighted coefficient must be test-uniform.
- Explicitly pay the joint-law form transfer (including weight shortfall if changing w), or transfer the combined gate once. The actual-law estimate given only inner collar data and an estimate under further outer conditioning need not coincide.
- Specify whether the reported threshold includes each fixed slack s and energy multiplicity M; divide the defect along with the coefficient when reducing the physical list to unit updates. A strict threshold at the final geometry is necessary for the proposed finite-size route.

## Not done / not checked

Neither the weighted return nor the shell gap is established for the native induced law. No re-derivation of the R552star rational coefficient certificate or downstream persistence/free-root hypotheses is performed. The Gaussian calculation is an abstract fixed law, and its expanding taper does not prove any analogue for Wilson pins. No measurements, native run, master edit, or push.

## Resume here

The original weighted lemma survives paper review, with the stronger (W1) and (W6) as additional options, and an exact endpoint counterexample delimiting weak loss-free improvement. A native application needs measurable actual lower weight, sufficient weighted return coefficient and full-shell payment on one enlarged admissible patch, followed by a vanishing actual mean uniform defect after the paid trial transfer.
