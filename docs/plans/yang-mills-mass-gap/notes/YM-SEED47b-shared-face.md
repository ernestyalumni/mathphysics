# YM-SEED47b. A shared face mode in the intermediate heat test

## Result

There is a positive Markov law with all three **individual** Wilson skin distributions, including the actual middle heat channel, for which the signed bracket of SEED47 is large on a time interval contained in
\[
               [10^{-4}/(4097^2\beta),\ 2/\beta].
\]
More precisely one can take the lower endpoint \(\tau_0=10^{-4}/l^2,\ l=\lceil4096\sqrt\beta\rceil\), and an upper endpoint chosen in \([1/\beta,2/\beta]\). The lower bound survives the entire original quadratic subtraction and rebate. It also holds on a sufficiently extended interval reaching the paid upper cutoff. The active position uses only the two initial trees as prefixes. Even its noisy middle density p in the polarized bracket is exactly the Wilson one.

We **replace the conditional kernels of the two arms**. The example excludes a derivation from the separate skin laws, gauge symmetry, separation, and a small heat loss alone. It gives no lower bound on the unmodified Wilson joint law.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED4, SEED6 and SEED44–47. Two author-side readers checked the radial score bound, the active hit direction and the subtractions. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED4-first-mask SEED6-signed SEED44-reveals SEED45c-finite-separator SEED46-heat-tail SEED47-intermediate
do
    git show c676afff1:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. A bounded mode of the actual middle law

Use the original unselected periodic SU(2) Wilson measure on sides \(4s,8s,8s,8s\), \(s\ge8,\ \beta\ge1\). Let \(\mu,\pi,\nu\) be its separate marginals of \(X=S_0,\ Z=S_{\lfloor s/4\rfloor},\ Y=S_s\). Use the same product heat \(T_u\) on the m middle links as in SEED45. Take an elementary face f entirely in Z, with angle \(\vartheta\in[0,\pi]\). Write
\[
  l=\lceil4096\sqrt\beta\rceil,\qquad
  c_0=E_\pi\cos(l\vartheta),\qquad
  \phi=\frac{\cos(l\vartheta)-c_0}{1+|c_0|},\qquad
  V(u)=E\big(E[\phi\mid T_u]^2\big).
\]
Then \(\phi\) is gauge invariant, centered, and bounded by one. We claim
\[
 \begin{split}
 V(0)&\ge0.48,\qquad
 V(u)\ge0.478 \quad (0\le u\le10^{-4}/l^2),\\
 V(1/\beta)&\le0.001 .                                             \tag{1}
 \end{split}
\]

For the upper estimate change one raw link of f in the radial direction of the face product, holding all other links fixed. The coordinate change is a Haar isometry. The radial unit field has divergence \(2\cot\vartheta\). By the conditional six-staple density bound of SEED6 §6 the angle density is at most \(400\beta^{3/2}(2/\pi_{\rm c})\sin^2\vartheta\), with \(\pi_{\rm c}\) the circle constant. On two endpoint caps of angular radius \(\beta^{-1/2}\) use this density, and elsewhere \(|\cot\vartheta|\le\sqrt\beta\). This gives
\[
                E\cot^2\vartheta\le (1+1600/\pi_{\rm c})\beta
                                                \le511\beta .
\]
Integration by parts of the radial field multiplied by \(\sin(l\vartheta)\) on the full raw field given \(T_u\) yields
\[
 \|E[\cos(l\vartheta)\mid T_u]\|_2
       \le \frac{2\sqrt{511\beta}+\sqrt{18\beta}+\sqrt{3/u}}{l}
       \le \frac{50\sqrt\beta+2/\sqrt u}{l}.                       \tag{2}
\]
Indeed in the conditional integral the radial derivative hits the sine, the raw Wilson log density and the single noisy-link log likelihood. The two latter scores cost at most \(\sqrt{18\beta}\) by SEED4 §2 and \(\sqrt{3/u}\) by the three-dimensional heat score bound SEED47 (4), respectively, in root mean square **after averaging the observation**. Conditional Jensen applies to each term. The radial boundary terms vanish by the Haar area factor. Without the observation omit the heat score, also for frequency \(2l\). Thus \(|c_0|\le50/4096\) and
\[
  E\phi^2\ge\frac{(1-25/4096)/2-(50/4096)^2}{(1+50/4096)^2}>0.48 .
\]
Centering the conditional cosine only decreases its second moment. Equation (2) proves the last bound of (1).

For the small-time estimates, form the same cosine on the observed face. Given the raw links, the four independent central increments, translated or inverted as needed, compose to heat time \(4u\) on the face. The function \(\cos(l\vartheta)\) is l-Lipschitz in angle, and the angle itself is distance from identity. For heat from identity the mean squared geodesic distance at time t is at most \(3t\), and its fourth moment at most \(15t^2\). Indeed the radial generator is \(\tfrac12\partial_r^2+\cot r\,\partial_r\). On \(r^2,r^4\) it gives at most 3 and \(10r^2\) respectively by \(r\cot r\le1\). These inequalities integrate against the heat density by parts, since the radial area factor kills the boundary terms also at the cut point. With \(v=\operatorname{Var}(\phi\mid T_u)\), the observed-face trial gives
\[
             Ev\le12l^2u,\qquad Ev^2\le240l^4u^2 .                 \tag{3}
\]
For the latter use conditional Jensen on the squared trial error. Since \(Ev=V(0)-V(u)\), this proves (1). By the heat Markov property V is decreasing in the weak sense, with a smooth derivative at all positive times.

### 2. Change the arms and keep the three marginals

Take the tree-first orders of SEED44. Let x and y be the fair signs obtained by thresholding the first fresh square traces of X and Y at their respective marginal medians. The marginals have smooth positive link densities, so no atom occurs at a median. Both signs are invariant under site gauges and independent of their own tree. Draw the middle Z from \(\pi\). Given Z draw the two full ends independently, with densities
\[
                   1+x\phi(Z)/2,\qquad 1+y\phi(Z)/2               \tag{4}
\]
relative to \(\mu,\nu\). The resulting joint density is strictly positive. These kernels preserve all three separate laws and their site gauge symmetries. They are time independent. In particular the noisy middle posterior given the two initial trees is exactly the unconditioned Wilson noisy middle law, as those trees are independent of the signs and Z. The conditional kernel between different skins is now specified by (4).

Conditional on \(T_u\), put \(b=E[\phi\mid T_u]\). The joint end density minus the product of its marginals has density \(xyv/4\) relative to \(\mu\otimes\nu\), by expanding the two factors. Its chi-squared divergence from the conditional product is
\[
             \frac{v^2}{16(1-b^2/4)^2}\le v^2/9 .
\]
Therefore
\[
         I(X;Y\mid T_u)\le(240/9)l^4u^2 .                          \tag{5}
\]
This even satisfies the numerical bound of SEED45b (1) once \(m\ge4097^4\), with no restriction on the relative growth of \(\beta\) and m. The argument uses (3) and relative entropy bounded by chi-squared divergence. We do not assume the full Wilson field for (4).

### 3. The actual signed direction of this experiment

The end ratio relative to the independent marginals is \(1+cxy,\ c=V(0)/4\in[0.12,1/4]\). The SEED4 prediction gives \(G=c^2/2\) since the two candidate signs disagree with probability one half. Use the SEED44 hit direction, recomputed with (4), at any integer \(n\ge4\) with equal thresholds \(\sqrt n\). There is no clipping. The centered hit function is
\[
     F=p_n-(1-(1+cxy)/n)^n=f_0+f_1 xy .
\]
Then \(f_0\le0,\ |f_0|\le f_1\) by concavity and the two opposite signs of the function values. For the slopes,
\[
                    c/\mathrm e\le f_1\le0.6c .
\]
Indeed the mean slope on \([1-c,1+c]\) is at least the central slope \((1-1/n)^{n-1}\) by convexity of the derivative. The largest slope there is bounded by \(\exp[-(1-c)(n-1)/n]\le e^{-9/16}<0.6\).

Only the first chord pair contributes. After seeing x the left function is known at each fixed Y, and when the left position is first, the two right predictors are known after seeing y. At that pair \(F_0=f_0\), the right initial predictors vanish, \(d=f_1xy,\ e=f_0d\) in SEED44 notation. Consequently
\[
  Z_2=(1+f_0^2)f_1^2,\qquad
  L=(1-2a\lambda f_0) f_1 xy-\lambda Z_2,\qquad
                      a=25/8,\quad\lambda=2/25 .
\]
The product mixture \(R_u\) of SEED46 relative to the product of the two fresh marginal laws is \(1+xy V(u)/4\). Thus **the entire** polarized test of SEED47, with any fixed \(0\le h\le1\), becomes
\[
  A(u)=\Sigma\ddot R_u(L-\lambda hZ_2)
           =(1-2a\lambda f_0)\,\frac{f_1}{4} V''(u).               \tag{6}
\]
No sign assumption on a Hessian or removal of its competing terms enters here. The end sign discontinuities are harmless for derivatives at positive heat time, which act only on the smooth noisy middle densities.

### 4. An intermediate lower bound with the subtractions paid

Take \(0<\tau\le10^{-4}/l^2\). By monotonicity and the mean value theorem there is \(U_0\in[1/\beta,2/\beta]\) with \((U_0-\tau)|V'(U_0)|\le0.002\), using (1). Integration by parts gives
\[
 \begin{split}
  \int_\tau^{U_0}(u-\tau)A(u)\,du
   &=(1-2a\lambda f_0)\frac{f_1}{4}
       [V(\tau)-V(U_0)+(U_0-\tau)V'(U_0)]\\
   &\ge 0.47 f_1/4 .                                               \tag{7}
 \end{split}
\]
For the time interval in the opening statement take \(\tau=\tau_0\). The identity of SEED47 (2) is valid also on this short interval. Its terminal term \((U_0-\tau)S_h(U_0)\) is nonnegative by monotonicity. The negative \(B(U_0)\) term and the infinite-time subtraction are bounded in magnitude together by \(2\lambda Z_2\), since \(B(u)=Z_2\) is constant. In fact the full original quadratic cost and the additional rebate \(B_{\rm reb}\) of SEED44 (7) cost exactly
\[
           2\lambda Z_2+\lambda B_{\rm reb}
                  =(f_0^2+f_1^2)/4\le0.075 f_1 .                  \tag{8}
\]
Indeed insert \(D_n=c f_1,\ E_PF^2=f_0^2+f_1^2+2cf_0f_1\) into SEED44 (9), and use \(2a\lambda=1/2\) to cancel the mixed term. For the inequality use \(f_1\le0.6c\le0.15\). Even deducting all of (8) from (7) leaves at least \(0.0425 f_1>10^{-3}\). The full \(G=c^2/2\) independently checks the violation of the first-mask target.

The same lower bound (7) applies on \([\tau,U]\) when \(U\ge\max(2,1/\beta)\) and \(U C_g^2 m e^{-12U}\le0.002\), with \(C_g\) from SEED46. In fact
\[
       -V'(U)=E|\nabla E[\phi\mid T_U]|^2\le C_g^2 m e^{-12U}.
\]
Use the heat derivative (2) of SEED46 for the same scalar on each side. The gradient of the posterior mean is the covariance of \(\phi\) with the input orbit log gradient under the orbit mixture posterior. Apply the deletion estimate there and \(|\phi|\le1\). The middle marginal is the original one, and \(\phi\) is invariant under its gauges. One may increase U to satisfy this condition and the paid terminal estimates simultaneously. The starting time in SEED47 §4 falls below \(\tau_0\) for all sufficiently large m under its stated allocation.

## Not done / not checked

**GAP:** The two new arm laws do not arise here from Wilson plaquettes throughout either intervening annulus. Preserving all three unconditioned marginals and even the exact middle heat density at the active prefixes is insufficient for the signed bound. The construction changes the endpoint predictions given the middle, which are exactly the functions on which the other two Hessians act. There is no Wilson joint counterexample, inference about the physical spectral gap or continuum conclusion.

## Resume here

Estimate the coefficients of oscillating middle face tests in a true Wilson arm conditional on its endpoint. Keep the separate question of many weak shared modes. Excluding this single planted mode alone does not bound their sum.
