# YM-R206r | Review of one stationary crossing and its energy estimates

## Result

The two readings of YM-R206 support the fixed-volume comparison of the entire projected Wilson thermal trace with the simultaneous-invariant crossing heat trace. An observation on a subset of the interpolation interval gives another sufficient test by Jensen's inequality. The two readings of YM-R208 support the conditional crossing estimate after restricting the long covariance sum to symmetric functions. The version checked here makes that restriction explicit. The separate example with a changed spatial action has small thermal cost and a divergent crossing heat trace. It shows a limitation of the sufficient test.

## Labels

**conjectured**. Paper review. We checked the quoted stationary limit, the endpoint regression estimate and the scalar calibrations against YM-R193, YM-R197, YM-R204 and YM-R205 where those inputs were outside the individual reading packets. No measurements, formal replay or inference about priority.

## Evidence

### 1. Which crossing and which spectrum

In YM-R206 (2) let \(D\) denote the unprojected transfer and \(\Pi\) the probability Haar average over site rotations. Simultaneous invariance gives \(T=D\Pi=\Pi D=\Pi D\Pi\). The series for the kinetic exponential is positive semidefinite with summable traces on the diagonal. Strict kernel positivity gives a simple positive ground state \(\psi_0\) of \(D\). Its rotations are normalized positive ground states, hence coincide. The two transfers share the top eigenpair, and each positive-eigenvalue eigenfunction of \(T\) is invariant and has the same eigenvalue under \(D\).

On one stationary step the substitution \(Y=h\cdot Y_{\rm old}\) removes the temporal variable \(h\) by Haar invariance. The resulting pair law \(\xi\) has both marginals \(\pi=\psi_0^2 dx\). Its transition is the ground transform of \(D\), giving the regression \(r_j f_j(Y)\) for \(f_j=\psi_j/\psi_0\) from the projected spectrum. The gradient in YM-R206 (1) is taken directly in the pair variables. A test invariant under simultaneous rotations can involve both fields in a single loop, for instance the trace of an \(X\) link times the inverse \(Y\) link. Such tests belong in the heat count. Projecting each slice independently could lose them.

For a periodic replacement at power \(H\), the remaining \(H-1\) steps are invariant at their two ends separately. Thus rotating the selected crossing leaves their kernel unchanged and gives the relative density \(k_{H-1}(y,x)/S_H\) of YM-R197 Section 5. In the pointwise comparison \(1-\delta\le k_{H-1}\le1+\delta\), the scalar \(S_H\) cancels from Rayleigh quotients. Min-max on the common invariant subspace, including the constant, bounds stationary eigenvalues below by \((1-\delta)/(1+\delta)\) times periodic marginal eigenvalues. A quantitative period or another estimate on return to stationarity is still needed.

### 2. Determinants and a restricted observation interval

For \(A=\sqrt t e^s\), \(B=\sqrt t e^{-s}\), \(Z=AX+BY+G\), the term \(-AB\,X\cdot Y\) in the Gaussian likelihood cancels the kinetic interaction. Conditional independence makes the covariance of \(f(X)\) with \(AX-BY\) given \(Z\) equal to the gradient of its observed conditional mean. Differentiating the squared mean by the two flux equations therefore gives twice its Euclidean energy. At the negative end \(AZ\to tY\) in probability and the bounded posterior mean converges in mean square to the endpoint regression. At the positive end \(Z/A\) recovers \(X\) in mean square.

For any finite list, the Gram matrix \(U\) increases from \({\rm diag}(r_j^2)\) to the identity. Orthonormalizing costs \({\rm tr}(U^{-1}U')/2\) in total energy. Integrating the logarithmic derivative proves the prefix comparison in YM-R206 (4). Put \(a_j=\int_{\mathbb R}\nu_j(s)\,ds\) for the ordered positive observation prices. For each \(x\ge0\), maximizing \(nx\) minus the respective prefix sums gives
\[
        \sum_j(x-\kappa_j)_+\le\sum_j(x-a_j)_+ .
\]
Integration against \(m^2 e^{-mx}dx\) yields \(S_m-1\le\sum_j e^{-ma_j}\). This direction uses sums over modes. No matching of individual sorted modes at different interpolation parameters is assumed.

The Jensen observation from Opus also works on a subset. Put \(z=A/(A+B)\), let \(\widetilde{\mathcal L}_z\) be the invariant gradient generator for the law of \(Z/(A+B)\), and write \(\widetilde\nu_j(z)\) for its ordered positive prices. Since \(dz/ds=2z(1-z)\) and \((A+B)^2=t/[z(1-z)]\),
\[
        a_j=(2t)^{-1}\int_0^1\widetilde\nu_j(z)\,dz .
\]
For a measurable \(E\subset(0,1)\) of length \(\delta>0\), drop the nonnegative integral off \(E\), apply convexity of the exponential under \(dz/\delta\) on \(E\), and sum by Tonelli. This gives
\[
       S_m-1\le
       \frac1\delta\int_E {\rm Tr}_{{\rm inv},0}
          \exp[-m\delta\,\widetilde{\mathcal L}_z/(2t)]\,dz .
\]
The heat time loses a factor \(\delta\). With a probability density \(w>0\) almost everywhere on \(E\) the corresponding weight is \(w(z)\,dz\) and the time is \(m/(2t w(z))\), allowing an infinite upper bound. The restricted test can avoid controlling the ends of the interval. It relaxes the integrated ordered-price estimate in (5) and bypasses the product lift. A claim of strict improvement over (5) or all choices in (7) would go beyond Jensen.

### 3. Invariant products, finite cutoff and scalar normalization

For the product operator of YM-R206 Section 3 the lift is an invariant isometry in norm. The spatial tangent projections and the independent noise derivative give
\(\sigma_j\le t(2\cosh(2s)+\zeta)\nu_j(s)\) by individual min-max. At \(\zeta=2\) this implies \(\widetilde\nu_j(z)\ge\sigma_j\) because \((A+B)^2=t(2\cosh(2s)+2)\). Hence the uniform subset integral above is finite at fixed size. In the general integrated comparison \(I_2=1/2\) and \(I_\zeta\uparrow\pi/4\) as \(\zeta\downarrow0\).

For the simultaneous-invariant heat trace on pair times noise, take the Haar average of the product of the two twisted traces. The pair factor is nonnegative by the scalar heat kernel between a point and its rotation. The absolute value of the other factor is at most \((1-e^{-b})^{-12V}\) at noise time \(b>0\). This proves (6) while retaining invariant combinations of two noninvariant factors. Restoring the ground mode gives (7). The noise factor tends to one for \(V=(2m)^3\) and either \(\zeta=2\) or \(\zeta=m^{-1/2}\), since \(12V e^{-m\zeta I_\zeta}\to0\). Taking \(\zeta=0\) would lose summability in this estimate.

For (8) require a common \(d>0,A<\infty,0<\alpha<1\). Take \(Ld\) large enough that \(A(1+y^\alpha)\le y/4\) for \(y\ge Ld\). The integrated low count then costs at most \(2e^{-Ld/4}\). For \(a_*=m/(2t)>v=(1+t)^{-1}\), the linkwise lower bound on the Laplacian of the log density is \(-18t\), comprising \(-6t\) from the spatial half weight, \(-9t\) from the ground function and \(-3t\) from the kinetic factor. The square-root conjugation loses at most \(9t\) per link. The one-sphere heat estimate and \(9tv+\log\sqrt{2\pi}<10\) give the short trace bound \(e^{Y_*}\) for \(6V\) spheres. Above \(t x_*/M\) this leaves at most \(e^{-Y_*-m}\). Count the retained eigenvalues through the cutoff and keep that count constant thereafter. If \(x_*<d\), the gap condition through the cutoff leaves no retained excited mode. The finite cutoff still grows with volume.

In the scalar comparison the two prices per frequency are \(t(e^{\omega_k}\pm1)\). In particular
\[
         M(e^{\omega_0}-1)=c e^{\omega_0/2}>c
           \qquad\big(\omega_0=2\,{\rm arsinh}(c/(2M))\big).
\]
Thus \(d=c\) works. The contrary numerical objection in the Opus reading used \(\omega_0<c/M\) without accounting for the exponential. Counting occupations in two copies of three dimensions gives the exponent \(3/4\) in (8) by YM-R204. For the normalized observation the one-coordinate price divided by \(2t\) is
\[
      \frac{\sinh\omega_k}{1+2z(1-z)(\cosh\omega_k-1)}
          \ \ge\ 2\tanh(\omega_k/2).
\]
The integral of that price over \(0<z<1\) is exactly \(\omega_k\), by substituting \(2z-1\). This is a fixed-frequency identity. The lower bound agrees with \(\omega_k\) through second order at zero.

### 4. Why the endpoint quotient needs its own proof

In YM-R206 (9), \(J\) includes centered invariant last-slice functions in the actual stationary block with temporal links. On the centered endpoint space \(R=J^*L_\ell^{-1}J\) is compact, positive and injective. The form domain of \(Q=R^{-1}\) is \({\rm Ran}\,R^{1/2}\), and the operator domain is \({\rm Ran}\,R\). The orthonormal vectors \(L_\ell^{-1/2}Je_j/\sqrt{\rho_j}\) fix the components of the minimizing extension in energy coordinates. Each gauge transformation is an isometry. Averaging contracts the energy, preserves the projected constraint and makes the actual conditional expectation invariant. This verifies the two formulations of the infimum.

The regression on a crossing \(k\) steps before the last slice is \(r_j^k f_j\). The coefficients of YM-R197 Section 2 have squared sum \(1/\sum_{k=1}^\ell r_j^{2k}\), giving an extension with the required mean. Here temporal derivatives do count. After noise averaging, simultaneous invariance bounds their cost by \(12\min(A^2,B^2)\) times the mean Euclidean energy per squared coefficient. The overlapping spatial lists cost \((A+B)^2\) times that energy. Integrating with the stated normalized weight gives
\[
 \frac{t}{2I}\frac{1-r_j^2}{\sum_{k=1}^\ell r_j^{2k}}
      =\frac{2t}{I}\frac{\sinh^2\kappa_j}{1-e^{-2\ell\kappa_j}}
      \le B_\ell(\kappa_j)\quad(0<\kappa_j\le1).
\]
The clipped convex function in (10) has its kink at \(B_\ell(\Omega)\), \(0<\Omega\le1\). Only transfer prefixes below this threshold in the transformed variable are needed. Each discarded summand is at most \(e^{-(m-h)\Omega-h\kappa_j}\), with \(1\le h<m\) and unchanged spatial volume and coupling. This proves the proposed split. The low quotient sum and the separate upper bound on the crossing trace at the shorter power still require estimates. YM-R205 (9) supplies the scalar quotient comparison at stationarity. Taking the nonlinear trace before projecting in YM-R204 gives a different operation.

### 5. The parity repair and the one-time variance test

Kimi identified the sign issue in the long covariance sum. The checked text of YM-R208 Section 1 explicitly uses only symmetric \(F\) there. For a centered simultaneous-invariant test of exchange parity \(\epsilon=\pm1\) put \(g=\mathbb E[F\mid X]\). Its conditional mean at the new slice is \(\epsilon g\). The temporal rotation on one step makes \(h_i\) independent of the rotated pair and \(g\) is invariant, so this identity passes to the original new slice. The lag-\(k\) covariance, \(k\ge1\), is \(\epsilon\langle g,P^{k-1}g\rangle\). In YM-R193 (7) the omitted transfer power tends in Hilbert–Schmidt norm to the ground projection at fixed block length \(J\). This passes the bounded squared gradients as well as the norms. Take the given unbounded sequence of even periods first, then \(J\to\infty\) at fixed spatial size and coupling.

For symmetric tests regression onto \(h(X)+h(Y)\) gives \(V(F)\ge\langle g,(I-P)(I+P)^{-1}g\rangle\). The variance per crossing of the long sum is \(\|F\|^2+2\langle g,(I-P)^{-1}g\rangle\). Its product with \(V(F)\) dominates \(\|F\|^4\) by Cauchy–Schwarz with the reciprocal operators. The spatial overlap costs two times the energy. On each temporal site the rotation can be evaluated on either end, with six incident links each counted twice in the site sum. Taking the smaller bound costs at most six times the total energy. This explains \(8C\) in (3). Antisymmetric tests instead give \(\|F\|^2\le2V(F)\) by comparison with \(g(X)-g(Y)\) and \(P\ge0\).

Apply (2) separately on each parity. Norm and energy add over parities, which gives (1). No additivity of the one-sided conditional variance over the two parts is required. A parity eigenbasis similarly yields
\[
          T_s\le\sqrt{8C B_s V_s}+2V_s .
\]
The heat-row formula for \(V_s\) has time \(s/2\) on each row and the factor \(1/2\) from the independent copy conditional on \(X\). The assumption \(V_s\le d B_s/t\) at one time is sufficient for the trace argument alone. It gives no general Poincaré coefficient. Uniformity of \(D,d\) in \(C\le D M^2/t\) and in the one-step assumption is essential on the chosen physical sequence.

### 6. Directional entropy and multiplicity

The cyclic kernel argument for YM-R208 (8) uses the nonnegative invariant heat kernel and matrix trace Hölder with \(q\) exponents equal to \(q\). Each trace-one multiplier contributes a factor one. The bounded-log expansion against a fixed form-domain vector only needs strong continuity on its cross terms. The regularization of \(R/r\) handles zero eigenvalues and \(r=0\). The self-adjoint block dilation of \(W\) gives the factor \(\sqrt2\) for the Hilbert–Schmidt Lipschitz bound on \(|W|\). For finitely many columns first project the label coordinates and renormalize their integrated Gram matrix. Convergence in the form norm and rank at most the column count allow passage of the entropy by uniform integrability. In the subsequent limit \(U\Pi_jU\) increases to \(U^2\) with local ranks at most \(18V\), and \(a\log(18V)\) dominates the entropy cost. The nonzero spectra of \(U^2\) and \(A\) agree. These limits give
\[
              T_s\log T_s+sB_s\le T_s\log(1+T_s)+sE_s+J_s .
\]
The mixed derivatives in (7) precede diagonal evaluation, and the scalar heat form has factor \(1/(2v)\). With (5) and \(s B_s\ge LT_s/(2D_1)\), the stated \(P_s\le(1-e^{-z})^{-1}\) follows for \(z>0\).

As Opus noted, the rank bound can use \(15V\) almost everywhere. Condition on a spatial spanning tree in the first field. Under product Haar the holonomies of two distinct chords, both based at the root, are independent Haar elements. Almost surely they do not commute, so a stabilizer has zero Lie algebra. The smooth density preserves this null-set statement. The simultaneous orbit then has dimension \(3V\) and every invariant differential annihilates it. Even this refinement leaves a logarithm growing with \(M\) at fixed \(L\). The Bochner sufficient condition at the end of YM-R208 follows by applying the same absolute-value bound to covariant derivatives and summing the integrated Hessian identities. It is an optional route to the first part of (5).

In the scalar model the conditional variance \(e^{-\omega_k}/t\) gives \(d=1\). First-degree Hermites have constant gradients. The weighted higher-degree contribution to \(E_s\) is at most \(2\sum_r\gamma_r z_r(P_s/(1-z_r)-1)\), exponentially small relative to \(B_s\) for large \(L\). The entropy estimate uses \(\sum_r\sqrt{p_r}\le C_c(1+L)^3\) and hence permits \(b_1=6\). Removing all spatial differences keeps the variance bounds but repeats the small price \(V\) times, each with limiting heat weight \(e^{-cL/2}\) at fixed \(L\). This isolates the multiplicity problem.

### 7. What the modified action rules out

The separate example in YM-R208 keeps the Wilson temporal faces and changes the spatial prices on disjoint squares and the remaining links. With \(B=1024\), \(t=(\log M)/768\), the ground transition density of each block lies in \([\varepsilon,A_*]\) relative to its own stationary law, with \(\varepsilon=e^{-16t}=A_*^{-1}\). Site rotations preserve that law. Thus for products of rotated steps the last column has mean one and oscillation at most \(A_*(1-\varepsilon)^{H-1}\). This controls the temporal marginal and gives \(1\le S_m\le(1+\Delta_m)^{3V}\to1\), since \(m\varepsilon=LM^{47/48}\).

The simultaneous center flip of one link across all times centers the square test. Its energy is \(O(e^{-(B-16)t})=O(M^{-21/16})\) at variance tending to one. The \(V/4\) tests are orthogonal in norm and energy. At \(s=m/(2t)\), min-max gives \(T_s\ge(1-o(1))V/4\). The common row component gives \(\langle f,(I-P)f\rangle\ge\varepsilon\|f\|^2\) on the centered block. Applied to \(f(Y)\) this forces \(d\gtrsim t e^{(B-32)t}=tM^{31/24}\) in (2).

For the full-field comparison the chain reset estimate must retain the no-reset probability in the hybrid density. Its \(j-i\) factors cost at most \((1-\varepsilon/A_*)^{j-i}\) relative to the original rows. The independent extra value, first tail transition and conditional replacement cost \(2A_*\), \(A_*/\varepsilon\) and \(A_*^2/\varepsilon^2\), respectively. The squared convolution bound costs at most \((2A_*/\varepsilon)^2\). Together these give \(8A_*^6\varepsilon^{-5}\) in (11). Closing the chain costs \(A_*/\varepsilon\) because the normalization cancels in the ratio of extreme densities. The single-time comparison, open chain and closure give the exponent \((B+80)+176+32=B+288\) in (13).

At fixed temporal links the spatial chains are independent. The score variance estimate uses open-pair mixing with cost \(10t^2/\varepsilon\), closure at cost \(A_*/\varepsilon\), and the incidence bound 48. This gives \(480t^2\varepsilon^{-3}|u|^2\). Differentiating the conditional expectation in a unit temporal direction uses the conditional coefficient \(C_X\) once, by covariance with that score. The temporal marginal coefficient is at most \(2/3\) for large \(M\) uniformly over \(H\ge m\). The final comparison is \(O((1+t^2)e^{1360t})=o(M^2/t)\). The bounds require large sizes, including \(\varepsilon\le1/2\), or \(M\ge2^{48}\), in the reset proof.

The example preserves site gauges and temporal positivity. It has extra center symmetries, period two in two spatial directions and no full axis symmetry. For \(t=\kappa\log M\) these estimates need \(B-16\ge1/\kappa\) and \(B+336<2/\kappa\), possible only for \(\kappa<1/352\). The failure concerns promotion of the long variance bound to the one-step or crossing estimate. The actual thermal cost tends to zero.

### 8. Reading record

The table records SHA-256 identifiers. The YM-R208 readings preceded the explicit parity restriction, order of limits and enlarged discussion of the changed action. The checks above cover those revisions.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R206 | Kimi K3.1 Pro | 1a85494cb70aa2b23e8e319e1490d6c59957a77d73d76a6ee319c2ec92641abb | 3ffa17ecfe42ca06e02763945a667fd11e3b9a1332519a85dfd7f69d800500e0 |
| R206 | Opus 5.5 | 1a85494cb70aa2b23e8e319e1490d6c59957a77d73d76a6ee319c2ec92641abb | b455b7018919ceb56c1e852bf423171aea2454a50f8e8800e95c28f32d12e999 |
| R208 | Kimi K3.1 Pro | 76b9978ac479df9bcfcddebc2ce1de52bc92ab76e5a50d2132acc3250e59744a | f9caf84462ddd670442e65955e32aa5bab30ae47363f61dedfce7e5d896da685 |
| R208 | Opus 5.5 | 76b9978ac479df9bcfcddebc2ce1de52bc92ab76e5a50d2132acc3250e59744a | 9c1007b0b69dee0817b637e337909bd366dd5a6758164957f5e91193858d7c07 |

## Not done / not checked

GAP: The isotropic Wilson law at physical running has no verified simultaneous-invariant count of the required strength, low quotient estimate with a controlled tail, or sufficient averaged crossing estimates here. The long-field variance bound itself needs proof in that regime. Neither scalar calibration nor the modified spatial action settles those inputs. No continuum limit, uniqueness statement or physical mass gap follows.

## Resume here

For the direct observation test, charge the length of the retained interpolation set in the heat time. For the crossing test, control both the weighted variation of the gradient matrix and its directional entropy at the stated time, including mixed invariants of the two slices.
