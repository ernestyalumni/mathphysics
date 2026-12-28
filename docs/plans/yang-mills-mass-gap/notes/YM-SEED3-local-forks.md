# YM-SEED3. A bounded local tensor test for the eight Wilson masks

## Result

For the fixed masks of SEED2 §2, the quantity W in (1) is bracketed by signed expectations of bounded two-copy statistics. An upper bound of \(1/150000\) on the average of W over the eight masks suffices for \(K_t<1/18\). Each statistic uses four entries of a local buffer tensor. Its score is independent of all four external row and column multipliers. The sampling law still requires the proper normalization.

The upper comparison needs only one genuine full-field equilibrium draw per observation. Its two auxiliary shells can come from arbitrary independent resets based on the shared near pins alone. The signed combination charges the reset bias exactly. A lower comparison uses two forks of a conditional stationary kernel. Neither one assumes equilibration of those auxiliary processes.

## Labels

**Conjectured** pending review, conditional on the finite SEED2 implication. The probability calculations are on paper. No acquisition, numerical validation, or claim of a cutoff-uniform thermal hit. The cost to contract the tensors and to sample the original equilibrium law remains open.

## Evidence and sources

SEED2 supplies the deterministic histories and the chain estimate. The swap is a conditional version of R13, the variance comparisons use NA1r, and the positive polynomial is R22. The errors below concern their combination on the actual conditional law.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show 854d2a281:"$N/YM-SEED2-slab.md" | sed -n '25,86p'
git show 76a75868f:"$N/YM-R13-replica-swap.md" | head -24
git show 76a75868f:"$N/YM-NA1r-forked-energy-bounds.md" | sed -n '41,77p'
git show 76a75868f:"$N/YM-R22-positive-truncation.md" | head -28
~~~

### 1. A Hilbert vector in the original field

On the ordinary Wilson grid of \(4\times8^3\) cells from SEED2 fix a target cell Q and the earlier neighboring cells S in its parity order. Write \(\sigma=X_S\), \(\xi=X_{D_Q}\) for the shared pins and distance-two shell. In this note E without a subscript includes the actual Wilson field and all the specified auxiliary randomness. The conditional density of the Q variables x is
\[
 p_\xi(x)=L_\sigma(x,\xi)/Z_\sigma(\xi),\qquad
 L_\sigma(x,\xi)=\int \prod_{f} w_f(x,\xi,\sigma,u)\,du,\qquad
 Z_\sigma(\xi)=\int L_\sigma(x,\xi)\,dx .
\]
All reference measures are product probability Haar. The integrated links u belong to \(N_Q\setminus(S\cup\{Q\})\). Use all plaquettes touching x or u, each once, and \(w_f=\exp[\beta(\operatorname{ReTr} U_f/2-1)]\). All omitted factors are constant in \(x,u\). This conditional formula is valid for arbitrary auxiliary shell values at the same near pins.

Set \(v_\xi=\sqrt{p_\xi}\) in real \(L^2(dx)\), \(R_\xi=v_\xi\otimes v_\xi\) in the Hilbert space of Hilbert–Schmidt operators. These are unit vectors in their respective spaces. Define
\[
 m=E[R_\xi\mid\sigma],\quad W=E\|R_\xi-m\|^2,\quad
 d(\xi,\eta)=1-\langle R_\xi,R_\eta\rangle=1-F(p_\xi,p_\eta)^2 .
                                                                    \tag{1}
\]
Thus \(W=E d(\xi,\xi')\) for independent true shells given \(\sigma\). In particular the dependence of W on the exterior survives in their conditional law.

Let \(c_*\) be the optimal local mean \(1-F\) in SEED2 §2 over predictors allowed to see just \(\sigma\). Then
\[
                            c_*\le W\le 4c_* .                      \tag{2}
\]
Indeed at each \(\sigma\) the optimal affinity is \(b=\|E[v_\xi\mid\sigma]\|\) by normalizing this positive mean. For two conditionally independent shells \(E[F\mid\sigma]=b^2\). Hence \(1-b\le 1-b^2\le E[d\mid\sigma]\le2(1-b^2)\le4(1-b)\). Average over \(\sigma\). A choice of optimal predictor is only needed for existence in the product trial. It need not be evaluated. Since \(4\cdot512/150000<1/73\), the mean W threshold in the result suffices by SEED2 (1)–(3). A lower bound on W above four times that threshold excludes this particular mean Hellinger budget, leaving other seed criteria open.

### 2. Two forks and the signed estimate

For the **upper** bound let \(\eta_1,\eta_2\) be independently generated given \(\sigma\), with common kernel and conditionally independent of the observed field given \(\sigma\). Put \(a=E[R_{\eta_1}\mid\sigma]\). For the **lower** bound start two fresh independent copies of a transition from the identical original configuration \(\omega\). The transition preserves \(\sigma\) and has the true conditional Wilson law given \(\sigma\) as stationary measure. Denote the output shells by \(\xi_1,\xi_2\) and put \(b_\omega=E[R_{\xi_1}\mid\omega]\). Then
\[
 \begin{aligned}
 L&=E d(\xi_1,\xi_2) = W-E\|b_\omega-m\|^2,\\
 U&=E[d(\xi,\eta_1)+d(\xi,\eta_2)-d(\eta_1,\eta_2)]
                           = W+E\|a-m\|^2 .                         \tag{3}
 \end{aligned}
\]
The first line follows from the unit norms, conditional independence and \(E[b_\omega\mid\sigma]=m\). In the second line the two mixed inner products average to \(E\langle m,a\rangle\), the reset product to \(E\|a\|^2\). No sign is imposed on individual samples. A deterministic predictor shell depending on \(\sigma\) is allowed. If both resets secretly copy \(\xi\), the putative upper statistic vanishes at any W.

The lower transition may be any fixed number of exact heat baths on the complement of S. A common frozen training parameter can be conditioned on if independent of the evaluation field. In particular a reset chain must discard **all** original values outside S before it begins. A shell produced by keeping the surrounding observation fixed generally violates that condition. The two comparisons pay different errors and may use different algorithms.

### 3. Four tensor entries without row normalizers

Given the two shells \(\xi,\eta\) in any occurrence of d, draw \(x\sim p_\xi,\ y\sim p_\eta\) independently. Write
\[
 A=L_\sigma(x,\xi)L_\sigma(y,\eta),\quad
 B=L_\sigma(x,\eta)L_\sigma(y,\xi),\quad
 D=\frac{(\sqrt A-\sqrt B)^2}{A+B}
        =1-\operatorname{sech}\!\left(\tfrac12\log(A/B)\right).
\]
Then
\[
                         E[D\mid \sigma,\xi,\eta]=d(\xi,\eta).       \tag{4}
\]
Indeed the sampling density is \(A/(Z_\sigma(\xi)Z_\sigma(\eta))\). Exchanging x,y leaves D unchanged and exchanges A and B. Replace A by \((A+B)/2\) in the integral. The cross term integrates to \(F^2\) after normalization. In (4) only, any multiplication \(L_\sigma(x,\xi)\mapsto l_\sigma(x)L_\sigma(x,\xi)r_\sigma(\xi)\) with positive factors cancels from the score. In particular for the four contractions one may drop every face independent of u that sees only one argument. The Q and shell are separated by at least one cell layer, so no plaquette reads both directly. Include the proper x-dependent factors in generating x,y.

In the mixed upper terms the observed Q field can supply x. Given \(\sigma,\xi,\eta_i\) it has the right law since the reset depends only on \(\sigma\). For each auxiliary shell independently generate its own local x or y with the correct conditional density. In the lower comparison, output cells of the two forks need not be independent given both shells. Generate the local cells afresh, conditional on their respective shell and the common pins. These local draws can be realized by proposing all free \(x,u\) from Haar, accepting with the full product of weights. With n incident faces each success probability is at least \(e^{-2\beta n}\). Truncating after H trials and using any fallback yields TV error at most \((1-e^{-2\beta n})^H\) per draw. This proves a finite cost bound only. A different exact method or certified sampler may be essential in practice.

### 4. A deterministic local tensor error

Let n now count the retained plaquettes in the score contraction after the exact cancellations of §3. It suffices to keep those meeting a hidden link. Use the same list at all four entries. For any entry let
\[
 w_{f,m}=e^{-2\beta}\sum_{j=0}^m
           \frac{\{\beta(1+\operatorname{ReTr}U_f/2)\}^j}{j!},
 \qquad \delta_m=\Pr\{\operatorname{Pois}(2\beta)>m\}.
\]
R22 gives \((1-\delta_m)w_f\le w_{f,m}\le w_f\) and \(\delta_m\le e^{2\beta}2^{-(m+1)}\). The product is pointwise nonnegative, so the exact truncated integral \(\widehat L\) satisfies
\[
      -\rho\le \log(\widehat L/L)\le0,\qquad
             \rho=-n\log(1-\delta_m).                              \tag{5}
\]
Here L inside the logarithm denotes the same stripped entry. The polynomial integral is a finite tensor contraction: expand each plaquette in quaternion monomials and contract each hidden link against its Haar moments. The monomial degree per incident link is at most m per face, hence at most \(6m\) before link integration. Signs of monomial coefficients require exact contraction or a separate interval enclosure. No rank truncation of intermediate contractions is justified by the polynomial bound.

For the cross log \(u=\log(A/B)\), (5) gives \(|\widehat u-u|\le 2\rho\) by the common one-sided bound. The function \(f(u)=\sqrt{1-\operatorname{sech}(u/2)}\) is continuous and for \(u\ne0\) has derivative of absolute value
\[
 \tfrac14\operatorname{sech}(u/2)\sqrt{1+\operatorname{sech}(u/2)}
 \le 1/(2\sqrt2).
\]
The bound crosses zero by continuity and splitting there. Thus an estimate \(\widehat D\) using the truncated tensors at the **same draws** gives
\[
             |\sqrt{E D}-\sqrt{E\widehat D}|\le \rho/\sqrt2         \tag{6}
\]
by the triangle inequality in ordinary \(L^2\). More generally if absolute cross-log error is at most e, replace \(\rho/\sqrt2\) by \(e/(2\sqrt2)\). This includes independently certified numerical errors. The bound can be used on the average over equally likely masks. Uniform n can be taken as \(24(3s)^4\) since the radius-one cell box has \(4(3s)^4\) links and at most six incidences each. To prescribe \(\rho\le\epsilon\) it suffices to choose \(m\) with \(e^{2\beta}2^{-(m+1)}\le1-e^{-\epsilon/n}\) for \(n>0\). At zero retained faces D vanishes. Thus the polynomial degree for fixed accuracy grows at most as \(O(1+\beta+\log s)\). The contraction width is a separate problem.

For an individual nonnegative score suppose the implemented draw law is within TV \(\tau\) of the intended one and \(\widehat d\) is its expected truncated score. Bound the true expectation between
\[
 \left(\sqrt{(\widehat d-\tau)_+}-\rho/\sqrt2\right)_+^2
 \quad\text{and}\quad
 \min\{1,(\sqrt{\min(1,\widehat d+\tau)}+\rho/\sqrt2)^2\}.
\]
Use the upper endpoints for both positive terms and the lower endpoint for the subtracted term to upper-bound U. Use the lower endpoint for L. This remains valid if the scores are dependent across terms. TV errors include any change to the original equilibrium or fork joint law. Sampling errors would require their own simultaneous bounds before using sample averages. In particular a finite data point is not a bound on the ordered family.

### 5. A hand control and the physical question

At fixed \(\sigma\) let the true shell be a fair sign and \(p_\xi(x)=(1+\gamma x\xi)/2\) on two signs, \(0<\gamma<1\). Opposite shells have \(F=\sqrt{1-\gamma^2}\). Equal shells give D zero. For opposite shells D is \(2\gamma^2/(1+\gamma^2)\) when the two draws differ and zero otherwise. They differ with probability \((1+\gamma^2)/2\). Thus \(W=\gamma^2/2\). An identity lower fork gives zero and deterministic plus resets give \(U=\gamma^2\). Independent fair resets give \(U=W\), but the signed sample can be negative: with different resets and all three independently drawn cell signs, take a mixed observation equal to the cell sign of the opposite reset and the remaining reset sign different. Both mixed scores vanish while the reset pair score is positive. All these events have positive probability. Clipping the signed difference would change the comparison.

For the Wilson application use one fixed physical \(\ell\), \(s=\ell M\), \(t=4s\) and the genuine bare coupling at each regulator. Take the ordinary torus of that geometry. Average the eight upper bounds at each regulator **before** testing the threshold. The hypothesis is a frequent bound on the same order used by SEED2 §4. Eventual validity in the cutoff at frequently returned outer volume indices suffices. The Maxwell control of SEED1 and SEED2 excludes this success under the corresponding massless thermal and local factorization hypotheses.

## Not done / not checked

**GAP:** No proof that U is small on the running Wilson family. Neither a low bond dimension nor equilibrium sampling at the required accuracy follows from (5). An upper failure may be caused by poor resets. A lower failure may be caused by slow fork equilibration. The open estimate concerns the true whole-field law, not a chosen coarse prior.

## Resume here

Seek a direct expectation bound for the four-entry signed comparison. A suitable positive tensor must approximate the **integrated** entries including hidden loops. Relative entry control sufficient for (6) can be relaxed if the error in the cross log itself is certified. The exact cancellation of multiplicative row and column errors is a useful test for this purpose.
