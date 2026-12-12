# YM-R301 | One return profile from an unpinned spatial field

## Result

Fix one ordinary fundamental \(SU(2)\) Wilson ring at \(t>0\), time period \(m=2r\ge2^{16}\) and spatial periods \(2m\). Use \(V=(2m)^3\), spatial fields \(X_j\), and the projected transfer \(T\). Write \(Z_j={\rm Tr}\,T^j,\ S_j=Z_j/\|T\|^j,\ z=\log S_m,\ K_m=\log(Z_m^2/Z_{2m})\) at this same spatial geometry and coupling. Let \(H\) be the log return of the **one spatial observation** from YM-R300 (1),
\[
 H(\theta)=\int\log\left\|
    \int k_{\theta/2}(U,\cdot)\,d\mu_x(U)
                \right\|_{L^2(\mu)}^2\,d\rho(x).
\]
Here \(\rho\) is the marginal of \(X_0\), \(\mu_x\) the equilibrium law conditional on \(X_0=x\), and \(k\) the heat kernel of the **unconditioned full field** relative to its probability \(\mu\), projected onto site invariants. Use all unit round link metrics and energy \(\int |df|^2d\mu\). The conditional copies only specify the initial observation. The subsequent heat moves every link.

Put
\[
 \begin{gathered}
    J=\lceil 4\log_{3/2}m\rceil,\qquad h=1/160,\qquad
    F(x)=H(m^2 x^2/t),\\
    A_m=\frac1h\int_{h/J}^{h}\log(1+F(x))\,dx,\qquad
    a=\log(4/3).
 \end{gathered}
\]
Then, given the one-step estimate of YM-R300,
\[
 \boxed{\quad A_m\le a/4\quad\Longrightarrow\quad
      K_m\le \frac{192\log(1+t)}{m}+\frac{24}{a}A_m .
         \quad}                                                     \tag{1}
\]
There is a finite version with no integral in Section 2. The same assertions hold with \(H\) replaced throughout by the smaller one-observation capacity \(\Gamma\) of YM-R300 (4). The equilibrium path law, spatial field and heat generator stay the same at all times in the profile. There is no separate pressure input and no heat with a frozen slice.

In particular let \(m=LM\) on the prescribed admissible inputs with \(\log(1+t)=o(m)\) for each fixed multiplier \(L\). The following is a sufficient **single profile** condition.
\[
                   \lim_{L\to\infty}\limsup_{M\to\infty} A_m=0 .
                                                                     \tag{2}
\]
Take the limits through eligible multipliers and meshes, with arbitrarily large eligible meshes at each multiplier. Then one can fix **one** such multiplier and have \(K_m<1/20\) on all sufficiently fine members of its indicated family. Indeed \(Z_m^2/Z_{2m}=e^{K_m}<e^{1/20}<1/(1-1/20)=20/19<53/50\), where the last comparison is \(1000<1007\). Thus \(50Z_m^2<53Z_{2m}\). Section 4 states what would have to be proved about the actual law. No limit is asserted for that law here.

## Labels

**conjectured**. Paper implication from YM-R300 (2)–(5), including the mean-one ensemble version. The length allocation adapts the integral method in YM-R295 Section 9 to the unpinned recurrence. A positive scalar control and a persistent mode check delineate the input. No numerical experiment or formal replay.

## Evidence

### 1. An additive variable for the iteration

Let \(I_j=I(X_0:X_j)\) in nats. The one-sided identity YM-R300 (5) gives \(I_1\ge\cdots\ge I_r\ge z\). Set \(E_j=I_j+z\). Since \(S_{2m}\ge1\), \(K_m\le 2z\le E_r\). For \(1\le u<v\le r,\ d=v-u-1\ge28\) take \(q=1/2\) in YM-R300. Then \(2P\le14/d\le q\), so the available heat time is at least \(d^2/(2304t)\). Write \(\beta=2/3\). Monotonicity of \(H\) gives
\[
   \frac34 I_v+\frac14 z\le\frac12 I_u+\frac12 H(d^2/(2304t)),
       \qquad E_v\le\beta E_u+\beta F\big(d/(48m)\big).              \tag{3}
\]
Keeping the \(z\) term in the first inequality allows its use in the second with no residual error. The heat norm is at least one by its mean and is nonincreasing by further heat contraction. At finite size the smooth kernel and compactness make \(H\) continuous at every positive argument. The function \(\Gamma\) is nonnegative, nonincreasing and convex as a supremum of affine functions, bounded above there by \(H\). It too is continuous on this open interval.

At the starting point use the two temporal layers incident to \(X_0\). Transport the two adjacent spatial fields into its frame, writing them as \(Y_-,Y_+\), and add a standard real Gaussian noise vector to
\[
                  S=\sqrt t\,[(X_0,X_0)+(Y_-,Y_+)].
\]
Call the noisy observation \(W\). Each temporal plaquette carries weight proportional to \(\exp(t X_{0,e}\cdot Y_{\pm,e})\) in real unit quaternion coordinates. The cross terms in \(-\|S\|^2/2\) cancel precisely those interactions. Given \(W\), \(X_0\) and the exterior are therefore independent. Hence \(I_1\) is at most the information between the full field and the observation. Each list of \(3V\) unit quaternions has squared norm \(3V\), so \(\|S\|^2\le24Vt\) in dimension \(n=24V\). Comparing the conditional normal of mean \(S\) and identity covariance with the fixed normal of covariance \((1+t)I_n\) and zero mean gives at most \(n\log(1+t)/2\) in mean divergence. Subtracting the output divergence gives the information. Thus
\[
                       E_1\le 2 I_1\le24V\log(1+t).
                                                                    \tag{4}
\]

### 2. A finite list of return bounds suffices

For any positive integer \(N\) and \(x_0,\ldots,x_{N-1}>0\) choose \(d_j=\lceil48mx_j\rceil\). Suppose \(d_j\ge28\) and \(\sum_j(d_j+1)\le r-1\). Apply (3) from level one, using the indices in the order \(N-1,\ldots,0\). Each step of \(d_j+1\) uses \(F(d_j/(48m))\le F(x_j)\). For the remaining distance use monotonicity of \(E_j\). We get the exact sufficient estimate
\[
      K_m\le \beta^N\,24V\log(1+t)+
                       \beta\sum_{j=0}^{N-1}\beta^j F(x_j).
                                                                     \tag{5}
\]
For a given mesh these are bounds on at most \(N\) returns, with no assumption on the function between their arguments. As a special case, suppose \(F\) has been bounded at threshold crossings, with the thresholds and the distance budget verified independently. No integration of the heat is then required.

### 3. Choosing lengths by the size of the return

Take \(N=J\). We use \(J\le m/128\) for \(m\ge2^{16}\). Indeed \(\log(3/2)>1/3\) and \(J\le12\log m+1\), with \(12\log m+1\le m/128\) at \(2^{16}\) and the slack increasing thereafter. Hence \(48mh/J\ge 48\cdot128/160>28\). Also \(\beta^J\le m^{-4}\).

If \(0<A_m\le a/4\), let \(\delta=4A_m/a\le1\), and set
\[
       x_j=\min\{x\in[h/J,h]:F(x)\le\delta(4/3)^j\}.
\]
Continuity gives the minimum for each nonempty set. The sets are nonempty, using \(J\ge2\) for the next factor \(1/2\). Otherwise \(F(h)>\delta\) would imply \(A_m\ge\frac12\log(1+\delta)\ge\delta\log(2)/2>A_m\). For each \(x\) let \(N(x)\) count the violated thresholds. If \(N(x)=k\ge1\), then \(F(x)/\delta>(4/3)^{k-1}\). For \(k\ge2\) it follows that \(\log(1+F(x)/\delta)\ge k a/2\), and the same holds at \(k=1\) since \(\log 2>a/2\). By concavity, \(\log(1+y/\delta)\le\delta^{-1}\log(1+y)\) for \(y\ge0\). Integrating the lengths of the violated sets yields
\[
 \sum_{j=0}^{J-1}x_j=h+\int_{h/J}^{h}N(x)\,dx
                        \le h+2h A_m/(a\delta)=3h/2.
\]
At \(A_m=0\) the function vanishes on the interval by continuity. Take every \(x_j=h/J\) and \(\delta=0\). In either case the step budget in (5) holds, including the missing endpoint and rounding per step,
\[
       \sum_j(d_j+1)\le 2J+72mh\le(1/64+9/20)m\le m/2-1 .
\]
The weighted cost in (5) is at most \(\beta\delta/(1-4\beta/3)=6\delta=24 A_m/a\). Combining with \(V=8m^3\) proves (1).

### 4. What would suffice on actual Wilson rings

Take \(L\) large enough that the upper limit of \(A_m\) is strictly below \(a/1200\). Condition (2) permits this. At this **fixed** \(L\) the initial price in (1) tends to zero and the other term has upper limit strictly below \(24/1200=1/50<1/20\). This proves the stated consequence. Neither an integral in a continuum model nor a choice of \(L\) depending on \(M\) enters the argument.

For (2), the following two estimates suffice together.

* For every fixed \(x\in(0,h]\), \(\lim_{L\to\infty}\limsup_{M\to\infty} F(x)=0\).
* On \(h/J\le x\le h\), \(\log(1+F(x))\) is bounded above by a common integrable function on \((0,h]\), for all sufficiently large \(L\) and all sufficiently large \(M\) at each such \(L\).

Indeed, for this common bound \(g\), any fixed \(0<\epsilon<h\) and all sufficiently fine meshes at each such multiplier,
\[
 A_m\le h^{-1}\int_0^\epsilon g(x)\,dx+\log(1+F(\epsilon)).
\]
Use \(g\) only on the part above the actual lower endpoint \(h/J\), extending the bound down to zero by nonnegativity. Take the mesh upper limit first, then the multiplier limit, then \(\epsilon\downarrow0\). This includes any fixed polynomial upper envelope in \(1/x\), and even \(F(x)\le C\exp(Cx^{-\alpha})\) for \(0<\alpha<1\). The estimate never probes times below \(m^2h^2/(tJ^2)\). These statements concern absolute log returns averaged under the stationary marginal, without division by the number of spatial sites.

One may use the invariant heat restricted also to reflection about the observed slice when evaluating \(H\). At each \(x\) the equilibrium conditional law is already reflection invariant, and so is its heat evolution. At the capacity level the same conclusion follows by symmetrizing every likelihood about this one slice. Its conditional expectation there is unchanged, the mean stays one and convexity of \(|dh|^2/h\) gives no larger energy. Thus the restricted supremum agrees. No one optimizer has to be symmetric about all intermediate slices.

### 5. Scalar calibration and a persistent bit

Use the massive periodic scalar example of YM-R293 Section 4, with mass \(L/m>0\) and energy normalized there. For spatial frequency index \(k\) its single observed correlation at heat time \(m^2x^2/t\) is a convex combination of \(e^{-m^2x^2(\rho_k+\nu_j)}\), hence
\[
       0\le c_k\le e^{-x^2(L^2+4|k|^2)}.
\]
Use \(\rho_k=(L/m)^2+4\sum_i\sin^2(\pi k_i/(2m))\) with \(|k_i|\le m\) and \(\nu_j\ge0\). In real orthonormal coordinates each standardized normal pair with correlation \(c\) contributes
\[
             f(c)=-\tfrac12\log(1-c^2)+c/(1+c)
\]
to the integrated log diagonal. Indeed the likelihood at equal arguments \(u\) is \((1-c^2)^{-1/2}\exp(c u^2/(1+c))\). Thus \(F(x)=\sum_k f(c_k)\) in this model. By \(f(c)\le 2c/(1-c)\), \(1/(1-e^{-y})\le1+1/y\) and the product Gaussian sum bound \( \sum_{k\in\mathbb Z^3}e^{-4x^2|k|^2}\le (1+\sqrt\pi/(2x))^3\), for \(L\ge1\) we get
\[
             F(x)\le 2(1+x^{-2})(1+\sqrt\pi/(2x))^3 e^{-L^2x^2}.
\]
This gives both tests in Section 4. It is a calibration of the heat input alone.

In contrast, if the observation contains a fair bit whose readings at time zero and at time \(m^2 h^2/(2t)\) disagree with probability \(\epsilon\), then \(F(h)\ge\log2-h_2(\epsilon)\). The mean log return dominates the information of the observation with the full state at half that heat time by conditional Jensen applied to the full heat density, and the two bits are a further processing of the pair. Thus persistent bit memory at that time precludes (2) for \(H\). In the circle control of YM-R293 Section 5 take \(t=1\) for this comparison. Since the bit loss tends to zero already at time \(m^2\), it also does so at the shorter time by the spectral theorem. Neither example has been used as a Wilson estimate.

## Not done / not checked

GAP: no estimate of the single-slice log return, or of the alternative capacity, is supplied for physical Wilson running. Small ordinary stochastic mutual information alone does not imply a small mean log diagonal for general diffusions. The conditional comparison does not construct a continuum limit, prove uniqueness or give a physical mass gap.

## Resume here

Estimate the spectral measure of the full gradient generator seen by the spatial observation. A projected count can give an upper bound even when the unprojected heat trace contains extra slow modes. Retain a separate estimate for the growth of that count as the energy cutoff increases.
