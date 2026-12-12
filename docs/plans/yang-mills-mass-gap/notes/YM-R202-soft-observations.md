# YM-R202 | Continuous observations of a Wilson slice

## Result

The separating data in YM-R199 can be replaced by the quaternion coordinates of a **single** spatial slice revealed through additive Gaussian noise. The test now involves the averaged heat variances of those coordinates in linearly tilted Wilson laws. There are no exact pins, ordering of pins or per-link likelihood divisors. One must integrate over the information supplied at **all** observation precisions up to a specified cutoff. There is also a version using the infinite integral.

At physical running the sufficient decay profile has the same power \(3/2\) and the same scale \(m^2/t\) as YM-R199. For the free real massive field the infinite integral has an exact formula as the difference of two matrix traces. It satisfies the profile when the mass in physical units is bounded below. If that mass tends to zero, the diagnostic diverges at the largest test time, even with the finite cutoff. We give no corresponding upper bound on the physical Wilson law.

## Labels

**conjectured**. Paper argument. The information derivative is the Gaussian channel identity between mutual information and mean squared error, proved in Section 1. The propagation step uses the one-form argument of YM-R199 Sections 2–3. No measurement or kernel replay.

## Evidence

### 1. Observations and the finite information identity

Use the time period \(m\ge8\) even, spatial periods even and at least four, spatial site count \(V\), and periodic fundamental \(SU(2)\) Wilson probability with face factors \(e^{-t(1-\operatorname{ReTr} U_p/2)}\), \(t>0\). Write \(X\) for the spatial links at zero and \(Y\) for those at time \(m/2\). Embed \(X\) in \(\mathbb R^{12V}\) by the unit quaternion coordinates, so \(|X|^2=3V\). For \(u>0\) observe
\[
                  \Theta_u=u X+\sqrt u\,G
\]
with \(G\) an independent standard Gaussian in \(\mathbb R^{12V}\). Only the individual laws at each \(u\) enter here. For joint observations one may use Brownian noise at time \(u\). Given \(\Theta_u=\theta\), write \(\mu_\theta\) for the posterior field law, \(a_\theta=\mathbb E_{\mu_\theta} X\). Its density against the original law is proportional to \(\exp(\theta\cdot X)\), since the squared norm term in the likelihood is constant. At zero use the original law.

For \(U>0\),
\[
 \begin{split}
 2 I(Y;\Theta_U)
    &=\int_0^U\mathbb E_\theta
            \big\|\mathbb E_{\mu_\theta}[X-a_\theta\mid Y]
                            \big\|_{L^2(\mu_\theta)}^2\,du,\\
 I(X;Y)&= I(Y;\Theta_U)+I(X;Y\mid \Theta_U).                       \tag{1}
 \end{split}
\]
The outer expectation uses the actual observation law at \(u\). Indeed write \(p_u\) for its density, \(p_u^y\) for the density given \(Y=y\), and \(a_\theta^y=\mathbb E[X\mid\theta,y]\). Gaussian differentiation gives
\[
 \partial_u p_u=\tfrac12\Delta p_u-\operatorname{div}(p_u a_\theta),
              \qquad \nabla\log p_u=a_\theta-\theta/u,
\]
and the same formulas with superscript \(y\). In differentiating the relative entropy of \(p_u^y\) against \(p_u\), the two diffusion terms yield minus half the mean squared score difference by parts. The transport terms yield the mean inner product of the drift difference with that score difference, under \(p_u^y\). The two differences are identical. On any compact positive \(u\)-interval these operations have Gaussian tails times a polynomial bound, uniformly in \(y\), by boundedness of the shifts. Average over \(y\) and use \(0\le I(Y;\Theta_u)\le I(X;\Theta_u)\le u\mathbb E|X|^2/2\) at zero. The last bound compares the Gaussian likelihood with centered noise of the same covariance, subtracting the nonnegative marginal relative entropy. The second line follows by the chain rule and conditional independence of \(Y,\Theta_U\) given \(X\).

For a direct cutoff bound, let \(W\) be every link outside \(X\). The log densities of \(W\) given two slices \(x,x'\) differ by at most \(4t\sum_e |x_e-x'_e|\) pointwise. Indeed only the two temporal plaquettes incident to each spatial link in the slice couple it to the exterior. Each real plaquette value is a unit linear functional in the link. The conditional normalization costs at most the same amount again. This bound holds after observing \(\Theta_U\) since \(W\) given \(X\) is unchanged. Compare the conditional law at \(x\) to the mixture over an independent posterior copy \(x'\) by Jensen for the negative logarithm. Then
\[
 \begin{split}
 I(X;Y\mid\Theta_U)&\le I(X;W\mid\Theta_U)\\
 &\le4t\sqrt{3V}\,\sqrt{2\mathbb E|X-a_{\Theta_U}|^2}
                         \le24\sqrt2\,tV/\sqrt U .                  \tag{2}
 \end{split}
\]
In the last estimate use \(\Theta_U/U\) as a predictor of \(X\), at squared error \(12V/U\). In particular (1) holds with infinite integral for \(2I(X;Y)\).

### 2. Uniform control at high precision

Let \(P_q^\theta\) be the reversible heat semigroup for the ordinary gradient energy on all links in \(\mu_\theta\), with the unit round metric on each link. Put
\[
 B_U(q)=\int_0^U\mathbb E_\theta
              \sum_{\alpha=1}^{12V}
          \|P_q^\theta(X_\alpha-a_{\theta,\alpha})\|_2^2\,du .       \tag{3}
\]
The norms are in the indicated posterior. For fixed finite parameters the tilted densities are smooth and strictly positive on a compact connected product. On bounded sets of \(\theta\) the heat operators conjugated to the reference Haar space have continuous bounded potential perturbations. This gives measurability by the integral formula for the difference of semigroups. Nonnegative integrands permit passage to infinite precision by monotone limits.

The following elementary bounds give both a better information remainder and finiteness of (3) at \(U=\infty,\ q>0\):
\[
 \begin{split}
  2I(X;Y\mid\Theta_U)&\le 12000 V(1+t^2)/U,\\
  0\le B_\infty(q)-B_U(q)&\le 12000 V(1+t^2+q^{-1})/U .             \tag{4}
 \end{split}
\]
To see this, take a single link \(y=X_e\) and write the observed four-vector on it as \(r n\), \(r\ge0\), \(|n|=1\). Put \(P_y=I-yy^T\). The tangent logarithmic derivative on this link is \(P_y(rn+t w)\), where the staple vector satisfies \(|w|\le6\). For a smooth scalar test \(h\) of mean zero in the posterior, integration by parts in the four ambient directions gives
\[
 \mathbb E_{\mu_\theta}[yh]
   = \mathbb E_{\mu_\theta}[(1-n\cdot y)y h]
      +r^{-1}\mathbb E_{\mu_\theta}
                  [\nabla_e h+(tP_yw-3y)h],\qquad r>0.              \tag{5}
\]
Indeed the divergence of the projected constant vector \(P_y v\) is \(-3v\cdot y\), and \(P_y n=n-y+(1-n\cdot y)y\). For a unit test on \(Y\) centered in the posterior the derivative term vanishes. For \(h=P_q^\theta H\) with \(H\) centered of norm at most one, \(\|h\|_2\le1\) and \(\|\nabla_e h\|_2^2\le1/(2q)\) by heat dissipation. Use smooth approximation in the first case. Thus for either case the absolute value in any one coordinate is bounded by
\[
       \|1-n\cdot y\|_2+r^{-1}\big(6t+3+(2q)^{-1/2}\big)
\]
with the last summand omitted for the test on \(Y\). Supremizing separately gives the projection norm or the heat norm, by self-adjointness. Either norm is at most one without (5).

Under the actual joint observation, \(|y-n|\le2|G_e|/\sqrt u\) by normalization of \(y+G_e/\sqrt u\). Hence \(\mathbb E(1-n\cdot y)^2\le96/u^2\), since \(\mathbb E|G_e|^4=24\). Also \(r<u/2\) implies \(|G_e|>\sqrt u/2\), with probability at most \(384/u^2\). On the other event use \(r^{-1}\le2/u\) in the displayed bound. The mean squared norm for one coordinate is at most
\[
  u^{-2}\{384+192+24(36t^2+9+1/(2q))\}
                      \le 1000(1+t^2+q^{-1})/u^2 .
\]
There are \(12V\) coordinates. Integrate in \(u\) from \(U\) to infinity, using (1)–(2) for the first assertion in (4). One may also use \(\mathbb E|X-a_\theta|^2\le\min(3V,12V/u)\) up to \(U=1+t^2+q^{-1}\). This yields
\[
       B_\infty(q)\le V[12003+12\log(1+t^2+q^{-1})].
\]
This elementary bound has no spatial decay.

### 3. The separation estimate

Define \(K_m=2\log Z_m-\log Z_{2m}\) at the same spatial periods and \(t\). The transfer comparison in YM-R196 Section 1 gives \(0\le K_m\le2I(X;Y)\). For clarity, the square root of the joint density is the kernel \(T^{m/2}/\sqrt{Z_m}\). Its fourth Schatten norm to the fourth power is \(e^{-K_m}\). Pairing it with the two square roots of the marginal densities gives at least \(e^{-I(X;Y)/2}\) by Jensen and at most its operator norm.

Let \(D=m/2\), \(S>0\), \(J\ge1\) an integer, and set
\[
 s_j=S2^{-j},\qquad r_j=D2^{-j/4},\qquad
 L_j=\min\{r_j/16,r_j^2/(768t s_j)\},\qquad
 E_U=\min\{48\sqrt2\,tV/\sqrt U,12000V(1+t^2)/U\}.
\]
For \(0<U<\infty\),
\[
 \boxed{\displaystyle
 \sqrt{(K_m-E_U)_+}\le
      \sqrt{B_U(S)}
     +2\sqrt2\sum_{0\le j<J}2^{j/2}e^{-L_j}\sqrt{B_U(s_{j+2})}
     +2\sqrt{9VUS}\,e^{-L_J}.}                                      \tag{6}
\]
Every \(B_U\) in this upper bound can be enlarged to \(B_\infty\). Keep \(U\) finite in the final term.

Here the heat equation is on the full product at **fixed** \(\theta\). In the one-form calculation of YM-R199 Section 2 the only entries that change under conjugation by the time weight are mixed Hessian blocks at distinct times. The added linear tilt on the spatial slice has only single-link diagonal Hessians, regardless of its size. The original row bound \(3t(\cosh\kappa-1)\) and the unweighted nonnegative Hodge form therefore suffice. In particular no bound on the maximum posterior tilt, uniform gap or sign of the diagonal curvature is needed.

More explicitly, write \(f=X_\alpha-a_{\theta,\alpha}\) with all derivative components at time zero. The weighted one-form estimate and the interval splitting of YM-R199 (5)–(6), now at distance \(D\), give
\[
 \|\mathbb E_{\mu_\theta}[f\mid Y]\|_2
 \le \|P_S^\theta f\|_2+
   2\sqrt2\sum_{0\le j<J}2^{j/2}e^{-L_j}\|P_{s_{j+2}}^\theta f\|_2
                   +2\sqrt S\,e^{-L_J}\|df\|_2 .
\]
The separation uses the time of the coordinate itself. No neighboring staple is observed in (3). In the gradient sum the four real coordinates on each sphere contribute \(\operatorname{Tr}P_y=3\) at every point. Thus \(\sum_\alpha\|dX_\alpha\|_2^2=9V\). Take the triangle inequality for the direct integral over observations and \(u\), summing the squared coordinate norms. Equations (1), (2) and (4) give (6).

### 4. Physical scale and a finite list

Take \(m=LM\) even, spatial sides \(2m\), \(t\sim a\log M\) with \(a>0\). Choose
\[
 S=D^2/t,\qquad U=(1+t^2)m^4,\qquad
 J=\lceil2\log_2(4608\log m)\rceil .
\]
Then \(E_U\le96000/m\), and at all sufficiently large sizes \(L_j=2^{j/2}/768\) for \(0\le j\le J\) since \(2^{3J/4}=O((\log m)^{3/2})\le48D\). In particular \(e^{-L_J}\le m^{-6}\). The last term of (6) is \(O(m^{-3/2}\sqrt{\log m})\). The positive times required are \(S\) and \(S/2^{j+2}\), \(0\le j<J\). The shortest is of order \(m^2/[t(\log m)^2]\).

A sufficient condition is a common finite \(A\) and common bounded nonnegative nonincreasing \(d(x)\to0\) at infinity such that
\[
      B_U(q)\le A V(tq)^{-3/2} d(tq/M^2)                              \tag{7}
\]
at every time on the list. Require the complete list on the **same** box, for arbitrarily fine meshes for each of arbitrarily large fixed positive integers \(L\). The constants and function cannot depend on the mesh, running coupling or multiplier. For \(q=S/2^k\) the square root is then at most
\[
              8\sqrt A\,2^{3k/4}\sqrt{d(L^2/2^{k+2})}.
\]
The \(S\) term tends to zero with \(L\). For the sum use the convergent majorant proportional to \(\sum_{j\ge0}2^{5j/4}e^{-2^{j/2}/768}\). Each fixed index has a bound tending to zero as \(L\) grows. Thus one fixed \(L\) suffices to make the first two terms of (6) smaller than \(1/8\) at its sufficiently fine hits. With the vanishing last term and \(E_U\) this yields \(K_m<1/20<\log(53/50)\) at arbitrarily fine meshes at that fixed multiplier. The same proof works with \(B_\infty\). On this list (4) bounds the difference by \(O(1/m)\). Establishing either profile, or the required absolute budget in (6) at one multiplier, is open.

### 5. Exact scalar calibration

Use the real lattice field of YM-R200 with precision \(A=t(\Delta+\mu^2 I)\), graph Laplacian on the four-dimensional torus and \(\mu>0\). Here \(X\) consists of \(V\) real site values on the time-zero slice, and \(P\) denotes orthogonal coordinate projection onto it. Use (3) with these coordinates. Because the likelihood includes the term \(-u|X|^2/2\), the posterior precision is \(A_u=A+uP\). In this model it is independent of the observed values. Acting on linear coordinates the heat flow multiplies by \(\exp(-qA_u)\) in centered variables. Put
\[
              E_1(x)=\int_1^\infty e^{-xv}\frac{dv}{v}\qquad(x>0).
\]
For every \(q>0\) the exact answer is
\[
 \begin{split}
  B_U(q)&=\int_0^U\operatorname{Tr}
                          (P A_u^{-1} e^{-2qA_u})\,du\\
        &=\operatorname{Tr}E_1(2qA)-\operatorname{Tr}E_1(2qA_U),\\
  B_\infty(q)&=\operatorname{Tr}E_1(2qA)-
                           \operatorname{Tr}E_1(2qA_{\rm cut}),       \tag{8}
 \end{split}
\]
where \(A_{\rm cut}\) deletes the slice rows and columns. For the middle equality differentiate the trace of the exponential under the defining integral. Cyclicity moves \(P\) through the trace and the integral converges exponentially, with a positive lower bound on the precision at fixed parameters. For the last equality, the inverses \(A_U^{-1}\) tend in norm to the inverse cut matrix extended by zero, by block inversion. Apply the continuous function \(x\mapsto E_1(2q/x)\) with value zero at zero. Thus the two traces concern the **one-particle matrices**, irrespective of the total number of Hermite products.

Set \(\tau=tq\). For each spatial eigenvalue \(\lambda_k\) of the spatial Laplacian the loss in (8) is between
\[
        \tfrac12 E_1(2\tau(\mu^2+\lambda_k))
          \quad\text{and}\quad E_1(2\tau(\mu^2+\lambda_k)).          \tag{9}
\]
For the upper bound use interlacing with the principal submatrix in that frequency. For the lower bound set \(\phi(\alpha)=E_1(2\tau(\mu^2+\lambda_k+2-2\cos\alpha))\). The cycle eigenangles are \(2\pi j/m\) for \(0\le j<m\), the cut angles \(\pi j/m\) for \(1\le j<m\). Their trace difference is
\[
 \tfrac12(\phi(0)+\phi(\pi))+
             \tfrac12\sum_{j=0}^{2m-1}(-1)^j\phi(\pi j/m).
\]
The last sum is nonnegative. Indeed the power series for \(\exp(4\tau v\cos\alpha)\) has nonnegative Fourier coefficients. Their total after integration is finite by the value at \(\alpha=0\). The alternating sum retains exactly the frequencies equal to \(m\) modulo \(2m\), each with positive factor \(2m\).

For spatial periods \(2m\), \(\sum_k e^{-2b\lambda_k}\le1+C V b^{-3/2}\) for \(b>0\). To see this, use \(\lambda_k\ge c_0|k|^2/m^2\) in the centered frequency cube. The nonzero Gaussian sum is bounded by \(C(m/\sqrt b)^3\) by the integral bound on each axis when \(b\le m^2\), and by \(C e^{-c_0 b/m^2}\) when \(b\ge m^2\). Integrating this estimate in (9) gives
\[
 B_\infty(q)\le E_1(2\tau\mu^2)+C V\tau^{-3/2}e^{-2\tau\mu^2}.
\]
At \(\mu M\ge c>0,\ 0<\tau\le m^2/4\), the first term is also bounded by \(C_c V\tau^{-3/2}e^{-2\tau\mu^2}\), using \(E_1(x)\le e^{-x}/x\). This proves (7) with the infinite integral and \(d(x)=e^{-2c^2 x}\). The constants are independent of \(L,M,t\).

If \(M\mu\to0\) at fixed \(L\), the zero spatial frequency forces \(B_\infty(S)\to\infty\) by (9), since \(E_1(x)\to\infty\) as \(x\downarrow0\). This divergence persists for **any** \(U\ge t\). Indeed in that frequency alone the updated cycle precision divided by \(t\) dominates the cycle Laplacian plus a unit penalty at the origin. Its lowest eigenvalue is at least \(1/(2m^2)\), by bounding each value along the path from the origin by its value there plus the successive differences and using Cauchy–Schwarz. All higher eigenvalues are at least the corresponding unperturbed cycle ones by min-max. At \(q=S\) their contribution, together with the lowest, to the updated trace is bounded by \(E_1(1/4)+2\sum_{j\ge1}E_1(c_1 j^2)<\infty\) for an absolute \(c_1>0\). The original zero-frequency trace contains \(E_1(m^2\mu^2/2)\to\infty\). Other spatial contributions to the loss are nonnegative. Thus for positive \(\mu=\mu(M)\) and the cutoff of Section 4, the joint profile is possible exactly when \(\limsup_M M\mu(M)>0\), using even multipliers on a suitable subsequence for sufficiency. The mass here is inside the common factor \(t\) in the precision.

## Not done / not checked

GAP: the trace differentiation in (8) uses Gaussian linearity and a deterministic precision update. In the nonlinear posterior the heat generator and eigenfunctions depend on the observation and the measured coordinates need not lie in an invariant linear space. Even the sufficient bound (7) requires a separate physics estimate. No physical Wilson seed, uniqueness theorem, continuum construction or mass gap follows here.

## Resume here

Study the response of the weighted heat variance to additional Gaussian observations. A substitute for (8) has to pay for the motion of the spectrum and eigenfunctions. The single-coordinate integration by parts in (5) removes the high-precision tail. The main task is the overlap with slowly relaxing modes at intermediate precision.
