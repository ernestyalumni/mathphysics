# YM-R192 | A weighted three-sphere Hessian estimate for the Wilson field

## Result

Subject to the geometric matching and heat comparisons of YM-R190 and the spectral implication of YM-R187, the actual periodic fundamental \(SU(2)\) Wilson integrals in four dimensions obey
\[
      50 Z_t(m,2m,2m,2m)^2 < 53 Z_t(2m,2m,2m,2m)                   \tag{1}
\]
for all sufficiently large even \(m\) at each fixed
\[
                         0<t<\sqrt{60/473}.
\]
For example \(0<t\le 7/20\) works for every even \(m\ge 2^{20}\) by the explicit estimates below. The weight is \(\exp[-t(1-\operatorname{ReTr}U_p/2)]\) per elementary face, counted once. The extension comes from a logarithmic Sobolev bound on all functions of the full four-dimensional field. It retains the square of the Hessian in the Fisher information identity.

## Labels

**conjectured**. Paper calculation. The review is recorded in YM-R190r. We spell out the weighted sphere argument and its application to the integrated density. The inputs include the matching and Hessian bound of YM-R190, its heat estimate (2)–(3), the entropy descent, the comparison of the lifted metric and the analytic facts in Sections 5, 6 and 8. We also use YM-R187 Section 3 and (7)–(8), with positivity of the transfer by the quaternion exponential series and commuting site projection. The theorem addresses a bounded range of fixed couplings. The running parameter of the proposed physical trajectory diverges. This gives no seed there. No measurements or formal replay.

## Evidence

### 1. An integrated curvature contribution on one sphere

Use a unit round \(S^3\), probability Haar \(d\sigma\), and \(d\mu\) proportional to \(e^\phi d\sigma\) with \(\phi\) smooth. For every smooth \(f>0\) we claim
\[
\begin{split}
 \int f^2|\nabla^2\log f|^2\,d\mu
 \ \ge\ \int\bigg[
  \left(1-\frac3{64}|\nabla\phi|^2\right)|\nabla f|^2
       +\frac14\nabla^2\phi(\nabla f,\nabla f)
       +\frac{21}{704}\langle\nabla\phi,\nabla f\rangle^2
                               \bigg]\,d\mu .                       \tag{2}
\end{split}
\]
The Hessian norm is the Hilbert–Schmidt norm. We give the calculation to track both the sign of the tilt and the constants.

Write \(a=\nabla f,\ v=\nabla\phi,\ X=|a|^2,\ Y=v\cdot a,\ H=\nabla^2 f,\ d=\operatorname{tr} H=\operatorname{div}\nabla f,\ T=H-(d/3)g\), where \(g\) is the metric. All integrals in this section are against \(\mu\). Integration of a divergence under this measure gives minus its vector field paired with \(v\). First put
\[
 D=\int dY,\qquad Q=\int T(v,a),\qquad
             U=\int[\nabla^2\phi(a,a)+Y^2].
\]
Integrating the divergence of \(Y a\) gives
\(D=-U-Q-D/3\). The vector field \(H^\sharp a-d a\) has ordinary divergence
\(|H|^2+2X-d^2\) by the Bochner identity, since the Ricci tensor equals \(2g\). Thus
\[
 \int(d^2-|H|^2-2X)= Q-\tfrac23 D.
\]
Using \(d^2=3(|H|^2-|T|^2)\) and the first equality proves
\[
                  \int |H|^2=\int (X+\tfrac32 |T|^2)
                                      +\tfrac34 Q+\tfrac14 U .       \tag{3}
\]

Next write \(C=\int dX/f,\ W=\int YX/f,\ B=\int X^2/f^2,\ A=\int T(a,a)/f\). The divergence of \(aX/f\) yields
\[
             C+W+2A+\tfrac23 C-B=0.
\]
Expanding \(f\nabla^2\log f=H-a\otimes a/f\) and using this equality gives
\[
 \int f^2|\nabla^2\log f|^2
          =\int |H|^2+C+W
          =\int |H|^2+\tfrac35 B-\tfrac65 A+\tfrac25 W.             \tag{4}
\]

To minimize the terms involving \(T\), let \(P_0\) take the trace-free part of a symmetric tensor and set
\[
  Z=P_0\left(\tfrac34\operatorname{sym}(v\otimes a)
                                   -\tfrac65 a\otimes a/f\right),
\]
with symmetrization by the average. Then
\(\frac32|T|^2+\langle T,Z\rangle\ge-|Z|^2/6\).
For the two trace-free tensors before their scalar coefficients, omitting the divisor \(f\), the squared norms and inner product are
\[
          \tfrac12|v|^2X+\tfrac16 Y^2,\qquad
          \tfrac23 X^2,\qquad \tfrac23 XY.
\]
Substituting in (3)–(4) gives the lower bound
\[
 \int\left[X+\tfrac14\nabla^2\phi(a,a)
     -\tfrac3{64}|v|^2 X+\tfrac{15}{64}Y^2+
                \tfrac{11}{25}X^2/f^2+\tfrac35 YX/f\right].
\]
The last two terms are at least \(-9Y^2/44\). Since \(15/64-9/44=21/704\), this proves (2).

The same proof at \(\phi=0\) gives \(\int f^2|\nabla^2\log f|^2\ge\int|\nabla f|^2\). More generally for a fixed coordinate with conditional log-density oscillation at most \(b\), comparison with Haar gives coefficient \(e^{-b}\) in this Hessian estimate by bounding the density above and below. The weighted Ricci term is still needed to deduce an entropy inequality. We will use the stronger form (2).

### 2. Product fields and logarithmic Sobolev convention

On a product of round three-spheres with positive smooth density \(e^\Phi\) up to normalization, apply (2) at each site with all other sites fixed. The derivatives of the conditional \(\phi\) in its own variable are the corresponding derivatives of \(\Phi\). The off-diagonal blocks of \(\nabla^2\log f\) contribute nonnegative squares. Define
\[
  R_i=\tfrac3{64}|\nabla_i\Phi|^2 I
                        -\tfrac14\nabla^2_{ii}\Phi
\]
on the tangent space of coordinate \(i\). If \(\nabla^2\Phi\le H_0 I\) as a full quadratic form and each \(R_i\le R_0 I\), then for \(\rho=3-H_0-R_0>0\) the logarithmic Sobolev inequality holds with coefficient \(1/\rho\):
\[
        \operatorname{Ent}(F^2)
                         \le \frac2\rho\int|\nabla F|^2 .           \tag{5}
\]
Indeed for a positive density \(h\) use \(f=\sqrt h\) in (2) and multiply by four. This gives
\[
 \int h|\nabla^2\log h|^2\ge (1-R_0)\int h|\nabla\log h|^2.
\]
The weighted Ricci tensor is at least \((2-H_0)I\). The Fisher information dissipation formula of YM-R190 section 8 now gives \(I'(s)\le-2\rho I(s)\) under the reversible heat flow with this invariant measure. On the connected compact product \(h_s\) is smooth and strictly positive for \(s>0\), with convergence to one in smooth norms and hence both its entropy and \(I(s)\) tending to zero. Integrating to equilibrium gives (5), first with \(h=F^2/\int F^2\) positive, and then by regularization. The integrated estimate is used at each positive time with the original conditional weights. No pointwise lower bound of three on the Ricci tensor is invoked.

### 3. Estimates for the matching of YM-R190

Use the parity matching in YM-R190 Section 3 on the torus of \(Z_t(m,2m,2m,2m)\) in (1), with all periods even and \(m\ge512\). Denote the selected links by \(y\), all other links by \(x\). For the remainder of the proof assume \(0<t<\sqrt{60/473}\).

**Conditional law of the selected spins.** For a single conditional spin the tilt has the form \(\phi(y)=a_0\cdot y\) with \(r=|a_0|\le6t\), by the one-selected-edge property. Write \(u=\phi(y)\in[-r,r]\). Its Hessian is \(-u I\) and \(|\nabla\phi|^2=r^2-u^2\). Thus \(H_0=6t\) is admissible and
\[
             R_i=\left(\tfrac3{64}(r^2-u^2)+u/4\right)I
                       \le(r/4)I .
\]
The scalar expression increases in \(u\) for \(r\le8/3\), which covers our range. At fixed \(x\) the spins are independent. We obtain (5) for the product conditional law with
\[
                         \rho_Y=3-\tfrac{15}2t>0.                    \tag{6}
\]

**Marginal on the other spins.** Its log density \(\Phi\) is the sum in YM-R190 (4). The upper Hessian bound in YM-R190 (8) gives \(H_0=107t^2/5\). For the extra term \(R_i\) in Section 2 we need a lower bound on the diagonal Hessian and a gradient bound at the same configuration.

Fix a residual link \(i\). It occurs six times in this sum of log integrals, once for each face through it. In any single integral where it occurs it belongs to just one of the six three-edge routes. The routes around a given selected edge have disjoint interiors and use distinct residual links on these periods. Write \(p\) for this route transport, \(w\) for the sum of all six transports at that selected edge, and
\[
        c=p\cdot w,\qquad \kappa=6-c,\qquad z^2=|w|^2-c^2.
\]
As in YM-R190, \(0\le\kappa\le10,\ z^2\le\kappa(10-\kappa)\). Under the single spin tilt \(t y\cdot w\), write \(t\mathbb E y=\gamma w\). Then \(0\le\gamma\le t^2/4\) by the bound on \(b(s)/s\) in YM-R190 Section 3, taking the continuous value at zero.

For a unit geodesic of the one residual link, \(p'\) is a unit tangent at \(p\) and \(p''=-p\). Differentiating the log integral once gives \(\gamma w\cdot p'\), of absolute value at most \(t^2 z/4\). Differentiating twice gives
\[
             -\gamma c+\operatorname{Var}(t y\cdot p')
                          \ge -\tfrac{t^2}{4}\max(c,0).
\]
Both bounds hold in every unit direction. Sum the six contributions and apply Cauchy to the gradient sum. In the following display the index runs over these six occurrences with their own \(c,z,\kappa\):
\[
 R_i\ \le\ \frac{t^2}{16}
       \sum_{\rm occurrences}\left(\max(c,0)+\frac{18}{64}t^2z^2\right)I
             \ \le\ \frac94t^2 I .                                  \tag{7}
\]
Indeed \((18/64)t^2\le1/10\). For \(\kappa\le6\) the bracket is at most \(6-\kappa+\kappa(10-\kappa)/10\le6\), and for \(\kappa>6\) it is at most \(25/10\). This uses the common geometry of the gradient and the diagonal curvature.

Combining (7) with the full Hessian bound YM-R190 (8) as \(H_0\) in Section 2 gives
\[
                        \rho_X=3-\frac{473}{20}t^2>0.                \tag{8}
\]

### 4. Full field, four slices and strip

Use (6) and (8) in the conditional entropy argument of YM-R190 Section 5. That argument only needs the indicated logarithmic Sobolev coefficients for the two laws. In particular the exponential moment bound follows from (5) with \(\rho_Y\). The derivative of the conditional expectation is retained. The coefficient for the full four-dimensional field is
\[
 C_{\rm full}=\frac1{\rho_Y}+
                  \frac{1+108t^2/\rho_Y^2}{\rho_X}.
\]
For the simultaneous-invariant functions of each lifted four-slice marginal the coefficient is \(C=7C_{\rm full}\), by the temporal rotations in YM-R190 Section 6. We never apply the matching after fixing temporal links.

Put \(\tau=m/(4t),\ v=(1+t)^{-1},\ B=96m^3(10+12t+\tfrac32\log(1+t))\). For fixed \(t\) in our range, \(\tau\ge v+C\log(102B)\) eventually, proving (1) by YM-R190 (2)–(3) and YM-R187 (1). For \(0<t\le7/20\) we have
\[
 \rho_X\ge823/8000>1/10,\qquad \rho_Y\ge3/8,\qquad
 108t^2/\rho_Y^2<95,\qquad C<7000 .
\]
Also \(102B<2^{18}m^3\), and \(\tau\ge5m/7\). It suffices that \(5m/7-1\ge7000(18\log2+3\log m)\). This holds already at \(m=2^{19}\) by \(\log2<7/10\), and the derivative of the left side is larger thereafter. The more conservative threshold in the result follows. In particular \(t=7/20\) lies above the interval in YM-R190.

### 5. Rate before the numerical cutoff

In fact, for fixed \(0<t<\sqrt{60/473}\), even \(m\ge512\) and \(\tau\ge v\), we have
\[
 0\le K_m=2\log Z_t(m,2m,2m,2m)-\log Z_t(2m,2m,2m,2m)
   \le 768m^3 e^{-m/8}+4B\,e^{-(\tau-v)/C}.                          \tag{9}
\]
For the lower bound use the nonnegative transfer eigenvalues. For the upper bound retain the log of the trace including constants throughout YM-R187 (7)–(8). More explicitly use all its indices, the same probability density there, and the same split of the product heat times. Uniformly at every integration point the Gaussian log trace is at most \(2(192m^3)e^{-m/8}\) by \(-\log(1-u)\le2u\) for \(u\le e^{-m/8}\le1/2\), \(u\ge0\). For the compact heat time \(a\ge\tau\) use monotonicity and YM-R190 (2). The log trace \(\log(1+\operatorname{Tr}_{{\rm inv},0}P_a)\) is at most \(2B e^{-(\tau-v)/C}\). The product of the two corresponding exponential bounds is independent of the integration point, so it bounds \(1+\chi^2_{\rm last}\). Now use \(K_m\le2\log(1+\chi^2_{\rm last})\) from YM-R187 Section 3. Thus the strip quantity tends to zero exponentially at fixed \(t\) in this range.

## Not done / not checked

GAP: the matching estimate (8) degenerates at \(\sqrt{60/473}\). Even an improvement by a fixed factor would leave the physical trajectory open. The inequalities do not establish a continuum construction, uniqueness or a physical mass gap. No priority claim about strong-coupling results is intended.

## Resume here

Investigate how much the integrated Hessian term can control at large \(t\) if the conditional field varies slowly only after blocking. A coarse estimate needs a bound uniform in the eliminated degrees of freedom or a charged error for the exceptional ones. A separate finite check can verify the weighted square completion without assuming any Yang–Mills input.
