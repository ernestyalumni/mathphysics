# YM-R552bb. Variance with typical exterior data and a separate boundary estimate

## Result

On the issued ordinary output, the local lower density gives an
accurate pinned law in mean. Changing one pin admits a comparison
of central means using bounded observables in a thin inner strip.
This gives a conditional alternative to R552az (6). It uses weak
block variance under typical pins and allows the inverse boundary
conductance to grow as **any fixed inverse mesh power**. The two
inputs remain open. No estimates at interpolated pins are needed.

## Labels

**Conjectured** for this paper reduction pending review.
**Source-claims** as in R552ba. Assume the R552aw–ba locality
inputs and the native spectral reduction where explicitly used.

## Evidence

### 1. What law is pinned

Use R552az `fb35168ba` (2)–(3), R552ba `2de472b3f` and the
geometry of R552ar `45e11a1f0`. Write \(s=\log(1/a_k)\),
\(\ell_-\le n a_k\le\ell_+\) with fixed positive endpoints.
Take \(R=\lceil s^2\rceil+11\), a box \(D\) of side
\((2R+1)n\), and its exterior collar \(C\) of thickness \(n\).
Assume torus side at least twice \(w=(2R+3)n\). Each site
carries its four positive bonds. Let \(\lambda=\nu_C\) and
\(p_x=\nu(D\mid C=x)\) under the **actual** output law \(\nu\).

Use the R552az lower log density \(\Phi-B\), averaging the
log over translations and site gauges if necessary. The
average preserves the pointwise lower bound on the invariant
\(\log Q\) and its mean difference at most \(2M b_k\) by
invariance of \(\nu\). Each translated term averaged over
gauges still depends only on its original translated bonds.
Here \(M\) is the torus site count, \(b_k=o(a_k^j)\) for
every fixed \(j>0\), and term diameters are at most
\(d_k=e^{o(s)}< n\). Normalize the exponential to \(\gamma\).
Let \(q_x\) be its pinned law in \(D\), given by just the
terms meeting \(D\) with the collar set to \(x\). Use probability
Haar as base measure. All densities have positive upper and lower
bounds at a fixed regulator. The pinned densities are defined
by these formulas everywhere, including atypical pins.

Write \(\tau_x={\rm TV}(p_x,q_x)\), using half the \(L^1\) norm.
Then
\[
      \mathbb E_\lambda {\rm KL}(p_x\Vert q_x)
       \le 2(2w)^4 b_k,\qquad
      \bar\tau:=\mathbb E_\lambda\tau_x\le (2w)^2\sqrt{b_k}.
                                                                    \tag{1}
\]
Indeed pack at least \(M/(2w)^4\) disjoint boxes including
their collars. Under \(\gamma\), given the complement of all
interiors the conditional law is the product of the \(q_{x_i}\).
Apply the KL chain rule to \({\rm KL}(\nu\Vert\gamma)\le2M b_k\),
drop the exterior KL and the conditional dependence cost among
interiors, and project the remaining conditioning to each
collar by convexity. Each term then equals the left side
by translation. Pinsker and Jensen give the second bound.
This integrates only exterior data drawn from \(\lambda\).

### 2. Changing one pinned bond

Let \(S\subset D\) consist of the inner strip within \(n\)
sites of the exterior. For pins \(x,y\) differing on one
positive bond, set
\[
   A=e^{4|\rho|},\qquad
   r=\min\{A,dq_y/dq_x\},\qquad
   \rho=\beta(N,p,k+1)\,{\rm kernel.penalty}.
\]
Then \(r\) is a function only of \(S\) by cancellation of
interior terms and the range bound. The normalization ratio
is constant in the interior variables. In contrast, use the
**actual** law for the inequality \(p_y\le A p_x\).
Indeed R552ay `0e861bb51` (1) gives the factor \(e^{2|\rho|}\)
on changing the bond before integrating the remote exterior,
and conditional normalization costs the same factor again.
R552ba gives \(\log A=O(1+s)\).

For \(0\le f\le1\) on \(D\), let \(h(x)=p_x f\). Then
\[
 |h(y)-h(x)|\le
   |\operatorname{Cov}_{q_x}(f,r)|+
                 (A+1)\tau_x+2\tau_y .                          \tag{2}
\]
In fact the positive measure \(q_y-r q_x\) has mass
\(\sup_E(q_y(E)-Aq_x(E))\le\tau_y+A\tau_x\).
Integrate \(f-q_x f\) against it and then pay both TV errors.
This clipping step avoids pointwise estimates on the truncated
gas likelihood. It is also possible to use (2) for simultaneous
changes on \(b\) prescribed bonds with \(A=e^{4b|\rho|}\).

### 3. Two sufficient estimates

Here and below a negligible sequence of nonnegative costs
means \(\mathcal L c=o(a_k^j)\) for every fixed \(j>0\)
along the same openings, where \(\mathcal L=\limsup_h\limsup_N\)
first returns in cutoff at fixed issued period, then along
the same outer refinement. Allow a common subsequence of
openings. Use a common \(\omega>0\).

1. For \(\lambda\)-almost every pin, require
\[
 \omega\,{\rm Var}_{q_x} u\le
 n^{-4}\sum_z \|(I-P_z^x)u\|_{2,q_x}^2+\epsilon_x O_u^2 ,
       \qquad \bar\epsilon=\mathbb E_\lambda\epsilon_x
                      \ \text{negligible}.                       \tag{3}
\]
Here \(P_z^x\) resamples \(D\cap V_z\) given its complement
in \(D\) under the pinned law, \(V_z\) has side \(n\), and
\(O_u\) is the global oscillation. Take bounded real measurable
\(u\) invariant under site gauges trivial at all vertices
incident to the exterior bonds. Costs are nonnegative and
measurable. Pins in a negligible event can always be charged
\(\omega\). An oscillation sum as in R552az suffices since
the scaled number of nonempty updates is \(O((1+R)^4)\).

   The same condition on \(p_x\) suffices. For a fixed \(u\)
   both the variance and each mean projection residual squared
   are infima of expectations of squared prediction errors
   with predictions clipped to the range interval of \(u\).
   The admissible predictors (constants or functions of the
   complement) are the same under either law. Thus each
   difference is at most \(\tau_x O_u^2\), and transfer costs
   only \((\omega+O((1+R)^4))\bar\tau\) in mean. This also
   proves the converse. No one-sided comparison of gaps for
   rare functions follows with zero defect.

2. On the collar alone let \(X\sim\lambda\) and draw \(Y\)
   by choosing a uniform positive bond there and resampling
   from its conditional law under \(\lambda\) given the other
   collar bonds. Require for invariant events \(E\)
\[
 \lambda(E)(1-\lambda(E))\le
       B_s\,\mathbb P(X\in E,Y\notin E)+\zeta,\qquad
 B_s\le e^{C(1+s)},\qquad \zeta\ \text{negligible} .              \tag{4}
\]
Use a fixed \(C\), eventually through the indicated returns.
The single-bond update includes the probability of choosing
that bond. It suffices to test level sets of the \(h\) in
(2) used below. With invariant \(f\), the density formula
and an interior change of variables make \(h\) invariant on
collar data. Integrating (4) on \(\{h>t\}\) for \(0<t<1\)
gives for independent pins \(X,X'\)
\[
 \mathbb E |h(X)-h(X')|
               \le B_s\mathbb E|h(X)-h(Y)|+2\zeta .              \tag{5}
\]
The left side before doubling is the integral of the
independent directed crossing probability. For the right
side use equal marginals, which also imply equality of the
two directed crossing probabilities.

### 4. Propagation with fixed exterior

For a fixed pin put
\(A_x=n^{-4}\sum_z(I-P_z^x)\) and \(u_v=e^{-v A_x}f\).
Use \(f\) invariant with values in \([0,1]\). This evolution
preserves the range and the gauge subgroup in (3) by the
explicit conditional density. It works for bounded measurable
functions since the finite sum generates a Poisson average
of conditional updates. Differentiation and (3) give
\[
 {\rm Var}_{q_x}u_v\le e^{-2\omega v}
                 {\rm Var}_{q_x}f+\epsilon_x/\omega .
\]
For \(0\le g\le 1\) let \(Z_f,Z_g\) be the sets of update
bases meeting the respective supports inside the box.
Let \(d\) be their max-norm set distance divided by \(n\),
and \(s_f=|Z_f|/n^4\). Then
\[
 |\operatorname{Cov}_{q_x}(f,g)|
   \le e^{-\omega v}+\sqrt{\epsilon_x/\omega}
                       +v s_f e^{Q_0v-d},\qquad Q_0=7^4e^3 .      \tag{6}
\]
Indeed use the oscillation estimate R552aq `460c244b9` (8)
with \(H=1\) and intersections with \(D\). A conditional
update at \(z\) reads only a collar of thickness \(n\)
outside the updated set and the fixed pins. A change on
a second update set at distance greater than \(3n\) between
bases therefore adds no oscillation. The weighted column
sum is at most \(n^4 Q_0\), yielding
\(n^{-4}\sum_z e^{d_*(z,Z_f)}o_z(u_v)\le s_f e^{Q_0v}\)
with distances in units of \(n\). Integrating the derivative
of the covariance from zero to \(v\) costs only terms
meeting \(g\) by orthogonal projection, hence at most
\(v s_f e^{Q_0v-d}\). Use Cauchy–Schwarz at time \(v\).
Only \(f\) and its evolved functions need the symmetry.
Set \(Q_*=\max(1,Q_0,\omega)\), \(c=\omega/(2Q_*)\).
Taking \(v=d/(2Q_*)\) bounds (6) by
\[
      T_f(d)+\sqrt{\epsilon_x/\omega},\qquad
      T_f(d)=(1+s_f d)e^{-c d}.                                 \tag{7}
\]

### 5. Returning the boundary mixture

Start \(f\) on a bounded physical support near the center
so \(s_f=O_f(1)\). For the strip \(S\), the separation
between update supports is at least \(R/2\) in scaled units
eventually. Use \(v=R/(4Q_*)\) in (6) with \(g=r/A\).
Equation (2), the actual one-bond update and Jensen give
\[
 \mathbb E|h(X)-h(Y)|
 \le A\left[T_f(R/2)+\sqrt{\bar\epsilon/\omega}\right]
                           +(A+3)\bar\tau .                      \tag{8}
\]
For another \(0\le g\le1\) supported in \(D\), use the total
covariance identity under the actual marginal. The conditional
covariance differs from its \(q_x\) counterpart by at most
\(3\tau_x\) by comparing the product and the two means.
The covariance of the conditional means is bounded by half
the left side of (5) by independent copies. Thus
\[
 \begin{split}
 |\operatorname{Cov}_\nu(f,g)|\le{}&
 T_f(d)+\sqrt{\bar\epsilon/\omega}+3\bar\tau+\zeta\\
 &+\tfrac12 B_s
  \left[A(T_f(R/2)+\sqrt{\bar\epsilon/\omega})+
                                      (A+3)\bar\tau\right].
 \end{split}                                                      \tag{9}
\]
Every term except \(T_f(d)\) is negligible. The proof uses
only \(A B_s=e^{O(1+s)}\), the negligible costs in (1),
(3) and (4), and \(R/s\to\infty\). Alternatively the products
in (9) themselves specify the needed tolerance when a worse
boundary coefficient is available. The strip bound in (8)
is independent of its number of sites.

Use the R552aq Section 4 matched reflected words and their
partners at delay \(2j\), splitting complex tests into four
pairs of rescaled real ones. Translation permits centering
the first support in \(D\). For \(j=o(R)\) the second fits
and \(d\ge 2j/\ell_+-O_f(1)\). Take \(\eta_k\) to bound
the returned negligible terms in (9) with \(s_f\) replaced
by 1 there, increasing by a fixed word-dependent factor
outside the bound. Increase \(\eta_k\) by \(e^{-R}\) and set
\(j_k=\lceil\sqrt{s\log(1/\eta_k)}\rceil\) eventually.
Then \(s=o(j_k)\), \(j_k=o(R)\) and
\(j_k=o(\log(1/\eta_k))\). The actual centered pairings
after both returns have upper \(j_k\)-th root at most
\(e^{-2c/\ell_+}\) in the opening limsup, since the rescaling
cost is \(e^{O_f(1+s)}\) and the polynomial in \(d=O(R)\)
also has unit limiting root. These delays are fixed for
each opening before both returns.

Under the other R552aq and R552ar hypotheses this gives
their same conditional spectral exclusion below
\(c/\ell_+\) via R552aq (14), with the entire determining
grid family and common subsequential Gram construction.
It does not prove weak variance on the free marginal for
all functions. The argument controls the returning pairings
directly.

### 6. Checks

Read-only inputs displayed in the session. Variables denote
note paths under `docs/plans/yang-mills-mass-gap/notes`
with the indicated IDs.

```sh
git show 2de472b3f:$FBA |sed -n '72,96p'
git show fb35168ba:$FAZ |sed -n '52,75p'
git show 0e861bb51:$FAY |sed -n '31,54p'
git show 45e11a1f0:$FAR |sed -n '20,103p'
git show 45e11a1f0:$FAR |sed -n '105,136p'
git show 460c244b9:$FAQ |sed -n '154,289p'
```

## Not done / not checked

**GAP:** Neither (3) nor (4) has been established on the
issued output. Uniform control of typical pinned fluctuations
alone leaves the covariance of conditional means unpaid.
No unconditional gap or numerical measurement.

## Resume here

Audit the direction of the KL projection, the clipping loss
in (2), the conditional gauge subgroup and the exponents
in (9). Seek a bound on the collar bottleneck restricted to
the actual central predictions, or a way to remove those
predictions from the spectral test.
