# YM-R552bq. A conditional force criterion on the middle Wilson slice

## Result

A weighted inequality on the middle slice controls the
two-slice angle of R552bp. The weight is a covariance of
conditional temporal forces with all spatial endpoint
terms canceled. An integrated version works through
gauge null directions and tensorizes for independent
channels. The Gaussian test is exact. There is a simple
strong-coupling calibration. The estimate on the issued
running family remains open.

## Labels

**Conjectured** pending review. **Source-claims** for R552bp
and its native inputs. R201's one-spin bound is used only
in the optional stronger fixed-coupling calibration.

## Evidence

### 1. The slice calculation

Take the literal kernels of R552bp `f970b8e86` Section 3.
At the earlier pins \(Y=(b,x)=(B,X_a)\) let \(u=X_{a+1}\),
\(v=X_{a+2}\). Write \(A(u)=K_h(x,u)\),
\(K(u,v)=K_h(u,v)\), \(R(v)=K_{P_{\rm per}-(a+2)h}(v,b)\).
The two-slice density is proportional to \(A(u)K(u,v)R(v)\).
Set
\[
  H(u)=\int K(u,v)R(v)\,dv,\quad
  \mu(du)\propto A(u)H(u)\,du,\quad
  p_u(dv)=K(u,v)R(v)\,dv/H(u).
\]
Haar reference measures and unit round metrics apply
on each SU(2) link. All fixed-regulator densities are
smooth and strictly positive on compact products.

For a real bounded \(f(b,v)\) let \(g(u)=p_u f\). Define
the score and the positive semidefinite form
\[
 S=\nabla_u\log K(u,v)-\nabla\log H(u),\qquad
 G(u)=p_u(S\otimes S).
\]
Differentiation gives
\[
   \nabla g=p_u[(f-g)S],\qquad
   G=\nabla^2\log H-p_u(\nabla_u^2\log K).                       \tag{1}
\]
In the second identity differentiate along a geodesic, then
polarize. It includes the derivative of the normalizing
factor. By gauge invariance \(S\) annihilates infinitesimal
gauge directions on \(u\). No inverse or quotient chart
for \(G\) is needed.

Let \(L=-\Delta-\nabla\log(AH)\cdot\nabla\) on this slice.
A sufficient estimate at the pins is
\[
 \int G(\nabla\phi,\nabla\phi)\,d\mu
              \le q\int |L\phi|^2\,d\mu,\qquad 0<q<1             \tag{2}
\]
for smooth invariant real \(\phi\).
Indeed choose \(L\phi=g-\mu g\). On a connected compact
product the smooth positive density has a finite Poincaré
constant at this regulator by comparison to Haar. The
zero-mean energy form therefore gives a unique weak solution,
smooth by elliptic regularity, invariant by uniqueness.
Equivalently one can use finite eigenfunction approximations
to this solution and pass in the graph norm. Then
\[
 \begin{split}
 {\rm Var}_\mu(g)
   &=\int\langle\nabla\phi,\nabla g\rangle\,d\mu\\
   &\le\left(\int G(\nabla\phi,\nabla\phi)\,d\mu\right)^{1/2}
               \left(\int{\rm Var}_{p_u} f\,d\mu\right)^{1/2}.
 \end{split}
\]
Square and cancel a variance, unless it already vanishes.
Thus \({\rm Var}_\mu(g)\le q\int{\rm Var}_{p_u}f\,d\mu\).
Average over the actual pins and use total variance to
obtain R552bp (1). It suffices that (2) hold for the
indicated solutions. If the right side of (2) has an
extra \(\delta_Y\|L\phi\|_\infty^2\), write \(v_0={\rm Var}_\mu g\),
\(d_0=\int{\rm Var}_{p_u} f\,d\mu\). Then
\[
     v_0^2\le qv_0d_0+4\delta_Y\|f\|_\infty^2d_0,\qquad
     v_0\le qd_0+2\sqrt{\delta_Y}\|f\|_\infty^2 .
\]
On exceptional pins use \(v_0\le\|f\|_\infty^2\).
The corresponding mean error must obey the accurate run
condition R552bo (2). For complex functions sum the real
inequalities, allowing twice the additive cost.

Two features of (2) are useful.

* By the integrated Bochner identity on the compact product
  the right integral without \(q\) equals
  \[
   \int\{\|\nabla^2\phi\|_{\rm HS}^2+
       (2I-\nabla^2\log A-\nabla^2\log H)(\nabla\phi,\nabla\phi)\}
       \,d\mu .                                                  \tag{3}
  \]
  Indeed integrate the Laplacian with drift of
  \(|\nabla\phi|^2/2\), commute the gradient through the
  Laplacian using \({\rm Ric}=2I\) on each unit three-sphere
  and integrate the derivative of \(L\phi\) by parts.
  Thus (2) retains a nonnegative second-derivative term
  even when pointwise curvature fails.
* For independent products at fixed pins the scores of
  different factors are conditionally centered, so \(G\)
  is block diagonal. Apply each exact (2) in its variable
  and sum. The operators \(L_i\) commute on different
  factors and \(\langle L_i\phi,L_j\phi\rangle\ge0\)
  for \(i\ne j\) by two integrations by parts, giving a
  squared mixed derivative. This proves (2) for the
  product with the same \(q\) on the product invariant
  class. No analogous claim is needed for the defects.

### 2. Which force is tested

At fixed \(u\) use the forward arc through \(v\) to \(b\),
including all its unobserved links. Write \(\beta\) for
the conventional coefficient per plaquette
\(\exp(\beta\,{\rm ReTr}(U_p)/2)\) up to a constant.
Let \(F_e\) be the next spatial link transported back by
the two temporal links to the frame of spatial link \(e\)
of \(u\). For a tangent vector \(\xi\) write
\[
             Z_\xi=\beta\sum_e \xi_e\cdot F_e
\]
in real quaternion coordinates. Differentiating the lower
endpoint of the forward integral gives
\[
 G(u)(\xi,\xi)
   ={\rm Var}\big(\mathbb E[Z_\xi\mid u,v,b]\mid u,b\big)
   \le {\rm Var}(Z_\xi\mid u,b) .                                \tag{4}
\]
Both conditioning expressions refer to this arc with
the specified times. The half spatial action at \(u\)
has identical derivative in the two terms of \(S\).
Only the first temporal plaquettes remain. The same
spatial terms must still be retained in (3). The covariance
of the projected force can be far smaller than the bound
in (4). In particular one may subtract a zero conditional
mean divergence on the open links between \(u,v\) before
taking that upper bound. For a smooth vector field \(W\)
on those interior links and conditional density \(p\),
\({\rm div}(pW)/p\) integrates to zero at every \(u,v,b\).
This includes vector fields chosen with those endpoints
held fixed.

R297 studies gradients in a Gaussian observation and their
integral over amplitudes. Here the derivative is at a
spatial-link boundary of the actual conditional arc.
R208 Section 1 concerns a stationary pair after a ground
transform. Formula (4) retains the return pin and does
not import a stationary transition at finite period.

### 3. A fixed-coupling Wilson calibration

Here are dimension-independent bounds illustrating the test.
Assume spatial sides at least four, and take the two arcs
from \(x\) to \(b\) through \(u\) and from \(u\) to \(b\)
through \(v\), each of length at least two fine steps.
Fix the spatial links at their respective endpoints.
On either arc fix temporal gauge on all steps except the
last. Explicitly use identity gauge at the left endpoint
and successive temporal products as the gauges at the
interior sites, with identity at the right endpoint.
At fixed temporal links before the last, changing the
interior spatial links and the last temporal links
preserves product Haar. The resulting integrand for an
invariant insertion no longer depends on the integrated
early temporal variables. Thus the remaining law is the
Wilson density with precisely those temporal links identity
and the prescribed spatial pins. In particular on the
second arc \(F_e\) in (4) is exactly the first new
spatial link in this gauge. Rotation of \(u\) on the
first arc does not change any invariant function of it,
nor its squared gradient norm.

A Poincaré gap \(\lambda>0\) in the product gradient
metric on each of these two arc laws implies
\[
    G(\xi,\xi)\le (\beta^2/\lambda)\|\xi\|^2,\qquad
    {\rm Var}_\mu \phi\le \lambda^{-1}\int|\nabla\phi|^2d\mu
                                                        \tag{5}
\]
for the form and the invariant functions respectively.
For the first inequality apply the second arc gap to
the linear \(Z_\xi\) in that gauge with squared gradient
at most \(\beta^2\|\xi\|^2\). For the second apply the
first arc gap to the invariant lift from \(u\). Integration
by parts and Cauchy–Schwarz then give
\(\int|\nabla\phi|^2d\mu\le\lambda^{-1}\|L\phi\|_2^2\).
Thus (2) holds with \(q=\beta^2/\lambda^2\) if
\(0<\beta<\lambda\).

For an elementary calibration, on the ungauged product
with arbitrary fixed links every plaquette has Hessian
in modulus bounded on a velocity field by the square
of the sum of the four speeds, times \(\beta\).
Differentiate the four quaternion factors twice on
unit-sphere geodesics, using the same speeds for inverses.
Each link meets at most six plaquettes. Cauchy–Schwarz
therefore gives total cost \(24\beta\) times the sum
of squared speeds also after the gauge fixing above.
The analogue of (3) on all free links gives
\(\lambda=2-24\beta\) when positive, by applying the
identity to a first nonconstant eigenfunction. This
already calibrates (2) for \(0<\beta<2/25\).

With the one-spin gap three of R201 (1) one may instead
use \(\lambda=3-29\beta/2\) when positive. In the
integrated Bochner identity collect the diagonal pieces
by link, including the diagonal Hessian of the potential.
At fixed other links these pieces are exactly the
one-link squared generator norm, because each conditional
law is an exponential of a linear function on the sphere.
They sum to at least three times the gradient energy by
R201. Drop the nonnegative mixed second derivatives of
the test. Each ordered mixed Hessian of the potential
costs at most \(\beta\) times the product of speeds per
shared plaquette.

For clarity, use comparison weights \(1\) for spatial
links, \(3/4\) for last temporal links. A free spatial
link has at most twelve spatial partners on spatial
plaquettes. Away from the last crossing it has at most
two further spatial partners. At the last crossing
it has at most one earlier spatial partner and two
temporal partners, since the final spatial slice is
fixed. A free temporal link has at most six other
temporal and six spatial partners. Thus the weighted
row sums divided by the row weights are at most
\(\max(14,13+2(3/4),6+6/(3/4))=29/2\).
Apply \(2ab\le (w_j/w_i)a^2+(w_i/w_j)b^2\) to each
pair. This proves the asserted lower bound, giving (2)
for \(0<\beta<6/31\). These simple calibrations concern
arbitrary pinned endpoints. They are not attempts to
improve existing small-coupling mixing windows. R214
can instead exploit separation if an appropriate gradient
gap is available. In the running regime the desired
estimate must exploit the projection in (4) or other
information lost by this coarse comparison.

### 4. Tensor and density controls

A standardized Gaussian pair of correlation \(c\) has
\(p_u=N(cu,1-c^2)\), \(G=c^2/(1-c^2)\).
The Gaussian generator satisfies
\(\|L\phi\|_2^2=\|\phi''\|_2^2+\|\phi'\|_2^2\)
by integration by parts. Thus (2) is sharp at
\(q=c^2/(1-c^2)\) by a linear test. This includes the
standardized conditional pair of R552bp (6). Any number
of independent copies retain this same sharp constant.

In contrast, consider the stationary control of R552bp
Section 4 with one-step correlation \(0<\lambda<1\).
The two replicas of the terminal state given a common
\(j\)-step ancestor have unconditional correlation
\(\lambda^{2j}\). The ratio of the \(j=2\) and \(j=1\)
replica densities is unbounded along \((x,-x)\), because
the bivariate density there is proportional to
\(\exp[-x^2/(1-\lambda^{2j})]\).
Even on a fixed small rectangle where the ratio exceeds
\(1+c_0>1\), its product grows as \((1+c_0)^m\)
on the \(m\)-fold product rectangle. The quadratic
comparison can hold with \(q=\lambda^2\) by spectral
decomposition despite this failure of a pointwise
density bound. A scalar supremum would be wasteful.

### Checks

Read in the local paper session using the following note
paths. `N` denotes the program notes directory.

```sh
git show f970b8e86:$FBP | sed -n '111,149p'
git show f970b8e86:$FBP | sed -n '191,217p'
git show master:$N/YM-R297-pinned-fisher.md | head -63
git show master:$N/YM-R208-crossing-energy.md | sed -n '18,64p'
git show master:$N/YM-R214-discrete-rate.md | head -30
git show master:$N/YM-R201-tilt-gap.md | head -16
```

## Not done / not checked

**GAP:** no estimate (2) with \(q<1\) through the
running Wilson returns. A boundary force variance without
its conditional projection may be large even if the
projected score is small. No measurements or continuum
claim.

## Resume here

Look for a time-local comparison of the two terms in (1)
against the integrated curvature in (3). Keep the
marginal law with its actual return factor and avoid
an unproved bound for the Hessian of the long kernel.
