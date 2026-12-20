# YM-R552bp. Two consecutive slices and the exact conditional replica forms

## Result

A one-step conditional correlation strictly below \(1/\sqrt2\)
in the specified sense gives a native positive-energy exclusion.
A smaller test class compares two ordinary replica forms on
the original torus and gives an explicit rate. The sharp threshold
is reached by a soft periodic Gaussian family. This identifies
a Wilson estimate to prove, without a change of period or
a separate persistence assumption.

## Labels

**Conjectured** for the implications pending review.
**Source-claims** for R552bo's ordinary history and native
inputs. The Gaussian controls below are paper calculations.

## Evidence

### 1. Use a common terminal test

Adopt R552bo `05221bb6d` with stride \(h\), \(r=2\),
\(B=X_0,\ t=a+2,\ Y=(B,X_a)\), \(a\ge1\). For a bounded
invariant complex function \(f\) of \(B,X_t\), put
\[
 D_j(f)=\mathbb E{\rm Var}(f(B,X_t)\mid B,X_{t-j}),
                         \quad j=1,2 .
\]
Complex variance uses squared modulus. The following single
input is sufficient, with \(0<q<1\) fixed and the defects
on arbitrarily long accurate runs as in R552bo (2).
\[
          D_2(f)\le(1+q)D_1(f)+\epsilon_a\|f\|_\infty^2 .        \tag{1}
\]
Allow the test to vary at each regulator. In particular
it may depend on the early cut \(B\). It need not be a
function also of \(X_a\).

Indeed for the martingale there, take \(f(B,X_t)=M_t\).
The two conditional means are \(M_{t-1},M_{t-2}\) by the
tower property on the arc and the two-cut factorization.
Thus \(D_1=d_t,\ D_2=d_{t-1}+d_t\). It suffices to use
these tests with the common future marks there. For the
finite readings of R552bo (5) take \(T=A+m+n+1\).
Apply
\[
                  d_{a+1}\le qd_{a+2}+\epsilon_a                 \tag{2}
\]
at \(a=A,\ldots,A+m+n-1\). For each \(1\le j\le m\)
iterate \(n\) times from \(d_{A+j}\), then sum. Since
the sum of all martingale energies is at most one,
\[
      \|M_{A+m}-M_A\|_2^2\le
               q^n+\frac{m}{1-q}\max_{0\le i<m+n}\epsilon_{A+i}.
                                                                    \tag{3}
\]
Use R552bo Sections 4–5, cutoff then outer return, then
small run defect at fixed \(m,n\), then \(m\to\infty\).
The early projection vanishes for the time difference.
The resulting pairing costs at most \(q^{n/2}\).
At delay \(2d\) use \(n=\lfloor2d/h\rfloor-2\), apply the
spectral theorem and then the entire native approximation
there. This excludes
\[
                         (0,-\log(q)/(2h)) .                     \tag{4}
\]
The factor two comes from taking the square root of (3).
No conclusion concerns the multiplicity at zero.

### 2. The conditional angle normalization

Write \(G=f(B,X_t)\). Conditional on \(Y,X_{t-1}\) the
prediction is the same as given \(B,X_{t-1}\), again by
the two arcs. Consequently
\[
 \|\mathbb E[G\mid Y,X_{t-1}]-\mathbb E[G\mid Y]\|_2^2
                                      =D_2-D_1 .
\]
Inequality (1) is equivalent to bounding this by
\(qD_2/(1+q)+\epsilon_a\|f\|_\infty^2/(1+q)\).
Thus a sufficient stronger input is that the conditional
maximal correlation of \(X_{t-1},X_t\) at typical pins
is at most \(\rho_*<1/\sqrt2\). More precisely, if
\(\rho(Y)\) is the operator norm of conditional expectation
on the centered spaces, take
\(q=\rho_*^2/(1-\rho_*^2)\) for \(0<\rho_*<1/\sqrt2\)
and defect
\[
              (1+q)\mathbb E[(\rho(Y)^2-\rho_*^2)_+] .
\]
This follows by multiplying by the conditional variance,
at most \(\|f\|_\infty^2\). A weak integrated estimate
directly on the displayed prediction norm suffices even
when the operator norm is too sensitive to rare states.

To compare to the variance input, at fixed pins on the
centered joint space let \(P,Q\) be the orthogonal
projections onto the two individual centered slice spaces.
For any centered \(u\), put \(L=\|Pu\|^2+\|Qu\|^2\).
Then \(L=\langle u,Pu+Qu\rangle\) and
\(\|Pu+Qu\|^2\le(1+\rho)L\) by the maximal correlation.
Hence the sum of the two residuals squared is at least
\((1-\rho)\|u\|^2\). Conversely a pair of unit vectors
in those spaces with real inner product \(c\ge0\) gives
a sum vector of squared norm \(2+2c\), with projection
norms each at least \(1+c\). Approaching the supremum
proves sharpness when both spaces are nonzero. In
particular \(1-1/\sqrt2\) is R552bo's \(g_2\).

### 3. Literal ordinary Wilson kernels

Let \(P_{\rm per}\) denote the issued physical period.
Let \(K_s(x,y)\) be the spatial-link kernel on this same
torus over duration \(s>0\), integrating interior links
and temporal links, putting half of each endpoint spatial
plaquette weight at each end. Adjacent kernels integrate
by product probability Haar to \(K_{s+s'}\). This follows
by restoring each full shared spatial weight, retaining
the same bare coupling and lattice. A common scalar per
step cancels below. Write \(Z=\int K_{P_{\rm per}}(b,b)\,db\).
All kernels at positive aligned times are pointwise positive
at the regulator. The return arc from \(X_t\) to \(B\)
has kernel \(R(y,b)=K_{P_{\rm per}-th}(y,b)\).

Given \(B=b,X_{t-j}=x\), the law of \(X_t=y\) has density
\[
          L_j(y\mid b,x)=
           \frac{K_{jh}(x,y)R(y,b)}{K_{P_{\rm per}-(t-j)h}(x,b)} .
\]
Multiply the squared two-copy difference by half the pair
law. This gives the exact finite form
\[
 \begin{split}
 D_j(f)=\frac1{2Z}\int & |f(b,y)-f(b,y')|^2\,
       R(y,b)R(y',b)\\
  &\times\frac{K_{(t-j)h}(b,x)K_{jh}(x,y)K_{jh}(x,y')}
                      {K_{P_{\rm per}-(t-j)h}(x,b)}
                       \,db\,dx\,dy\,dy'.                        \tag{5}
 \end{split}
\]
The denominator occurs once since the joint pin density
cancels one of its two copies. In particular the two forms
use the same \((b,y)\) marginal, with different earlier
slices. This preserves the actual return arc of each test.
Unlike the auxiliary-period replica comparison in R552u
Section 1 there are no shifted partition ratios. The price
is a new inequality (1) on these normalized forms. No
finite-period sign of the vacuum stencil in R105 is used.

### 4. Two controls on sharpness

First drop the periodic conditioning only for this separate
control. In a stationary reversible Markov chain with
transition \(K\) and stationary measure \(\pi\), take a
terminal \(f\) of one state and condition just on its
\(j\)-step ancestor. Then
\[
       D_j=\|f\|_\pi^2-\|K^j f\|_\pi^2,\qquad
       D_2-(1+q)D_1=
       \langle f,(1-K^2)(K^2-q)f\rangle_\pi .
\]
Thus for a self-adjoint positive contraction \(K\) the
all-functions zero-defect comparison is **equivalent**
to absence of spectrum in \((\sqrt q,1)\), by spectral
projection and bounded approximation. Even in this simple
case a sign at one test gives no general estimate. This
control explains the exponent in (4).

Next take stride one and use a periodic Gaussian model
with modes \(i=1,\ldots,m\) independent. For each mode
choose \(0<\lambda_i<1\). At integer circumference \(L\)
the density against Lebesgue measure on that mode is
proportional to
\[
  \exp\left[-\frac1{2(1-\lambda_i^2)}
             \sum_{j\bmod L}(x_{j+1}-\lambda_i x_j)^2\right].
\]
This is the cyclic product of transition densities for
\(x\mapsto\lambda_i x+\sqrt{1-\lambda_i^2}\,\xi\)
with independent standard normal \(\xi\). Its quadratic
form is positive definite, by iteration around the cycle.
These are reversible positive transfers in standard
Gaussian measure. Indeed the Hermite degrees have
eigenvalues \(\lambda_i^d\) as verified below.

For one mode write \(\lambda=\lambda_i\) and
\(l=L-a>2\). Given \(Y\), the next two states are the
first two steps from \(X_a\) conditioned to reach \(B\)
at step \(l\). Before conditioning, the covariance at
steps \(u\le v\) is \((1-\lambda^{2u})\lambda^{v-u}\)
by summing the independent increments. Subtract the
product of the two covariances with step \(l\) divided
by its variance. The resulting covariance is
\[
 (1-\lambda^{2u})\lambda^{v-u}
               \frac{1-\lambda^{2(l-v)}}{1-\lambda^{2l}} .
\]
In particular the squared correlation between steps
one and two is
\[
 \rho_i^2=\frac{\lambda_i^2}{1+\lambda_i^2}
       \frac{1-\lambda_i^{2(l-2)}}{1-\lambda_i^{2(l-1)}}
                   < \frac{\lambda_i^2}{1+\lambda_i^2}.          \tag{6}
\]
The pin values affect only the means.

For completeness, standardize the two states in each
mode at the pins. If \(X,Y'\) are standard normals with
correlation \(c\), then
\(\mathbb E[e^{tY'-t^2/2}\mid X]=e^{tcX-t^2c^2/2}\).
Coefficient comparison gives conditional multiplier \(c^d\)
on Hermite degree \(d\). Pairing two generating functions
gives \(e^{tu}\), hence the squared normalization \(d!\).
Their products are complete in finite Gaussian dimension.
Indeed orthogonality to all polynomials makes the Gaussian
weighted Laplace transform vanish by its entire series
(Cauchy–Schwarz with all exponential moments), hence the
Fourier transform vanishes. Independence gives products
of multipliers, so on the centered product space the norm
is exactly \(\max_{i\le m}\rho_i\).

Take \(\lambda_i\uparrow1\). Every finite model satisfies
the conditional two-slice variance estimate at
\(g=1-1/\sqrt2\) with zero defect, and (1) with \(q=1\).
Yet in the ordered limits \(m\to\infty\) then \(L\to\infty\),
each fixed coordinate has time covariance \(\lambda_i^d\)
at lag \(d\). For example the periodic covariance at
\(0\le d<L\) is
\((\lambda_i^d+\lambda_i^{L-d})/(1-\lambda_i^L)\),
by solving the cyclic linear recursion with independent
Gaussian residuals and constant Jacobian. The returned
bounded sign test on that coordinate has nonzero first
Hermite coefficient \(\mathbb E|X|\), so these bounded
tests see arbitrarily small positive energies.
This is a periodic transfer control, with no asserted
relation of its coordinates to the native determining list.

A strict \(q<1\) cannot be recovered with defects (2)
of R552bo in this control. Choose a fixed \(i\) with
\(\lambda_i^2>q\). For the unbounded terminal coordinate
\(D_1,D_2\) in the returns are \(1-\lambda_i^2\) and
\(1-\lambda_i^4\) by the bridge covariance for the
one-step and two-step starting pins, at every fixed \(a\).
The sign excess is strictly positive. Clip the coordinate
at a large **fixed** magnitude. Its \(L^2\) error uniformly
at sufficiently late periods is as small as desired by
the single-coordinate Gaussian variance bound. Each
projection residual is an \(L^2\) contraction. Hence a
fixed bounded test retains positive excess uniformly in
the returned offset values, contradicting arbitrarily
small run defects. Strictness has real content.

### Checks

Local paper session with `FBO` and `N` the R552bo note
path and program notes directory.

```sh
git show 05221bb6d:$FBO | sed -n '38,97p;168,216p'
git show 05221bb6d:$FBO | sed -n '219,260p'
git show 66c232cfc:$N/YM-R552u-weighted-return.md | head -90
git show master:$N/YM-R105-bounded-local-gap-tests.md | grep -inE "thermal|period|kernel" | head -14
```

## Not done / not checked

**GAP:** no uniform bound for (5) on the issued SU(2)
family. The vacuum-chain equivalence does not identify
the thermal conditional operator. The stronger estimate
at every pin may fail while a weak mean estimate holds.
No measurements and no inference of vacuum uniqueness.

## Resume here

Inspect a sufficient local inequality for (5). In
particular a positive kernel comparison of the two
difference measures might waste an exponential spatial
volume factor, even in a Gaussian product with a uniform
rate. Look for a comparison that tensorizes instead.
