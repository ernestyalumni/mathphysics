# YM-R552bo. A one-sided slab threshold from bridge martingale increments

## Result

A weak conditional variance bound on a fixed number \(r\)
of full spatial slices, with coefficient strictly above
\(1-\cos(\pi/(2r))\), suffices for a positive-energy
exclusion on the native chamber. The argument keeps a
second cut on the finite torus. There is no separate
persistence or tail hypothesis. The test can be restricted
to sums of predictions of one common future variable.
The uniform Wilson estimate on whole slices is open.

## Labels

**Conjectured** for the paper implication pending review.
**Source-claims** for ordinary Wilson reflection positivity,
the issued returns and R552ak–am with R552bf's conditions.
This criterion uses the original fine law. It does not use
the signed gas, the local output approximant to its density,
or the earlier weighted projection threshold R552bg.

## Evidence

### 1. Input on a one-sided marginal

Fix an integer stride \(h\ge1\) in **physical schedule units**
and \(r\ge2\). Let \(X_j\) denote all spatial links of the
original fine field at time \(jh\) and \(B=X_0\). Translate
the origin as needed. For an integer \(a\ge1\), let
\(Y=(B,X_a)\). Use the actual joint marginal of
\(Y,X_{a+1},\ldots,X_{a+r}\), integrating all other
variables, including the entire unobserved return arc.
Let \(P_j\) project by conditional expectation given \(Y\)
and all these last \(r\) slices except \(X_{a+j}\).
Use the ordinary probability Hilbert space. In particular
the right neighbor of \(X_{a+r}\) is **not** fixed.

Assume for this marginal a returned weak variance bound
\[
 g\,\mathbb E{\rm Var}(u\mid Y)\le
       \sum_{j=1}^r \|(1-P_j)u\|_2^2
          +\epsilon_a \|u\|_\infty^2,\qquad
             g>g_r=1-\cos(\pi/(2r)).                             \tag{1}
\]
The normalizations are one update per slice and the
unconditional mean over the actual pins. Tests may be
bounded gauge-invariant real functions of all displayed
slices, including \(Y\), varying with the regulators.
Use \(\epsilon_a\ge0\) at each regulator, common to these
tests. Complexification costs at most twice that defect.
An averaged typical-pin condition with the corresponding
mean defect suffices. Section 2 gives a smaller test class.

Write \(\mathcal L=\limsup_p\limsup_N\) on the prescribed
issued outer sequence, cutoff first at fixed period. All
finite lags in each application are fixed before these
returns. A sufficient defect condition is
\(\mathcal L\epsilon_a\to0\) as \(a\to\infty\). More
precisely it suffices that for every fixed \(n\) and
every \(\eta>0\) some integer \(A\ge1\) has
\[
            \max_{0\le i<n}\mathcal L\epsilon_{A+i}\le\eta .      \tag{2}
\]
Thus arbitrarily long accurate runs of offsets suffice.
This need not be uniform as a diagonal cutoff and period
vary together. The entire transverse torus varies with
the regulators. No bounded spatial window is substituted.

### 2. Exact finite increments

Put a bounded gauge-invariant mark \(w\), \(|w|\le1\),
strictly after slice \(X_T\) and before the return to \(B\).
Let \(\mathcal F_i\) include \(B\), the fine arc from
\(B\) up to time \(ih\) and its endpoint spatial links.
The process
\[
     M_i=\mathbb E[w\mid\mathcal F_i]
            =\mathbb E[w\mid B,X_i],\qquad
     d_i=\|M_i-M_{i-1}\|_2^2,\quad 1\le i\le T
\]
is a martingale with \(M_0=\mathbb E[w\mid B]\).
For the equality, fixing both spatial slices separates
the two open arcs. Assign temporal links by the intervals
they span. Haar and every Wilson action term factor between
the arcs after fixing the slices, as in R552bk `64f7c9c9a`
Section 2. The same statement with just \(X_i\) would
ignore the thermal return path. Conditional means have
gauge-invariant versions by Haar averaging. All increments
are orthogonal and \(\sum_{i=1}^T d_i\le1\).

Let
\[
 \theta=\pi/(2r),\quad W_j=\cos((j-1/2)\theta),\quad
 W_{r+1}=0,\qquad w_j=W_j-W_{j+1}\quad(1\le j\le r),
\]
using the prescribed zero for the last boundary value.
For \(a+r\le T\), take
\(u=\sum_{j=1}^r w_j M_{a+j}\). These tests and their
real and imaginary parts alone suffice in (1). They
are bounded by \(W_1\le1\). Moreover
\[
 \mathbb E{\rm Var}(u\mid Y)
     =\|u-W_1M_a\|_2^2=\sum_{j=1}^r W_j^2 d_{a+j}.               \tag{3}
\]
Indeed \(Y\) is contained in \(\mathcal F_a\) and \(M_a\)
is measurable on \(Y\). Expand the difference in increments.

For \(j<r\) all terms except \(w_j M_{a+j}\) are known
to \(P_j\). Predict the missing martingale value by
\((M_{a+j-1}+M_{a+j+1})/2\). The squared error is
\((d_{a+j}+d_{a+j+1})/4\). For \(j=r\) predict with
\(M_{a+r-1}\), costing \(d_{a+r}\). These are upper
bounds on the optimal errors, with no assertion that
the interpolations are exact. It follows that
\[
 \sum_{j=1}^r c_j d_{a+j}\le 2\epsilon_a,\qquad
 c_j=gW_j^2-
 \begin{cases}
   (w_{j-1}^2+w_j^2)/4,&j<r,\\
   w_{r-1}^2/4+w_r^2,&j=r ,
 \end{cases}
 \qquad w_0=0 .                                                  \tag{4}
\]
This is the only use of the variance input. In particular
one could establish the weighted martingale test directly.

### 3. From the threshold to a rate

For \(j<r\), \(w_j=2\sin(\theta/2)\sin(j\theta)\)
increases. Also \(w_r=\sin(\theta/2)\), so
\(w_r^2\ge w_{r-1}^2/4\). Hence the subtracted costs in
(4) are nondecreasing, and \(c_j\) decreases strictly.
The tridiagonal form
\[
           \tfrac12\sum_{j<r}(W_j-W_{j+1})^2+W_r^2
                      =g_r\sum_{j=1}^r W_j^2
\]
is evaluated by applying its matrix to the cosine vector.
Use the reflected ghost values \(W_0=W_1\) and
\(W_{r+1}^{\rm ghost}=-W_r\) for that calculation alone.
Thus \(\sum c_j=(g-g_r)\sum W_j^2>0\).

Choose any \(z>1\) with
\(C(z)=\sum_{j=1}^r c_j z^{j-1}>0\), possible by continuity.
Every partial sum starting from \(j=1\) is at least
\(c_*=\min(c_1,C(z))>0\) because the terms change sign
at most once from positive to negative. Set
\(K_z=\sum_{j=1}^r |c_j|z^{j-1}\).

Fix \(m,n\ge1\), \(T=A+m+n+r-1\). Sum (4) for
\(a=A+i\), \(0\le i<m+n\), with weights \(z^{-i}\).
The coefficient of \(d_{A+t}\), \(1\le t\le m+n\),
is \(z^{1-t}\sum_{j\le\min(t,r)} c_j z^{j-1}\).
The later coefficients are bounded in modulus by
\(z^{-m-n}K_z\). Keeping just the first \(m\) favorable
terms gives the finite inequality
\[
 \|M_{A+m}-M_A\|_2^2
    \le \frac{K_z}{c_*}z^{-n-1}
        +\frac{2z^{m-1}}{c_*}
                    \sum_{i=0}^{m+n-1} z^{-i}\epsilon_{A+i}.       \tag{5}
\]
In particular, no uniform estimate for the accumulated
defect as \(m\to\infty\) is being imposed. We first
remove it on each fixed run.

### 4. Move the two early cuts away

Set the physical origin at \(X_{A+m}\), so \(X_A\)
is at \(-mh\) and \(B\) at \(-(A+m)h\). Let
\(w=(1-\tau_2)U\) for a fine bounded invariant
\(|U|\le1/2\) strictly after \((n+r-1)h\).
Use fixed physical support with eventual fit, allowing
moving tests. Let \(v\), \(|v|\le1\), be any invariant
mark in \(\mathcal F_{A+m}\) of fixed support near the
origin on the past side. All supports now have fixed
positions in these translated coordinates, independent
of \(A,m\). Take \(m\) sufficiently large for fit.
Then
\[
 |\mathbb E[vw]|\le \|M_{A+m}-M_A\|_2+\|M_A\|_2,\qquad
                   \mathcal L\|M_A\|_2\le 2/(mh+2) .             \tag{6}
\]
For the last estimate pair \(w\) against arbitrary unit
ordinary \(L^2\) functions of \(B,X_A\). The dual optimizer
can be taken gauge invariant and bounded at each regulator.
Use the reflection plane one schedule unit after \(X_A\),
at \(-mh+1\). Both slices are strictly before the plane.
Reflection Cauchy–Schwarz costs at most one on their side.
The future test is \(\tau_{mh}(1-\tau_2)(\tau_{-mh}U)\).
Since \(U\) starts strictly after \((n+r-1)h\ge2\),
its shifted base remains strictly on the future side.
The Gram argument in R552be `d6e54e553` Section 1
then costs \(\max_{0\le x\le1}x^{mh/2}(1-x)
\le2/(mh+2)\). In detail the shifted base and each
forward translate have ordinary norm at most one.
For near-maximizing tests extract the countable Gram
entries of fitting translates first at fixed period then
on the common outer sequence. Positivity and translation
symmetry give a symmetric shift, contraction by bounded
forward powers and log convexity. Its square has spectrum
in \([0,1]\). This argument does not impose a one-way
vacuum spectrum on finite thermal data.

For fixed \(m,n\) use (2) with length \(m+n\).
Take both returns in (5)–(6), then \(\eta\downarrow0\),
choosing a new finite \(A\) if necessary. The left pairing
is unchanged by this choice, by stationarity at each
fitting regulator. The bound on the early projection
is independent of \(A\). Now send \(m\to\infty\), giving
\[
          \mathcal L|\mathbb E[vw]|
                          \le \sqrt{K_z/c_*}\ z^{-(n+1)/2}.       \tag{7}
\]
The extra time difference removes an invariant component.
It is essential to this disposal of \(M_A\).

### 5. Native conclusion and a check of the critical number

Take a fixed bounded copied output template at a sufficiently
fine **fixed** opening as in R552bd `4933b5d37` Section 4.
Use its fine conditional pullback \(f\) with the full
positive-time margin. By the disjoint seed and translation
identities of R552bf `58851261e` Section 4 the required
reflected pairings may be evaluated with these fine tests
at every fitting regulator. For a large integer \(d\) use
\(U=\tau_{2d}f\) and \(v=\Theta(1-\tau_2)f\), with fixed
rescalings to meet the bounds. Use
\(n=\lfloor 2d/h\rfloor-r\), positive for large \(d\).
All fixed supports then satisfy (7), which in the common
Gram space of R552am `1229b1c1c` gives
\[
 0\le \langle(1-X)u,X^d(1-X)u\rangle
                       \le C_f z^{-d/h}.                         \tag{8}
\]
Here \(u\) is the centered auxiliary vector, \(X\) the
positive square of the Gram shift, distinct from a
spatial slice \(X_j\). Real and imaginary parts can also
be treated separately. The constant is independent of
\(d\). The expectation has zero mean correction due to
the difference. The order sends \(d\to\infty\) only after
the earlier estimates for each fixed \(d\).

The spectral theorem applied on each closed subinterval
of \((z^{-1/h},1)\) shows that \(u\) has zero mass there,
since \((1-x)^2\) is strictly positive there. Use this
for **all** the listed bounded template products on a
common selection. The norm approximation R552am (4)
passes the exclusion to every centered determining vector
and hence their closed span. The native part is reducing,
with \(X=e^{-2H}\) in schedule units. Thus (1)–(2) and
the cited native inputs exclude the open energy interval
\[
                         (0,\log z/(2h)).
\]
No uniqueness of the vacuum follows here.

As an algebraic check, let the slices be a real Gaussian
walk starting at a known value, and let the target be its
terminal value. The \(M_i\) are the walk values and
\(d_i=1\) for unit step variance. The midpoint and last
neighbor are the optimal predictors by the two Gaussian
densities or the fresh last increment. For the cosine
test the ratio of the sum of residuals to conditional
variance is exactly \(g_r\). The linear calculation uses
finite second moments and follows with bounded clipped
targets in the limit by \(L^2\) contraction. This checks
the numerical threshold in (4). It is neither a stationary
Wilson counterexample nor a proof of (1).

### Checks

Read in the local paper session with variables denoting
the matching program note paths.

```sh
git show 64f7c9c9a:$FBK | sed -n '99,137p'
git show d6e54e553:$FBE | sed -n '65,94p'
git show d6e54e553:$FBE | sed -n '165,254p'
git show 1229b1c1c:$FAM | sed -n '214,264p'
git show 4933b5d37:$FBD | sed -n '203,254p'
git show 58851261e:$FBF | sed -n '225,256p'
```

## Not done / not checked

**GAP:** the slice estimate (1) on long runs (2) has
not been derived for Wilson. It is a statement at fixed
temporal width and unbounded transverse size. Fixing the
far endpoint as well would change (3). A small number of
Rayleigh quotients cannot lower bound (1) for all tests.
No measurements or unconditional continuum gap result.

## Resume here

At \(r=2\) test a direct conditional angle between consecutive
slices given the two earlier pins. Optimize the interpolation
in (4) and check whether a stationary Gaussian field with
arbitrarily slow positive modes reaches the threshold.
Separate the actual transverse estimate from these checks.
