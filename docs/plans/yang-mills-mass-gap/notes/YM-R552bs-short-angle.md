# YM-R552bs. A three-step Wilson bridge criterion at fixed physical stride

## Result

With R552br's fixed-period thermal bound, a weak angle
\(\rho<1/2\) on the two inner slices of a three-step
bridge implies a native positive-energy exclusion of
width \({\rm arcosh}(1/(2\rho))/h\) at physical stride \(h\).
Both outer slices of this short bridge are fixed.
The long return enters through their actual distribution.
The coefficient is sharp in a Gaussian calibration.
The two Wilson inputs remain open.

## Labels

**Conjectured** pending review. **Source-claims** for the fine
transfer, basic positivity and R552ak–am with R552bf's
qualifications. This is an alternative to R552bo–bp and
uses R552br. The heat evolution is a proof device on the
sampled slices, with no dynamics postulate.

## Evidence

### 1. Literal input and quantifiers

Use R552br `56c18be0c` at each sufficiently late fixed
issued period \(P\) on the same outer sequence. Fix
\(h>0\) in schedule units. Sample a cycle of \(m=\lfloor
P/h\rfloor\) slices, with successive spacings tending to
\(h_P=P/m\) as the cutoff is removed. Round the positions
to mesh sites at each regulator. Allow the whole grid to
be translated by a common aligned shift. Eventually
\(m\ge5\), \(h_P\to h\). Use the **original** full spatial
slices, normalized transfer powers \(K\) and cyclic law.
Write \(S\) for their ground-normalized trace.

Require at each such \(P\) the following estimates through
the cutoff \(N\to\infty\).

1. For some aligned \(\tau_N\to\tau\) with \(0<2\tau<h_P\),
   \(\limsup_N S(\tau_N)<\infty\). There is no uniformity
   required in \(P\).
2. Take three successive spacings \(a,b,c\) and the values
   \(x,y\) on their outer slices. On the two inner slices
   use the conditional density
   \[
       \lambda_{x,y}(du\,dv)=
       \frac{K_a(x,u)K_b(u,v)K_c(v,y)}
            {K_{a+b+c}(x,y)}\,du\,dv .                           \tag{1}
   \]
   For a common \(0<\rho<1/2\) define \(e(x,y)\) by
   \[
     \sup_{|f|,|g|\le1}\big(
       |{\rm Cov}_{\lambda_{x,y}}(f(u),g(v))|
       -\rho\sqrt{{\rm Var}_{\lambda_{x,y}} f\,
                       {\rm Var}_{\lambda_{x,y}}g}\big)_+ .
   \]
   Use real measurable tests. A countable dense set of
   bounded simple tests suffices on the finite configuration
   spaces with their Borel measures, by density in marginal
   \(L^2\) using a countable generating algebra. In particular
   the defect is measurable. Require for each position
   \[
       \lim_{N\to\infty}\mathbb E[e(x,y)]=0,\qquad
       d{\mathbb P}(x,y)=
       \frac{K_{a+b+c}(x,y)K_{P-a-b-c}(y,x)}{S(P)}dx\,dy .        \tag{2}
   \]
   At this step \(m\) is fixed. It would not suffice in
   this proof to pay a positive error at every fixed period
   just because it vanishes as \(P\to\infty\).

The product rule for the cyclic kernel gives (1) also when
all other sampled slices are fixed. This is the point of
using full spatial slices. The conditional correlation
in D1 Section E3 is a useful Gaussian comparison. Here we
use two interior time slices with the original Wilson
exterior averaged as in (2). R552bp instead integrates the
right end before testing its angle. The thresholds differ.

### 2. The local projection sign

Retain one sampled slice \(X_0\) as pin. Index the other
slices \(1,\ldots,m-1\) in cyclic order starting after it.
Write \(P_i\) for expectation given all other slices
and \(Q_i=1-P_i\). All norms here use the full cyclic law.
Nonadjacent \(Q_i,Q_j\) commute and their cross term is
nonnegative because the corresponding sites are conditionally
independent given the rest. There is no free-to-free edge
across the pin.

For adjacent indices and any real \(|F|\le1\),
\[
       \langle Q_i F,Q_j F\rangle
          \ge -\rho\|Q_iF\|\|Q_jF\|-\delta_N,\qquad
                        \delta_N\longrightarrow0 .               \tag{3}
\]
The uniform error is at fixed \(P\). To prove this, let
\(f\) be \(F\) minus its conditional expectation on all
remaining slices outside the pair. Put \(u=P_i f,v=P_j f\).
They depend on distinct inner variables given the remainder,
and are conditionally centered and bounded by two.
By (2) and Cauchy–Schwarz,
\(|\langle u,v\rangle|\le\rho\|u\|\|v\|+4\mathbb E e\).
On a hypothetical sequence violating (3) by a fixed
amount, pass to a limit of the three-vector Gram matrix
of \(f,u,v\). All pairings are bounded. In the resulting
real Gram space \(f-u\perp u,\ f-v\perp v\).
If either projection vanishes the residual cross term
is nonnegative. Otherwise the two unit vectors along
\(u,v\) have absolute inner product at most \(\rho\).
Project \(f\) onto their plane. The two residuals in
the plane are perpendicular to the respective lines,
so their cross term is at least minus \(\rho\) times
the product of their norms. The component perpendicular
to the plane contributes its squared norm to the cross
term and increases both residual norms. This contradicts
the proposed violation. Take the maximum of the bounded
errors over the finitely many edges. No division by
a small finite-regulator residual is used.

### 3. Weighted propagation and persistence

Set \(A=\sum_{i=1}^{m-1}Q_i\) and \(F_t=e^{-tA}F\)
for \(|F|\le1\). This preserves the bound by the Poisson
series of the average of the \(P_i\). Fix
\(0\le\kappa<{\rm arcosh}(1/(2\rho))\),
\(\lambda=1-2\rho\cosh\kappa>0\).
For a reference index \(l\) use
\(b_i=e^{2\kappa(i-l)}\),
\(D_t=\sum_i b_i\|Q_iF_t\|^2\). Differentiation gives
\[
       D_t'/2=-\sum_{i,j}b_i\langle Q_i F_t,Q_j F_t\rangle
                  \le-\lambda D_t+2\delta_N\sum_i b_i .          \tag{4}
\]
Indeed with \(y_i=\sqrt{b_i}\|Q_i F_t\|\), the possible
loss on an edge is \(2\rho\cosh\kappa\, y_i y_{i+1}\)
plus the two weighted errors. The sum of \(y_i y_{i+1}\)
is at most \(\sum y_i^2\). This proves (4) with no
time-step approximation. At fixed \(m,l\), for fixed \(t\)
\[
                 \limsup_N D_t\le e^{-2\lambda t}
                                               \limsup_N D_0 .   \tag{5}
\]

With \(\kappa=0\), R552br (2) implies
\[
        \lim_{T\to\infty}\limsup_N
            \|F_T-\mathbb E[F\mid X_0]\|_2=0 .                   \tag{6}
\]
Indeed the pin projection is preserved, and for each
positive tolerance the squared residual is bounded
eventually by that tolerance plus a finite multiple of
the unweighted \(D_T\). Apply (5) with \(D_0\le m\),
then send \(T\to\infty\) before decreasing the tolerance.
This step is entirely inside the fixed period. The
possibly very poor constants in R552br do not enter
the next estimate.

Let \(F,G\) be bounded by one, depending respectively on
at most \(s_F,s_G\) sampled slices apiece other than the
pin. They may also depend on the pin. Suppose their
nonpinned supports are at indices at most \(l\) and
at least \(l+d\), respectively. For \(d\ge1\),
\[
 \limsup_N\left|\langle F,G\rangle-
        \langle\mathbb E[F\mid X_0],G\rangle\right|
        \le \lambda^{-1}\sqrt{s_F s_G}\,e^{-\kappa d}.           \tag{7}
\]
Indeed integrate \(-\partial_t\langle F_t,G\rangle
=\sum_i\langle Q_iF_t,Q_iG\rangle\) to fixed \(T\).
The absolute integrand costs \(D_t^{1/2}\sqrt{s_G}e^{-\kappa d}\)
by weighted Cauchy–Schwarz, and \(D_0\le s_F\).
Use the integrated bound (4) through the cutoff, then
(6) for the endpoint and send \(T\to\infty\). Complex
tests follow by components with a fixed constant.
The distance is in stride indices along the opened path.

### 4. Connection to native marks

Take the bounded fine conditional pullback \(f\) of each
fixed copied template from R552bo `05221bb6d` Section 5.
For large integer delay \(2D\) take
\(v=\Theta(1-\tau_2)f\) and
\(w=\tau_{2D}(1-\tau_2)f\), rescaling to unit bounds.
Their supports lie in fixed-width time bands before zero
and after \(2D\) respectively. Fix an integer \(M\) large
enough that \(-M\) is earlier than the first band by
more than \(3h+3\). Translate the sample grid so that
\(X_0\) is at \(-M\). Eventually the two bands are away
from the cut and each other. At every fixed \(D,M\)
take periods large enough to fit, then cutoffs large
enough at those periods.

Given all sampled slices, the intervening fine arcs are
independent conditional bridges by Wilson factorization.
Use as \(F,G\) the conditional averages of \(v,w\) on
these slices in that order, taking a conjugate for the
inner-product convention if necessary. Each average
reads only slices in its band and the two bracketing
slices, since the intervening arc factors involve only
their endpoints. The product pairing is exact because
the sets of intervening arcs are disjoint. The support
counts are bounded in terms of the fixed widths and
\(h\). For fixed \(D,M\), the distance between lists
is at least \(2D/h-O(1)\) on sufficiently late periods
and cutoffs. Indeed \(h_P\to h\), the rounding errors
vanish, and at most two additional bracketing intervals
are lost. The bound can use a common additive constant
by taking the period late enough at each fixed delay.

The pin term in (7) is bounded by \(\|\mathbb E[w\mid X_0]\|_2\).
Use R552bo (6) with this single early slice, plane
\(-M+1\) and \(M\) units of advance. The returned cost
is at most \(C_f/(M+2)\) by the same Gram argument.
Thus, taking the cutoff return first, then the same outer
return, then \(M\to\infty\), the auxiliary Gram moments obey
\[
    0\le\langle (1-X)u,X^D(1-X)u\rangle
                        \le C_{f,\kappa}e^{-2\kappa D/h}.
\]
Neither the pairing nor the exponent depends on which
early pin was used. By R552bo Section 5, taking \(D\to\infty\)
and using all the determining approximations excludes
\((0,\kappa/h)\). Take the union as \(\kappa\) increases
to the stated endpoint. The argument is insensitive to
extra zero-energy vectors.

### 5. Gaussian normalization

Use the periodic Gaussian recursion with coefficient
\(\zeta=e^{-mh_0}\) for positive mass parameter \(m\)
and stride \(h_0\), writing \(m\) just here for mass.
Given both outer endpoints of a three-step arc, the two
inner variables have precision proportional to the matrix
with diagonal \(1+\zeta^2\) and off-diagonal \(-\zeta\).
Their conditional correlation is therefore
\(\zeta/(1+\zeta^2)=1/(2\cosh(mh_0))\).
By the Hermite argument of R552bp `c151818d2` Section 4
this is the maximal correlation. The normalized thermal
trace at positive time \(t\) is \((1-e^{-mt})^{-1}\)
from the same Hermite eigenvalues. Thus the endpoint
formula recovers \(m\) exactly, also in a fine-mesh
realization with one-step coefficient \(e^{-ma_N}\).
The critical value \(1/2\) is approached at fixed stride
as the mass tends to zero. This calibration is specific
to a two-ended bridge.

### Checks

The local session read the following program notes.

```sh
git show 56c18be0c:$FBR | sed -n '44,85p'
git show 05221bb6d:$FBO | sed -n '174,195p'
git show 05221bb6d:$FBO | sed -n '219,260p'
git show c151818d2:$FBP | sed -n '194,203p'
git show master:$N/YM-D1-layer-all-functions.md | grep -n 'sinh' | head -2
```

## Not done / not checked

**GAP:** both fixed-period heat boundedness and the
strict bridge estimate for Wilson remain open. A bound
on the integrated two-slice covariance of a few fixed
marks cannot control (2). A defect small only in the
outer return needs another argument. No measurements.

## Resume here

Apply R552bq's force criterion directly to the short bridge.
Control the two endpoint choices by their actual law.
Investigate whether the short trace assumption follows
from the existing seed or entropy programs on the same
spatial geometry and without changing the issued coupling.
