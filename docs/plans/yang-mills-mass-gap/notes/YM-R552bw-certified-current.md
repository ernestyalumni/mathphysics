# YM-R552bw. Certified trial currents and a finite bridge dictionary

## Result

A trial divergence field on the actual pinned Wilson slab
gives a one-sided certificate for the two-slice angle,
with a residual penalty requiring no inverse gap estimate.
There is also a direct matrix test using only separate
source couplings and current inner products. At any finite
regulator a positive Taylor truncation at the temporal
crossings gives an explicit operator error for the missing
endpoint functions. No contraction or running estimate
is supplied.

## Labels

**Conjectured** for the arguments pending review.
**Source-claims** as in R552bv and R552bs. All law-dependent
quantities below are at fixed pins and fixed regulator
until the final scope statement.

## Evidence

### 1. Direct witness

Use R552bv `36d6ac300` Section 1 including the temporal
gauge with the last crossing retained, and real centered
gauge-invariant tests \(f(U),g(V)\). Set \(F=f+g\).
For arbitrary smooth vector fields \(J_i\) along group
\(i\), possibly depending on all free variables, write
\[
 D_i=\nabla_i^*J_i=-{\rm div}_i J_i+\nabla_i W\cdot J_i,\qquad
               D_v=\sum_i v_iD_i,\qquad D=\sum_i D_i .
\]
Use weights \(w_i\in[-1,1]\) equal to \(1\) through
time \(l\) and \(-1\) from time \(r\) onward.
Each \(D_i\) integrates to zero against any function
independent of group \(i\) by partial integration.
In particular, also for bounded measurable tests,
\[
       \langle f-g,D_w\rangle=\langle F,D\rangle
           =\langle f,D_l\rangle+\langle g,D_r\rangle .          \tag{1}
\]
There is no derivative of an unknown conditional expectation
on the right. Completing the square gives
\[
      \|f-g\|^2\ge 2\langle F,D\rangle-\|D_w\|^2 .                \tag{2}
\]
Consequently a lower bound by
\((1-\rho_0)(\|f\|^2+\|g\|^2)\) on the right for **every**
pair in two centered linear dictionaries bounds their
maximal correlation by \(\rho_0\). Apply it to unit
vectors with both signs.

For example choose fixed weights and a list of trial
fields indexed by \(j\), one field for each column.
Let \(B_{ij}\) pair endpoint basis element \(i\) with
the total divergence of field \(j\) by (1).
Let \(G\) be the Gram matrix of the weighted divergences
and \(M\) the block diagonal of the two separate endpoint
Gram matrices. For column coefficients \(Tx\) linear
in the two lists of source coefficients \(x\), the test is
\[
          BT+T^\top B^\top-T^\top G T
                       \succeq (1-\rho_0) M .                   \tag{3}
\]
Use independent endpoint bases, or remove known null
directions before testing with interval errors. No
matrix inversion is needed to verify a proposed \(T\).
For example if Euclidean operator errors in \(B,G,M\)
are bounded by \(b,d,m\), pay at least
\(2b\|T\|+d\|T\|^2+(1-\rho_0)m\) in the computed
minimum eigenvalue margin for exact \(T\), \(0\le\rho_0<1\).
A zero trial gives a vacuous bound. Failure of a restricted
witness is not a lower bound on the true correlation.

### 2. An alternative normalized residual test

Use centered unit tests with \(c=\langle f,g\rangle\ge0\).
A field with \(\langle F,D\rangle\ne0\) can be rescaled
so \(\langle F,D\rangle=\|F\|^2\).
Write \(\epsilon=\|D-F\|/\|F\|\).
Use any numbers
\(b_{ij}\ge\max(0,-\langle D_i,D_j\rangle)\) for \(i<j\),
and set
\[
          C=\sum_{i<j}(w_i-w_j)^2 b_{ij}/\|F\|^2,\qquad
          R=(\epsilon+\sqrt{\epsilon^2+4C})/2 .
\]
Then
\[
      \frac{1+c}{1-c}
         \le \frac{\|D_w\|^2}{\|F\|^2}
         \le 1+C+2\epsilon R .                                  \tag{4}
\]
Thus \(C+2\epsilon R<2\) with common strict slack suffices
for a common angle below \(1/2\) on the indicated tests.
For an exact gradient solution and the elementary edge
bound of R552bv this becomes its \(4A_*<2\) after
optimization. One may use (2) directly if the weighted
norm is available.

For the proof the first inequality is Cauchy–Schwarz
in (1). For real \(v\) the expansion
\[
       \|D_v\|^2=\langle D,D_{v^2}\rangle
                     -\sum_{i<j}(v_i-v_j)^2\langle D_i,D_j\rangle
\]
is algebraic. Put \(v_p=w^{2^p}\) entrywise for \(p\ge0\).
For \(p\ge1\), both endpoint weights are one, so
\(\langle F,D_{v_p}\rangle=\|F\|^2\). Let
\(r_p=\|D_{v_p}-F\|/(2^p\|F\|)\) for these \(p\).
The powers are \(2^p\)-Lipschitz on \([-1,1]\).
Subtract the squared norm of \(F\), use \(D-F\perp F\)
and divide by \(4^p\|F\|^2\) to obtain
\[
                   r_p^2\le C+2^{1-p}\epsilon r_{p+1}.
\]
The supremum is finite at this regulator by the finite
sum of the norms of \(D_i\). Taking it gives
\(\sup_{p\ge1} r_p\le R\). The original expansion with
\(v=w\) now proves (4). No uniform bound on the separate
divergence norms entered the final estimate.

For a local estimate on the cross terms, identify the
two product tangent orders by transpose. Twice integrating
by parts in the different groups gives
\[
 \langle D_i,D_j\rangle
  =\mathbb E\left[
     \langle\nabla_j J_i,(\nabla_i J_j)^\top\rangle_{\rm HS}
                   +\nabla^2_{ij}W(J_i,J_j)\right].
\]
Indeed \(\nabla_i\) commutes with the unweighted divergence
in group \(j\), and the derivative of its drift produces
the displayed mixed Hessian. Use
\(\langle A,B\rangle\ge-\|A-B\|^2/4\) by expanding
\(\|A+B\|^2\). A permissible charge on pairs with
different weights is therefore
\[
 b_{ij}=\tfrac14\mathbb E\|\nabla_j J_i-(\nabla_i J_j)^\top\|^2
     +{\bf1}_{j=i+1}\tfrac{\beta}{2}
                            \mathbb E(|J_i|^2+|J_j|^2).
\]
Only the middle temporal crossings can contribute the
second term, by R552bv (2)–(3). Nonlocal trial dependence
can still cost the first term on distant pairs. It vanishes
for exact gradient fields, even for an approximate scalar
Poisson solution.

### 3. A finite dictionary with a paid angular remainder

Return to the gauge-invariant joint law **before** temporal
gauge fixing. Write its unnormalized endpoint density as
\(A(u)K(u,v)B(v)\), where \(K\) is the actual middle
kernel. As in R552bp `c151818d2` Section 3 retain the
spatial half weights \(a(u),a(v)\) of \(K\).
Let \(M_s\) count spatial links on a slice. At the first
and last elementary crossings of the middle leg, counted
once if coincident, the temporal factor up to constants is
\[
   e^{-\beta M_s}e^z,\quad
   z=\beta\sum_{e=1}^{M_s}(1+x_e\cdot y'_e)
                         \in[0,2\beta M_s] ,
\]
where \(y'_e\) includes the two temporal transports.
For a single crossing both endpoints can enter this
same \(z\). Replace each indicated \(e^z\) by its Taylor
sum from zero through degree \(d\). The integrand is
nonnegative, and the relative error on each such factor
is at most
\[
 \delta_d=1-e^{-2\beta M_s}\sum_{i=0}^d
                                  (2\beta M_s)^i/i! .
\]
Indeed the error function increases with \(z\) by direct
differentiation. All other factors are positive. After
integration the replacement obeys
\[
          0\le K-\widetilde K\le 2\delta_d K .
\]
The kernel \(\widetilde K/[a(u)a(v)]\) has degree at most
\(d\) separately in the real quaternion coordinates on
each endpoint, since each dot product is linear in each
endpoint it touches. One may independently gauge average
it there, preserving the bounds and degrees.

Use **true** endpoint marginals \(\mu,\nu\) with densities
\(m(u),n(v)\) against Haar, and the unchanged full normalizer
\(Z\). The joint density relative to the product is
\(k=A K B/(Zmn)\). Replace only \(K\) in this formula.
The bilinear error on unit marginal \(L^2\) tests is at
most \(2\delta_d\), since the integral of \(|f(u)g(v)|\)
against the true joint law is at most one.
The approximate kernel has its two spans contained in
the lists of degree-\(\le d\) invariant polynomials
multiplied respectively by
\[
                A(u)a(u)/m(u),\qquad B(v)a(v)/n(v) .
\]
These positive multipliers are finite and bounded at each
fixed regulator. They are generally nonconstant and
must be paid in an implementation.

Center both lists in their true marginals. For arbitrary
unit centered tests project onto these centered spans.
The approximate bilinear pairing is unchanged, since
both the inputs and their projections are centered.
Charge \(2\delta_d\) before and after projection to the
true pairing. Therefore (3) on those dictionaries implies
\[
                 \rho_{\rm full}\le \rho_0+4\delta_d .           \tag{5}
\]
All true pairings used for invariant tests in (3) agree
after the temporal gauge change. The same is true of
their separate means and norms. The approximation here
does not replace the gauge-fixed density in (1).
At any finite regulator \(\delta_d\to0\), but the degree
may be large compared to a feasible tensor dimension.

### 4. Scope and checks

Section 3 is an existence result for a finite dictionary
at one regulator. Its explicit error is the Poisson tail
above degree \(d\) at mean \(\lambda=2\beta M_s\).
For fixed \(d\) this tail tends to one as
\(\lambda\to\infty\). More generally even
\(d\le(1-\epsilon)\lambda\) with fixed \(\epsilon>0\)
gives lower bound \(1-1/(\epsilon^2\lambda)\) by
Chebyshev's inequality. On a fixed physical cubic slice
the link count grows as the inverse mesh cubed.
For example side four gives \(M_s=3\cdot4^3=192\),
hence \(\lambda=960\) at \(\beta=2.5\).
The degree cost is already on the order of a thousand
before counting basis functions. Both marginal multipliers
also require the full outer legs. This estimate supplies
no feasible contraction or fixed-degree cutoff certificate.
The direct current tests in Sections 1–2 are independent
of this dictionary choice and still need a cost bound.

This is a sufficient finite test. It would pay R552bs (2)
if (5) were below a common \(\rho<1/2\) except on sets
of actual pins of vanishing mass at each fixed period,
with all integration and truncation errors included.
The longer-node or thermal hypotheses are separate.
This does not turn a single finite certificate into
a conclusion about the cutoff returns. In particular
a finite dictionary of bare traces omitting the marginal
multipliers is not justified by (5).

Local paper session with program note path variables.

```sh
git show 36d6ac300:$FBV | sed -n '24,74p'
git show 36d6ac300:$FBV | sed -n '75,136p'
git show c151818d2:$FBP | sed -n '111,137p'
git show 25757c353:$FBS | sed -n '49,70p'
```

## Not done / not checked

**GAP:** no certified numerical evaluations of (3) or (5).
No uniform degree, tensor cost, Wilson angle bound or
continuum result. No hardware used for measurements.

## Resume here

Independently check the residual powers in (4), the
mixed derivative transpose, and the two uses of the
relative kernel error in (5). A first computational
study could use a scalar or one-link bridge with known
norm before considering reliable integration of the
conditional pin weights on a full spatial slice.
