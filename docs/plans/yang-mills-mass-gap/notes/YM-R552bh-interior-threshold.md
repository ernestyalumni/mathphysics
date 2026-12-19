# YM-R552bh. An interior criterion with subexponential free-box costs

## Result

One full physical patch estimate above the R552bg threshold,
plus exclusion of exponentially persistent central fluctuations,
suffices for a conditional gap. The second condition allows
weak variance costs growing subexponentially in physical box
side at each fixed tolerance. There is no separate tail input.
Using only time differences leaves a possible extra vacuum.
Neither required estimate has been proved for the issued law.

## Labels

**Conjectured** for this paper reduction pending independent
review. **Source-claims** for the native construction as in
R552bf. The comparison uses R552aw–ba, R552bg and the
earlier-output Gram argument R552am, R552bd–be.

## Evidence

### 1. Two inputs at different sizes

Use R552bg `2e48ace1c` Sections 1–3 with **only** the
full \(r^4\) shape in its local estimate (1), for a single
fixed \(r\ge3\). Assume \(g\kappa>B_r\) there and write
\(\lambda=(g\kappa-B_r)/\cos^3(\pi/(r+1))>0\). For convenience
take cells of physical side one, \(n=1/a_k\) sites per axis,
an integer in the issued schedule. This aligns the cell grid
under translations by two time units. All updates have rate
one per cell. Use a centered box \(D\) of odd side \(J\) cells
and write \(D[b]\) for its concentric subbox of cell radius
\(\lfloor b\rfloor\). Define
\[
   \mathcal E_D(u)=\sum_{i\in D}
          \mathbb E_{\nu_D}{\rm Var}(u\mid D\setminus i)
\]
on the actual marginal, summing over cells. Write
\(\mathcal R=\limsup_k\limsup_h\limsup_N\), cutoff first
at fixed issued period, then the same outer return, then
increasing opening. Keep \(J\) fixed through \(\mathcal R\).

The second input is as follows. For every \(b>0\), along
unbounded odd \(J\), require finite positive \(C_{J,b}\)
with \(\log^+ C_{J,b}=o(J)\) at that tolerance, such that
\[
       \mathcal R\sup_u\left[
          {\rm Var}_{\nu_D} u-C_{J,b}\mathcal E_D(u)\right]
                       \le b .                                   \tag{1}
\]
Use either of these test classes.

* For centered exclusion use real invariant \(0\le u\le1\)
  supported in \(D[J/3]\).
* For positive-energy exclusion use
  \(u=(1-\tau_{-2})U\), with real invariant \(0\le U\le1\)
  and both supports in \(D[J/3]\).

The supremum allows measurable tests varying at each regulator.
Section 4 gives a weaker version. The first input is at a
fixed physical size and needs a quantitative coefficient.
The second does not require a common positive coefficient
over growing boxes, nor a vanishing defect with \(k\) for
any one prescribed value of \(C_{J,b}\).

### 2. Local evolution inside the free box

Use the positive comparison law of R552bb `e23ef2574` and
write \(\eta(dx,dU)=\lambda_D(dx)q_x^D(dU)\), where the
pins have their actual distribution. By R552bg (2) its box
marginal is within \(\bar\tau_D\) in TV of \(\nu_D\), with
\(\mathcal R\bar\tau_D=0\) for fixed \(J\).
For functions of \(D[J/3]\), let \(A_x\) be the full pinned
generator on \(D\) and
\(D(u)=\overline{\langle u,A_xu\rangle_{q_x^D}}\).
Every contributing cell has all neighbors inside \(D\).
The conditional kernel there does not depend on the exterior
pin given the remaining cells. Hence \(D(u)\) equals the
free Dirichlet form of the mixture marginal. For the
specified tests, comparison by clipped predictors gives
\[
 \left|\mathcal E_D(u)-D(u)\right|\le 4 J^4\bar\tau_D,\qquad
 |{\rm Var}_{\nu_D} u-{\rm Var}_\eta u|\le 4\bar\tau_D .          \tag{2}
\]
Here oscillation is at most two. The mixture thus inherits
(1), since \(J,C_{J,b}\) are fixed in \(\mathcal R\).

Evolve a primitive \(0\le f\le1\) supported within a fixed
number of cells of the origin by the conditional updates in
\(D[J/4]\) only. These are exact local Gibbs kernels under
\(\eta\), reading at most one cell layer beyond the active
box. Denote the resulting Poisson average at time \(t\)
by \(U_t\). Set \(u_t=U_t\) or \(u_t=(1-\tau_{-2})U_t\)
respectively. Translation covariance of the symmetrized
local log density makes the shifted evolution use the same
kernels in the shifted active box. In both cases \(u_t\)
is in the class of (1) for all \(t\) and large \(J\).
It is invariant by equivariance of the interior kernels,
and is independent as a function of the external pins.

Let \(Z\) be the union of the initial cell supports and \(s_0\)
the sum of their sizes, counting both in the difference case.
Set \(Q=81e\). The weighted oscillation argument of R552bg
Section 5 for each primitive gives
\[
 \sum_i e^{d(i,Z)} o_i(u_t)\le s_0 e^{Qt},\qquad
 \|u'_t+A_xu_t\|_\infty\le s_0 e^{Qt-J/5}.                       \tag{3}
\]
Here \(d\) is max-distance in cells. The residual is the
sum of omitted projections on the corresponding primitive,
whose bases are at least \(J/5\) from its initial support
eventually. The bound holds for all \(x\). The radius loss
allows any fixed initial support and the two-cell shifts.

For \(u_t\), the proof of R552bg (5) needs only full patches.
Indeed every truncated translate is within \(r\) layers of
the boundary in at least one coordinate throughout its
intersection, missing both supports for large \(J\). Its
operators \(Q_i u_t\) and conditional centered part vanish.
The weighted convolution count is unchanged, with zero
contributions from these translates. Thus
\[
       \overline{\|A_x u_t\|^2}\ \ge\
          \lambda D(u_t)-4\bar\delta_D,\qquad
                        \mathcal R\bar\delta_D=0                 \tag{4}
\]
using the full-patch defects in R552bg (5). The pin averaging
uses only the original mixture, irrespective of how long
the test function has evolved.

### 3. An exponentially small energy at finite time

Write \(D_t=D(u_t)\), \(W_t={\rm Var}_\eta(u_t)\).
Since \(\|A_xu_t\|_\infty\le 2J^4\), differentiation and
(3)–(4) give
\[
 D'_t\le -2\lambda D_t+8\bar\delta_D+
                         4J^4s_0 e^{Qt-J/5},\qquad
 |W'_t+2D_t|\le 4s_0 e^{Qt-J/5}.
\]
For the latter identity center by the **mixture mean**.
The operator \(A_x\) annihilates constants at each pin
and integrates to zero there, so the leading term is
exactly \(-2D_t\). Take \(T=J/(10Q)\) and
\[
     L_J=8\bar\delta_D+4J^4s_0 e^{-J/10},\qquad d_0=4s_0 .
\]
For \(0\le t\le T\), \(D_t\le d_0 e^{-2\lambda t}
+L_J/(2\lambda)\). Therefore
\[
 \begin{aligned}
 \mathcal R D_T&\le d_0 e^{-\lambda J/(5Q)}
                        +2J^4s_0 e^{-J/10}/\lambda ,\\
 W_t&\le W_T+(d_0/\lambda)e^{-2\lambda t}
                         +T(L_J/\lambda+4s_0e^{-J/10}).
 \end{aligned}                                                     \tag{5}
\]
At every fixed \(J\) the time \(T\) is still fixed through
all the returns and the opening limit. This is why a
nonuniform volume factor multiplying a vanishing defect
is allowed. Put \(\alpha=\min(\lambda/(5Q),1/10)\).
Along the sizes in (1), the first line and (2) imply
\(\mathcal R W_T\le b+o_J(1)\) since
\(C_{J,b}(1+J^4)e^{-\alpha J}\to0\).
In fact any strict upper exponential rate below \(\alpha\)
for \(C_{J,b}\) suffices.

For real \(0\le v\le1\) on a second support at cell distance
\(d\) from \(Z\), integrate the covariance derivative using
the exact **active** evolutions. Each active projection
has zero integral at its fixed pin. Only projections hitting
the second support contribute, so by (3) applied separately
to the two primitives
\[
  |\operatorname{Cov}_\eta(u_0,v)|\le
                       \sqrt{W_t}+t s_0 e^{Qt-d}.                \tag{6}
\]
This controls the covariance of the mixture itself, including
pin variation. The initial pairing changes by at most a fixed
multiple of \(\bar\tau_D\) under the actual law.

Take the previously fixed output templates of R552bd
`4933b5d37` Sections 3–4. Use the two real parts and
imaginary parts after rescaling, taking the reflected
first probe and its translated partner separated by
\(2m\). For the second version of (1), apply the filter
as in R552be `d6e54e553` Section 4. The disjoint full
seed cones give the actual earlier-output covariance
exactly at all sufficiently large fixed \(m\). Here
\(s_0\) is uniformly bounded and \(d\ge 2m-O(1)\).
This is done on the level \(k\) test after conditional
pullback. The earlier-output reading is independent of
the intermediate \(k\) and of the auxiliary size \(J\)
once fitting. Each fixed \(m,t\) allows all sufficiently
large \(J\). Apply \(\mathcal R\), then let \(J\) grow
through the sizes for the tolerance \(b\), then let
\(b\downarrow0\). Equations (5)–(6) now cost at most
\[
       C_f\left(e^{-\lambda t}+t e^{Qt-2m}\right)
\]
for the returned pairing, with constants depending on the
earlier word and opening. Choose \(t=m/\max(1,Q,\lambda)\).
Take \(m\to\infty\) only after this bound. R552bd Section 4
gives the conditional rate
\[
                 m_*=\lambda/(2\max(1,Q,\lambda)).               \tag{7}
\]
With the full other native hypotheses the first class excludes
\([0,m_*)\) on the centered subspace. The second excludes
\((0,m_*)\) and leaves the vacuum multiplicity open.

### 4. The remaining obstruction in event form

It suffices that for each \(b>0\) there are arbitrarily
large \(J\) for which the returned upper limit of \(W_T\)
is at most \(b\) on the specified initial tests. The variance
inequality (1) is only one way to ensure this. Here is a
different sufficient test and the associated obstruction.

Keep the full-patch assumption. Suppose that under the
other spectral dependencies the indicated exclusion fails.
By density some fixed centered native vector has positive
projection in the excluded interval. Hence a fixed earlier
template has spectral weight there by R552am (4), also
after multiplication by \(1-X\) for the positive-energy
version. For that template the returned upper limit of
\(W_T\) for at least one central primitive must remain
bounded below by a positive constant along arbitrarily
large odd \(J\). In detail, if the liminf over \(J\) of
the maximum of the two returned terminal variances for
its normalized reflected real and imaginary parts were
zero, (5)–(6) along this one subsequence of sizes would
give (7) for the template at every fixed large \(m\),
contradicting its spectral weight. This argument uses
the fixed-template Gram selection common to all \(m\).
Thus at every sufficiently large \(J\) one can take
a component with a common positive lower bound, allowing
the component to vary. By (2), (5) and strict slack in
the constants, cofinally in \(k\), then cofinally in
the outer indices and cutoffs, there is a central test
\(u=u_T\) of range in \([-1,1]\) with
\[
       {\rm Var}_{\nu_D}u\ge b_0>0,\qquad
        \mathcal E_D(u)\le C_f(1+J^4)e^{-\alpha J}.              \tag{8}
\]
The energy upper bound is through an iterated limsup
at fixed \(J\), so one may intersect it with the cofinal
lower choices by increasing the multiplicative constant.

Let \(E_t=\{u>t\}\) for \(-1<t<1\).
Under \(\nu_D\), let \(Y^{(i)}\) resample one cell given
the rest of \(D\). Then
\[
 \begin{split}
 \int_{-1}^1 \nu_D(E_t)(1-\nu_D(E_t))\,dt
         &=\tfrac12\mathbb E|u(Y)-u(Y')|\ge b_0/2,\\
 \int_{-1}^1\sum_i\mathbb P(1_{E_t}(Y)\ne1_{E_t}(Y^{(i)}))\,dt
         &\le \sqrt{2J^4\mathcal E_D(u)} .
 \end{split}
\]
Here \(Y'\) is independent, \(|u-u'|\le2\), and the second
line follows by coarea and Cauchy–Schwarz using the two
conditionally independent cell draws. The set of thresholds
with product at least \(b_0/8\) has length at least \(b_0/4\)
by bounding the product above by 1. Thus some invariant
central event has both probabilities at least \(b_0/8\)
and summed mismatch at most
\[
            (8/b_0)\sqrt{2J^4 C_f(1+J^4)}\,e^{-\alpha J/2}.      \tag{9}
\]
Unlike an obstruction with vanishing minority mass, this
one has fixed positive minority mass. Conversely, excluding
(9) with this cofinal meaning for every fixed positive
minority tolerance suffices under the other assumptions.
One can restrict to the thresholds of evolved primitives
used above. For differences the event itself need not be
a difference of indicators. A bottleneck alone does not
imply a soft native spectral state.

### 5. Checks

The commands below displayed the paper inputs and the
integer-grid definitions in the session. Variables denote
repository-relative paths and the local November source
checkout at `c1bb5a5566b2bad9d593980d470439f815895317`.

```sh
git show 2e48ace1c:$FBG |sed -n '174,218p'
git show 2e48ace1c:$FBG |sed -n '259,294p'
git show d6e54e553:$FBE |sed -n '128,158p'
git show d6e54e553:$FBE |sed -n '197,228p'
git show e23ef2574:$FBB |sed -n '42,64p;120,137p'
git show 4933b5d37:$FBD |sed -n '155,201p'
git show 638dc9521:$FAM |sed -n '223,248p'
so() { git -C "$S" show "$V:lean/$1.lean" |cat -n|sed -n "$2"|cut -c1-245; }
so YM/Lattice/Scale '32,45p;94,99p'
```

## Not done / not checked

**GAP:** Both the local patch gate and exclusion of the
persistent central tests are open on the native law. There
is no unrestricted comparison from typical fixed pins
to free boundaries and no claim about a finite regulator
witness before charging errors.

## Resume here

Check that truncation costs vanish for interior supports,
that the two shifted evolutions use the same translated
kernel, and that (8) is only a necessary obstruction.
Seek a lower bound against persistence for bounded
translation differences at fixed minority mass.
