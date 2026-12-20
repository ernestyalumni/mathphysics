# YM-R552bg. A weighted finite-size criterion in physical blocks

## Result

A weak variance estimate on fixed patches above an explicit
threshold of order \(r^{-2}\) controls decay of heat-bath
energy on every larger fixed box. Here \(r\) counts **physical
blocks per axis**. A separate qualitative condition removes
persistent variance. The comparison pays the local-density
error in mean over actual exterior data. Neither a patch
estimate nor removal of persistent variance is established
for the Wilson law.

## Labels

**Conjectured** for the paper argument pending review.
**Source-claims** for the R552aw–ba inputs. This is a
weighted Knabe-type comparison for sums of projections.
The argument below derives the constants directly.

## Evidence

### 1. Physical blocks and local hypothesis

Use R552bb `2db75644a` Section 1 and R552ba `2de472b3f`.
At an opening \(k\) tile a box \(D\) with \(J^4\) disjoint
cells of side \(n\) in sites, \(0<\ell_-\le n a_k\le\ell_+\)
fixed in physical units. A site includes four positive bonds.
Use all translates needed below, with an exterior collar
of thickness \(n\). First \(J\ge r\ge3\) are fixed integers,
then \(J\) may grow **after** the returns and opening limit.
Let \(q_x^D\) be the Gibbs law in \(D\) under the symmetric
lower density in R552bb given pins \(x\) on its collar.
Take \(x\) from the actual collar distribution. For expectations
over these pins write a bar. Use
\(\mathcal L=\limsup_h\limsup_N\) through the prescribed
returns, then increase \(k\) on one sequence of openings.

For any rectangular patch \(I\) with side counts
\(1\le r_j\le r\), use the analogous pinned \(q_y^I\).
Assume for bounded real functions invariant under gauges
trivial at vertices incident to exterior bonds,
\[
 g\,{\rm Var}_{q_y^I} u
   \le \sum_{i\in I}\|(1-P_i^I)u\|_{2,q_y^I}^2+
                    \epsilon_I(y)O_u^2,\qquad
 \lim_k\mathcal L\bar\epsilon_I=0.                               \tag{1}
\]
Here \(i\) ranges over **cells**, \(P_i^I\) is the exact
one-cell conditional expectation given all other cells
and pins, \(O_u\) is global oscillation, and \(g>0\)
is common. Use measurable defects in \([0,g]\), clipping
by \(g\) if needed. Translation covariance allows the same
choice by shape. Boundary shapes account for every translate
of an \(r^4\) cube truncated at a face, edge or corner.
The proof only requires the indicated rectangular shapes.
There is no periodic boundary assumption for the patch.

Equivalently (1) may be checked under the actual conditional
law of \(I\) given its collar. Indeed R552bb (1) applies
also to a rectangle packed with its collar in cubes of
side \((r+2)n\). Write \(\bar\tau_I\) for the mean TV
cost. The comparison by infima of squared prediction errors
in R552bb Section 3 costs \((g+|I|)\bar\tau_I\) in mean,
where \(|I|\) counts cells. Similarly
\[
      \bar\tau_D\le [2(J+2)n]^2\sqrt{b_k}                        \tag{2}
\]
for the larger box, with the cost \(b_k\) of R552az (2).
This vanishes after both returns and increasing \(k\) for
each fixed \(J\). The interaction diameter \(d_k<n\)
eventually, which ensures the prescribed collar suffices.

### 2. A projection calculation

At fixed \(x\) use \(L^2(q_x^D)\). Write \(Q_i=1-P_i^D\)
inside the box and zero on the rest of the integer cell grid.
Define
\[
          A=\sum_i Q_i,\qquad
          D_u=\langle u,Au\rangle=\sum_i\|Q_i u\|_2^2 .
\]
Each nonzero \(Q_i\) is an orthogonal projection. For cells
at max-distance at least two, no local term meets both.
Conditional on all other cells, the two are independent.
Consequently the projections commute and
\(\langle Q_i u,Q_j u\rangle\ge0\) at these separations.

Set \(\theta=\pi/(r+1)\), \(c=\cos\theta\),
\(w_z=\prod_{j=1}^4 \sin(\theta z_j)\) on \([1,r]^4\)
and zero elsewhere. Write \(S_i=\sum_z w_z^i\) for \(i=1,2\).
For each integer translate \(b\) with nonempty intersection
\(I_b\) with the box, put \(A_b=\sum_i w_{i-b}Q_i\).
Its output has conditional mean zero given all cells outside
\(I_b\). Write \(u_b^\circ\) for \(u\) minus this conditional
mean of \(u\). For any real \(a\),
\[
   \|A_bu\|^2\ge 2a\langle A_bu,u\rangle-a^2\|u_b^\circ\|^2
\]
by completing the square. Conditional on the exterior of
the patch, its law is precisely \(q_y^{I_b}\) at the induced
pins. The restricted function remains invariant for the more
restricted patch gauge group. Hence
\[
   g\|u_b^\circ\|^2\le\sum_{i\in I_b}\|Q_i u\|^2+
                 e_b(x)O_u^2,\qquad
 e_b(x)=q_x^D[\epsilon_{I_b}(y)].
\]
Use the fixed exterior \(x\) also in evaluating \(y\).
Under \(\lambda_D(dx)q_x^D\) the collar of \(I_b\) differs
in TV from its actual distribution by at most \(\bar\tau_D\)
by (2), since it lies in the box plus collar. Thus
\(\bar e_b\le\bar\epsilon_{I_b}+g\bar\tau_D\).
This is the step requiring bounded defects even at poor pins.

Each cell is in exactly \(r^4\) translates, with weight sum
\(S_1\). Sum the completed squares and use \(a=gS_1/r^4\).
This gives
\[
 \frac1{S_2}\sum_b\|A_bu\|^2
  \ge g\kappa D_u-\frac{g\kappa}{r^4}
                            \sum_b e_b(x)O_u^2,\qquad
 \kappa=\frac{S_1^2}{r^4S_2}
       =\left[\frac{2\cot^2(\theta/2)}{r(r+1)}\right]^4 .        \tag{3}
\]
The last formula follows from the one-dimensional sums
\(\sum_{j=1}^r\sin(j\theta)=\cot(\theta/2)\) and
\(\sum_{j=1}^r\sin^2(j\theta)=(r+1)/2\) by geometric series.
Thus very small weights near the boundary do not require
a weighted local gap.

### 3. Overlap constant

Define \(G_d=\sum_i\langle Q_i u,Q_{i+d}u\rangle\).
Then \(G_0=D_u,\ |G_d|\le D_u\) by Cauchy–Schwarz,
and \(G_d\ge0\) at max-distance at least two. Also
\[
  \|Au\|^2=\sum_d G_d,\qquad
  S_2^{-1}\sum_b\|A_bu\|^2=\sum_d C_d G_d,\qquad
  C_d=S_2^{-1}\sum_z w_z w_{z+d}.
\]
The last coefficient factors into normalized one-dimensional
overlaps. At offsets zero and one those are \(1,c\) by the
sine recurrence with zero endpoints. At offset two it is
\[
        c_2=2c^2-1+2(1-c^2)/(r+1)\le c^3 .
\]
Indeed use the recurrence twice, restoring the lost endpoint
square \(\sin^2\theta\) in the unnormalized sum. The inequality
reduces to \(c^2/(1+c)\le1-2/(r+1)\), true for \(r\ge3\).
The overlaps decrease with absolute shift since the sine
sequence has centered interval superlevel sets, and each
pair of such intervals has nonincreasing intersection size
under increasing displacement. Therefore \(C_d\le c^3\)
at max-distance at least two.

Subtract \(c^3\|Au\|^2\) from the weighted sum. At distance
one with \(j\) nonzero coordinates the overlap is \(c^j\)
and the multiplicities for \(j=1,2,3,4\) are \(8,24,32,16\).
The \(32\) terms cancel. Count directed offsets, without
another factor two. Including \(d=0\) gives
\[
 \begin{split}
 S_2^{-1}\sum_b\|A_bu\|^2
   &\le c^3\|Au\|^2+ B_r D_u,\\
 B_r&=1-c^3+8(c-c^3)+24(c^2-c^3)+16(c^3-c^4)\\
    &\le 59(1-c)\le \frac{59\pi^2}{2(r+1)^2}.
 \end{split}                                                       \tag{4}
\]
The \(j=4\) contribution uses the **lower** bound on \(G_d\).
As a separate check, just subtract \(\|Au\|^2\). This gives
the looser penalty \(81-(1+2c)^4\) since the sum of overlaps
on the central \(3^4\) offsets is \((1+2c)^4\). For independent
cells and a centered function of one cell the weighted sum,
\(\|Au\|^2\) and \(D_u\) all agree, consistent with the
diagonal normalizations in both comparisons.

Combining (3) and (4) yields the explicit sufficient gate
and estimate
\[
 \begin{gathered}
       g\kappa>B_r,\qquad
       \lambda=(g\kappa-B_r)/c^3>0,\\
       \|Au\|^2\ge \lambda D_u-\delta_D(x)O_u^2,\qquad
       \delta_D(x)=\frac{g\kappa}{r^4 c^3}\sum_b e_b(x),\\
       \bar\delta_D\le
       \frac{g\kappa(J+r-1)^4}{r^4 c^3}
                    (\max_I\bar\epsilon_I+g\bar\tau_D).
 \end{gathered}                                                     \tag{5}
\]
The coefficient is independent of \(J,n\). The defect need
not be. Since \(\kappa\to(8/\pi^2)^4>0\), the threshold
\(B_r/\kappa\) has order \(r^{-2}\). These are unit-rate
updates of disjoint physical cells. They are not all
single-link updates rescaled by a volume factor.

### 4. Persistent variance

For \(u_t=e^{-tA}u\) at each pin, \(O_{u_t}\le O_u\).
The pinned conditional kernels preserve the indicated gauge
invariance. Energy has derivative \(-2\|Au_t\|^2\).
Integration of (5) gives
\[
  D_{u_t}\le e^{-2\lambda t}D_u+
                         \delta_D(x) O_u^2/\lambda .             \tag{6}
\]
This does not by itself control variance after the two
returns. A fixed positive eigenvalue below \(\lambda\)
on bounded normalized tests would contradict a vanishing
defect, but eigenvalues going to zero may survive.

One additional sufficient condition on the large boxes
is the following. At every fixed \(J\), for every \(b>0\)
allow an arbitrarily large finite \(C_{J,b}\) such that
for the tests in question, with \(O_u\le1\),
\[
          \overline{{\rm Var}_{q_x^D} u}
                  \le C_{J,b}\overline{D_u}+b+o(1).             \tag{7}
\]
Here \(o(1)\) vanishes through the prescribed returns and
increasing opening. Allow the tests to depend on pins,
and require (7) also along their fixed-time heat evolutions.
No uniformity in \(J,b\) is required. Equivalently for the
full class of such tests it suffices that averaged energy
tending to zero forces averaged variance to tend to zero
on every subsequence. To see the nontrivial direction,
if no constant works at some positive tolerance, take
successive constants tending to infinity and select tests
with variance above the tolerance and energy tending to
zero on a violating subsequence. This uses bounded variance
and the same iterated late-index selection as R552bc.

Under (7), integrate the variance derivative \(-2D_{u_t}\)
from fixed \(t\) to fixed \(T>t\), then apply (7) at \(T\)
and (6) throughout. If \(D_u\le d_0\) uniformly, this gives
\[
 \limsup_k\mathcal L\overline{{\rm Var}_{q_x^D} u_t}
       \le d_0 e^{-2\lambda t}/\lambda
              +C_{J,b}d_0 e^{-2\lambda T}+b .
\]
All terms involving \(\bar\delta_D\) vanish at fixed
\(J,T,b\). Send \(T\to\infty\) and then \(b\downarrow0\).
In particular (7) upgrades to a uniform returned rate in
the energy estimate for variance, taking \(d_0\) equal to
the number of cells meeting the initial support for a
unit-oscillation test. More precisely at \(t=0\) one can
keep \(\overline{D_u}\) with its coefficient \(1/\lambda\)
on the left before taking limits, yielding
\[
       \limsup_k\mathcal L
       \left(\overline{{\rm Var}_{q_x^D}u}
                            -\lambda^{-1}\overline{D_u}\right)
                    \le0                                         \tag{8}
\]
using \(d_0=J^4\) for the term containing \(C_{J,b}\).
For a full test class the argument is uniform over bounded
pin-dependent choices if (7) is uniform.

### 5. Conditional spectral use and limits of the test

For fixed earlier probes of R552bd `81a68f04f` Section 3,
use the disjoint-cell evolution here. Its propagation
constant can be taken as \(Q_0=81e\) per unit update time.
Indeed the conditional update of a cell reads at most its
neighbors at max-distance one and the fixed pins. In the
weighted oscillation proof R552bb Section 4 there are at
most \(3^4\) entries per column, each with distance factor
at most \(e\), now summing over cell indices with no
\(n^{-4}\). The number \(d_0\) of initially met cells is
uniformly bounded for fixed earlier supports. For a second
unit-range test at cell distance \(d\), integrating the
covariance derivative costs at most
\(t d_0 e^{Q_0t-d}\). By the estimate before (8), Cauchy–Schwarz
and Jensen the remaining term has returned upper bound
\(\sqrt{d_0/\lambda}\,e^{-\lambda t}\) after averaging
absolute pinned covariances and increasing the opening.
Use (2) to compare with the actual pinned conditional
covariance as in R552bd. These bounds use (1), (5) and (7).

For delay \(2m\), take a sufficiently large **fixed** odd
\(J\) to fit the two supports. The mixture term, using the
actual conditional projection of the earlier first probe
onto the collar, remains. After the two returns, that norm
is at most the norm of its projection onto the exterior
of physical radius \((J-3)\ell_-/2\) in the common tower,
by R552bd Sections 2–3. This bound is independent of \(k\).
Thus one may send \(k\) to infinity and then \(J\) to
infinity for each fixed \(m,t\), assuming the corresponding
tail orthogonality in R552bd. Since
\(d\ge 2m/\ell_+-O(1)\), take
\(t=m/(\ell_+\max(1,\lambda,Q_0))\). By R552bd Section 4
the conditional rate in schedule units is
\[
          \lambda/(2\ell_+\max(1,\lambda,Q_0)).
\]
It gives a centered exclusion with the full orthogonality
assumption, or a positive-energy exclusion with orthogonality
only on differences. All native and locality prerequisites
there remain in force.

The separate persistence issue is concrete. For the uniform
law on a bit with refresh at rate \(h\downarrow0\), the
generator is \(A=h(I-\Pi)\) with \(\Pi\) projection on
constants. For any fixed \(\lambda>0\) one has
\(\|Au\|^2\ge\lambda D_u-\lambda h O_u^2\).
Nevertheless the bit variance at fixed time tends to its
initial variance. This example checks the inference from
the scalar inequality (5) alone. It is not the cell
projection system or a Wilson counterexample.

### 6. Checks

The following commands displayed the inputs in the session,
using the indicated repository-relative note variables.

```sh
git show 2db75644a:$FBB |sed -n '42,64p;120,137p'
git show 2db75644a:$FBB |sed -n '174,195p'
git show 81a68f04f:$FBD |sed -n '155,201p'
git show 031b46619:$FBE |sed -n '197,228p'
```

## Not done / not checked

**GAP:** No proof of (1) above threshold, (7), or the
separate tail hypothesis for the native output. A finite
set of trial energies can disprove a proposed lower estimate
at a regulator with a specified defect, but cannot certify
the all-function estimate. No runs or general priority claim.

## Resume here

Check the lag-two overlap, the coefficient of the sixteen
corner offsets, the truncation shapes and order of limits.
Try localizing (5) to the interior with a finite duration
before the boundary is reached.
