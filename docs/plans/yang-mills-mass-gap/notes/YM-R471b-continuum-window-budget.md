# YM-R471b. A quantitative budget for a returned physical energy window

## Result

For the actual November Wilson return, a bound on transitions from high
thermal energies can use an **unmarked** shorter trace and an approximation
of the native word on the **full** period. There is no need to match that
word on a shorter torus. Separately, Lorentz covariance gives a quantitative
energy-window bound for continuum vectors. Together the estimates control
two of the errors in the marked-shell criterion of
[YM-R471a](YM-R471a-marked-transition-concentration.md) and
[YM-R486](YM-R486-single-shell-physical-band.md).

The quantitative marked concentration on the physical Wilson returns
remains open. The estimates below leave the exact native coupling, field
labels and two-stage return in place. They establish no mass gap.

**Evidence.** Paper deductions from the positive folded transfer,
the native return in [YM-R106](YM-R106-undecorated-phase-spectrum.md),
and the physical Lorentz action in each attached sector. The statements
are conditional where they use genuine Wilson bounds. No lattice run
or formal replay was performed.

## 1. High transition energies without a shorter marked reading

Use the same geometry and unselected return as
[YM-R471](YM-R471-bounded-infrared-rank.md). The spatial graph, cutoff,
coupling, insertion labels and reflection are fixed when comparing two
temporal lengths. Write \(P\) for the long physical period and normalize
its positive transfer by its Perron eigenvalue. Write \(H=-a^{-1}\log W\)
for the resulting Hamiltonian, \(a\) for lattice spacing and
\(Z(u)=\operatorname{Tr}e^{-uH}\). Zero transfer eigenvalues contribute
zero to positive-time powers.

Fix a native word with folded insertion \(A\) of width \(\sigma\),
a positive reflected gap \(d\), and set \(s=2\sigma+d<P\). The width,
gap and periods here are the actual rounded regulator values.
The positive thermal difference measure is given by the squared entries
of
\[
           B_A=e^{-dH/2} A e^{-(P-s)H/2}/\sqrt{Z(P)}
\]
in the energy basis, at energy difference \(E_j-E_i\) for row \(j\)
and column \(i\). Fix a physical shell \(J\subset(0,b)\) and
\(\Lambda>b\). If a transition contributes to \(J\) and
\(\max(E_i,E_j)>\Lambda\), then \(E_i>\Lambda-b\).
Put
\[
       \tau_{P,s}=\frac{1}{Z(P)}
                 \sum_{E_i>\Lambda-b}e^{-(P-s)E_i}.
\]

Take a bounded mark of supremum norm at most \(M\) in the **same**
slab, with folded insertion \(A_M\) and full-period reflected norm
error \(\|B_A-B_{A_M}\|_{\rm HS}\le e_M\). Then
\[
 \boxed{\quad
    \sqrt{\mu_A(J;\max(E_i,E_j)>\Lambda)}
                               \le e_M+M\sqrt{\tau_{P,s}} .
       \quad}                                                     \tag{1}
\]
Indeed projection onto the indicated matrix entries is an
orthogonal projection in Hilbert–Schmidt norm. The bound
\(|A_M(x,y)|\le M W^{\sigma/a}(x,y)\) gives \(\|A_M\|\le M\)
by pointwise domination on absolute values. Summing the selected
output rows of each column gives at most \(M^2\), since \(H\ge0\)
and \(d>0\). This proves the second term in (1). The bounded mark
needs no continuum limit on the shorter torus.

For example, let the original mark be the complex random variable
\(F\) and clip its modulus to \(M\) without changing its phase.
Use its physically reflected copy \(F^\Theta\) at gap \(d\).
If the ordinary long-period absolute moment
\[
                      Q_p=\mathbb E_P |F^\Theta F|^p
\]
is finite for some \(p>1\), the squared reflected norm error is at
most \(M^{-2(p-1)}Q_p\). Each of the two clipping errors vanishes
below its own threshold and is bounded by \(|F|{\bf1}_{|F|>M}\),
or the reflected version. Optimizing (1) over \(M>0\) gives
\[
 \mu_A(J;\max(E_i,E_j)>\Lambda)
                      \le 4Q_p^{1/p}\tau_{P,s}^{\,1-1/p}.          \tag{2}
\]
At \(\tau_{P,s}=0\) use the limit \(M\to\infty\).
Bounds on separated correlation returns alone do not provide
the absolute moment of repeated fields in \(Q_p\). Another input is
approximation by bounded full-period marks with ordered reflected
errors tending to zero, for example the construction under the
additional hypotheses of [YM-R552ak](YM-R552ak-source-replacement.md)
§7, equation (13). Fix the approximation first, take the cutoff then volume
returns, and only then improve the approximation.

If \(P'<P-s\) is a shorter positive physical period on the same
spatial transfer, then
\[
  \tau_{P,s}\le e^{-(\Lambda-b)(P-s-P')}\frac{Z(P')}{Z(P)}.         \tag{3}
\]
Each high-energy column contributes the stated exponential factor.
For \(P'/P\to\theta<1\), fixed \(s\), and an ordered growth slope of
\(\log[Z(P')/Z(P)]\) strictly less than \((1-\theta)(\Lambda-b)\),
the bound decays exponentially in \(P\) after the inner return.
For example, a common sublinear bound on this unmarked logarithm
suffices. One way to obtain it is to bound
\(2\log Z(P')-\log Z(2P')=o(P)\) on the **same** spatial box:
monotonicity and \(Z(P)\ge1\) give
\(\log[Z(P')/Z(P)]\le \log Z(P')\le 2\log Z(P')-\log Z(2P')\).
When \(2P'=P\), half the last bound suffices. This does not require
a passing seed. The full-period thermal approximation and the
unmarked bound remain separate Wilson inputs.

## 2. A uniform Lorentz-averaged continuum bound

In an attached physical character let
\(\nu_v(B)=\|{\bf1}_B(H_{\rm phys})v\|^2\) be the energy measure
of a continuum vector. The joint spectrum lies in \(E\ge|\mathbf p|\).
Parameterize boosts by \(\xi\in\mathbb R^3\), with time row
\((\sqrt{1+|\xi|^2},\xi)\), and write \(U_\xi\) for the unitary.
Lorentz spectral covariance gives boosted energy
\[
                    g(\xi)=E\sqrt{1+|\xi|^2}+\mathbf p\cdot\xi ,
\]
up to the sign of the last term. For \(0<h\le1\), let \(\mu_h\)
be normalized Lebesgue measure on the ball \(|\xi|\le h\).
For any Borel \(B\subset[a_*,\infty)\), \(a_*>0\),
\[
 \int\|{\bf1}_B(H_{\rm phys})U_\xi v\|^2\,d\mu_h(\xi)
                   \le \frac{21\,|B|}{a_* h^2}\|v\|^2 .           \tag{4}
\]
The measure \(|B|\) is Lebesgue measure in energy. It can be the
combined length of arbitrarily many intervals.

At a fixed joint spectral point, if \(g\) hits \(B\) on the ball,
then \(E\ge a_*/(\sqrt2+1)\). There the Hessian of \(g\) is at least
\(\mu I\) with \(\mu=E/2^{3/2}\). Minimize \(g\) on the closed ball
at \(\xi_*\). On each entering polar ray its first derivative at
\(\xi_*\) is nonnegative, and at radius \(r>0\) it is at least
\(\mu r\). With \(R(\theta)\) the length of the ray in the ball,
changing variables from \(r\) to \(g\) bounds
\(\int r^2{\bf1}_B(g)\,dr\) by \(R(\theta)|B|/\mu\).
The spherical mean of
\[
 R(\theta)=-\xi_*\cdot\theta+
       \sqrt{h^2-|\xi_*|^2+(\xi_*\cdot\theta)^2}
\]
is at most \(h\). Thus the normalized volume bound is
\(3|B|/(\mu h^2)\). Substitution gives constant
\(12+6\sqrt2<21\). Integrate over the joint spectral measure.
The zero-energy point contributes zero.

Let \(\omega_v(h)=\sup_{|\xi|\le h}\|U_\xi v-v\|\). Minkowski in
the boost probability space then gives
\[
        \sqrt{\nu_v(B)}
              \le\omega_v(h)+\|v\|\sqrt{21\,|B|/(a_*h^2)}.       \tag{5}
\]
It yields absolute continuity using strong continuity, and
a rate if a norm modulus is known. For example a Lipschitz
modulus \(L_v h\) gives
\(\nu_v(B)\le(L_v+\sqrt{21}\|v\|)^2 (|B|/a_*)^{1/2}\)
for \(0<|B|\le a_*\), by taking \(h=(|B|/a_*)^{1/4}\).
The null-set case follows by taking \(h\downarrow0\) in (5).
The Lipschitz premise is additional for arbitrary point plants.

For a fixed boost-averaged vector
\(v_\chi=\int\chi(\xi)U_\xi v\,d\mu_h(\xi)\) with
\(\chi\in L^2(\mu_h)\), Cauchy–Schwarz and (4) give
\[
     \nu_{v_\chi}(B)
         \le \frac{21\|\chi\|_{L^2(\mu_h)}^2\|v\|^2}{a_*h^2}|B|. \tag{6}
\]
Taking \(\chi=1\), \(h\downarrow0\) gives a norm-dense family
of such vectors. This concerns the physical continuum space.
A mixed estimate requires a phase-averaged modulus or a suitable
common attached vector. Using (6) in a native word test also
requires identifying the boost average with its tested
insertions. R106 does not supply that identification as a
quantitative hypothesis.

The qualitative absolute-continuity result has precedent in
[R471a](YM-R471a-marked-transition-concentration.md) and
[Kruse, Proposition 4.7](https://arxiv.org/html/2404.05619v2).
Equations (4)–(6) track the energy set length and vector modulus.

### A finite boost cover of a lower interval

Take \(0<e_0\le b'<a_1<b_1\) with \([a_1,b_1]\subset J\),
and set \(S=\operatorname{arcosh}(b_1/e_0)\) and
\(\ell=\log(b_1/a_1)\). At any joint point with \(E\in[e_0,b']\),
choose the sign of a one-axis rapidity so that the longitudinal
momentum is nonnegative. The boosted energy
\(E\cosh t+|p_\parallel|\sinh t\) reaches \(b_1\) by \(S\).
Its derivative is at most its value, so it stays in
\((a_1,b_1)\) for at least \(\ell\) in rapidity.
A mesh of \([-S,S]\), including endpoints, with gaps smaller
than \(\ell/2\), hits \(J\) for every such joint point.
The joint spectral theorem gives
\[
          \nu_v([e_0,b'])\le\sum_j \nu_{U_{t_j}v}(J).             \tag{7}
\]
Reverse every rapidity sign if using the opposite convention.
The number of terms is independent of regulators and grows at
most logarithmically in \(1/e_0\) for a fixed shell.
This is a quantitative version of the boost argument in R486 §1
in the attached continuum space, without a boost on the finite tori.

## 3. Combining the estimates on the matched return

Fix one compact shell \(J\) away from zero, a larger compact
window \(J'\subset(0,\infty)\) with \(J\subset\operatorname{int}J'\),
and one native word. The common physical slab and delay for
that test are fixed before the return. They may depend on the word.
Suppose the overlap of the high transitions is paid by (1).
For instance take bounded full-period replacements with errors
vanishing in the iterated upper return as the approximation level
grows, and use (3) to bound \(\limsup_P\limsup_{a\to0}\tau_{P,s}\)
by zero. This fixes the approximation level before either limit.
For the R552ak option, align the reference gap \(d=2t\) on the
native grid and apply its reflected approximation to the translated
word at \(t\), then shift the bounded replacement back. Use the
same common slab, enlarged once to contain all fixed supports.
The same-issued-family realization and determining grid in
[YM-R552al](YM-R552al-issued-family.md) are conditional on that
producer's alignment and copied-dependency hypotheses. One should
verify them before using this approximation route. Bounds at
different reference gaps may not be substituted by monotonicity,
since finite thermal difference measures are bilateral.

For a quantitative shell comparison use the assumptions of
[R486 §2](YM-R486-single-shell-physical-band.md).
Let \(\mu_{\rm lat}\) be the finite marked difference measure and
\(\nu\) the matched returned measure at the same reference delay.
Given the common exponential moment and transform discrepancy
\(\epsilon_{\rm ret}\), R486 (14) bounds the error for a taper of
width \(\delta\) by
\(C_\star[(\Omega\delta)^{-1}+\Omega e^{-\sqrt A}]\), where
\(A=\log(2M_\star/\epsilon_{\rm ret})\) and \(\Omega\) is its
frequency scale. Use \(A>1\), clip the intervals to \(J\), and
choose \(\delta<\operatorname{dist}(J,\partial J')\). The qualitative hypotheses in (1)–(3) do not require a rate
for this marked return. The estimate below needs a rate.

Suppose selected low transitions on \(J\) lie in at most \(k\)
intervals of total length \(u\), apart from marked residual mass
\(\eta_{\rm low}\). If the continuum diagonal bound available for
this very word is \(\nu(B)\le D|B|^\alpha\) on \(J'\) with
\(0<\alpha\le1\), taper the interval union to zero outside its
\(\delta\)-neighborhood inside \(J'\). Examples of such bounds
are (5) under a Lipschitz boost modulus and (6) for an identified
boost average. A fixed positive reference delay only decreases
positive-energy band weights. Positivity and R486 (14) give
\[
 \mu_{\rm lat}(J)\le
   \mu_{\rm bad}(J)+\eta_{\rm low}
   +D(u+2k\delta)^\alpha
   +C_\star[(\Omega\delta)^{-1}+\Omega e^{-\sqrt A}].              \tag{8}
\]
For nonempty lists choose \(\delta=(\Omega k^\alpha)^{-1/(1+\alpha)}\)
once it fits in \(J'\). The two taper costs are bounded by a
constant times \((k/\Omega)^{\alpha/(1+\alpha)}\), besides the
\(u^\alpha\) and exponentially small terms. This supplies an
explicit error budget for a growing marked list. It only uses
a bound under the real returned measure for the tested vector.

With qualitative returns, bounded lists and shrinking intervals,
use compactness and absolute continuity as in R471a without
claiming the rate in (8). In both cases a vanishing mass estimate
must cover a determining family on one common returned hierarchy.
Use the fixed-period full-mesh return first, then the outer
returned subsequence, with a fixed separation, matching stencils
and adjoints. If the estimate holds only frequently, the
unboundedly many good outer indices must have arbitrarily fine
common good meshes on this same returned sequence. See R152s §1
for choosing good periods before refinement. To pass to the physical characters, use the open-band
identity of R106 and the actual onto attachments. If every tested
word has zero mass on the same open shell, R486 §1 excludes the
entire lower positive-energy interval by boosts. Equation (7)
quantifies this last implication for identified test vectors.
The oscillation or concentration estimate on the *retained*
low marked transitions is not supplied by (1)–(8).

## 4. A converse bound and a heat-trace control

For one word and a bounded replacement with \(M>0\), suppose the
marked mass is at least \(v_*>0\) on each of
\(k\) disjoint intervals in \(J\), (1) gives a useful converse.
If its high-transition bound is below \(v_*\), each interval
contains a low-low difference. With \(D_\Lambda\) eigenvalues
through \(\Lambda\) counting multiplicity, this forces
\(D_\Lambda(D_\Lambda-1)/2\ge k\).
For \(P-s>t_0>0\), the bound
\(\tau_{P,s}\le Z(t_0)e^{-(P-s-t_0)(\Lambda-b)}\) follows by
summing only the high input energies and \(Z(P)\ge1\).
Since \(Z(t_0)\ge e^{-t_0\Lambda}D_\Lambda\), these observations give
\[
 Z(t_0)\ge
 \min\!\left\{
 e^{-t_0\Lambda}\frac{1+\sqrt{1+8k}}2,\quad
 e^{(P-s-t_0)(\Lambda-b)}\frac{(\sqrt{v_*}-e_M)^2}{M^2}
 \right\},\qquad e_M<\sqrt{v_*}.                                 \tag{9}
\]
Indeed if the second bound fails, the high-transition error is
less than \(v_*\), forcing the first. At finite regulation all
quantities refer to the same transfer.

If a matched continuum word has nonzero nonatomic mass within
the interior of \(J\), choose any fixed \(k\) disjoint open subintervals with
positive mass. The ordered return gives a common positive lower
bound \(v_*\) in them. Assume the native reflected approximation
in §1 so a fixed \(M\) and sufficiently small \(e_M\) can be
chosen before both limits. At fixed \(k\), the second threshold
in (9) grows without bound in the outer period. Then \(k\)
can be made arbitrarily large. Under these inputs this rules out
a bounded ground-normalized trace at a fixed physical \(t_0\)
on the **growing native spatial tori**. This conclusion has
different geometry from a seed at a fixed physical box size.
It also does not preclude a small excited weight at the growing
physical period.

For an explicit obstruction to transferring long-period trace
information to a fixed target time, tensor a host model with
four independent Ising spin-line species, one interacting only
along each coordinate axis. Let \(J_0\)
be mesh steps per physical unit and \(P\) the returned outer
period. Choose the nearest-neighbor line weight so that the
excitation has physical energy \(4\log J_0/P\), at each fixed
\(P\). This is consistent with one constant unequal-neighbor
price \(c>0\) and an issued coupling satisfying
\(\tanh(c\beta/2)=\exp[-4\log J_0/(J_0 P)]\).
If a uniform leading logarithm across periods is desired, use
\(\min(P,(\log J_0)^2)\) in this formula, which equals \(P\)
eventually at fixed period and does not change the first limit.
The spin system preserves local bounded energies, positivity
and axis-permutation symmetry.

Every ordinary host word is unchanged by the independent factor.
At each fixed \(P\) the excited spectator spectrum leaves every fixed
physical energy window. The native ground-normalized heat-trace
factor at time \(P\) is \((1+J_0^{-4})^{(PJ_0)^3}\to1\).
At shorter fixed physical time \(L\), fixed spatial side \(2L\)
and that same coupling, the spectator collision cost is
\[
  (2LJ_0)^3[2\log(1+J_0^{-4L/P})-\log(1+J_0^{-8L/P})].
\]
It diverges at fixed \(P>4L/3\), and the later outer limit cannot
repair it. On the native spatial side itself, time \(P/2\) instead
has the spectator trace factor \((1+J_0^{-2})^{(PJ_0)^3}	o\infty\).
Counts on fixed energy windows and the longer trace can therefore
agree while thermal weight
escapes to infinity at the target time. This is a control on
the inference, with a different law from SU(2) Wilson theory.


## Resume here

Start with a fixed shell away from zero and a determining grid of
native reflected sources. Establish the unmarked same-transfer
bound in (3) and the full-period reflected approximation in (1).
Then use verified low-transition enclosures or the positive moment
tests of [YM-R494](YM-R494-positive-shell-moment-certificates.md)
to bound the residual \(\eta_{\rm low}\). Equation (8) allocates
the errors without replacing either ordered limit by a diagonal.

The independent full-trace route is still available. In that route
the kernel-checked conditional implication
[BoundaryGap.lean](../ledger/evidence/YM-R26/BoundaryGap.lean)
tests the centered step-\(2t\) inequality for every finite native
word combination in the matching chamber. The checked
[November seed wrapper](YM-O10-november-submission.md) and the
paper frequent-seed attachment of
[R152s](YM-R152s-native-witnesses.md) have different period and mesh
hypotheses. Match them before invoking a continuum result. A
verified [R157](YM-R157-signed-wilson-action.md) schedule ending
at \(b\le L J_0\) would already bound the half-period excited trace by
\((425/6796)e^{-P\log 2/(2L)}\) on the allowed geometry with full period \(P\). Multiply it by the fixed doubled-source norm for the
folded test and take the ordered limits. No such schedule follows
from the window bounds above.

For a separate route from a smoothed thermal test back to its
unsmoothed value, see the
[short seam budget](YM-R471c-short-seam-budget.md).
