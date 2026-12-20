# YM-CM10. Defective averaged split with a stochastic interior block map

## Result and claim boundary

Hexagon v7 Theorem 114 uses the deterministic
straight-path map \(c\), the set of touched coarse paths
and the fine exterior sigma-field specified in
main.tex:8530--8567. Its split proof is at
8955--9020. The averaged (X) simplification of AX1
and the defective split and local weak inequality
of W5 rely on that projection identity.

There is a useful variant for the **actual stochastic
native step** of the November Run. It uses an
arbitrary interior coarse update set, rather than the
entire set touched by the fine cube. Conditioning on
the coarse exterior of that smaller target can only
reduce the fine Dirichlet form, which has the required
direction for a lower estimate. The resulting averaged
(X) admits a local oscillation defect directly from
a conditional collar TV estimate. A collar that is
large in native lattice units but small physically
allows the geometric cost to approach one.

The statement is a paper deduction. CM7--CM9 and
LEM8za supply parts of the conditional comparison
route identified below. The comparison of the actual
signed-gas law to a positive local trial, the fiber
variance inequality, and localization or almost
orthogonality of the cross term remain separate.
This packet does not assert the Hexagon deterministic
straight-path split at weak coupling, or the physical
mass-gap estimate.

## 1. Define the joint-law projections

Let \((U,V)\) have the true joint law of two
successive native fields of the same issued Run;
\(U=Y_{k+1}\) is fine and \(V=Y_k\) is coarse.
Their marginals are denoted \(\mu\) and \(\nu\).
This construction needs no inverse stochastic map.
The native seed and tag law has been integrated to
this actual joint law. Fine cube \(C_x\) has side
\(n'\) in fine units, and we write \(U_{\rm out(x)}\)
for all fine links excluded from its resampling
set. Use either the source links-touching-cube
convention throughout, or fix the base-site
convention throughout with explicit margins.
Choose any coarse link set \(T_x\) and let
\[
 \mathcal F_x=\sigma(U_{\rm out(x)},V_{T_x^c}),\qquad
 \mathcal H_x=\mathcal F_x\vee\sigma(V)
                  =\sigma(U_{\rm out(x)},V),\qquad
 Q=\Pi_{\sigma(V)} .
\]
All projections in this section act in the same
joint law. For physical \(f=f(U)\) the ordinary
fine form is
\[
 E=n'^{-4}\sum_x
                  \mathbb E\operatorname{Var}(f\mid U_{\rm out(x)}).
\]
Nested conditioning gives the exact direction
\[
 E\ge E_{\mathcal F}:=n'^{-4}\sum_x
                          \mathbb E\operatorname{Var}(f\mid\mathcal F_x).
                                                               \tag{1}
\]
The inequality needs no conditional independence
of coarse observations and fine updates. In
particular \(T_x\) can be strictly smaller than
the set of coarse observation patches meeting
the fine cube. Including more observations in
\(\mathcal F_x\) helps (1), which is a lower bound.
For the native random maps this is different
from assuming the coarse exterior is a function
of the fine exterior alone.

Set \(F(V)=\mathbb E[f(U)\mid V]\), \(k=f-F\),
\(a=\|k\|_2^2=\mathbb E\operatorname{Var}(f\mid V)\).
Gauge covariance of the actual joint law and the
fine root action implies that \(F\) is coarse
gauge invariant for gauge-invariant \(f\). Thus
the projection construction takes bounded
invariant functions at one level to bounded
invariant functions at the next level.

Write \(P_T^\nu\) for coarse conditional
expectation given all links outside \(T\), and
define
\[
 \begin{split}
  g_x&=F-P^\nu_{T_x}F,\qquad
  u_x=\Pi_{\mathcal F_x}g_x,\qquad
  w_x=(I-Q)u_x,\qquad W=\sum_x w_x,\\
  S&=n'^{-4}\sum_x\|g_x\|_2^2,\qquad
  U_X=n'^{-4}\sum_x\|u_x\|_2^2,\qquad
  \Phi=n'^{-4}\sum_x
              \mathbb E\operatorname{Var}(f\mid\mathcal H_x).
 \end{split}
\]
The coarse exterior component
\(P^\nu_{T_x}F\) is \(\mathcal F_x\)-measurable
by definition. Consequently the orthogonality
calculation in Theorem 114 applies unchanged.
Explicitly, with \(g=F\) in the joint law,
\[
 \begin{split}
 \|f-\Pi_{\mathcal F_x}f\|^2
  &=\|g-\Pi_{\mathcal F_x}g\|^2
      +\|k-\Pi_{\mathcal F_x}k\|^2
      -2\Re\langle\Pi_{\mathcal F_x}g,k\rangle,\\
 \|g-\Pi_{\mathcal F_x}g\|^2&=\|g_x\|^2-\|u_x\|^2,\\
 \|k-\Pi_{\mathcal F_x}k\|^2
      &\ge\|f-\Pi_{\mathcal H_x}f\|^2,\qquad
 \langle\Pi_{\mathcal F_x}g,k\rangle=\langle w_x,k\rangle .
 \end{split}
\]
Here \(g\) is \(\mathcal H_x\)-measurable and
\(k\perp L^2(\sigma(V))\). Summing and using (1),
\[
       E\ge S-U_X+\Phi-2n'^{-4}\Re\langle W,k\rangle.           \tag{2}
\]
The fiber form is now the actual posterior cube
resampling of the fine links given \(V\) and the
fine exterior. It is a soft conditional
likelihood, distinct from the exact hard
straight-path fibers in Hexagon. CM7 applies to
good relative charts of this native conditional
law, subject to its trial comparison premises.

## 2. Interior geometry with exact coarse count

Let the blocking factor be the actual integer
\(L=a_k/a_{k+1}\), and the fitting torus side at
the fine level be \(L\) times the coarse side.
Use a coarse cube of side \(n\) and an integer
coarse collar width \(d\). For every coarse cube
base \(y\) and every \(w\in\{0,\ldots,L-1\}^4\)
define the fine cube base
\[
                 x=Ly-Ld\,\mathbf1-w .
\]
This runs bijectively over all fine cube bases:
modulo \(L\) the offset determines \(w\), then
\(y\). Let \(T_x\) be the coarse cube resampling
set \(T_y\) of side \(n\), independent of \(w\).
Choose
\[
                           n'\ge L(n+2d+2).                   \tag{3}
\]
The embedded coarse cube, with the \(O(1)\)
endpoint margin for the links-touching convention,
lies inside the fine cube with distance at least
\(L(d-O(1))\) to its exterior. If the target
prediction patches read an extra \(J+O(1)\)
coarse layers, use \(d\) large relative to \(J\)
and count only the remaining collar. This
does not alter the exact count.

Let \(e=n^{-4}\sum_y\|F-P_{T_y}^\nu F\|^2\)
be the ordinary coarse block form. The bijection
gives the literal identity
\[
                       S=(Ln/n')^4 e .                        \tag{4}
\]
Thus a small interior collar costs the same
explicit scale factor as in the source split,
without needing the full touched-set count
or a boundary layer variance estimate for the
smaller \(T_x\).

A possible schedule takes \(n'=L(n+2d+2)\),
in which case the physical side increases
by \(2(d+1)a_k\). For \(d_k=a_k^{-o(1)}\)
these additions are summable over a native
tower whose ratios are all at least three.
Starting with a positive physical side,
all cube sides stay between finite fixed
positive physical bounds. The product of
geometric factors \((n'/(Ln))^4\) is
bounded, by telescoping physical cube
side ratios. This only addresses the
geometric overhead, not the remaining
energy-split constants.

## 3. Mean collar TV gives a local weak averaged (X)

For each \(x\) define the actual conditional
TV error
\[
 \Delta_x=
  {\rm TV}\big(
    \mathcal L(V_{T_x}\mid U_{\rm out(x)},V_{T_x^c}),
    \mathcal L(V_{T_x}\mid V_{T_x^c})\big).
                                                               \tag{5}
\]
Here TV is the supremum of event probability
differences, so it also bounds the mean
difference of a function of oscillation one.
For bounded \(F\), let
\(o_{T_x}(F)\) be its coordinate oscillation
varying only \(V_{T_x}\); a Borel bounded
version suffices (the actual positive finite
marginal can also be used to take essential
versions). Then pointwise
\[
                     |u_x|\le\Delta_x o_{T_x}(F).              \tag{6}
\]
Indeed \(u_x\) is exactly the difference of
the two conditional means of \(F\) in (5),
holding their common \(V_{T_x^c}\) fixed.
Suppose
\(\sup_x\mathbb E\Delta_x\le \epsilon_X\)
on the specified fitting regulator and
geometries. Since \(0\le\Delta_x\le1\),
\[
 U_X\le\epsilon_X (Ln/n')^4 J_n(F),\qquad
 J_n(F)=n^{-4}\sum_y o_{T_y}(F)^2 .                            \tag{7}
\]
No normalized maximal-correlation estimate
on every fiber enters this deduction. The
defect is already a **local coarse
oscillation charge**, rather than the
volume times the global oscillation of \(F\).
This is the exact weak averaged (X) input
for (2).

A strong all-function alternative to (5)
would bound the projection of a centered
coarse \(g_x\) in \(L^2\) conditional on the
coarse exterior. The existing local TV
event reveal gives only (7) for bounded
functions. Even a rare exceptional
conditioning can support an arbitrary
normalized \(L^2\) function, so TV small
in the average alone cannot certify the
original strong averaged constant.
This distinction is the reason to use
W5's defective route.

## 4. What the native conditional screening can pay

CM7 at a666f26d9 gives a uniform conditional
Hessian on the good convex domain for the
local retained regular action and actual
native observation factors, with fixed good
exterior shell values. CM8 at 8bb98b631
gives the resulting all-indicator TV change
under remote good fine pins. With (1)--(2)
there, the rate is at least
\(\mu=c/(\log\widehat\beta_k)^{23}\);
at a tile buffer of side \(\ell\) in coarse
units and corresponding fine read radius,
the deterministic TV diameter of the core
conditional can be bounded by a polynomial
prefactor times \(e^{-c\mu L\ell}\).
Common pinned coordinates and common
product-good restrictions as in LEM8za
are admissible in this comparison, since
they only fix coordinates or retain
the original product domain.

CM9 at da2708aae gives augmented-law joint
bad-witness tails of exponent
\(\zeta=P^{1-o(1)}\), including both the
native fine curvature and the observed
noise. All-tag deterministic geometry
supplies the relative fine chart and
the coarse curvature needed in the test
windows. For deterministic candidate paths
of bad tiles these joint tails survive
completion of each exact conditional
replica, as in Section 5 of CM9 and the
marked-path proof of LEM8za. No uniform
posterior probability of a good window
given arbitrary pins is needed.

The conditional mean TV of (5) can be
expressed as conditional collar screening
with target the unknown coarse field
\(V_{T_x}\), common observation
\(V_{T_x^c}\), and one additional
observable \(D=U_{\rm out(x)}\).
LEM8za's comparison construction is
stated for partially observed native
hidden laws and far observation variables.
For this application its target needs
the following explicit extension: allow
\(D\) to be a specified set of far hidden
fine coordinates rather than only far
coarse observations. In a genuinely
finite-range augmented factorization
there is no geometric obstruction to
this extension. Condition on all of \(D\)
in the first law, and in the second law
only on the common coarse exterior.
Integrating the actual marginal of the
common coarse exterior and actual first
law's \(D\) restores the ordinary
augmented joint law in each completed
replica. A revealed separator in the
observed collar disconnects the unknown
coarse target from those far fine
coordinates just as it does from far
observations. Every \(D\)-constraint
must be on the exterior side of every
tested large good window in the reveal
construction. The final separator must
also include the complete fine and tag
read buffers of the finite-range
factorization. Under these conditions
the path argument of LEM8za has the
same event and probability inputs.
This is a proposed scope extension of
that reduction, which needs to be
checked in the complete reveal coupling.

One must also check thinner collars
than the displayed fixed-fraction
collar in LEM8za. In its path count
the number of starting blocks is
polynomial in \(1+n/\ell\), and a
connecting bad/failure path across a
collar of width \(d\) has length at
least \(c\,d/\ell\), provided the
interaction-range and tile-neighborhood
expansions are fixed multiples of
\(\ell\). Thus the same bound, if
those geometric margins are verified,
has the form
\[
 \epsilon_X \le C\epsilon_{\rm cmp}
    + C(1+n/\ell)^4
          \exp[-c\min(\zeta,\log(1/\epsilon_c))d/\ell].
                                                               \tag{8}
\]
Here \(\epsilon_c\) is the good-window
conditional TV diameter, and
\(\epsilon_{\rm cmp}\) pays a single
joint comparison to the ordinary
augmented law on the full tested
window. The exact actual signed gas
does not have a known finite-range
positive conditional factorization;
\(\epsilon_{\rm cmp}\) cannot be
omitted without a direct actual-law
argument. A small specific entropy
does not automatically imply the
needed whole-window TV approximation
or substitute conditional version.

For example, if the full retained
range fits the tile, one can choose
\(\log\ell=P^{1/3}\) up to a bounded
factor, \(d=\lceil \ell\,\widehat\beta_k^2\rceil\),
and \(n\asymp 1/a_k\). Then
\(d=a_k^{-o(1)}\), \(d/n\to0\),
\(\log(n/\ell)=O(\widehat\beta_k)\),
and the exponential term in (8)
beats every fixed inverse mesh power.
Indeed \(\zeta\ge P^{1-o(1)}\) and the
conditional rate times \(\ell\) from
CM8 dominates such powers of \(P\).
The total witness count per enlarged
tile has logarithm \(O(P^{1/3})\), as
required by CM9. This is a compatible
choice of scale rates, conditional on
the two remaining comparison/reveal
requirements of (8); it is not a
proof of the complete actual-law
collar estimate.

## 5. Cross term, fiber form and tower limitation

To use (2), one still needs a fiber
variance estimate comparing \(a\)
to \(\Phi\), including any defective
local charge. CM7--CM8 only give
convex posterior results on good product
windows with all margins controlled.
Uniform all-function Poincare on the
whole actual conditional fiber, or a
weak version with a local oscillation
charge, does not follow from a small
one-window failure probability. LEM8g's
resampling proof addresses globally
uniformly convex product fibers, hence
could be applied to an admitted all-good
product conditional law. It does not
give the probability or defect
comparison needed for the actual one.

For the cross term an elementary
finite-support bound is available. If
only \(N_*\) values of \(x\) have
\(g_x\ne0\), then
\[
             \|W\|^2/n'^8
                    \le (N_*/n'^4) U_X .                      \tag{9}
\]
This is Cauchy--Schwarz and
\(\|(I-Q)u_x\|\le\|u_x\|\).
For \(F\) supported on a coarse box of
side \(h\), at most \(O(L^4(n+h+1)^4)\)
fine translated cubes touch its
support, so \(N_*/n'^4\) is at most
a physical support-volume factor.
Combining (7)--(9) then gives the desired
type of small local defect for the cross
term on a specified bounded local
conditional mean, without a separate
strong (D).

However \(F=\mathbb E[f(U)\mid V]\)
for a local \(f\) may have global
dependence on the entire coarse field.
There is no justification for
substituting the support of \(f\)
for that of its conditional mean.
One needs either a separate uniform
localization of the latter and a
control of its oscillation charges,
a direct almost-orthogonality
estimate, or an actual finite-window
version with boundary terms paid.
Applying (9) with every torus cube
would give an uncontrolled volume
factor under the returned limits.
The local weak tower discussion of
W5 retains this same obstacle. The
stochastic split (2) and (7) supply a
different way of paying its averaged
(X) component, conditional on (8),
while respecting that remaining
limitation.

## Review targets

Check the conditioning direction
in (1) and the exact projection
calculation (2); the aligned interior
cube count with endpoint margins
in (3)--(4); the oscillation/TV
normalization in (6)--(7); and the
proposed extension of LEM8za to a
far hidden-coordinate conditioning
and thin collar before relying on
(8). Preserve the separate fiber
and coarse conditional-mean locality
questions. No numerical run or
continuum gap assertion.
