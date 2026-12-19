# YM-R552ai. A bounded past witness from a local coarse prediction

## Result

For two reflected patches of the actual November stochastic block map,
the error of a bounded fine approximation splits into a signed conditional
covariance and a change of prediction when the opposite patch is revealed.
The final noise needs only an ordinary first absolute moment of the local
prediction at each fixed opening. A one-bond score test controls the error
without an exponential in the number of bonds. Inequality (8) would give
nonzero bounded visibility of a soft component under explicit inputs.
The needed Wilson decay estimates remain open.

## Labels

**Conjectured** for the new paper implications. **Source-claims** for
the issued history, native returns, W5 and the comparisons described
below. No measurements, independent review or Lean run.

## Evidence

### 1. Two patches and one bounded pullback

Adopt the ordinary SU(2) Wilson law, shifted reflection conventions
and separated native returns of R552ac. Write \(F\) for the original
fine field. Take a fixed complex future mark \(g=(1-\tau_t)f\) with
positive margins, retained full stencils and zero finite mean.
The reflected variable \(g_-=\Theta g\) includes conjugation.
Use any fixed finite word combination for which the stated returns
hold, starting for example with the grade-four trace. All estimates
below are first at finite cutoff \(N\) and issued period index \(p\).
Write \(\mathcal L\) for \(\limsup_k\limsup_N\) on one common issued
outer sequence \(p_k\).

Fix an opening level \(i<N\). On the same native downward history
let \(U\) be a fixed finite patch of output bonds at level \(i\)
in the future, and \(V\) its reflected copy, using inverse links
where required. Identify their coordinates by reflection. Include
both endpoints in testing support. Choose them so their full
dependence regions in the fine lattice lie in a fixed physical box
\(B\) strictly in the future and its mirror. Use R552ac (7) with
strict extra margins for rounding. The expansion is bounded by
\(\sum_{j\ge i}(J(j+1)+6)a_j\), tending to zero as \(i\to\infty\).
For instance, a sequence of patches in a fixed inner future box
with a common collar fits for all sufficiently large \(i\) and
periods. At each \(i\), sizes may depend on \(i\), independently
of \(N,p\) once they fit.

Conditional on \(F\), \(U,V\) are independent for this layout.
Indeed generate the frame tags independently by site, predictor
tags independently by bond given the frames, and group noises
independently by bond. Use fresh random seeds at successive levels.
When tracing both patches back, their determining sets of seeds
and sites remain disjoint by the margins. The law including \(F\)
is reflection equivariant by `BlockControl.symmetric` at the aligned
reflection through the origin. Gauge equivariance gives the
corresponding covariance of the observed patches.

Write
\[
 A(U)=\mathbb E[g\mid U],\quad A_-(V)=\mathbb E[g_-\mid V],
 \qquad b(F)=\mathbb E[A(U)\mid F] .
\]
The analogous pullback of \(A_-\) is \(\Theta b\).
Both \(A\) and \(b\) have zero ordinary mean. They are invariant
under the appropriate gauge transformations by equivariance and
invariance of \(g\). On observed endpoints gauge values lift to
the finer sites by prescribing them on the embedded grid. Gauge
averaging or the canonical density formulas give invariant versions.
In particular \(b\) is an admissible fine local mark up to scaling.

Set \(\rho=\beta(N,p,i+1)\,\mathrm{kernel.penalty}\) and let
\(\rho_i^*\) be the uniform upper bound from `Conv.band` at that
fixed level. Every last-step bond noise has density proportional
to \(\exp(\rho\tau(uP^{-1}))\), with \(P\) its prediction and
\(\tau=\operatorname{ReTr}/2\). At a fixed \(u\) the ratio
between any two prediction densities is at most \(e^{2\rho}\).
Thus the density of \(U\mid F\) is at most \(e^{2\rho |U|}\)
times that of \(U\) after mixing, where \(|U|\) counts bonds.
In particular
\[
        \|b\|_\infty\le e^{2\rho |U|}\mathbb E|A(U)|.             \tag{1}
\]
The analogous statements hold on the other side. Denominators
are positive since the noises are positive. No inverse bound on
a whole-volume density is used. At a **fixed** \(i\) even a large
finite constant in (1) is acceptable. For a single mark on aligned
nodes the required \(\mathbb E|A|\) is exactly the marginal norm
in R552ac (6) with the observation on the **same** side as the
mark. This is a different quantity from the earlier opposite-side
pairing.

### 2. Exact reflected error

Use \(\operatorname{Cov}(X,Y\mid\cdot)\) bilinearly and let
\[
 \Delta_+=\mathbb E[g\mid U,V]-A(U),\qquad
 \Delta_-=\mathbb E[g_-\mid U,V]-A_-(V).
\]
The finite reflection seminorm satisfies
\[
 \begin{aligned}
 0\le\|g-b\|_{\rm ref}^2
 &=\mathbb E[(g_--A_-)(g-A)]\\
 &=\mathbb E\operatorname{Cov}(g_-,g\mid U,V)
                        +\mathbb E[\Delta_-\Delta_+]\\
 &\le |\mathbb E\operatorname{Cov}(g_-,g\mid U,V)|
                             +\mathbb E|\Delta_+|^2.             \tag{2}
 \end{aligned}
\]
The first equality uses conditional independence of the two seed
sets for the product of approximants. The next one uses the same
joint conditional law for both marks. The inequality uses reflection
symmetry of the distribution for equal mean squares. Reflection
positivity is required only on the original fine lattice. Neither
summand in the identity is assumed positive under the conditioning.
The first term uses the joint insertion, not a product of two
separately pushed densities.

The second term is necessary. For example, take a fair sign \(Z\),
let \(g=g_-=Z\), observe \(U=Z\) flipped with independent probability
\(e\in(0,1/2)\), and \(V\) an independent such observation given \(Z\).
Set \(a=1-2e\). Then \(b=a^2 Z\) and the squared residual is
\((1-a^2)^2\). On equal observations the joint conditional mean is
\(2aU/(1+a^2)\), and on opposite observations it is zero. Thus
the mean conditional covariance is
\((1-a^2)/(1+a^2)\) and the signed correction is
\(-a^4(1-a^2)/(1+a^2)\). This checks the possible negative sign and
shows why a prediction on both halves cannot simply be used as a
local future observable.

### 3. A test using one output bond at a time

For a list \(W=(w_1,\ldots,w_l)\) of distinct observed last
output bonds and a disjoint initially observed set \(Z\), define
\(\mathcal F_j=\sigma(Z,w_1,\ldots,w_j)\). Use actual positive
bond orientations. Let \(P_j\) be the corresponding last prediction
including its tags. For a unit quaternion imaginary basis
\(X_1,X_2,X_3\), set
\[
 S_{j,a}=\rho\,\tau(X_a w_j P_j^{-1}),\qquad
 c_j=\left(\sum_{a=1}^3
        |\operatorname{Cov}(g,S_{j,a}\mid\mathcal F_j)|^2
                   \right)^{1/2}.                               \tag{3}
\]
The order of the reveals is arbitrary but fixed before conditioning.
The scores retain the finest mark and the actual posterior of the
history and its tags. One may also use conditional expectations of
the score given all finer fields and the observed bonds, since
\(g\) is a function of \(F\).

Write \(G_j=\mathbb E[g\mid\mathcal F_j]\). At fixed previous
observations the density of the new bond is a mixture of the
noise laws. Conditional on hidden fields and tags, its dependence
on that bond is just its own noise factor. Differentiate the
ratio for \(G_j\) along \(w_j\mapsto\exp(sX_a)w_j\).
Differentiation of the normalization subtracts the conditional
score mean, so the gradient norm equals \(c_j\). This differentiation
is legitimate at fixed regulator by the bounded mark and bounded
derivatives of the strictly positive noise on the compact group.
Unrevealed output bonds have been integrated out. There is no
differentiation of the hidden tag decisions.

Here are explicit bounds under the conditional measure \(\nu\)
of the revealed bond. Its maximum and minimum Haar densities have
ratio at most \(e^{2\rho}\). Under Haar, compare the values of a
smooth function at \(u\) and \(v u\) for independent Haar \(u,v\).
Join the two by left translation along the shortest logarithm of
\(v\), length at most \(\pi\). Integrate the gradient along the path
and use Haar invariance at each intermediate time. Jensen gives
mean absolute deviation at most \(\pi\int|\nabla h|\) and the
pair formula for variance gives at most
\((\pi^2/2)\int|\nabla h|^2\). For \(\nu\) compare to the Haar
mean as a trial constant, costing at most two in the first moment
and one in the variance. Thus
\[
 \begin{aligned}
 \mathbb E|G_l-G_0|
    &\le 2\pi e^{2\rho}\sum_{j=1}^l\mathbb E c_j,\\
 \mathbb E|G_l-G_0|^2
    &\le (\pi^2/2)e^{2\rho}\sum_{j=1}^l\mathbb E c_j^2.          \tag{4}
 \end{aligned}
\]
Use the triangle inequality in the first line and orthogonality
of the conditional expectation increments in the second. The cost
\(e^{2\rho}\) occurs once in each bound, irrespective of list length.

Apply the first line with \(Z=\varnothing,W=U\) for a sufficient
bound on \(\mathbb E|A|\), and the second with \(Z=U,W=V\) for
\(\mathbb E|\Delta_+|^2\). These are different posterior problems.
In particular the latter asks for a response to **remote** bonds
only after conditioning on the local patch. The former needs
boundedness, without any smallness, at each fixed opening. If
desired the actual sum of squared martingale increments can replace
its score bound without the one-bond comparison factor.

### 4. Visibility with a quantitative lower bound

Define the two costs at fixed opening
\[
 \begin{split}
 K_i&=1+e^{2\rho_i^*|U|}\mathcal L\,\mathbb E|A|,\\
 E_i&=\mathcal L\left(
     |\mathbb E\operatorname{Cov}(g_-,g\mid U,V)|
                   +\mathbb E|\Delta_+|^2\right).
                                                               \tag{5}
 \end{split}
\]
One can replace the second cost by the upper return of the exact
left side of (2), retaining any favorable cancellations. Equations
(1)–(4) are sufficient tests that do not involve an assumed energy
band. For example, if the conditional covariance average in absolute
value tends to zero with \(i\), and the remote sum of squared scores
after both returns is \(o(e^{-2\rho_i^*})\), then \(E_i\to0\).
With \(O(a_i^{-4})\) observed links it suffices that each remote
root-mean-square covariance norm after the returns be uniformly
\(o(a_i^2 e^{-\rho_i^*})\). The dependence on the noise precision
matters even though the patch volume is absent from the exponent.

Use \(v\) for the returned OS vector of \(g\) and
\(X=e^{-tH_{\rm OS}}\). For fixed complex polynomial \(P\), put
\[
 T_B(P)=\mathcal L\,
      \|\mathbb E[P(\tau_t)g\mid F|_{\Theta B}]\|_1,               \tag{6}
\]
as in R552ac. For \(K_i<\infty\), duality and reflection
Cauchy–Schwarz give
\[
 |\langle v,P(X)v\rangle|
      \le K_i T_B(P)+\sqrt{E_i}\,\|P(X)v\|.                       \tag{7}
\]
Indeed split the left mark \(g=b+(g-b)\) before taking returns.
The bounded piece pairs against the marginal (6). The residual
uses (2), with the other factor the **signed** reflected norm of
the translated fine word, which has the prescribed return. For
each polynomial all terms fit eventually in the outer period.
R552ac bounds the marginal by the returned norm and gives
continuity under polynomial approximation. This reasoning requires
no convergence of \(b\) or \(A\) in a common probability space.

Take a continuous nonnegative \(\varphi\) compactly supported in
\((q,1)\) for some \(0<q<1\). Uniform polynomial approximation on
\([0,1]\) **after** the returns gives
\[
  T_B(\varphi)\ \ge\
  \frac{\langle v,\varphi(X)v\rangle-
                        \sqrt{E_i}\|\varphi(X)v\|}{K_i}.          \tag{8}
\]
Thus for a nonzero soft component, choose such a function with
strictly positive expectation. Any one opening with finite \(K_i\)
and \(E_i<\langle v,\varphi(X)v\rangle^2/\|\varphi(X)v\|^2\)
certifies positive visibility. A sequence with \(E_i\to0\) and
each \(K_i<\infty\) suffices without a growth bound in \(i\).
One fixes a successful \(i\) before using the polynomial limit.
The physical box need not grow with polynomial degree.

Under W5 at its proposed \(q\), R552ac (4) makes the left side zero.
In fact, whenever all such marginals vanish, (8) implies
\[
          \|{\bf1}_{(q,1)}(X)v\|^2\le E_i                         \tag{9}
\]
for every finite-cost opening, by bounded continuous compactly
supported approximations tending to that indicator and spectral
dominated convergence. Equivalently, if a soft mass \(w>0\) exists
and W5 holds, at every opening with \(K_i<\infty\) the signed
conditional residual must pay at least \(w\). This gives a necessary
failure alternative even when the score test is too expensive.
The vector \(v\) is filtered, killing the fixed space. The assertion
extends to an energy exclusion only with the required determining
family and a common rate.

### 5. Why compact good-chart costs alone do not close (5)

LEM8j Sections 1–2 treat a **factor-two projected** map in tree
gauge with fixed coarse links. The physical variations used for
its convexity live inside that constrained chart. LEM8k Section 1
bounds covariances by \(2e^{-a d}\) times the product of standard
deviations in a convex comparison fiber. Its Sections 4–5 charge
the unmodified-law frozen information with a local oscillation
defect, at one step. LEM8t Sections 1–2 give a negative Hessian
direction for the ordinary physical Wilson action at small stationary
magnetic curvature. That direction need not preserve the projected
links. It blocks a direct inference of global convexity from small
plaquette angles and does not invalidate the constrained comparison.

In (2)–(4) conditioning is on a **partial noisy output** of the
native tower. Even if an analogous chart comparison were proved
for the whole conditioned history, one must still include covariance
of the conditional means over the frozen data. For example, if
\(\mathcal J\) is that extra information, the covariance in (2)
splits into
\[
 \mathbb E[\operatorname{Cov}(g_-,g\mid U,V,\mathcal J)\mid U,V]
 +\operatorname{Cov}\big(\mathbb E[g_-\mid U,V,\mathcal J],
                  \mathbb E[g\mid U,V,\mathcal J]\mid U,V\big).
\]
The same split applies for each bond score. A bound on the first
piece leaves the second. R552ae also shows why a cost growing with
the ordinary variance of the point difference needs quantitative
suppression before the cutoff return. Neither a physical separation
at fixed \(i\) in coarse sites nor a vanishing bare probability by
itself supplies that suppression. A measured failure of the
sufficient upper bound in (4) would leave the signed identity in
(2) undecided.

### 6. Source checks

Use R552ac Sections 1–4, R552ae, and the comparisons to LEM8j,
LEM8k and LEM8t at the review pins on local item 13. In the
following commands `S` is `OpenAI-YM-20261104`.

```sh
V=c1bb5a5566b2bad9d593980d470439f815895317
git show d33986234:$FAC|sed -n '121,154p;232,252p'
git -C "$S" show "$V:lean/YM/RG/History.lean"|cat -n|sed -n '111,119p'
git -C "$S" show "$V:lean/YM/RG/History.lean"|cat -n|sed -n '204,210p'
git -C "$S" show "$V:lean/YM/RG/Block.lean"|cat -n|sed -n '42,49p;63,68p'
git -C "$S" show "$V:lean/YM/RG/Block.lean"|cat -n|sed -n '118,134p;143,159p'
git -C "$S" show "$V:lean/YM/Extra/MULTISOURCE_TRAJECTORIES/Localization.lean"|head -13
git -C "$S" show "$V:lean/YM/Extra/MULTISOURCE_BOUNDS/Trajectory.lean"|head -27
git -C "$S" show "$V:lean/YM/Extra/MULTISOURCE_BOUNDS/Application.lean"|head -19
git -C "$S" show "$V:lean/YM/Extra/MULTISOURCE_BOUNDS/Application.lean"|cat -n|sed -n '72,132p'
```

Here `FAC` denotes the notes path `YM-R552ac-native-local.md`
relative to the mathphysics root, including its directory.
History lines 111–119 and 209 give the symmetries and coupling
band. Block lines 44–49, 63–67, 118–131 and 143–158 specify
the tag factorization, noise and normalization. The additional
source headers distinguish the exact localization identity from
quantitative control of signed pieces. Application lines 81–128
use a specified copied layout, including the `Offer` hypothesis.
I have not deduced a bound on the conditional covariance with
arbitrary partially revealed patch observations from that interface.

## Not done / not checked

**GAP:** The same-side marginal bound at fixed opening and the
decrease of the reflected defect on a sequence of openings are
unproved for Wilson. No claim that the score bounds are necessary.
No inference from the trace alone to a determining family, or
from a bounded family at one regulator to a returned spectrum.

## Resume here

Audit (2) with the shared stochastic history, the one-bond
conditioning in (4), and the order of projections in (7)–(9).
Try to control the local first absolute moment in (1) via the
one-source density after integrating exterior bonds. Separately
seek a two-source signed estimate for (2) that avoids using a
raw point variance at the final opening.
