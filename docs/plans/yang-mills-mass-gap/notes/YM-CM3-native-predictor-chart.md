# YM-CM3. Deterministic native predictor estimates in a curvature chart

## Status and result

This is a paper derivation for the exact November SU(2) kernel used in
CM1/CM2, with source pin
`c1bb5a5566b2bad9d593980d470439f815895317`. It applies to every
admissible frame and predictor tag, including the fallback branches,
without assumptions on the input law. A uniform bound for minimizing
frames uses the quaternion representation and complete pair cost of
the actual algorithm. A small chart in which all tags become dummy
uniform tags has an analytic predictor and explicit derivative bounds.
The local likelihood comparison after summing the tags remains valid
even across eligibility changes. No numerical measurement, Lean replay,
or independent-family review has been carried out. The statistical
conditional-reset and covariance estimates remain open.

## 1. Rooted frames and the elementary holonomy bound

For any native StepData write \(L\) for its odd integer block ratio,
\(J\) for its patch order and \(r=(J+3)L\) for the fine patch
radius (`RG/Patch.lean:22–49`). In each endpoint-centered
box write \(A_u\) for the canonical transport from its center to
the patch point \(u\) in one fixed axis order, and \(T_{uv,\ell}\)
for the source route between patch points \(u,v\) in axis order
\(\ell\). Write \(\delta\) for the maximum chord of internal
plaquettes, using the fundamental SU(2) chord of
`Gauge/MatrixGroup.lean:115–145`. With normalized
Hilbert–Schmidt distance, this chord between two group elements is
the ordinary Euclidean distance between their corresponding unit
quaternions. It is invariant under common left and right group
multiplication.

As in CM2 §4, each loop
\(E_{uv,\ell}=A_uT_{uv,\ell}A_v^{-1}\) has route length at most
\(16r\). There is a reduction by at most \(128r^2\) adjacent
different-axis plaquette swaps followed by opposite-step
cancellations. All intermediate routes stay in the patch box:
sorting does not change the internal step order of any one
coordinate, so no intermediate coordinate prefix escapes the
range of the original coordinate. Thus
\[
                  |E_{uv,\ell}-1|\le \Delta,\qquad
                     \Delta=128r^2\delta .                      \tag{1}
\]
The underlying paths are exactly the axial and via definitions
in `RG/Patch.lean:96–100`. The convention includes routes
traversing negative coordinate directions and their inverses.

On the fallback branch, line 149 of that file gives
\(h_u=T_{b0,\ell}^{-1}T_{bu,\ell}\) for the chosen axial root
\(b\) and order \(\ell\). Comparing the center-to-\(b\)-to-\(u\)
route with \(A_u\) uses the same bound on triangle length and
the same swap argument, so
\[
                        |h_u A_u^{-1}-1|\le\Delta.              \tag{2}
\]
It holds for every axial tag, including every allowed eligible tag.

## 2. A sharper bound for the minimizing frame

For the selected minimizing frame, write
\[
              h_u=g_u A_u,\qquad g_0=1.
\]
The score defined in `RG/Patch.lean:106–116` is the uniformly
averaged price over all ordered patch pairs and all axis orders.
For SU(2), \(\mathrm{price}(W)=1-\Re W=|W-1|^2/2\).
Consequently the score in the \(g\) variables is
\[
 \frac12\,\mathop{\mathrm{avg}}_{u,v,\ell}
                    |g_u E_{uv,\ell}-g_v|^2 .
\]
Using \(g_u=1\) as competitor bounds the minimum by
\(\Delta^2/2\). For any minimizing tuple, the triangle inequality
in the averaged squared norm and (1) give
\[
 \big(\mathop{\mathrm{avg}}_{u,v}|g_u-g_v|^2\big)^{1/2}
   \le
   \big(\mathop{\mathrm{avg}}_{u,v,\ell}
                      |g_uE_{uv,\ell}-g_v|^2\big)^{1/2}
     +\Delta
   \le 2\Delta.
\]
If \(M\) denotes the patch number of sites and
\(\bar g=M^{-1}\sum_u g_u\), the left squared average is
\(2(1-|\bar g|^2)\). Thus
\[
                         |\bar g|^2\ge 1-2\Delta^2.              \tag{3}
\]

The anchored minimum minimizes also among unanchored tuples:
a common left multiplication to anchor the center conjugates
every via product and preserves its price. We may therefore
optimize any one site with all others fixed. Let \(O\) be the
number of axis orders. The objective to maximize in \(g_u\)
is its real Euclidean scalar product with
\[
 W_u=\frac1{2O}\sum_{v\ne u,\ell}
                  (g_v E_{uv,\ell}^{-1}+g_v E_{vu,\ell})
       =M\bar g-g_u+\varepsilon_u,\qquad
 |\varepsilon_u|\le (M-1)\Delta.                                \tag{4}
\]
Indeed the two ordered pair contributions are
\(\Re(g_uE_{uv,\ell}g_v^{-1})\) and
\(\Re(g_vE_{vu,\ell}g_u^{-1})\); the self-pair terms are
constant under changing \(g_u\).
Quaternion right-multiplication by a unit quaternion is
orthogonal and these contributions give precisely the real
linear objective in (4). At the minimum, if \(W_u\ne0\),
\(g_u=W_u/|W_u|\); if \(W_u=0\), the implication
\(W_u+g_u=(|W_u|+1)g_u\) still holds. In either case
\(M\bar g+\varepsilon_u\) is a positive multiple of \(g_u\).

For \(\Delta\le2/5\), (3) gives
\(|\bar g|\ge\sqrt{17}/5>0\). The elementary normalized-vector
comparison
\[
 \left|\frac{a+b}{|a+b|}-\frac{a}{|a|}\right|
       \le 2|b|/|a|
\]
gives \(|g_u-\bar g/|\bar g||\le 2\Delta/|\bar g|\).
Use this also at the center where \(g_0=1\), yielding
\[
 |g_u-1|\le 4\Delta/|\bar g|
              \le (20/\sqrt{17})\Delta <5\Delta.
\]
For \(\Delta>2/5\), the elementary unit-quaternion distance
bound \(2\le5\Delta\) gives the same conclusion. Therefore
\[
       \boxed{\quad |h_u A_u^{-1}-1|\le5\Delta
                           \quad\text{on both branches.}\quad}  \tag{5}
\]
The estimate has no factor growing with the number of patch
points beyond the geometric \(\Delta\) in (1). It holds for
every minimizing frame even without using its uniqueness,
and hence for the exact selected minimizer when the source
branch test chooses it.

## 3. Compare each connector to the straight coarse root bond

Fix a positive coarse bond \(e=(x,a)\), write \(x'\) for its
other endpoint, and \(P_e^0(U)\) for the straight \(L\)-step
root transport between the two embedded coarse sites. In a
coarse block tree gauge this is simply the corresponding coarse
root-path variable. It can be compared in any common input
gauge, since all predictions and \(P_e^0\) transform at the
same two roots. Denote by \(\delta_e\) the largest chord of
plaquettes in the union of the two endpoint patches, and put
\[
       \Delta_e=128r^2\delta_e,\qquad
       \Gamma_e=10\Delta_e+4rL\delta_e.
\]
For a fixed patch point \(u\), the actual connector
(`RG/Block.lean:31–37`) is
\(Y_e(u)=h_x(u)T^L_{\mathrm{embed}\,x+u,a}h_{x'}(u)^{-1}\).
Replace its two frame values by their canonical axial route
transports. By (5) this changes the connector by at most
\(10\Delta_e\) in chord. To compare the resulting route to
the straight root path, commute the \(L\) steps of the straight
connector through at most \(4r\) canonical route steps.
Different-axis swaps contribute at most \(4rL\) plaquettes;
same-axis reversal cancellations are exact. Every intermediate
plaquette is inside the rectangular union of the two patches
(the patches overlap, since \(r\ge L\)). This gives
\[
                 |Y_e(u)-P_e^0|\le\Gamma_e                     \tag{6}
\]
for every point and every frame tag.

The predictor cost in `RG/Patch.lean:153–174` is the
mean squared chord of the connector to the proposed prediction
with weights that are nonnegative and sum to one (lines 79–91).
Its optimum is no larger than \(\Gamma_e^2/2\), by the
competitor \(P_e^0\). Consequently every minimizing predictor
\(Q_e\) satisfies
\[
 \begin{split}
 |Q_e-P_e^0|
 &\le \left(\sum_u\omega_u |Q_e-Y_e(u)|^2\right)^{1/2}
       +\left(\sum_u\omega_u |Y_e(u)-P_e^0|^2\right)^{1/2}\\
 &\le 2\Gamma_e.
 \end{split}
\]
The fallback predictor is a connector value itself and
satisfies (6). Thus the global deterministic estimate is
\[
       \boxed{\quad |Q_e(U,t,r_e)-P_e^0(U)|
                 \le 2\Gamma_e
                 =(2560r^2+8rL)\delta_e
                 \le 2568r^2\delta_e .\quad}                  \tag{7}
\]
It holds for every combination of site-frame and bond tags,
including across branch changes. Both (5) and (7) are
invariant chord comparisons, so they also hold in a common
coarse block tree gauge.

If
\[
 128r^2\delta_e < C.frame\_cut,\qquad
 \Gamma_e^2/2 < C.predictor\_cut,                                \tag{8}
\]
all frame branches at the two endpoints are Min and all
predictor branches for that bond are Best. The first assertion
is (1) on the axial triangles actually checked by `usesMin`;
the second follows from the predictor competitor just used.
When (8) is imposed at all affected bonds, all their tags
are unused and uniformly distributed as specified by
`Patch.frameMass` and `predictorMass`. At a locally flat
reference on the whole union of read patches, the error
in (7) is exactly zero, and (8) holds because the cuts are
strictly positive. This recovers directly the flat-branch
identifications in `Comparison/RG02/Bare/Eligible.lean:23–46`.

## 4. Uniform stability of the Min frame and analytic chart

A second useful result is a local continuity bound for the
minimizer, independent of \(M\). For two data sets \(E,E'\)
as in §2 suppose both satisfy
\(\max |E_{uv,\ell}-1|,\max |E'_{uv,\ell}-1|\le1/16\).
Put \(\delta_{\mathrm{hol}}=\max|E_{uv,\ell}-E'_{uv,\ell}|\).

Rotate each minimizing tuple by its common left quaternion so
that its mean is positive real. Call the rotated tuples \(g,g'\).
Their real means \(a,a'\) are at least \(31/32\) by (3),
and the normalized-vector estimate after (4) gives
\[
                    \max_u |g_u-1|,\ \max_u |g'_u-1|
                                      \le 4/31.
\]
Divide \(\varepsilon_u\) of (4) by \(M\), writing the
linear-in-tuple response \(B_u(g;E)\). Its norm on unit
tuples is at most \(1/16\). Both tuples solve
\[
       g_u=\mathrm{normalize}(a+B_u(g;E)),\qquad
       a=M^{-1}\sum_v \Re g_v,                                 \tag{9}
\]
where \(\mathrm{normalize}(z)=z/|z|\).
Let \(D=\max_u|g_u-g'_u|\). For unit quaternions
\(\Re g_u=1-|g_u-1|^2/2\), so
\[
 |a-a'|\le(4/31)D,\qquad
 |B_u(g;E)-B_u(g';E')|\le D/16+\delta_{\mathrm{hol}}.
\]
Both arguments of normalize have norm at least
\(31/32-1/16=29/32\). Hence
\[
       D\le(64/29)\big[(4/31+1/16)D+\delta_{\mathrm{hol}}\big],
       \quad D\le(31744/8304)\delta_{\mathrm{hol}}.
\]
Returning to center-anchored tuples \(g_0^{-1}g_u\) costs
at most twice the sup distance. We obtain
\[
 \max_u |g_0^{-1}g_u-(g'_0)^{-1}g'_u|
                         \le 8\delta_{\mathrm{hol}}.            \tag{10}
\]
This also implies uniqueness of the anchored minimizing frame
in this chart.

The map (9) on the closed set of unit tuples with each member
within \(1/4\) of 1 is a contraction for fixed \(E\) in the
same chart. The real mean there is at least \(31/32\).
The map's image lies within \(4/31<1/4\) of 1 by the
normalization bound. The real mean difference is at most
\(D/4\) and the \(B\) difference is at most \(D/16\); the
resulting Lipschitz constant is
\((64/29)(1/4+1/16)=20/29<1\).
The rotated minimizer exists and is already a fixed point
in this domain, so this characterizes it uniquely. The map is
real analytic in its nonzero quaternion arguments and in the
data. In local spherical coordinates its derivative in the
tuple has spectral radius below 1 (the product sup metric
used for the contraction induces the tangent norm). The usual
finite-dimensional analytic implicit-function argument thus
gives analytic dependence on the holonomy data locally.
Anchoring again by common group multiplication and constructing
the frame using canonical routes are analytic. On the strict
chart (8) with these small triangles, the actual source
selector uses exactly this frame.

For link-wise perturbations of magnitude at most
\(\epsilon\) within the read boxes, the difference between
triangular loop elements is at most \(16r\epsilon\) by
telescoping the products, and the canonical transports
differ by at most \(4r\epsilon\). Thus the frame difference
in this chart is at most \(132r\epsilon\) from (10), and
the connector difference at most
\((264r+L)\epsilon\). The SU(2) Best predictor is the
normalized weighted quaternion mean of its connector values,
since its averaged price is \(1-\Re(\bar Y Q^{-1})\).
If both charts satisfy \(\Gamma_e\le1/4\), those means
have norm at least \(3/4\). Its normalization therefore
gives the local difference bound
\[
          |Q_e(U)-Q_e(U')|
                      \le (8/3)(264r+L)\epsilon.                \tag{11}
\]

For completeness the same argument gives angular derivative
bounds on the strict chart. Along a real parameter path,
let \(D_1=\max|E'_{uv,\ell}|\), \(D_2=\max|E''_{uv,\ell}|\),
and \(G_1=\max|g'_u|\), \(G_2=\max|g''_u|\) for the mean-rotated
solution of (9). For a unit tuple in the radius-\(1/4\)
ball,
\[
 |a'|\le G_1/4,\quad |a''|\le G_2/4+G_1^2,\quad
 |B'|\le G_1/16+D_1,\quad
 |B''|\le G_2/16+2D_1G_1+D_2.
\]
The two bounds on \(a\) follow by differentiating the unit
norm and using \(\Re(g')=\langle1-g,g'\rangle\) and
\(\Re(g'')=\langle1-g,g''\rangle-|g'|^2\).
For any vector path \(z\) of norm at least \(m=29/32\),
differentiating its unit vector gives the bounds
\(|(\mathrm{normalize}\,z)'|\le |z'|/m\) and
\(|(\mathrm{normalize}\,z)''|\le |z''|/m+3|z'|^2/m^2\).
Substitution yields
\[
    G_1\le(32/19)D_1,\quad
    |(a+B)'|\le(29/19)D_1,\quad
    G_2\le 2D_2+24D_1^2 .
\]
For example, the last bound results after collecting the
\(G_2\) terms on the left with coefficient \(19/32\);
the remaining coefficient of \(D_1^2\) is
\((32/19)(1024/361+64/19+2784/361)<24\).
Anchored tuples consequently have first derivative at most
\(4D_1\) and second derivative at most \(4D_2+54D_1^2\).

If the actual fine link variation is simultaneous
left multiplication by unit-quaternion one-parameter groups
with generators of magnitude at most \(\epsilon\),
the inverse links have the same derivative norm bounds.
A product of \(j\) such links has first derivative at most
\(j\epsilon\) and second derivative at most \(j^2\epsilon^2\)
by the ordinary Leibniz rule. Take \(D_1\le16r\epsilon\),
\(D_2\le(16r)^2\epsilon^2\); the canonical frame factor has
corresponding bounds with \(4r\) in place of \(16r\).
Product differentiation gives
\[
 |h'|\le68r\epsilon,\quad |h''|\le15376r^2\epsilon^2,\qquad
 |Y'_e|\le(136r+L)\epsilon,\quad
 |Y''_e|\le40273r^2\epsilon^2,
\]
using \(L\le r\). Applying normalization to the weighted
mean with norm at least \(3/4\) gives the convenient bounds
\[
       |Q'_e|\le183r\epsilon,\qquad
       |Q''_e|\le160000r^2\epsilon^2.                           \tag{12}
\]
These hold along parts of the path staying in the specified
strict Min/Best chart with \(\Delta_e\le1/16,\Gamma_e\le1/4\).
For the log noise with fixed full output \(V\), multiply
(12) by its precision \(\rho\); the score is a linear
quaternion matrix trace in \(Q^{-1}\). This controls smoothness
and local derivatives before any probabilistic estimate.
It does not imply the positive conditional Hessian required
for a reset argument, since it is an absolute bound and
its constants and patch powers need to be compared to the
actual conditional principal form.

## 5. Likelihood comparison without mismatching eligible tags

Let \(U,U'\) agree on all fine links outside a set \(D\).
Let \(X\) be the set of coarse sites whose frame boxes
can read a changed fine link, and \(I\) the coarse bonds
with at least one endpoint in \(X\). Every connector route
lies in the union of its endpoint boxes, since those boxes
overlap by more than one link width. If neither endpoint
box reads a changed link, all factors of the bond predictor
and noise are exactly unchanged, and all site-frame tag
weights outside \(X\) are unchanged. This uses the endpoint
geometry of `RG/Block.lean:31–46`, not an assumption on
independence of the input fields.

Suppose for every \(e\in I\) there is a common reference root
transport \(p_e\) and estimates valid for all tags occurring
in the two inputs:
\[
  |Q_e(U,t,r_e)-p_e|\le d_e,\qquad
  |Q_e(U',t',r'_e)-p_e|\le d'_e.
\]
For each individual noise density and fixed \(V_e\) the
absolute log ratio to its reference prediction density is
at most \(\rho d_e\) or \(\rho d'_e\), since taking the
real quaternion trace after multiplication by \(V_e\) is
a linear functional of norm one. For each fixed collection
of outside site-frame tags, sum over all its incident
predictor tags and over the site-frame tags inside \(X\).
All their prescribed masses are normalized on their
own eligibility sets. Thus the product of reference noise
densities on \(I\) gives a comparison independent of
both inside and outside tag choices. The product on
unaffected bonds and the outside frame masses are identical
for \(U,U'\). Summing over the outside tags now gives
\[
     e^{-\rho\sum_{e\in I}(d_e+d'_e)}
       \le \frac{K(V\mid U)}{K(V\mid U')}
       \le e^{\rho\sum_{e\in I}(d_e+d'_e)}.                      \tag{13}
\]
Here \(K\) is the complete ordinary source density after all
tag sums. In particular (13) does not take a ratio of
individual tag probabilities that may vanish under one
configuration. It holds even if some affected site or bond
crosses a Min or Best branch boundary.

Equation (7) supplies such estimates using \(p_e=P^0_e(U')\)
and paying
\(d_e=2\Gamma_e(U)+|P^0_e(U)-P^0_e(U')|\),
\(d'_e=2\Gamma_e(U')\). In a reset preserving all these root
paths the root-transport term vanishes. A locally flat
reference in the affected read boxes has \(d'_e=0\)
and predictable deterministic branches there. One restriction
is geometric: a reference flat on every fine plaquette of
a coarse plaquette filling must have trivial product of its
four coarse root paths, since the ordered boundary holonomy
is a product of transported fine plaquette holonomies.
Arbitrary nonflat coarse root data cannot have that flat
reference while preserving all the roots. For nonflat
reference fields the \(\Gamma_e(U')\) term in (13), or a more
refined comparison, must be retained.

A posterior reset still requires an actual conditional-density
estimate on the preceding field, including its own clipped path
action and exact-cover gas, a sufficiently affordable likelihood
cost in (13), and control of exits from the chosen curvature
chart. Equations (7)–(13) provide deterministic controls for
the actual tags and noise only. They do not establish CM2's
posterior path-tail or covariance assumptions.
