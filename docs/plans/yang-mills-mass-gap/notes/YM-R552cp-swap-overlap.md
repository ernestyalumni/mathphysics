# YM-R552cp. An area obstruction to independent gauge alignment before a Wilson swap

## Result

At every common pin and every \(\beta\ge1\), a spatial cut
forces exponentially small overlap with independent sides.
The exponent is proportional to the number of crossed
plaquettes. This includes a swap after any separate gauge
choice in each replica. A successful coupled repair needs
information of order the cut area. The same estimate gives
a rank obstruction for the square root of the slice density.
It leaves genuinely interacting repairs and temporal decay open.

## Labels

**Conjectured** pending review. **Source-claims** for CO
`c56f84217` Sections 1–3, CM Sections 1 and 4 and the
sphere identities in CK. The swap affinity convention also
appears in R188 around (9) for different variables. Here
the cut is spatial and the estimates are conditional on
the full exterior of one slice. They are not estimates
of the information between opposite times.

## Evidence

### 1. What is being compared

Take the full unselected periodic SU(2) Wilson law,
all sides at least four. Use the original CO slice
probability \(\sigma\) given the common exterior \(O\).
The adjacent temporal faces contribute single-link
fields of norm at most \(2\beta\). The remaining
action consists of all spatial plaquettes. Write
\(\sigma(l,r)\) also for its density against product
probability Haar across a partition \(L,R\) of the
spatial links. Count the spatial plaquettes with
at least one link on each side, obtaining \(F\).

Select one left and one right link on each of
\(k\ge F/104\) crossed plaquettes, with no plaquette
using selected links from different pairs. Indeed
after selecting a pair, remove every candidate face
containing a link equal to or sharing a spatial
plaquette with either chosen link. This removes at
most \(2(1+4\cdot3)4=104\) faces including the one
chosen. Distinct links on an elementary face share
no other face at these side lengths. Condition
within the slice on the remaining links, on both
sides. The selected pairs become independent.
After fixed orthogonal coordinate changes within
each pair their densities are
\[
 p(x,y)\propto
    e^{\beta(b\cdot x+x\cdot y+d\cdot y)},\quad
          x,y\in S^3,\quad |b|,|d|\le5 .                        \tag{1}
\]
The mixed term is a real half-trace with two other
factors fixed, hence an orthogonal pairing of unit
quaternions, also for adjacent links or inversions.
Each variable has five remaining incident faces,
including the temporal faces. Those five fields
need no lower bound.

For probability laws let
\({\cal A}(P,Q)=\int\sqrt{dP\,dQ}\) be affinity
and \(o(P,Q)=\int\min(dP,dQ)=1-{\rm TV}(P,Q)\)
their overlap, using a common dominating measure.
Then \(o\le{\cal A}\). Use
\[
 \delta=1/48,\qquad
 e^{-4c}=\frac{1+e^{-\delta^2/40}}2,\qquad c>0.
\]
Our aim is the following uniform estimate, where
\(A\) is the integral operator with kernel
\(\sqrt{\sigma(l,r)}\) between the two Haar spaces.
\[
 \|A\|_4^4\le e^{-4ck},\qquad
 {\cal A}(\sigma,Q_L\otimes Q_R)\le e^{-ck}.                    \tag{2}
\]
The subscript 4 denotes Schatten norm. The product
laws are unrestricted within each side.

### 2. A single crossed pair keeps transverse noise

For a unit quaternion with tilt of radius \(t\),
write \(c_4(t)\) for its Haar normalizer and
\(r(t)=(\log c_4)'(t)=I_2(t)/I_1(t)\).
For \(t>0\),
\[
              \frac{r(t)}t=\frac1{4+t I_3(t)/I_2(t)}
                              \ge \frac1{4+t}.
\]
The equality follows by matching coefficients
in \(I_1-I_3=4 I_2/t\) using the Bessel series,
and the last ratio is a tilted mean by CK Section 1.
Thus the tangential eigenvalue of the Hessian of
\(f(v)=\log c_4(\beta|v|)\), for \(|v|\le6\), is
\[
     \beta^2 r(\beta|v|)/(\beta|v|)
                            \ge\beta/10\qquad (\beta\ge1).        \tag{3}
\]
Use its limit at zero. The radial eigenvalue is
nonnegative by convexity of the log normalizer.

For any unit direction perpendicular to the tilt,
the scalar coordinate in that direction has density
bounded above by \(2\sqrt{1+t}\). Indeed at scalar
coordinate \(s\), the remaining sphere has radius
\(a=\sqrt{1-s^2}\). The Haar coordinate density is
proportional to \(a\), and the sphere average over
the remaining directions contributes
\(\sinh(ta)/(ta)\) by integrating a uniform coordinate
on the unit two-sphere. Thus the ratio to the
density at zero is \(\sinh(ta)/\sinh(t)\) with
limit \(a\) at \(t=0\). This is at most one and
at least \(a e^{-t(1-a)}\) by concavity of
\(1-e^{-2ta}\) in \(a\). On
\(|s|\le1/(2\sqrt{1+t})\) this exceeds \(1/2\)
since \(a\ge\sqrt3/2\) and \(1-a\le s^2\).
Integrating that interval proves the bound.

Draw two independent pairs \((x,y),(x',y')\)
from (1). Put \(v=d+x,\ v'=d+x'\), and
\(w=x'-x\). Conditional on \(x,y'\), the law of
\(x'\) is the tilt with vector \(\beta(b+y')\)
of radius at most \(6\beta\). Choose a unit
direction perpendicular to \(v\) and \(b+y'\),
measurably by projecting coordinate vectors.
A projection of \(w\) in that direction is a
translate of the scalar just estimated. Hence
\[
 \mathbb P\big(|{\rm proj}_{v^\perp} w|
                       <\delta/\sqrt\beta\big)
     \le4\sqrt7\,\delta<1/4.
\]
The same estimate holds for \(v'\) by exchange.
With probability at least \(1/2\) both projections
are large. Zero endpoints have probability zero.
On this event the projected length stays at least
\(\delta/\sqrt\beta\) all along the segment because
the parallelogram area \(|(v+sw)\wedge w|\)
is constant, and \(|v+sw|\) never exceeds the
larger endpoint norm for \(0\le s\le1\).
The area is positive on the event.

By (3) the second derivative of \(f(v+sw)\)
therefore exceeds or equals \(\delta^2/10\).
The endpoint average minus the midpoint is at
least \(\delta^2/80\) by subtracting a quadratic
of that curvature. The exact affinity of
\(y\mid x\) and \(y\mid x'\) is the exponential
of minus this midpoint deficit, by integrating
the geometric mean of the two tilted densities.
On the other event the affinity is at most one.
Consequently the operator \(A_p\) with kernel
\(\sqrt{p(x,y)}\) satisfies
\[
 \|A_p\|_4^4
   =\mathbb E_{x,x'}{\cal A}(p(\cdot\mid x),p(\cdot\mid x'))^2
   \le (1+e^{-\delta^2/40})/2=e^{-4c}.                           \tag{4}
\]
The identity is the squared Hilbert–Schmidt norm
of \(A_p A_p^*\). This is a lower bound on
dependence of the two links. CM and CN bound the
loss of a centered signal from below, a different
direction and a different operator.

### 3. Keeping all unselected links

Write \(l=(l_0,x)\), \(r=(r_0,y)\), with \(x,y\)
now the two lists of selected links. At fixed
\(l_0,r_0\) the square root kernel in \(x,y\) is
\(\sqrt{\sigma_0(l_0,r_0)}\) times a tensor product
of the conditional pair kernels, where \(\sigma_0\)
is the remaining marginal. Its Schatten fourth
norm is at most
\(\sqrt{\sigma_0(l_0,r_0)}e^{-ck}\) by (4).
The rotations may depend on both exterior lists.

Expand \(\|A\|_4^4\) at the four corners
\((l_0,r_0),(l'_0,r_0),(l'_0,r'_0),(l_0,r'_0)\).
For the integral over the selected links the
absolute trace of the four kernels with alternating
adjoints is at most the product of their fourth
norms. Indeed apply Hilbert–Schmidt Cauchy–Schwarz
to two products and use
\(\|BC^*\|_2^2\le\|B^*B\|_2\|C^*C\|_2\).
The remaining integral is the fourth norm to
the fourth power for \(\sqrt{\sigma_0}\), at
most one by its unit Hilbert–Schmidt norm. This
proves the first part of (2) without assuming
that the two exterior lists are independent.
For the second part pair \(A\) with the square
roots of the two product densities, each of
\(L^2\) norm at most one. Use
\(\|A\|_{\rm op}\le\|A\|_4\). Singular parts
contribute zero to affinity since \(\sigma\)
has a Haar density.

**Tensor consequence.** Let the squared singular
values of \(A\) be \(\lambda_j\), in decreasing
order. They sum to one. By (2),
\[
             \sum_{j\le r}\lambda_j\le\sqrt r\,e^{-2ck}.
\]
A rank-\(r\) separated approximation to the positive
square root in \(L^2\) with error \(\epsilon<1\)
therefore needs \(r\ge(1-\epsilon^2)^2e^{4ck}\).
Indeed project onto its left range. The retained
squared norm is at most the sum of the top \(r\)
weights by expanding the projector in singular
vectors. This is total rank across a spatial cut
of the square root of a pinned classical density.
It gives no growing lower bound on each bond
when many bonds cross the cut. It says nothing
directly about a physical transfer gap or a
low-energy subspace after local integrations.

### 4. Gauge choices and repairs

Given the same exterior, take independent copies.
Allow arbitrary separate measurable preprocessing
of each entire copy, including rotations chosen
from its own links, the common pins and private
randomness. Exchange the \(R\) sides. The first
output has independent \(L,R\) conditional on
those common pins, since they came from different
copies. By (2) its overlap with the original
conditional target is at most \(e^{-ck}\).
Projection cannot decrease overlap or affinity,
so the same upper bound holds for the joint
proposal against the original pair of replicas.
This argument requires no assumption that a
field-dependent gauge transformation preserved
the pinned law. A common gauge change applied to
target and proposal by the same invertible map
does not affect their overlap either.

Here is a price for a more general first-output
law \(Q\), allowing dependence across the two sides.
Write \(Q_0=Q_L\otimes Q_R\) for the product of
its own marginals. At each pin, in nats,
\[
   o(\sigma,Q)\le e^{-ck}
              +\frac{I_Q(L:R)+\log2}{ck},\qquad k>0 .            \tag{5}
\]
Indeed choose the event \(B_0\) where the target
density exceeds that of \(Q_0\) relative to a
common dominating measure. Then
\(\sigma(B_0^c)+Q_0(B_0)\le e^{-ck}\) by (2).
Overlap with \(Q\) is at most
\(\sigma(B_0^c)+Q(B_0)\). Collapse the divergence
\({\rm KL}(Q\Vert Q_0)\) onto that event to
bound it below by \(ck\,Q(B_0)-\log2\).
The divergence comparison follows by conditional
Jensen or the log-sum inequality. This proves (5).
In particular an output whose overlap stays
positive needs information linear in \(k\) at least.
With common exterior sampled in both laws one
can average (5) at fixed cut and use conditional
information given the exterior.

If two parties use an interactive discrete transcript
with private independent inputs and randomness,
sending each message using only its own information,
the fixed pins and earlier messages, the inputs stay
independent given a completed transcript. Indeed
including private randomness in the inputs, the
event of each fixed transcript factors by party.
If each final side is produced by its respective
party, the information in (5) is at most transcript
entropy by the information chain rule. Shared random
seeds must be charged too unless fixed as additional
common data in the comparison. A separate bound
for a mixture of at most \(M\) product laws is
\(\sqrt M e^{-ck}\) on affinity by subadditivity
of square root and Cauchy–Schwarz on the mixing
weights. Even selection from \(M\) fixed candidate
maps after looking at both copies costs at most
\(M e^{-ck}\) in overlap if each candidate output
separately has independent sides. The selected
law is dominated by the sum of their laws.

A relative frame computed jointly from both fields
can evade the independence premise. Gauge rotations
computed from the *assembled* field can also mix
the sides. Equation (5) tests the final distribution
at the original pins, not a particular parameterization
of its rotations. These bounds do not exclude a
continuous shared frame or a repair which rebuilds
an interacting layer. They do not give an obstruction
after projecting away data on which (2) depends.

### 5. A cost on the actual CO sign histories

For a fixed cut, the raw exchange \(T\) of the
\(R\) links preserves two-copy Haar. With
\(P_2=\sigma\otimes\sigma\) write
\(\Lambda=d(T_*P_2)/dP_2\). The four-corner
integral in Section 3 gives exactly
\[
 \mathbb E_{P_2}\sqrt\Lambda=\|A\|_4^4\le e^{-4ck},
 \qquad P_2(\Lambda\ge e^{-2ck})\le e^{-3ck}.                    \tag{6}
\]
In particular the mean acceptance of this fixed
involutive swap using \(\min(1,\Lambda)\) is at
most \(e^{-4ck}\). The second inequality is Markov.
The ratio is the signed CO (3) ratio, including
its actual normalization.

Let \(B\) now denote the unordered link pairs of CO.
For a fixed finite menu of \(M_0\) possible prefix
cuts, each with at least \(k\) selected faces, let
\({\cal E}\) be the event that at least one menu
cut has
\[
                 \max_s\Lambda(B,s)\le e^{2ck}.
\]
A flip is an involution preserving \(B\), so the
ratio at the flipped signs is the reciprocal.
On this event the corresponding cut has
\(\Lambda\ge e^{-2ck}\) at the observed signs.
Thus \(P_2({\cal E})\le M_0 e^{-3ck}\) at every
common exterior by (6). Even choosing the cut
from this menu after inspecting \(B\) does not
remove this cost. This concerns the maximum-ratio
price in CO (4), not the optimal variance comparison
among all possible arguments.

There is also a weighted version. Use a menu fixed
before the probe and history, possibly specified by
the common exterior \(O\) alone. At one elementary
step write \(M_1\) for the number of retained CL
coordinates. Use \(\mathbb E_*\) of CO for their
bracket average and the two conditional copies,
\(G=g(x)-g(x')\), so \(\mathbb E_*|G|^2=2U_i\).
Then
\[
             \mathbb E_*[1_{\cal E}|G|^2]
             \le4 M_1(2+48\beta) M_0 e^{-3ck}.                  \tag{7}
\]
Indeed by symmetry and the squared triangle
inequality it suffices to bound four times the
first score square with this indicator. Integrate
the other copy given \(O\) and the first input.
The event becomes a weight in \([0,1]\) on the
first full field alone, independent of the choice
of probe data. This uses CM Section 1, since the
conditional slice law given \(O\) is the same
under each component of the CL mixture. Apply CM
(7) by integrating level sets of this weight.
Its mean in the original Wilson law is at most
\(M_0 e^{-3ck}\) by the conditional estimate.
This proves (7). For \(U_i\) itself exponentially
small the relative bound can be vacuous.

### 6. Physical cut and scope

For a periodic partition by a nonempty proper run of
complete layers perpendicular to axis 1, assign links
by their base layer. The two interfaces each cross
\(2n_2n_3\) spatial faces, from the two tangential
directions. Thus \(F=4n_2n_3\), and it suffices to
take \(k=\lceil F/104\rceil\). More generally any
cut with \(F\) bounded below by a positive constant
times \(a_*^{-2}\) has the same order of obstruction,
where \(a_*\) is the spatial mesh. This includes a
fixed physical interface with two positive transversal
lengths. For all sufficiently late cutoffs with
\(\beta\ge1\), the overlap in (2) vanishes
exponentially in the number of lattice faces already
at each fixed issued physical box and period.
Equation (5) forces vanishing overlap also for
\(o(k)\) output information. In (7) the absolute
exceptional weight vanishes if
\(\log(M_0M_1(2+48\beta))=o(k)\) for positive menu
and coordinate counts. For a relative conclusion
also require \(\log^+(1/U_i)=o(k)\). These rates
are explicit conditions, not assumptions of uniform
physical score strength.

Take cutoff at each fixed issued period, then
the same outer return. For a fixed support and
set of delays take the fitting \(D\) before these
limits. No change in the original family or
conditional sampling law has been made. The
obstruction is to independent gluing or limited
information across a sharp spatial cut. It does
not imply a large temporal \(J_D\), failure of CO's
component bound, or failure of the signed comparison.

### Source checks

Displayed in the terminal from the worktree, using
the notes directory `N` and paths for CO, CM, CK, CN.

```sh
git merge-base --is-ancestor c56f84217 HEAD
sed -n '26,105p;126,156p' "$FCO"
sed -n '102,128p' "$FCO"
sed -n '35,60p;94,121p' "$FCM"
sed -n '250,294p' "$FCM"
sed -n '50,75p;210,224p' "$FCK"
sed -n '149,156p' "$N/YM-R188-adaptive-barrier.md"
sed -n '339,351p' "$FCN"
```

## Not done / not checked

**GAP:** No efficient interacting repair, estimate
on a gauge quotient of both sides, or positive
lower bound on the score exposure in CN (9).
No measurement or continuum spectral conclusion.

## Resume here

Instead of an independent cut, retain the full
conditional Gibbs law on a buffer between the
sides. The comparison must then pay the dependence
of the two remote interiors after the buffer links
have been integrated. Test whether a finite-width
buffer still has an area cost for the same pins.
