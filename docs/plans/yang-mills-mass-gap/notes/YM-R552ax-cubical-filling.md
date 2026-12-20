# YM-R552ax. Filling arbitrary unions of SU(2) lattice boxes

## Result

At plaquette chord threshold \(z\), partition the four-torus
into boxes of side comparable to \(z^{-1/2}\). Keep any union
of closed boxes on which the connection has chord at most
\(z\). It admits a filling on all other boxes with chord at
most \(Cz\), preserving every kept link. The constant is
independent of the number, shape and topology of the holes.
This is a deterministic comparison for the actual SU(2) group.

## Labels

**Conjectured** for the following paper lemma and consequences.
**Source-claims** for the native chord and threshold conventions.
No probability lower bound follows just from a filling.

## Evidence

### 1. Precise problem

Use positive links with inverse on reversal and site gauges
\(U_{xy}\mapsto g_x U_{xy}g_y^{-1}\). In the fundamental
representation of SU(2) the normalized chord of a plaquette
is its Euclidean distance from one in unit quaternions.
This follows from `chord_price` or the two eigenangles.
The metric is bi-invariant.

Put \(q=\lceil z^{-1/2}\rceil\), for sufficiently small \(z>0\).
Use an aligned rectangular subdivision with integer side
lengths in edges between \(q\) and \(2q\) in every direction.
On a sufficiently large torus take consecutive lengths \(q\)
and merge each final short remainder into its predecessor.
Use closed boxes with shared faces, keeping subdivision
compatible across the periodic seams. Assume at least three
intervals per direction. Every elementary plaquette lies in
a box. On the union of any selected closed boxes let a common
link assignment have chord at most \(z\) on each of their
plaquettes. The goal is to extend those link values to all
boxes with chord at most \(Cz\) everywhere. No smallness of
individual links or large loop holonomies is imposed.

We use \(q^{-2}\le z\le4q^{-2}\), and constants below may
increase in the finitely many dimension steps. The two points
requiring care are making links small on a three-dimensional
boundary and keeping control of the curl when filling a box.

### 2. Extending a frame difference on one face

Let \(1\le j\le3\). On the boundary vertices of a \(j\)-box
of the above size suppose a map to unit quaternions has chord
differences at most \(K/q\) on boundary edges. For \(j=1\)
allow any two endpoint values. There is an extension to all
vertices with edge differences at most \(C(K)/q\).

First the boundary data are Lipschitz for the ambient lattice
\(\ell^1\) distance, with constant \(C(1+K)/q\). Endpoints of a
one-dimensional interval are at least \(q\) apart. In higher
dimensions a pair on a common face can be joined within the
face by a shortest coordinate path. If on faces of different
normals, move in the first face to the second, then finish in
the second, again at the ambient distance. For opposite faces
one may detour along a third face of a different normal, adding
at most \(4q\) steps to a distance at least \(q\).

For a small \(\epsilon>0\) the boundary image can be covered
by at most \(C_j((1+K)/\epsilon)^{j-1}\) chord balls of radius
\(\epsilon\). Subdivide each face into patches of scaled
diameter at most \(\epsilon/(C(1+K))\) after dividing coordinates
by \(q\), using a represented vertex per nonempty patch.
On \(S^3\) a chord ball of radius \(2\epsilon\) has normalized
volume at most \(C'\epsilon^3\) by the radial element
\(\sin^2\theta\,d\theta\). Since \(j-1<3\), choose
\(\epsilon=\epsilon(K)>0\) small enough that the doubled balls
miss a point. The entire boundary image is at least \(\epsilon\)
away from that point.

Stereographic projection from it is Lipschitz on this image
with constant depending only on \(\epsilon\), by the formula
\(y\mapsto y_{1:3}/(1-y_4)\) in rotated coordinates. For each
of the three real coordinates extend values \(f\) by
\(\min_{x\in\partial}(f(x)+L_f\|x-y\|_1)\) with the established
Lipschitz constant \(L_f\). The triangle inequality proves
agreement and the same Lipschitz bound. Inverse projection
\(v\mapsto(2v,|v|^2-1)/(1+|v|^2)\) has bounded derivative
on all of \(\mathbb R^3\). This proves the assertion. The
argument does not extend an arbitrary three-dimensional
boundary map into a four-box with the same Lipschitz control.

### 3. A small-link boundary frame

Let \(2\le d\le4\). Suppose the boundary of a \(d\)-box is
assigned links with elementary boundary plaquette chord
at most \(K/q^2\). For \(d=2\) this is vacuous. There is
a gauge on the boundary vertices in which all boundary
link chords are at most \(C(K)/q\).

Assign arbitrary frames to the corners. Work in increasing
dimension on the proper faces. In a \(j\)-face a provisional
frame from ordered paths from one corner makes every link
have chord at most \(2jK/q\). Indeed compare the ordered
paths to its endpoints by swapping one step through at most
\(2jq\) others. Each swap costs a conjugated elementary
plaquette and reversal does not change its chord. For
\(j=1\) the provisional links are exactly one.

On the boundary of this face, a frame has been assigned
at previous steps. The relative frame, old times provisional
inverse, has edge differences \(O_K(1/q)\). If \(V_{xy}\)
is a provisional link and \(R_x V_{xy}R_y^{-1}\) the old
one, then the distance from \(R_x\) to \(R_y\) is at most
the sum of the two link chords by bi-invariance. Apply
Section 2 and left multiply the provisional frame by the
extension. This keeps the old boundary frames and gives
small links on the whole face by the same triangle inequality.
Different faces of that dimension agree on their common
boundaries. The last frame extension has \(j=d-1\le3\).

### 4. Extending the connection with a curl bound

In this frame take principal logarithms of the boundary links.
For large \(q\) their norms are at most \(C_1/q\). Denote the
logarithm on a positive direction \(i\) edge from \(x\) by
\(a_i(x)\). On each boundary unit square in directions \(i,j\)
the additive curl
\[
     a_i(x)+a_j(x+e_i)-a_i(x+e_j)-a_j(x)
\]
has norm at most \(C_2/q^2\). Indeed expand the ordered
product of four exponentials to first order in the quaternion
algebra. The discarded norm is bounded by
\(e^{4C_1/q}(4C_1/q)^2/2\) by the exponential series.
The bound on the product chord gives the claim. The converse
estimate holds by the same expansion.

For each nonempty set \(S\) of coordinate axes define \(E_S a\)
on all edges. Clamp coordinates in \(S\) to endpoints and
interpolate over those endpoints. More precisely, for
\(i\notin S\) put
\[
 (E_S a)_i(x)=\sum_{\omega\in\{0,1\}^S}
        \left(\prod_{j\in S}\lambda_{j,\omega_j}(x_j)\right)
           a_i(x^{S,\omega}),                                   \tag{1}
\]
where the box starts at zero, \(x^{S,\omega}_j=\omega_j l_j\)
on \(S\), \(l_j\) is the \(j\)-side length,
\(\lambda_{j,1}(u)=u/l_j,\ \lambda_{j,0}(u)=1-u/l_j\),
and other coordinates are unchanged. For \(i\in S\)
put the edge value zero. Define
\[
                   \widetilde a=
       \sum_{\varnothing\ne S\subseteq\{1,\ldots,d\}}
                    (-1)^{|S|+1}E_S a .                         \tag{2}
\]
A boundary edge along \(i\) has an endpoint coordinate in
some axis \(j\ne i\) fixed along that edge. Pair each
nonempty \(S\) missing \(j\) with \(S\cup\{j\}\). Their
values agree there and cancel, leaving \(E_{\{j\}}a=a\).
Thus (2) extends the tangential data exactly.

Each summand has size at most \(C_1/q\). For a unit square
with neither direction in \(S\), its curl is the weighted
average of the clamped boundary curls. For both directions in
\(S\) it vanishes. With exactly one in \(S\), the curl is just
a difference of interpolants in the clamped direction. It is
bounded by \(2C_1/(q l_j)\) for that direction \(j\).
Hence (2) has curl \(O_K(q^{-2})\) on every square. Exponentiate
and use the converse expansion to obtain the required
plaquette bound. Undo the boundary frame using **any**
assignment of frames on interior vertices. Even a discontinuous
choice preserves plaquette chords and restores every original
boundary link. No extension of a small logarithm chart for the
gauge itself was needed.

### 5. Assemble arbitrary holes

Keep all closed subdivision faces of the selected boxes, including
all their fine links, unchanged. On each unassigned subdivision
edge put identity links. Fill the other unassigned subdivision
faces in order of dimension \(2,3,4\), using Sections 3–4 in
the coordinate plane of the face. When a face is reached, all
its boundary links are fixed and its relative interior has
no previously assigned edges except those lying on the
boundary. Each application preserves the boundary exactly.
Previously fixed plaquettes have the original bound or the
bound from an earlier dimension. Thus there are only three
successive increases of the constant, independent of how
many boxes are filled. This proves Section 1. It applies
also if the complementary union wraps, or all boxes are
unselected.

A local use starts with any field and calls a subdivision
box dirty if it contains an elementary plaquette of chord
greater than \(z\). A box without such a plaquette can be
kept. One can also leave a distant dirty box alone if all
subdivision interfaces of the region being filled have the
specified boundary bound. For example group the sites with
an incident plaquette above \(z\) by joining pairs at
max-distance at most \(R>10q\). Choose any set of components
to remove and fill every box containing one of their sites.
All boundary plaquettes shared with retained boxes have chord
at most \(z\). Otherwise their vertices would be in the chosen
components and the other box would have been included too.
No unchanged dirty plaquette can be inside the rebuilt boxes.
The proof on the unassigned faces uses only the bounds on
their own boundaries, so distant dirty boxes play no role.
For \(m\) selected sites at most \(16m\) boxes are involved,
each with at most \(4(2q+1)^4\) positive links with both
endpoints in the box. All changes are within \(2q\) of a
selected site in max-distance.

For \(z=\sqrt{P/b_0}\) of R552aw `854927089`, \(Cz<t\)
eventually since \(t/z=\sqrt P\to\infty\). The replacement
may introduce new plaquettes above \(z\) but does not
introduce any above the actual flag threshold \(t\).
This is essential for the choice of components in a later
gas comparison. No measurable selection of a filling is
needed for a pointwise inequality holding for each such
extension.

### 6. Source checks

Here `FAV` and `FAW` are the relative paths of the corresponding
notes, `S` is the November source repository and `V` is its
pin `c1bb5a5566b2bad9d593980d470439f815895317`. These commands
displayed the conventions and the earlier small-shell comparison.

```sh
git show 2d7424977:$FAV |sed -n '76,95p'
git show 854927089:$FAW |sed -n '22,37p;192,208p'
so() { git -C "$S" show "$V:lean/$1.lean" |cat -n|sed -n "$2"|cut -c1-245; }
so YM/Gauge/MatrixGroup '115,126p;169,177p'
```

## Not done / not checked

**GAP:** This gives a choice of links, with no volume lower
bound for a neighborhood of that choice. It does not prove
the uniform pin test of R552at, the trial pressure hypothesis,
variance bounds or a spectral gap. No measurements.

## Resume here

Audit the extension of the frame only through dimension three,
the mixed normal and tangential curl of (1), and the boundary
compatibility when removing selected components. Use the
last-step likelihood ratio for the changed links in a pointwise
comparison of the signed forced gas.
