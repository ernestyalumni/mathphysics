# YM-PAIR1d. Independent audit of temporal islands in the Wilson columns

Reviewed c2c544f0465d7387010bd4b220f0b4ae26a08668,
YM-PAIR1d-temporal-islands.md, Sections 1–4.
Verdict **ACCEPT**. Independent same-family paper review.
The deleted-square reference integrals, mixed-rotation diameter,
extra factor for free temporal endpoints, tail colors, and strict
ordinary-plaquette exposure control have the stated scope. A
physical lower bound on the exposed CL score variance is open.
No measurements or hardware use.

## 1. Exact slab marginals and separation

A positive spatial edge \(e=(v,w)\) has exactly one temporal
face between any two consecutive slices. The scalar of that
plaquette is obtained from \(u_v y_e u_w^{-1} x_e^{-1}\),
up to orientation and cyclic changes, and equals the dot product
\(x_e\cdot u_v y_e u_w^{-1}\). All temporal variables of this
face belong to its slab. Each temporal link at spatial vertex
\(v\) participates in exactly six such faces, one for each
incident spatial edge, since all sides are at least four.
Temporal links of two different slabs never share a plaquette.

For a deterministic choice of free temporal vertices in a
slab, delete every temporal face with at least one free spatial
argument. Each remaining face uses fixed spatial data. Its
dependence on temporal variables is either constant, a one-site
term, or a two-site nearest-neighbor term in the graph of the free
temporal vertices. Thus conditional on the common exterior the
deleted-square temporal reference weight factors over connected
components of the free temporal graph. Normalizing each factor
produces independent probability measures on these components.
Their normalizing factors depend only on the exterior because
all remaining spatial arguments are pinned. Slabs are likewise
separate in the deleted-square reference law.

For an active edge, its temporal endpoint pair is either fully
fixed or uses variables of precisely one component, since two
free endpoints are nearest neighbors and hence in the same
component. The separation condition ensures that component
touches no other active edge. Therefore integrating restored
active-square weights against these independent probability laws
gives exactly
\[
 L_{e,j}(x,y)=\int \exp(\beta x\cdot O y)\,d\sigma_{e,j}(O)
\]
for each active square, with \(O y=u_v y u_w^{-1}\) and
\(\sigma_{e,j}\) its deleted-square reference rotation law.
Each reference factor is counted once, including components
meeting zero active edges (whose normalized integral is one).
If both endpoints are fixed the reference rotation is
deterministic. Fixed temporal vertices can appear in multiple
such factors without introducing interactions.

Spatial faces meet at most one free link by the color condition
and give linear site fields. At the two boundaries of the free
time interval, an active temporal face whose other spatial
argument is fixed gives a positive one-site factor, possibly
nonlinear. All inner active faces of a column connect two
successive free spatial copies. Factoring the integrated weight
over columns and normalizing gives the claimed open product of
paths with edge factors \(L_{e,j}\), exactly linear site fields
at times interior to the free interval, and arbitrary positive
factors at its boundaries. The reference rotation law is used
inside the product of unnormalized weights. The restored
conditional rotation law instead depends on the unpinned
spatial coordinates.

## 2. Two-slab mixed diameter and the additional factor

Within two traversed slabs, integrating the intermediate free
spin with linear field \(b\) gives
\[
 K(x,z)=\iint Z(|b+\beta O_1^T x+\beta O_2z|)
                    \,d\sigma_1(O_1)d\sigma_2(O_2).
\]
The two rotation laws are independent at the reference stage.
In \(K(x,z)K(x',z')\) introduce independent primed draws
\(O_1',O_2'\). The fixed kernel of PAIR1b (4), reviewed
at 093321d57, obeys the cross-ratio inequality for any four
unit arguments. Apply it to the first-end arguments
\(O_1^Tx,{O'_1}^Tx'\) and second-end arguments
\(O_2z,O'_2z'\). Its upper product replaces the first
pairing by \((O_1^T x,O'_2z')\) and the second by
\(({O'_1}^T x',O_2z)\), with multiplier \(Z(2\beta)^2\).
The four independent integrals factor this crossed product
as \(K(x,z')K(x',z)\); swapping the independent right draws
is valid for arbitrary reference distributions, including
point masses. Interchange \(z,z'\) for the reverse inequality.
This proves the claimed diameter without a common fixed
rotation across rows. For a single slab, the bounds
\(e^{-\beta}\le L_{e,j}\le e^\beta\) give diameter at most
\(4\beta\).

At a free temporal endpoint of an active square, exactly
one of the six incident temporal faces is deleted: a
second deleted one would be a distinct active edge meeting
the same free component, prohibited by separation.
Conditioning on every other temporal variable in the
deleted-square law leaves a spherical tilt with field
length \(l\le5\beta\). Any fixed opposite temporal endpoint
and the fixed spatial argument define a Haar-preserving
isometry from this quaternion to the rotated variable
\(s=O^Tx\) or \(s=Oz\). Quaternion inversion, left and
right multiplication by unit quaternions, and their
composition preserve Haar. Consequently the conditional
density of \(s\) relative to probability Haar is between
\(e^{-l}/Z(l)\) and \(e^l/Z(l)\). Since
\(0\le(\log Z)'(l)<1\), the upper ratio is increasing
and the lower ratio decreasing with \(l\), so both
are enclosed by the bounds with \(l=5\beta\).
Averaging over the remaining temporal variables in the
reference law proves (4). If both temporal endpoints
are free, conditioning on the other one for this step
is legitimate regardless of their dependence. Integration
over finite compact variables of the positive continuous
tilt densities, after the isometric change of variable,
also gives a continuous positive density in the two
spatial arguments.

The reference kernel \(J\) thus has diameter at most
\(4(5\beta)=20\beta\) (the row density normalization
factor cancels). To apply the sharper factor, write the
two-slab kernel as a chain
\(x,s,s',z\), with \(J(s\mid x)\),
\(Z(|b+\beta s+\beta s'|)\), and \(J(s'\mid z)\).
Include the outer weights inherited from the actual
spatial columns and normalize the full enlarged joint
law once. If a temporal endpoint pair is fully pinned,
its rotation in this description is a deterministic
isometry and that map has prediction norm at most one.
For a free endpoint, adjacent joint marginals in the
enlarged chain have the kernel \(J\) multiplied by the
two single-end factors coming from the other chain
integrals. Both directions of its normalized conditional
prediction have norm at most \(\tanh(5\beta)\)
by the diameter comparison verified in the PAIR1b
review. The central \(Z\) kernel has norm at most
\((Z(2\beta)-1)/(Z(2\beta)+1)\) by that same comparison.
Prediction from \(x\) to \(z\) factors through the
rotated arguments with their actual centered marginals,
including the map on the right in its reverse direction.
For a leftover single slab use \(J(s\mid x)e^{\beta s\cdot y}\),
so the corresponding factors are \(\tanh(5\beta)\) if
free and \(\tanh\beta\) for the ordinary edge.

Pairing adjacent slabs between the queried times is
valid because each integrated intermediate spin is
strictly inside the free time interval and has a
linear spatial field. Outside tails become endpoint
factors. A traversed free slab contributes one \(J\)
factor even if both endpoints are free. Multiplying
all factors along the retained chain gives exactly (5)
with \(k_e\) the number of traversed slabs having a free
temporal endpoint. A zero exponent denotes one; at
zero coupling the spatial variables are independent.
No boundary slab outside the queried stride is counted
toward its contraction.

## 3. Geometries

With one active spatial column, every slab has at
most one active edge. Thus all temporal vertices
in all slabs can be free, including slabs not meeting
the active time interval. Those latter slabs contribute
constants to the spatial conditional law. Every
traversed slab has a free temporal endpoint.

For a direction and a proper spatial vertex color,
take all positive edges of that direction starting
at the chosen color. In any spatial face using this
direction, the two parallel edge tails are nearest
neighbors, so at most one belongs to the chosen
color. A face in the other two directions contains
no chosen edge. Every selected tail is isolated in the
induced graph of selected tails and cannot be the
head of another selected edge, since the two tails
in that case would be nearest neighbors. Thus each
free temporal tail in slabs meeting the active interval
touches precisely one active edge. This is also true
on both boundary slabs, where the other spatial
argument is fixed. Taking one head color works by
the same argument. On an all-even spatial torus
the summed parity gives two proper vertex colors.
For general periods at least four, color cycles of each
coordinate by alternating colors zero and one and,
if odd, assigning color two to the final site. Summing
the three cycle colors modulo three is proper since a
nearest-neighbor change alters one coordinate by a
nonzero residue. Hence three spatial directions give
a cover by six or nine classes as claimed. An induced
matching can free both endpoints of each edge, since
its free endpoint components have no cross adjacency.
It is also a valid spatial color: two edges of a
spatial face either touch or have adjacent endpoints.

The cited correlated-rotation example is an abstract
failure of product integration. For shared equiprobable
sign rotation and two dot-product values \(s_1,s_2=\pm1\),
the resulting matrix has diagonal entries
\(\cosh(2\beta)\) and off-diagonal entries one. Its
determinant is positive for \(\beta>0\), ruling out
a rank-one product in those arguments. The example
requires no attainability claim for that rotation law
in a Wilson slab.

## 4. Exposed variance and a genuine plaquette control

The disintegration of the Wilson field given either
exterior is preserved when conditioning on earlier
readings of \(C,X\), which are exterior measurable.
Thus the CL score mixture uses the same conditional
law, even on a component conditioned on an exact
probe value for almost every prescribed probe.
Both score and output observation involve spatial
links only. Integrating the temporal variables
therefore preserves their joint marginal conditional
on \(B\). The sigma-field \(B\) is contained in
\(H\), so conditional total variance gives the
first line of (6) with the original CL bracket unchanged.

After fixing \(B\), the score arguments still free
are the chosen color links at the input time. The
observed output slice reveals the chosen color links
at the output time. The integrated conditional law of
these banks is a product of the actual column endpoint
marginals. Expand the input score in the orthogonal
centered-coordinate subsets as in CM Section 3.
A nonempty subset \(S\) has squared prediction norm
multiplier at most the product of the individual
squared bounds, which is at most their largest.
Since \(0\le\tanh(5\beta)\le1\), the largest bound
from (5) uses \(\min_e k_e\). The total loss in the
original CL experiment dominates its further-conditioned
loss given \(B\) and the output, by conditional variance
monotonicity. The resulting second line of (6)
can use the original CL brackets and the same stride
accounting as PAIR1b. Enlarging the free set removes
exterior conditioning and may increase the exposed
variance; no addition over different exteriors is
required by this comparison.

For the strict example, let the test be the real
spatial plaquette containing the selected edge at the
input slice. This is a gauge-invariant function of the
full field. At identity values for all other links it
reduces to \(\operatorname{Re}x=t\), including either
orientation of the selected edge. Given the one free
tail temporal link \(u\), each of \(x,y\) has five
other staples all equal to identity. Their shared
face has \(u_w=1\), giving the specified joint density
in \(x,y\). Terms involving only \(u\) are constant
under this further conditioning. At \(u=\pm1\),
integrating \(y\) makes the two weights on \(x\)
proportional to
\[
       e^{5\beta t}Z(\beta\sqrt{26\pm10t}).
\]
Write \(g(s)=Z'(\sqrt s)/(\sqrt s\,Z(\sqrt s))>0\),
as in PAIR1b. The derivative of the log ratio is
\[
  5\beta^2\{g(\beta^2(26+10t))
                       +g(\beta^2(26-10t))\}>0
\]
for \(\beta>0\). Hence under the minus measure
the covariance of \(t\) with this ratio is strictly
positive by the independent two-copy covariance
identity, since its marginal has nontrivial support.
Normalization of the plus density divides that
covariance by the positive mean of the ratio; the
two means of \(t\) are strictly ordered.

At a fixed finite lattice, conditional expectations
of the genuine continuous plaquette are continuous
functions of the pinned links, by positivity of the
partition denominator and compactness. The distinct
means therefore persist for \(u\) in disjoint open
neighborhoods of \(1,-1\), and for the other pins
in a common open neighborhood of identity. Each such
exterior has conditional positive probability of
both \(u\) neighborhoods, and the exterior neighborhood
has positive original Wilson probability. This proves
strict positivity of the extra variance in the first
line of (6) for this genuine plaquette in the
unselected Wilson field. The control gives no
quantitative bound for the special CL score functions.

## Scope

No lower bound for \(V_i(B)/E_i\) or the physical
exposure hypothesis of PAIR1b (10) follows from these
conditional estimates. At large bare coupling the
additional factor tends to one. Free temporal components
that intersect multiple active edges would need a
joint treatment of their restored spatial weights.
The reviewed result covers the separation hypothesis
and does not yield a full interacting-layer or
continuum gap estimate.
