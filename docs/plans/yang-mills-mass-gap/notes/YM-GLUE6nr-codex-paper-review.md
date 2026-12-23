# YM-GLUE6nr. Independent paper review of weighted masks and signed-time reveal trees

Codex reader, December 23, 2026. Object YM-GLUE6n at
3d4feb5d43a21c0dbe8219367129de6c2d36a9b6, including its use of
GLUE6j (49c0cffc9), GLUE6ja (e16bce369), GLUE6m (b6f4e77d3) and
GLUE6l (be7fc7425).

**Verdict: ACCEPT conditional paper argument.** The mask-weighted
variance implication, fractional geometry bound, signed-time stopping
argument, absent-channel test, reduced shell and generic stabilizer
argument are correct in the specified geometries. This is an
independent reader of the Codex family, not a cross-family signoff.
No physical mask prices, exact integrals or numerical results were
obtained or rerun here.

## 1. Mask prices and allowed rows

A mask-specific reflected moment root gives the stated product
inequality (1) with separate b_M at each path occurrence. Within a
color the chessboard product uses one local function per enlarged box,
and the deterministic nonrevisiting path has at most one center in
that box. Taking a separate bound before applying color Hölder
preserves the product of the mask-specific prices. The prices refer
to one common color grid, not a patchwork of different grids in one
stationary path product.

The thermal price (2) is exactly the finite partition-function price
of GLUE6m (8). B(m) is the number of blocks at the base torus, and
the pure torus with the selected axes doubled has 2^d B(m) blocks.
Multiplying its pressure inequality by L B(m) yields the logarithm
of U_F U_1^(2^d-1)/D_1. The template F_M already includes q_M^L.
There is no second factor of L or missing normalization. This is a
check of the interface to GLUE6m, not an independent reexecution of
the thermal integrals.

For a deterministic ordered list of free neighbors, (3) adds only
the source and earlier siblings to the pins. A parent radius-two
bitmap suffices for its children's radius-one masks. More generally
a parent radius-(r+1) bitmap suffices for radius-r child pin data.
Any additional state labels used by the order or weights must be
specified in the row construction. Allowing extra completions is
conservative only when every actual history remains an allowed row.
All completions are taken jointly before the sum over children.

The fixed-state map T is monotone, positively homogeneous and
subadditive. With w>=1, Tw<=lambda w implies
T^h 1<=lambda^h w, and then T^h 1<=delta 1 for some h and delta<1
since the state set is finite. Conversely if T^h 1<=delta 1
and delta<=lambda^h<1, define

    w=sum_{j=0}^{h-1} lambda^(-j) T^j 1.

Then w>=1 and subadditivity gives

    Tw<=lambda [w-1+lambda^(-h) T^h 1]<=lambda w.

This proves the claimed equivalence for the chosen row envelope.
The weighted path sum is bounded from the leaves to the root using
(4) and dividing by the minimum positive terminal weight. The bound
does not charge unchosen later siblings as already revealed.

## 2. Independent fractional geometry calculation

For a displacement with j nonzero coordinates, intersection of the
two 81-cell boxes has 2^j 3^(4-j) cells, so the count outside the
parent box is d_j=81-2^j 3^(4-j). The four values are
27,45,57,65. A child sees at most these outside cells plus adjacent
later siblings. Each edge among the original free neighbors
contributes at most once to the latter count regardless of order.

The numbers of type-j offsets are 8,24,32,16. For each coordinate
where a fixed offset is nonzero, its permissible adjacent offset
coordinates have generating polynomial 1+t. For its zero
coordinates the polynomial is 1+2t. Removing the original offset
gives the type-neighbor rows

    (6,18,20,8)
    (6,12,12,4)
    (5,9,6,2)
    (4,6,4,0).

The proposed fractional shares S satisfy S_ij+S_ji=1 (with
S_ii=1/2). Their four row charges are, explicitly,

    3+15/2+2+1 = 27/2,
    7/2+6+4 = 27/2,
    9/2+6+3 = 27/2,
    7/2+6+4 = 27/2.

For an induced vertex set A this bounds its internal edge count
by (27/2)|A|. The full graph has 1080 edges and its sum of d_j
is 4160. The sum of d_j and the vertex degree equals 79 at every
type. Thus removing A lowers H by

    sum_{v in A}(d_type(v)+degree(v)) - e(A)
       =79|A|-e(A) >= (131/2)|A|.

Since H(full)=5240=(131/2)*80, equation (5) follows. This count
uses full sibling lists on the fitting periodic grids, where
offsets within radius two stay distinct.

At fixed depth D-1 each terminal center is at least one cell from
the test support. If it has zero free neighbors, the pinned
neighbors separate its free source from the test by plaquette
locality. The conditional variance increment is then zero.
Otherwise its trivial upper bound is no more than n times the
same upper bound (n>=1). It follows that n, although not strictly
positive on every state, is an admissible direct terminal weight
in the variance proof. Backward summation with (5) at each node
gives the stated factor lambda^(D-1) times at most 80 initially.
This is a bound on the variance, which does not require the
unweighted count of formal terminal paths to contract. The
strictly positive alternative n+eta follows with eta sufficiently
small when b<2/131 is common.

## 3. Directional stopping

For either sign, multiply (6) along the tree by the accumulated
weighted product and its accumulated signed exponential. Induction
from the leaves gives an upper bound w_epsilon(root) for the sum
of the terminal signed-exponential path weights. Before terminal
stopping each center is at least two cells from the support.
Therefore its earlier siblings cannot reveal the support. The
tree has finite depth on the torus since every previous center
remains pinned. No-child branches before stopping have zero
variance and need no terminal charge.

A path stopping within one cell of a test on a spatial slice has
absolute lifted time displacement at least D-1 from the original
time band. This follows from the circular time displacement, which
is at most the magnitude of any integer lift. Use the positive
or negative sign of (6) according to that lifted displacement.
Removing the signed exponential and the final positive weight gives
the stated e^(-gamma(D-1)) bound with the sum of the two weight
ratios. The stopping rule and path prices are geometric, independent
of link values, so (1) applies to every resulting terminal path.
The later time-band Cauchy-Schwarz inequality loses half the rate.
The ordered fixed-volume time return and separation limit in
GLUE6j give gamma/(2s). No reversed or physical-cutoff return
has been substituted.

## 4. Absent channels and pruned reveals

In a plaquette of directions i,j, its positive link anchors are
x,x+e_i,x+e_j (one occurs twice). The allowed differences are
therefore axial and oppositely signed two-coordinate differences.
Across cells of width at least two the possible nonzero offsets
are the eight axial and twelve mixed-sign offsets stated in
section 5. If all of these are pinned, no free link outside the
source shares its Wilson factors. In this geometry its row is
independent of the separator, so q_M=0 exactly, without a
restriction on beta.

After conditioning on pins and shell, factors meeting source or
hidden links cannot connect different components of their graph
defined by sharing a plaquette. Integrating the components that
do not meet source links yields factors independent of the source,
which cancel in the normalization of the source density. Thus the
conditional law of X given P and the full separator depends only
on P and S_0 as described by the author.

For a distant test f, X is conditionally independent of f given
P and the full separator, and its conditional law given the
separator depends only on S_0. By integrating the other separator
coordinates, X is conditionally independent of f and those other
coordinates given P and S_0. In particular

    E[f | P,X,S_0]=g_0=E[f | P,S_0],
    E[g_0 | P,X]=E[f | P,X].

Maximal correlation restricted to S_0 cannot exceed the full
separator bound. Absorb the variance as in GLUE6j, with g_0 in
place of g. If K is the collection of whole cells containing S_0,
then

    E[E[f | P,X,K] | P,X,S_0] = g_0.

The conditional law of total variance gives the claimed inequality
between the terminal variance given P,X after revealing K and the
variance of g_0 given P,X. The martingale comparison therefore uses
only the pruned list. Any omitted cell is still free. In particular
the full-list count (5) must not be reused for bounds on the
successors of a pruned list without another count. The note
explicitly distinguishes these two cases.

## 5. Generic corner stabilizer

For the GLUE6l singleton mask, pinned-cell face adjacency connects
all pinned cells in the radius-one box. The lower time layer is
complete and face-connected. Every pinned middle cell connects to
that layer. Every upper cell other than Y and the cell above C
connects to a pinned middle cell. The cell above C connects by a
lateral face to one of those upper cells. Within a pinned cell
its site hypercube is connected by links anchored there, and
face-adjacent pinned cells are joined by their pinned outgoing
links. Consequently all their sites lie in one pinned graph
component.

At width two take two elementary plaquettes in disjoint coordinate
planes from a lower cell corner. They use disjoint link sets and
their holonomies are independent Haar under the reference measure.
Almost surely they do not commute. The finite Wilson density is
strictly positive relative to Haar, so the same null-set conclusion
holds for the pinned marginal. A site gauge fixing the pinned links
must be transported along every pinned edge. At a loop base its
value must commute with both loop holonomies. For noncommuting
SU(2) elements this intersection is the center. Thus on the whole
connected component the stabilizer acts by a single common sign.

The beginning b=(1,0,0,0) of D has a pinned incoming v link
anchored at b-v in cell (0,0,0,-1). Its end b+t lies in Q.
The beginning h+t=(3,-1,0,0) of V has a pinned incoming v link
anchored at h+t-v in cell (1,-1,0,-1). Its end h+t+x also lies
in Q. Both endpoints of each link are in the pinned component,
so D and V are fixed by every such generic stabilizer. Additional
far pins cannot enlarge that stabilizer.

At the central pin assignment the stabilizer may be larger.
The strict GLUE6l lower covariance survives on an open neighborhood
by continuity of the normalized finite integrals. Noncommuting
pinned-loop holonomies hold almost everywhere there. For each
fixed such pin assignment the compact stabilizer can also average
the chosen separator prior. Covariance of the conditional source
channel makes the joint law the corresponding average of pushed
joint laws. Since D and V are themselves fixed by the stabilizer,
their joint law remains the same. Thus merely restricting the
arbitrary-prior test to stabilizer-invariant functions does not
remove the GLUE6l obstruction.

No conclusion is made here about realization of these coordinate
tests as conditional predictors of actual distant gauge-invariant
readings, or about the true separator prior or probability of a
reflected neighborhood in the ordinary Wilson law.

## Scope

All these results are conditional. They refine the geometric or
local reductions, and none establishes the required stationary
mask moments at the target or along the running coupling. No
measurement, independent numerical replay or branch integration
was performed.
