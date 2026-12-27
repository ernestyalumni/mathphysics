# YM-GLUE6ui. Fractional Hölder propagation on arbitrary cell grids

Paper derivation after GLUE6j 8a32c425f (conditional
martingale shell paths), GLUE6ja be48653eb (regular-grid
chessboard variant), and the recurrent-mask obstruction
GLUE6u 7159ab31f. The general 625-color conditional
moment order can be replaced by a fractional exponent
at most 256 once all four cell counts are at least six.
On large lattice periods with variable widths from the
specified interval, the conditional exponent can in
fact be exactly 81. Nothing here evaluates the underlying
Wilson moment.

## 1. A translated family of disjoint read boxes

Write the four-dimensional coarse-cell torus as

    G = product_i Z/(n_i),       N = product_i n_i,

with circular maximum distance. Assume n_i>=5 as in GLUE6j.
Let k_i=floor(n_i/3), r_i=n_i-3k_i in {0,1,2}, and choose

    S_i={0,3,...,3(k_i-1)} subset Z/(n_i),
    S=product_i S_i,           K=|S|=product_i k_i.

Any two distinct points of S differ in some coordinate
by circular distance at least three. Indeed the usual
successive gaps in S_i are three, and the final wrap
gap is 3+r_i>=3. Thus for every translate S+a, the
radius-one cell boxes B(c) about its distinct members
are pairwise disjoint. This remains true with unequal
lattice widths of the coarse cells. Cells partition the
positive link variables by anchor, and distinct sets of
cells own disjoint link variables. No probabilistic
independence is asserted by disjointness.

Use all N labeled translations a in G, retaining
multiplicity when different translations give the same
set. Each center c belongs to exactly K of those
labeled translates: the labels are precisely a=c-u
for u in S, all distinct. Define

    L=N/K = product_i n_i/floor(n_i/3).                      (1)

L need not be an integer. This is the exponent of the
conditional moment in the next section, not a claimed
integer number of colors.

## 2. Fractional Hölder inequality

Consider any fixed deterministic reveal path in GLUE6j
(7). Its n visited source centers c_0,...,c_(n-1) are
distinct, because each previous center is pinned before
recursing. Each q_j=q(z_j)>=0 is a deterministic
local function of the links owned by B(c_j), with the
path's fixed geometric mask, evaluated on the same
ordinary Wilson configuration U. No reshuffling or
redrawing of the actual path pins occurs.

Assume the following uniform conditional moment input
for every allowed local mask and applicable cell geometry:

    sup_omega E_mu[q_j^L | U_(B(c_j)^c)=omega] <= b^L.       (2)

Here mu is the ordinary Wilson law, with the local
configuration under the expectation integrated in full
conditionally on the exterior. This is precisely the
type of input in GLUE6j (8), with exponent (1).
It is not an assumption of conditional small cost
along the actual filtration. At a fixed mesh the
local q_j are finite bounded nonnegative functions.
Real positive powers in (2) therefore pose no
integrability or sign problem.

For every translate label a define

    J_a = {j : c_j in S+a},       m_a=|J_a|,
    F_a = product_(j in J_a) q_j^L.

An empty product is one. Every index j appears in
exactly K lists J_a. Pointwise, including when any
factor is zero,

    product_(j=0)^(n-1) q_j
        = product_(a in G) F_a^(1/N),                      (3)

since a given power q_j^L on the right is applied K
times with overall exponent LK/N=1. Hölder's inequality
with N factors and each exponent N gives

    E_mu product_j q_j
        <= product_(a in G) (E_mu F_a)^(1/N).              (4)

The exponents used in Hölder itself are integer N.
The power L=N/K is simply a real power of the costs.

For a fixed translate label, the boxes B(c_j) for
j in J_a are disjoint. For one of the j, the product
of all the other q_i^L in that translate is measurable
with respect to the outside field U_(B(c_j)^c).
By (2) and the ordinary tower property,

    E_mu F_a <= b^L E_mu product_(i in J_a, i!=j) q_i^L.

Repeat this one-factor removal over the disjoint
boxes, obtaining E_mu F_a<=b^(L m_a). This reasoning
does not require the boxes to be noninteracting or
their fields independent. It uses exactly the
uniform exterior-conditional hypothesis (2).

Substitute into (4) and count multiplicities:

    E_mu product_j q_j
        <= b^[(L/N) sum_a m_a]
        = b^[(L/N) K n]
        = b^n.                                             (5)

This proves the same pathwise estimate as the
625-color argument, without an integer coloring.
For a more convenient uniform exponent L_0>=L, a
bound on the conditional L_0-th root by b implies
(2) by the monotonicity of probability L^p norms
(or conditional Jensen applied to the concave power
L/L_0). It suffices to have larger fixed powers for
a volume family rather than exactly (1) on each torus.

The proof is for distinct centers, as supplied by
the GLUE6j growing pinned set. If a different
recursion revisited a center, the product in J_a
could contain two factors reading the same box;
the single-factor conditioning step above would
not follow from (2) at the stated exponent.

## 3. Exponent bounds and the GLUE6u obstruction

For n_i=3k_i+r_i,

    n_i/k_i = 3+r_i/k_i.

If n_i>=5, each factor is at most five, so (1)
improves or equals the old coarse 625 exponent.
If n_i>=6, then k_i>=2 and each factor is at most
four. Hence L<=4^4=256. If all four n_i tend to
infinity, L tends to 3^4=81; L is exactly 81 when
all four counts are divisible by three.

For the specific multiples-of-ten grids of GLUE6u,
each factor is at most 10/3. Indeed n_i=10m with
m>=1; for m=1,2 the ratio is 10/3, and for m>=3
the remainder bound gives a smaller or equal
ratio. Thus L<=(10/3)^4=10000/81. The conditional
Hölder calculation is applicable on those same
grids, even when they are not divisible by three.

GLUE6u proves on its recurrent mask an actual
uniform conditional event of probability greater
than 10^(-150) on which q>1/30. As a function of
a candidate moment exponent L, that event supplies
the lower expression

    (1/30) 10^(-150/L).                                    (6)

For L=625 it gives the obstruction in that note.
For any L<=256, the expression (6) is strictly
below 1/(30 sqrt(10))<1/90<1/79 because
150/256>1/2. Thus that particular lower estimate
cannot contradict the unit 79 branching budget
at the new conditional exponent. This comparison
does not bound the actual moment from above:
the moment at the target Wilson coupling, and
the recurrent mask at that smaller exponent,
remain uncomputed.

## 4. Time return with fixed spatial counts

In a transfer limit the three spatial cell counts
are fixed while the time count n_t goes to infinity.
The limiting value of (1) is then

    L_infinity = 3 product_(spatial i) n_i/floor(n_i/3),

which need not equal 81. In particular if all
three fixed spatial counts are at least six, it
is at most 3*4^3=192. There is no interchange
of large spatial volume with the time return.
Choose temporal site periods through multiples of
3s, where s is the fixed temporal cell width of
GLUE6j. The time cell count is then divisible by
three and the exponent equals L_infinity exactly
at every such fitting period. On the GLUE6u
spatial multiples-of-ten family, taking temporal
cell counts through multiples of thirty gives
L<=3*(10/3)^3=1000/9.

If arbitrary temporal counts n_t>=6 are preferred,
the uniform exponent 256 works for all these tori.
Alternatively any fixed exponent strictly greater
than L_infinity eventually bounds (1) along the
time return. In all cases the conditional moment
root bound b must be uniform along the relevant
temporal family. None of these limit statements
supply such a bound for Wilson theory.

With b<1/79 positive and uniform as above, insert
(5) into the unchanged GLUE6j path count
80*79^(n-1). The path sum is at most
(80/79)*(79b)^n. The square-root variance-to-
covariance step in GLUE6j makes the same spectral
deduction

    m_lat >= log(1/(79b))/(2s).                             (7)

Take the time period to infinity first, with the
spatial torus and separation fixed, and only
then take the separation large, using the standard
transfer identification of GLUE6j. A volume-uniform
rate follows only if the b bound holds over the
desired spatial volumes as well. This fractional
packing changes the needed moment order, not the
lattice-to-physical time conversion in (7).

## 5. Exact divisible-by-three cell counts using variable widths

Fix integer s>=2. Let a spatial lattice side have
integer length M>=6s. We want at least five cells,
widths from [s,2s-1], and a number divisible by
three. Choose

    n = 3 floor(M/(3s)),     R=M-ns.

Then n>=6, n is divisible by three, and
0<=R<=3s-1. Total capacity for width increments
above s is n(s-1), which satisfies

    n(s-1) >= 6(s-1) >= 3s-1

for s>=2. Therefore choose integers
r_1,...,r_n in [0,s-1] summing to R, for example
by assigning min(s-1, remaining R) in each
successive cell until the remainder is zero.
The widths w_j=s+r_j satisfy

    s<=w_j<=2s-1,      sum_j w_j=M.

This is an explicit partition of every spatial
side M>=6s, without requiring the side length to
be divisible by s or by three. The threshold
6s is also necessary under the requirement of at
least five cells and a count divisible by three:
such a count is at least six, and each width is
at least s.

Apply this partition independently on the three
spatial axes. In time retain width s and choose
periods divisible by 3s. All four cell counts
are now multiples of three, so (1) equals 81
exactly at every fitting spatial size and time
period. The local GLUE6h/GLUE6j geometry extends
to unequal widths precisely because each cell
width remains in [s,2s-1], including the
anchor-separator argument checked in GLUE6hi.
At fixed s the finite list of possible local
width triples/masks therefore still suffices.
The spatial partition is fixed throughout a
time return; the temporal spacing s remains
unchanged in (7).

The moment premise must apply to these variable-
width local configurations. A bound proved only
for equal widths cannot silently be used on the
new shapes. The construction enlarges the
compatible volumes for the conditional
argument only when that uniform local input
is supplied.

## 6. Distinction from the chessboard route

The present proof uses conditional moments on
disjoint owned-link read boxes and ordinary
Hölder. It does not use reflection positivity,
congruence of the enlarged boxes, or an even
number of blocks in a periodic chessboard tiling.

GLUE6ja's disseminated static moments are different
inputs: their chessboard inequality uses a
regular tiling by congruent reflected site
boxes. The five-cell construction uses uniform
widths in each direction and cell counts divisible
by ten, giving 625. The closed-half three-cell
variant already uses 81 on uniform-width grids
with cell counts divisible by six, so the number
of three-cell boxes per direction is even.
One can continue to use that variant on those
fitting grids.

The translated packing S+a used here has gaps
three or more in cell units, and with remainders
can leave uneven gaps. The width partition in
Section 5 can itself be nonuniform. Neither of
these constructions provides the congruent
reflection embeddings needed for the existing
chessboard dissemination argument. Replacing
its static product moments by a fractional
disseminated formula on these grids would
require a separate proof. In particular the
present result cannot turn a marginal moment
bound or an incomparable chessboard estimate
into the conditional bound (2).

The physical local moment premise and any
running-coupling uniform bound remain open.
This note establishes only the sharper
geometric/fractional propagation of a supplied
conditional estimate. No physical calculation,
numerical search, or resource claim was needed.
Independent mathematical review requested.

## 7. Any packing, and weighted path-specific Hölder

The translation argument does not need the packing to be a
Cartesian product. Let S be any set of coarse-cell centers with
pairwise circular maximum distance at least three, and let
K=|S|>0. All N translates of S give exactly the same proof of
(3)-(5) with L=N/K. In particular if K_max is the maximum size
of such a packing, L=N/K_max is optimal among uniform-coverage
fractional schemes on this torus. Indeed a weighted family of
packs with weights summing to one has sum of its center coverages
equal to the weighted average packing size, at most K_max.
A uniform coverage p therefore obeys Np<=K_max. Translates of
a maximum packing attain that bound by the uniform multiplicity
count used in Section 2. There is no assertion that the product
packing in Section 1 always maximizes K. When every n_i is
divisible by three, it is optimal because the disjoint B(c)
each contain 81 cells, so K_max<=N/81, already attained by the
product packing. No optimization search is required for the
proved bounds on other volumes.

One can improve further by using packs on each actual
deterministic path rather than requiring coverage of every
torus center. Let its indices be J={0,...,n-1}. Let S_r
be any finite family of subsets of J whose read boxes
are pairwise disjoint within each subset. Give them
weights alpha_r>=0 with sum_r alpha_r=1, and suppose

    p_i = sum_{r : i in S_r} alpha_r > 0
                      for all i in J.                        (8)

Thus p_i<=1. Omit every zero-weight pack. Empty positively
weighted packs are allowed, with product equal to one.
For each i define the available conditional moment root

    b_i(ell) = sup_omega
         (E_mu[q_i^ell | U_(B(c_i)^c)=omega])^(1/ell),
         ell>=1.                                           (9)

It may depend on the local read mask, width geometry,
and volume. A supplied upper bound for this expression
may replace b_i(ell).

Put L_i=1/p_i and F_r=product_{i in S_r}q_i^(L_i).
Pointwise the weighted product identity is

    product_i q_i = product_r F_r^(alpha_r),                 (10)

since sum_{r containing i} alpha_r L_i=1.
If a q_i is zero then at least one positive-weight pack
contains it and both sides are zero. Otherwise the identity
follows from the ordinary exponent law. No zero-to-zero
power is used. If one alpha_r is one, all other weights
are zero and (8) forces that single pack to cover the path.
The following proof in that case is just one conditional
removal per disjoint box. Otherwise apply weighted Hölder
with exponents 1/alpha_r to (10):

    E_mu product_i q_i <= product_r (E_mu F_r)^(alpha_r).

In each pack, condition outside B(c_i) and remove its
factor as in Section 2, now at that particular L_i.
This gives E_mu F_r<=product_{i in S_r}b_i(L_i)^(L_i).
Therefore

    E_mu product_i q_i
       <= product_r product_{i in S_r} b_i(L_i)^(alpha_r L_i)
       = product_i b_i(1/p_i).                              (11)

If b_i(L_i)=0, the nonnegative factor q_i has zero
moment and is zero almost surely, giving a zero path
product. This case also satisfies (11). A coverage p_i=1
is allowed and means that ordinary first conditional
moment suffices for that index. The argument requires
positive coverage for each index whose cost is present.

The moment root b_i(ell) is nondecreasing in ell.
Allocating greater pack coverage p_i to a position
uses a smaller, potentially more accessible exponent
there. The expense may be a greater exponent at
other positions. Equation (11) is an upper bound with
deterministic mask/geometry choices and deterministic
pack weights; no use of actual sampled values is
needed to pick a favorable pack family. A pathwise
proof of a contraction must still control the sum
of these upper bounds over all paths in GLUE6j.
Improving a selected path is not a control of that sum.

## 8. Explicit two-type pack allocation on the GLUE6u recurrent path

Here is an exact path-specific geometry to which (11)
applies, including when the singleton axis called t in
GLUE6u is spatial rather than the actual periodic time
direction tau. Translate the initial center to zero,
and write the successive centres in the special axis
coordinates of GLUE6u (2) as

    P_i = -i(2t+x+u+v),
    C_i = P_i-t.

Number these centers chronologically by j=2i at P_i
and j=2i+1 at C_i. The special t coordinate is then
-j and each of the other three coordinates is
-floor(j/2). Two centers separated by k=1 or 2
chronological positions have maximum cell distance
k and their radius-one boxes intersect.

For k=3,4,5, the special t coordinate displacement
has absolute value k. On a fitting torus of GLUE6u
with every cell period at least ten, its circular
distance is at least three, even if the special
t is a spatial axis. For k>=6, if the special t
is actual time tau, the actual time displacement is k.
Otherwise the actual time displacement along the
GLUE6u path is at least floor(k/2)>=3. In either
case GLUE6u uses a sufficiently large time period
for each fixed finite prefix that there is no wrap
shortening in this actual time coordinate. Thus every
pair with chronological separation at least three
has disjoint read boxes. This proves that on those
fitting time-return prefixes the read-box intersection
graph is exactly the square of the ordinary index
path: a conflict occurs at index separations one or two.

A first explicit pack family consists of the three
index residue classes modulo three, each assigned
weight 1/3. Their read boxes are disjoint and every
position has p_i=1/3, so (11) requires only exponent
3 along this particular recurrent path, rather than
the uniform spatial packing exponent. This observation
does not improve the uniform exponent on all possible
GLUE6j paths by itself.

There is an exact two-type coverage tradeoff. Let p_P
and p_C be fixed coverages for the P and C positions
of a prefix with at least four centers. Every triple
of consecutive centers forms a clique of mutually
intersecting read boxes, so a pack contains at most
one of the triple. Averaging over pack choices gives

    p_P>=0, p_C>=0,
    2p_P+p_C<=1,   p_P+2p_C<=1.                             (12)

These constraints are also sufficient for such
two-type coverage by a convex combination of
four elementary schemes:

- Empty pack, giving coverages (0,0).
- Two P-only parity packs, containing P_i with even
  or odd i respectively, each weighted 1/2 within
  that scheme. Their chronological spacing is at least
  four. This gives (1/2,0).
- The three index-modulo-three packs above, giving
  (1/3,1/3).
- Two C-only parity packs with weights 1/2,
  giving (0,1/2).

The four coverage vectors are exactly the vertices
of the polygon (12), and restriction of each pack
to a finite prefix preserves its coverage for every
existing index. To apply (11), choose a point with
p_P,p_C both positive.

The expensive recurrent 66-neighbor mask in GLUE6u
occurs at C_i. For an explicit asymmetric allocation,
give each of the three modulo-three packs weight 1/5,
and each of the two C-only parity packs weight 1/5.
These five weights total one, and yield

    p_C=2/5,  p_P=1/5,
    L_C=5/2,  L_P=5.                                      (13)

Each C position occurs once in a modulo-three pack
and once in a C parity pack. Each P position occurs
only in its modulo-three pack. If b_C(5/2) and b_P(5)
are uniform conditional root bounds over their
respective mask histories on a given path, an even
prefix with h P centers and h C centers satisfies

    E_mu product_path q <= [b_P(5) b_C(5/2)]^h.

For a prefix with unequal type counts, use their
actual exponents in (11). More generally the upper
edge p_C in [1/3,1/2), p_P=1-2p_C is realized by
mixing the three-color scheme with total weight
3p_P and the C parity scheme with remaining weight.
This permits trading a smaller required moment power
at C for a larger one at P. No actual values of the
conditional moments at those powers are obtained
here. In particular the GLUE6u rare-event lower
bound at moment625 supplies no refutation of these
smaller path-specific moment orders, but this
geometry alone establishes neither a bound on the
true recurrent product nor a uniform contraction
over all paths.

No computation or resource claim was used for these
extensions.
