# YM-GLUE6ui. Fractional Hölder propagation on arbitrary cell grids

Paper derivation after GLUE6j 49c0cffc9 (conditional
martingale shell paths), GLUE6ja e16bce369 (regular-grid
chessboard variant), and the recurrent-mask obstruction
GLUE6u c0c976157. The general 625-color conditional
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
