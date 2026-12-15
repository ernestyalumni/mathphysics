# YM-R428c K4a. Physical SU(2) rank counts by total electric degree

## Registration before enumeration

Use spatial periodic cubic graphs of side L=4,6,8,10,12,14
with distinct positive links x,y,z from each vertex. The
vertex index is x+L(y+Lz) with each coordinate in [0,L-1].
Link e=3 vertex+axis with axes 0,1,2. Give link e a
nonnegative twice-spin i_e, total degree n=sum_e i_e.
The rank at fixed labels is the product of local trivial
SU(2) multiplicities at all vertices, with all electric
flux sectors included. Use a bit per positive seam in axis
order (x=1,y=2,z=4), exponent given by the sum of i_e on
the links crossing the seam. Evaluate **every** physical
state of total degree n<=12, not a cap on a single link.
The degree controls a possible all-spin trace upper at
long periods. No simulation, magnetic interaction or
continuum interpretation of these dimensions.

## Combinatorial claims to check

1. The stack implementing ordered SU(2) fusion paths at
   each vertex gives a strand pairing with no same-bond
   turn. Together with through-link wiring this encodes
   each basis index into a multiset of primitive,
   unoriented, cyclically nonbacktracking closed walks.
   Split repeated powers into copies. Recover the labels
   and the fusion paths from the local transition counts.
   For separate commuting link weights the physical rank
   polynomial is bounded coefficientwise by the formal
   series det(I-B)^(-1/2) for the weighted oriented-edge
   nonbacktracking matrix B. Keep flux signs as group
   algebra variables, never take a nonnegative comparison
   after specializing them to negatives. Distinguish this
   from the diagonal supremum with exponent -2 in R131.
2. At connected support, the strand circuits can be
   joined at a common vertex by one of two cross-pairings
   without creating a reversal. A single walk can therefore
   enumerate all **labels**, after which the actual vertex
   multiplicities must still be evaluated.

## Exact first comparison

Use roots at the vertex 0. For L in increasing order
and n=4,6,8,10,12 in increasing order generate all
directed walks of length n from zero that return to zero,
excluding reversals of consecutive steps including at
closure. Use all six initial directions. Record their
counts per flux. The sorted list of n positive link
indices with repetitions is the key of a rooted connected
label. Deduplicate these keys. For each compute

- flux f and number v of distinct incident vertices,
- profile p=sum_{i_e>0}16^(i_e-1), a code for the histogram
  of positive labels through n=12,
- physical dimension d by the product of local invariants.

One CUDA calculation enumerates words in base five after
the initial step and uses Clebsch-Gordan recursions.
The independent CPU calculation joins two paths of equal
length at a common endpoint and computes local multiplicity
by weight-zero minus weight-two coefficients. Compare all
data between the two GPUs and the second model family's
CPU reader. Require identical SHA-256 for the canonical
binary stream over every rooted label ordered by (L,n,key).
Each row consists of four unsigned bytes L,n,f,v followed
by the n sorted uint16 link indices and uint32 d, all
little-endian. Check separately the following text rows.

    w L n f count            all n and f, even if zero
    r L n f v p keys sum_d   nonempty classes
    k L n f v p d key...     all individual labels at n<=8

Use the desktop RTX 3060 and laptop RTX 3070 in separate
claims plus one niced CPU each. Use the Mac mini on
one independent niced CPU for the second algorithm if
available, otherwise one niced desktop core. Stop if a
buffer guard or exact integer check fails. Rerun any
corrected implementation with a recorded amendment.
Store bulk data outside version control. Use the same
laptop secondary scratch volume as the earlier controls.
Use a separate single core for final reduction.

## Disconnected ranks and upper comparison

Let C_{n,f} be the connected count on the whole lattice.
Each rooted rank contribution has weight L^3/v by
translation. Require integrality of the aggregated classes.
For n<=12 there are at most three connected components.
Sum ordered products for exactly two and three, requiring
disjoint **vertices**, divide by the factorial, and combine
the fluxes by XOR. For a pair of components A,B their
overlap count is L^3 times the sum over both rooted at 0,
weighted by the product of dimensions divided by their
number of common vertices. For three components only
degree four can occur in each. Use inclusion-exclusion
of the three pairwise overlap events, including chains
and triangles. Cross-check by an independent reduction
with separately generated neighbor sets. Report ordered
pair and triple counts before division, C and the full
rank R for each degree and flux, including zeros. The
degree-zero state has flux zero.

Let w_{n,f} be the directed walk count at vertex zero.
Compute the primitive multiset majorant D by
  D_{0,f}=1[f=0],
  2 n D_{n,f}=L^3 sum_{j=4..n,g} w_{j,g} D_{n-j,f XOR g}.
An independent reader must instead remove shorter powers
to get unoriented primitive counts and expand the multiset
series or its equivalent recurrence. Require agreement,
integrality and R<=D in every flux. Do not conflate
connected physical ranks with the logarithm of D.
Test the wrong seam, a missing invariant multiplicity,
an omitted closure constraint, reversed orientation
counting, a lost component exclusion and a missing
factorial. Require all new readers and decision rules
committed before the numerical work.

## Predictions

1. At n=4,6 the physical and determinant counts agree
   in every sector. At n=8 the physical total is strictly
   below the majorant on each side.
2. For n=4 the neutral rank is 3 L^3 on all sides with
   an additional L^2 per one-bit sector precisely at L=4.
   At L>=8 the n=6 rank is 22 L^3 with no winding.
3. No degree n < L times the Hamming weight has positive
   physical rank in that flux. The bound is attained at
   every nonzero Hamming weight with minimal degree <=12.
4. For L=14 the walk counts per site at n=4,6,8 are
   24,264,4584. At L=10 the n=10,12 values are 88566,
   1752096 as in R84b.
5. Some connected labels at degree eight have dimension
   larger than one, and at least one degree-twelve
   connected rank exceeds two on every side.
6. The upper-to-actual total rank ratio at degree twelve
   on L=14 is below 1.05. This ratio by itself gives
   no bound on the high-degree remainder.
