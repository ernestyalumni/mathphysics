# YM-R428c K5c1. Open spatial SU(2) cube, recoupling and moment tests

## Scope

Use one ordinary open spatial cube, eight vertices and twelve
distinct edges. Include all six elementary faces with equal
weight, full SU(2) gauge projection at all eight vertices,
probability Haar measure and no fixed boundary values.
There are no center windings on this graph. The same side-one
spatial geometry occurs in R80a, whose weak-coupling limiting
argument is a different calculation. Use dimensionless
rotor H=K-u S/2, S=sum of six fundamental plaquette traces,
2K=sum i(i+2) at twice-spin labels i. This is a small
nonperturbative control for K5b, outside its large periodic
cube theorem. K5c1 tests only the finite tensors and exact
moments. Spectral, thermal and trial-basis decisions will
be registered on a separate pin before those runs.

## Canonical state and transfer file

Vertex bits are v=x+2y+4z. For axes a=0,1,2 put
b=(a+1) mod 3, c=(a+2) mod 3. Edge along a at coordinates
x_b,x_c has index e=4a+x_b+2 x_c. Its link matrix is
oriented from even to odd vertex parity. Face f=2a+w is
normal to a at x_a=w. List its four edges by increasing
index. A label word is sum i_e 16^e. Keep all 0<=i_e<=6
with total degree <=24 and an admissible triple at every
vertex (even total and all triangle inequalities). There
is one physical invariant per admissible trivalent vertex.
Sort the words by increasing unsigned integer.

Use a rational basis. For a vertex with edge labels
(A,B,C) in cyclic axis order (b,c,a), put
x=(A+B-C)/2, y=(B+C-A)/2, z=(C+A-B)/2 and h=x+y+z.
Set N_v=(h+1)! x! y! z! and R_I=product_edges(i+1)
divided by product_vertices N_v. The basis vector for word
I equals sqrt(R_I) times the normalized spin network with
invariant tensor proportional to [AB]^x [BC]^y [CA]^z
in the standard alternating two-spinor bracket convention.
Its norm squared is R_I. The empty vector and all six
single-face vectors have norm one. For a face insertion
S_f=Tr(U_f), each edge changes by one unit of twice-spin.

Use ascending mask=0..15 on the four sorted edges. A set
bit raises the corresponding label, a clear bit lowers it.
Reject out-of-domain target labels and inadmissible triples.
For each valid transition I to I' the predicted rational
coordinate of S_f in this basis is the product over the
four face corners of the following integers divided by the
product over the four face edges of (i'_e+1).

| Move on A,B | Factor at the source |
|---|---|
| ++ | (x+1)(h+2) |
| -- | 1 |
| +- | -(z+1) |
| -+ | y+1 |

Use exact reduced numerator and positive denominator.
Check this by an independent tensor calculation, including
relative signs. Omit no nonzero valid transition.

Use little-endian binary integers without padding. Write
one uint64 for the number of states, then all uint64 words.
Append one 16-byte row per valid transition, in ascending
(source index, face, mask) order. A row contains uint32
source index, uint32 target index, int32 reduced numerator,
uint32 denominator. Indices start at zero. The changed
edges determine the face and mask. No footer or extra count.
Compute SHA-256 of the entire stream. Require exact matching
digests for two CUDA devices and one independent CPU
implementation. Compare local formulas to the tensor
calculation and require exact weighted symmetry
R_target S_(target,source)=R_source S_(source,target).
Check all graph rows or justify reducing this test to the
corners. Also record the sorted state counts by degree.

## Contraction test

Use seven starting vectors, 0 the constant, 1 through 6 the
single-face fundamental traces in face order. Form all
columns S^l v_a for l=0..5 and a=0..6 in that order, plus
S^6 v_0. Every such column lies in the registered label
set because each action changes only four labels by one.
Take every upper-triangular pair of the 43 columns.
For each pair contract their ordinary Gram entry and
their Gram entry with 2K inserted. These are **uncut**
moment identities on the open cube. No transition outside
the retained set can affect them.

The primary contraction is in the rational spin basis
modulo enough distinct primes for exact signed integer
reconstruction. Use the first 17 primes starting at
1000000007, ascending and inclusive, checked by trial
division. Output raw rational residues, canonical in
[0,p), no scaling in the device file. At exponents l,r
the integer reconstruction multiplies by D^(l+r) with
D=420^4, divisible by every four-edge denominator.
These scalar products are then integers because the
leftmost starting row has R=1, S and 2K are self-adjoint
in that metric, and the scaled entries are integral.
Use the absolute bound 192 (12D)^12 from ||S||<=12,
2K<=192 on the retained space, and unit test vectors.
Verify twice the bound is below the prime product.
Use centered reconstruction, then undo D. Report
prime, left column, right column, raw Gram, raw 2K
as space-separated integers in that order.

The independent reader uses no recoupling graph for
these moments. Use spin character convolution on the
closed two-dimensional cube surface. For six functions
of the oriented face holonomies with character coefficients
c_(f,j), their product integrates to
sum_j product_f c_(f,j)/(j+1)^4. For the kinetic entry
derive the integration-by-parts rule for powers of S
times zero or one marked fundamental character on each
side. Coincident marks use 4-chi^2 for the common-link
gradient product on each of four edges, opposite marks
share no link, and adjacent marks use the perimeter
character after fusing two faces. Check the sign by
direct group differentiation. Require exact agreement
on all 1892 scalar moments, including every zero and
all 16082 paired modular records per device.

## Execution and failure controls

Use the RTX 3060 and RTX 3070 for the recoupling graph
and modular contractions, one low-priority CPU helper
each. Use an independent model family's CPU implementation
on the Mac mini for the graph and one low-priority CPU
for the analytical reduction. Check machine availability
and record each claim and release in STATUS. Freeze
all sources before their corresponding measurements.
The graph can be tested separately before the scalar
moment gate. Preserve a partial run if it fails and log
any corrections before replay.

Reject a broken local mixed sign, a missing triangle or
parity rule, an interchange of new and old dimensions,
an unweighted Gram, a missing kinetic factor and omission
of the all-faces surface invariant. Keep failed decisions
distinct from incorrect output. Arithmetic agreement alone
does not verify the continuum interpretation.

## Predictions before any execution

1. At degrees zero, four and six the state counts are
   1, 6 and 16. No positive degree below four and no odd
   degree occur. Below degree 24 no label reaches six.
2. Some transitions are negative, although elementary
   vacuum-to-square matrix elements are all positive.
   Omitting the mixed signs will alter a closed moment
   within the registered range.
3. The vacuum moments of S of orders two and four are
   6 and 102 respectively. At order six the first extra
   term relative to treating the six plaquettes as
   independent is 45. No odd vacuum moment is nonzero.
4. At two powers on each side the vacuum 2K moment is
   16 times the fourth vacuum moment. At least one
   adjacent-pair 2K entry differs from an opposite-pair
   entry at the same exponents.
5. All three graph digests and both exact moment
   methods agree. A failed identity blocks use of the
   graph in the later spectral comparison.
