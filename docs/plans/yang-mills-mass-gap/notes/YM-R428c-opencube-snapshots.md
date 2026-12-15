# YM-R428c K5c6a. A symmetry-resolved snapshot tensor on an open SU(2) cube

## Result

All **55,800 integer entries** of the overlap, kinetic
and plaquette forms agree. Each GPU produced the same
669,600 modular triples in 36 fields. Centered reconstruction
matched a separately written integer implementation run on
the Mac mini. The RTX 3060 and laptop RTX 3070 ran the
same CUDA source. A single-field comparison against the
independent calculation preceded both full runs.

The inputs are the approximate Schur vectors from K5c3
at `05e2d48e`, along with the seven free vectors.
The resulting matrices include every cross term between
those snapshots within the same representation. They
allow a later reduced-subspace test at an intermediate
coupling, without using its own snapshots. This is
[eigenvector continuation](https://arxiv.org/abs/1711.07090)
on the small open geometry. The arithmetic alone establishes
neither acceptable retention nor a spectral error.

## Construction and symmetry check

Use the word order, metric R and \(H(c)=K-cS/2\) of K5c1
at `8745f2a9`. Let \(w\) be the nonnormalized face seed
in A, E or T. Let \(z\ne0\) and Y be the proposed root
and approximate complementary solve from K5c3. In either
scalar column reconstruct
\[
                 -3c\,e_0/z+w-Y.
\]
Here \(e_0\) is the free vacuum and \(w\) is the sum of
the six faces. Indeed the vacuum row applied to the face
seed is \(-3c\). Multiply the negative-root G column
by \(-z/(3c)\) so that it has unit vacuum component.
The positive-root A column keeps its unit coefficient
on w. These normalizations simplify interpolation near
zero. Neither orthogonality nor exact solutions are
assumed. For the other sectors begin with \(w-Y\).

The cubic action on label words is ordinary permutation
in the K5c1 chart. At a vertex, an odd axis permutation
of the cyclic bracket convention gives \((-1)^h\),
where h is half the incident label sum. Over the cube
the product is one, since \(\sum_v h_v\) is the
total degree, even by the black-vertex parity test.
On reversing the bipartition use unitarity of each
link matrix and interchange of its endpoints. This
conjugates the contracted function because the vertex
coefficients are real. The function is itself real.
Indeed complex conjugation of SU(2) matrices in the
spinor basis is simultaneous conjugation by the
fundamental alternating form, and the same holds in
the symmetric powers. Invariance at every vertex
removes this common transformation. For the arithmetic one may also use just the
permutation action on the label Hilbert space. Every
generator preserves R and K and permutes the entire
weighted graph through degree 24, as verified on each
entry. This suffices for the compressed forms.

The G and A representatives are invariant. The T
representative changes sign under the first coordinate
flip, is fixed by the other two and by exchange of
the other axes. Its three cyclic images therefore have
distinct flip characters, and their span carries the
ordinary three-dimensional signed permutation action.
For E, all flips preserve the input and exchange
of the first two axes negates it. This condition
alone would allow the sign representation of the axis
permutation group. With \(\rho\) the three-cycle, apply
\[
               (2-I_\rho-I_\rho^2)/3
\]
to remove the cyclic invariant component. This operation
does not change the seed. The resulting vector and
its two images sum to zero, and the transposition
negates the first and exchanges the other two with
a minus sign. This is the two-dimensional standard
representation. The test confirms the generator
identities in the integers.

The projection changed the rounded E vector in **56
of 57** positive-coupling cases, before the link cap.
This is a count of nonzero corrections. It does not
measure their size. K5c3's earlier scalar residual
identity allowed an arbitrary finite Y, with all its
entries included in the residual, so those enclosures
do not require this additional symmetry of Y.
Here it is needed to use one representative to compute
a full multiplicity-two trial compression.

All caps preserve the group. For each copy of a given
type one uses the same abstract representative. The
invariant forms between copies thus have the same
entries for each member in an orthogonal basis of
equal-length representatives. This follows directly
from the distinct T flip characters and cyclic
permutation, and for E from the sum-zero relation
and the transposition on the three cyclic images.
For different types the forms vanish. Both scalar
columns are required. At \(c=2,d=20,J=5\), the
G,A overlap and their Hamiltonian entry are both nonzero.

## Data and controls

The 20 couplings include the free endpoint. There are
40 scalar columns, 20 doublet representatives and
20 triplet representatives. For each value of the total
degree cut d and maximum link label J there are
1,240 upper triangular triples of forms. The table counts
changed triples from increasing J by one.

| d | Words including the seven free states | 1 to 2 | 2 to 3 | 3 to 4 | 4 to 5 |
|---:|---:|---:|---:|---:|---:|
| 12 | 368 | 1,197 | 1,121 | 0 | 0 |
| 16 | 1,922 | 1,197 | 1,121 | 1,121 | 0 |
| 20 | 8,168 | 1,197 | 1,121 | 1,121 | 1,121 |

The cap saturates at \(J=d/4\). At each vertex pair the strands between distinct
incident edges in the counts given by the three
triangle differences of K5c1. The strands then form
closed walks without any immediate reversal of a
geometric edge. After one traversal of a given edge
another traversal in the same direction needs at
least three intervening steps by bipartiteness and
the exclusion of reversal. For the opposite direction
the intervening walk must return to its starting
vertex without immediate reversal, requiring at least
four steps. Thus any one edge can occupy at most
a quarter of the positions, counting cyclically
and then summing over walks.
The code also checks \(4\max i_e\le d\) word by word.
At every cut the local matrix coefficient counts for
caps 1 through 5 are 5, 14, 30, 55 and 91. None of
these counts is the rank of a final spatial-slice trial.

The largest scaled coordinate needs 120 magnitude bits.
The registered twice-bound has 733 bits and the product
of primes has 1,077. The seed normalization, signed pole,
metric replacement, saturation, crossing and symmetry
controls passed. The design is `dd005980`, and both sources
are frozen at `43bd0988` in
`ledger/evidence/YM-R428c/snapshots`. The byte digests
in `results.sha256` cover the pilot, full streams,
unreduced columns, divisors and independent integer forms.

## Replay

Take SRC as the absolute directory above, GRAPH as
the K5c1 binary and EXPANDED as the K5c3 expanded rows.
With a fresh output directory and sibling evidence
under SRC's parent, run the following. For two hosts
copy the same input files and use the corresponding
model substring on each one. Bring the two text files
back before comparison. The independent Python program
reads the original inputs without the packed columns.

```sh
python3 -I -B "$SRC/prepare.py" "$GRAPH" "$EXPANDED" >prepare.log
python3 -I -B "$SRC/independent.py" "$GRAPH" "$EXPANDED" >independent.txt
nvcc --std=c++17 -O3 -arch=sm_86 -I "$SRC/../opencube" "$SRC/snap.cu" -o snap
./snap "$GRAPH" packed.bin 'RTX 3060' 1 >desktop-pilot.txt
./snap "$GRAPH" packed.bin 'RTX 3070' 1 >laptop-pilot.txt
python3 -I -B "$SRC/verify.py" pilot >check-pilot.log
./snap "$GRAPH" packed.bin 'RTX 3060' 36 >desktop.txt
./snap "$GRAPH" packed.bin 'RTX 3070' 36 >laptop.txt
python3 -I -B "$SRC/verify.py" full >verify.log
sha256sum -c "$SRC/results.sha256"
```

For a temperature or spectral evaluation, divide each
integer triple by \(R_0 r_i r_j\), and the last entry by
an additional D. Here \(r_i\) is the last column of
`scale.txt`, \(R_0=(10!(6!)^3)^8\) and \(D=420^4\).
The geometry, boundary conditions, and Schur solves are
those of the finite open cube. No statement at infinite
volume or vanishing lattice spacing follows.
