# YM-R428c C5a. Haar moments and winding-loop channels on the spatial two-cube

## Result

On the C2 lattice take \(M=\sum_P\chi_1(U_P)/2\) and
let \(B_j\) be the **unscaled** trace around the two positive
x-links at transverse site \(j=y+2z\). All expectations below
are over independent probability Haar variables on the 24 bonds.
The constant and the four winding loops have unit norm and are
orthogonal. For \(h=0,1,2,3\) the following entries determine
the full matrices by translation.

| k | \(\mathbb E M^k\) | \(\mathbb E B_0^2 M^k\) | \(\mathbb E B_0 B_1 M^k=\mathbb E B_0 B_2 M^k\) | \(\mathbb E B_0 B_3 M^k\) |
|---:|---:|---:|---:|---:|
| 2 | 6 | 6 | 1/4 | 0 |
| 4 | 1713/16 | 429/4 | 35/4 | 3/4 |

The diagonal fourth moment is **larger** than the vacuum value
by \(3/16\). The preregistered equality in C5a-3 failed. Two
wrapping planes contain the selected winding loop. In each
of these contributions a fourth moment of an SU(2) character
replaces its second moment.

## Labels

**Reproduced** for both exact implementations and the channel
inventory. **Conjectured** for the paper argument pending review.
**Inconclusive** for the gap from these moments alone.

## Evidence

### 1. Surviving products and elementary integrals

A positive link and the positive link returning from its
neighbor are distinct. A center flip on any one of them kills
a monomial with an odd incidence there. At order two the
vacuum and loop diagonal keep just the 24 repeated squares.
In the diagonal product one can always integrate a square bond
outside the loop. The single half trace \(X_P=\chi_1(U_P)/2\)
has second moment \(1/4\) and fourth moment \(1/8\). Indeed
\(\chi_1^2=1+\chi_2\), and both summands are orthonormal.
The same private-bond integration works for a pair of distinct
squared faces in the fourth moment, since distinct faces share
at most two links and a loop uses at most one of either face.

A strip joining adjacent loop sites i and j consists of two
x-extended squares along the same transverse positive bond
direction, with complementary x starts. There are two choices
of the transverse positive bond between those sites. At fixed
x bonds, integrate the two transverse links of the strip.
The result for the product of its two \(X_P\)'s is
\(B_i B_j/16\). To see this, write the unscaled traces as
\(\operatorname{Tr}(A V C^{-1}U^{-1})\) and
\(\operatorname{Tr}(D U F^{-1}V^{-1})\).
Integrating V gives
\(\operatorname{Tr}(C^{-1}U^{-1}A D U F^{-1})/2\).
The conjugation average over U gives
\(\operatorname{Tr}(AD)\operatorname{Tr}(CF)/4\).
The two half traces supply the remaining factor \(1/4\).
Reversing the strip interchanges the two sites.

Here is a direct finite exhaustion rule for the parity classification.
Index the bonds by \(3v+a\), with v a three-bit vertex and
a the axis bit number, x first. Use the four members of
\[
 F(v,a,b)=\{(v,a),(v\oplus2^a,b),(v\oplus2^b,a),(v,b)\}
 \quad(a<b)
\]
as a 24-bit mask. For each nondecreasing k-tuple of masks
take its XOR. Compare with zero, or with the XOR of the two
loop masks. The table lists the counts **before** multiplying
by the multinomial coefficient. Each row for a neighbor is
for one fixed neighbor. Both implementations repeat this test.

| Target | Repeated face at k=2 | Strip at k=2 | Single face four times | Two doubled faces | Strip and a doubled face | Four distinct faces |
|---|---:|---:|---:|---:|---:|---:|
| Empty | 24 | 0 | 24 | 276 | 0 | 6 |
| Neighbor | 0 | 2 | 0 | 0 | 48 | 0 |
| Opposite | 0 | 0 | 0 | 0 | 0 | 8 |

For the empty target the six sets of four distinct faces are
the coordinate tori. Each consists of two complementary strips
with disjoint transverse links. Their product integrates to
\(1/256\) by the strip formula. With \(B_0^2\) inserted there
are two planes where \(\mathbb E B_0^4=2\) gives \(2/256\).
The other four give \(1/256\) since they contain no bonds of
the loop. Thus the vacuum fourth moment is
\[
 24/8+6\binom{24}{2}/16+24\cdot6/256=1713/16
\]
and the diagonal excess is \(24\cdot2/256\).

For a neighbor, each strip gives \(1/16\) with the two loops
inserted. There are two orders and two strips. At fourth order
an extra doubled face distinct from the strip has a private
bond and costs \(1/4\). If one strip face is tripled instead,
use \(\chi_1^3=2\chi_1+\chi_3\). Its degree-three character
cannot pair with a fundamental on a shared transverse bond,
so cubing the half trace multiplies the integral by \(1/2\).
The sum is \(2\cdot22\cdot12/64+2\cdot2\cdot4/32=35/4\).
For opposite sites the eight sets are the two routes via an
intermediate neighbor, with two choices per strip. Each
integral is \(1/256\) after the intermediate loop is squared.
The total is \(8\cdot24/256=3/4\).

### 2. Intermediate electric eigenvalues

Set \(r=a_1(t), x=r^2\), and write J for the **simple** adjacency
of the four transverse sites. Distinguish the four-dimensional
projection P onto the \(B_j\)'s from a plaquette. Let \(D\)
be the normalized electric convolution of C2. The contributions
to \(PM^2P\) from the intermediate D labels are as follows.
If eigenvalues coincide the contributions should be added.

| Intermediate eigenvalue | Matrix of the contribution |
|---|---|
| \(x^3\) | \(4I\) |
| \(x^2\) | \(I/2+J/4\) |
| \(a_2x^2\) | \(3I/2\) |

For a fixed loop, 16 faces are disjoint in links. Each produces
six fundamental bonds at squared norm \(1/4\). The remaining
eight touch exactly one link. On that link \(1\otimes1=0\oplus2\)
in twice-spin notation. Projecting to zero integrates the common
link, with coefficient \(1/2\) from fundamental orthogonality
and \(1/2\) from the half trace. The remaining four-bond character
has unit norm. This gives \(1/16\) at label zero and
\(1/4-1/16=3/16\) at label two. For neighboring loops the only
common intermediate labels are those with four fundamental
bonds, from the four ordered paths already counted. No labels
match at opposite sites. The exact inventory below checks every
pair of output labels by two methods. For the vacuum, M produces
only elementary four-link squares at eigenvalue \(x^2\), with
total squared norm six.

For each character of the two transverse translations put
\(d\in\{2,0,-2\}\) equal to its J eigenvalue. The multiplicities
are \(1,2,1\). In the corresponding normalized loop combination
the second and fourth moments are respectively
\((13/2,6,11/2)\) and \((251/2,213/2,181/2)\). In particular
the second moment weight at \(x^2\) can vanish for one mode.

### 3. Independent contraction and reproduction

For a link appearing \(2p\) times, pair all occurrences. Opposite
directions give the two endpoint Kronecker deltas. Equal
directions give the two alternating tensors in the same pair
order. The common denominator is \((p+1)!\). One derivation
writes the SU(2) matrix as the linear image of a uniform point
on the real unit three-sphere in four coordinates. Sphere
moments pair their indices with denominator
\(4\cdot6\cdots(2p+2)\), by splitting a standard Gaussian into
radius and direction. The two-entry coordinate contraction
gives twice the delta product or twice the alternating product
by the elementary SU(2) matrix form. The \(2^p\) cancels.
The first reader sums the resulting binary constraints on all
trace indices, retaining each alternating sign.

The independent reader uses unit quaternion multiplication.
A gauge transformation along a spanning forest first sets its
links to one. Conditional on the forest, all remaining links
are still independent Haar variables by left-right invariance.
The first reader also evaluates the original and reduced words
and checks equality. The other reader expands scalar parts of
quaternion words, integrates coordinate monomials by separate
even moments on the sphere and restores the unscaled factors of
two on both winding loops. A separate set-based program repeats
the mask calculation and enumerates the final labels. These
readers were supplied by Claude Sonnet independently of the
matrix pairing implementation.

The design was frozen at `46a8ff7a`, the sources at `3269540f`.
A Python 3.10 parse failure before any diagram was produced
required explicit tuple parentheses in one dictionary key at
`11afad5c`. The results agreed on all 768 diagrams, 40 common
paths and ten moment sums. The controls rejected a merged
parallel edge, a missing zero channel, an incorrect loop
normalization and a single reversed link. C5a-1, C5a-2 and
C5a-4 held. The vacuum part of C5a-3 held, and its loop
diagonal prediction failed as explained above.

From `ledger/evidence/YM-R428c/haar` with OUT an existing
absolute output directory use Python 3.10 or later.

```sh
python3 -I -B pairings.py write "$OUT"
python3 -I -B geometry.py > "$OUT/geometry.txt"
python3 -I -B quaternion.py "$OUT/input.txt" > "$OUT/independent.txt"
python3 -I -B pairings.py verify "$OUT" > "$OUT/verify.log"
HASHFILE="$PWD/results.sha256"
(cd "$OUT" && sha256sum -c "$HASHFILE")
```

## Not done / not checked

The moments are exact single-slice Haar integrals. They do not
by themselves control a nonzero magnetic coupling, a growing
spatial lattice or the continuum limit.
