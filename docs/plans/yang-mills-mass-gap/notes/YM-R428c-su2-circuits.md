# YM-R428c K4a. Counting the physical electric states by closed walks

## Result

Fix a finite loopless unoriented graph. Use a separate
identity for each bond, including parallel bonds. On the
SU(2) gauge-invariant Hilbert space write \(m(\alpha)\)
for the dimension of the entire Peter-Weyl block with
twice-spin \(\alpha_e\) on every link e. Write
\(\mathbf z^\alpha=\prod_e z_e^{\alpha_e}\). On the
oriented arcs of the graph define
\[
  B_{\mathbf z}(a,b)=
  {\bf1}_{\operatorname{head}(a)=\operatorname{tail}(b),\
           b\ne\bar a}\ z_{e(b)} ,
\]
with \(\bar a\) the inverse orientation of the same bond.
The proposed multivariate coefficient bound is
\[
        \boxed{\displaystyle
        \sum_\alpha m(\alpha)\mathbf z^\alpha
          \preceq\det(I-B_{\mathbf z})^{-1/2}.}                 \tag{1}
\]
The right side is expanded at the origin with constant
one. The comparison holds separately for any prescribed
seam parities after grouping the **nonnegative coefficients**.
The exponent here belongs to the dimension count. It
cannot be substituted for the exponent in R131 or R428c D,
which address other quantities including a pointwise
diagonal estimate.

On an even periodic cubic spatial slice put \(n=|\alpha|\)
and \(B=B_{\mathbf1}\). All n are even in the physical
support, and the shortest possible nonempty n is four for
side \(L\ge4\). A cost \(k_\alpha\ge\kappa|\alpha|\)
as in K1 or K3a thus has a physical thermal trace bounded by
\[
 \sum_\alpha m(\alpha)e^{-q k_\alpha}
 \ \le\ \exp\left(\sum_{n\ge4}
                    \frac{\operatorname{Tr} B^n}{2n}z^n\right),
 \qquad z=e^{-q\kappa}<1/5 .                                   \tag{2}
\]
The finite test below counts states through degree twelve.
The right side of (2) includes the full tail and requires
no truncation in representation label. Including a
magnetic interaction requires another estimate.

## Labels

**Conjectured** under the source review convention for (1).
**Reproduced** for the finite geometry and spin counts.
**Inconclusive** for a continuum limit.

## Evidence

### 1. An injection for the dimensions

A physical Fourier coefficient is specified by an
intertwiner on every vertex. Peter-Weyl orthogonality
and Haar gauge averaging give
\[
 m(\alpha)=\prod_v
   \dim\operatorname{Inv}\left(\bigotimes_{e\ni v}
                                 V_{\alpha_e}\right).
\]
SU(2) self-duality identifies incoming and outgoing
representation types in this dimension. There is one
representation space per **end** of each link. There is
no additional square of the product of vertex dimensions.
For background on the gauge-invariant basis see
[Baez, Spin Networks in Gauge Theory](https://arxiv.org/abs/gr-qc/9411007).

Choose an incident edge order at each vertex. In this
paragraph the labels in that order are \(i_1,\ldots,i_a\).
By multiplicity-free pairwise Clebsch-Gordan fusion the
local dimension counts the paths
\[
 h_0=h_a=0,\qquad
 h_j=h_{j-1}+i_j-2b_j,\quad
 0\le b_j\le\min(h_{j-1},i_j),\quad b_j\ \text{integral}.
\]
Interpret \(i_j\) as the number of strands of that edge
at this end. Number the strands and fix a through-link
wiring between corresponding numbers at the two ends.
At a vertex maintain a stack. Pair the first \(b_j\)
strands from the current bond to the top \(b_j\) already
on the stack and remove the latter. Push all remaining
strands of the current bond. The stack size after this
operation is \(h_j\). Thus it empties at the end. Each
pair uses two different physical bonds. Several strands
of the current bond are allowed to pair to strands of
one earlier bond.

The through-link wires and vertex pairings form disjoint
strand circuits. Each projects to an unoriented cyclic
walk on the graph, with no turn immediately reversing
the preceding bond including at closure. If the walk
is the r-fold repetition of a shorter primitive cyclic
word, replace it by r copies of that primitive word.
A primitive word has no proper cyclic period. Forget
roots, orientations, strand numbers and the order of
the words, keeping the multiset with repetitions.

The multiset determines the traversal count of every
bond, hence \(\alpha\). At a given vertex it also gives
the number of transitions between each pair of incident
bonds. For the jth bond the total number of its transitions
to earlier bonds is exactly \(b_j\). Both the counts and
the transitions survive the replacement by primitive
words. The paths are therefore recovered at all vertices.
This proves the injection even at multiple returns to
one vertex or repeated traversals of one bond. The proof
uses the paths as indices. It need not identify a chosen
basis vector with the trace function of its image walk.

### 2. The generating series

The unoriented primitive words \(\gamma\) with traversal
vectors \(\alpha(\gamma)\) have multiset series
\(\prod_\gamma(1-\mathbf z^{\alpha(\gamma)})^{-1}\).
Reversal acts freely on oriented primitive cyclic words.
An equality with a rotation of the reversed word would
give a reflection of its circular sequence of arcs.
Such a reflection either fixes a position, requiring an
arc equal to its reverse, or exchanges two adjacent
positions, requiring a reversal turn. Both are excluded.

A primitive unoriented word of length j repeated r times
contributes exactly \(2j\) distinct ordered arc sequences
to \(\operatorname{Tr}B_{\mathbf z}^{jr}\). There are
j possible starting phases in each of two orientations.
It therefore contributes
\(\mathbf z^{r\alpha(\gamma)}/r\) to
\(\sum_{n>0}\operatorname{Tr}B_{\mathbf z}^n/(2n)\).
Summing and exponentiating gives exactly the multiset
series, and the matrix log-determinant identity gives
(1). This is the orientation quotient of the classical
Ihara product, for which see
[Foata and Zeilberger](https://arxiv.org/abs/math/9806037).
The elementary counting argument makes clear why the
half exponent is allowed here. All operations are formal
at any fixed total degree. On the cubic graph the row
sum for uniform z is \(5z\), giving convergence in (2).
For nonnegative markers the proof also applies to weighted
sums of the individual coefficients of (1). In particular
any nonnegative function of total degree can be applied
before summing.

### 3. Complete connected enumeration

Call groups of active edges connected when their incident
graph is connected, including contact at a vertex. Every
admissible connected labeling of positive degree occurs
as the edge counts of a **single** cyclically nonbacktracking
walk. To prove it, start with the previous circuits before
splitting powers. If two meet at a vertex with transitions
\((a,b),(c,d)\), then \(a\ne b,\ c\ne d\) as bond identities.
At least one of the two cross-pairings
\((a,c),(b,d)\) or \((a,d),(b,c)\) has both pairs distinct.
Failure of both would force equality in one of the original
pairs. Reconnect the chosen occurrences by a valid pairing.
This merges the two strand circuits without changing the
edge counts. The graph of meetings is connected, so repeat.
The local fusion paths may have changed. The enumeration
uses just the label counts from this walk.

Conversely a cyclically nonbacktracking walk supplies
local pairings across distinct bonds, so the resulting
labels admit a physical intertwiner. Indeed in any
incident order set \(b_j\) equal to the number of the
current strands paired to earlier ones. It is at most
the number of previously unmatched strands, and defines
a valid fusion path. These two implications justify
enumerating sorted bond lists, deduplicating them, and
then computing the actual product of local dimensions.
Counting walks themselves as independent states would
overcount. At total degree at most twelve every label
and every intermediate spin in one vertex recursion
is at most twelve.

### 4. Flux-resolved comparison including disconnected labels

Use a periodic cube with \(V=L^3\) vertices and positive
bonds in the three coordinate directions. The flux mask
has one bit for each seam, given by the traversal count
modulo two. Combining two configurations adds their bits
by XOR, denoted \(\oplus\). Moving a seam by one unit
changes its count modulo two by a sum of vertex parities,
which vanish. Thus a translation preserves f. A set with
flux f has degree at least \(L\,|f|_1\), where \(|f|_1\)
is its Hamming weight, since each parallel cut in a
specified direction must be crossed at least once. Straight
winding cycles realize equality for each specified set of
directions. They can meet at vertices, with multiplicity
still positive by the transition construction.

At fixed degree n and flux f denote the rank by \(R_{n,f}\)
and the right side of (1) by \(D_{n,f}\), grouping
coefficients by degree and seam bits. Write \(w_{n,f}\)
for the number of cyclically nonbacktracking walks of
length n and flux f starting at a **fixed vertex**, both
orientations and all first steps counted. The exact group
algebra identity following from Section 2 by differentiation is
\[
   2nD_{n,f}=V\sum_{j=4}^n\sum_g w_{j,g}D_{n-j,f\oplus g},
       \qquad D_{0,f}={\bf1}_{f=0}.                             \tag{3}
\]
Odd degrees vanish by bipartiteness. An independent
calculation removes repetitions from \(Vw_{j,g}\), accounting
for the \(2i\) phases at primitive length i and the fact
that even powers have zero flux. It expands the resulting
unoriented primitive multiset factors using binomial
coefficients. This tests the inverse-orientation factor,
shorter repeated powers and flux handling in (3).

For the actual rank, let \(C_{n,f}\) count connected
states. A label with v vertices and dimension d found
among those containing vertex zero contributes \(Vd/v\)
to the full connected count. This follows by summing
over all choices of a marked vertex then dividing by v.
It remains true for supports periodic under translations.
For a pair of connected objects with incident vertex sets
S and U, the overlap correction is a sum over pairs both
rooted at zero of
\[
                            Vd_S d_U/|S\cap U|.
\]
The same marking identity proves this formula, counting
objects separately when they have the same vertex set.
Subtract from the unconstrained ordered product, convolving
flux by XOR. For three components at degree at most twelve
all three have degree four. Use inclusion-exclusion of
the three pairwise overlap events. Each of the three
double-event terms is an overlap chain centered at the
object common to the two events. The triple-event term
counts triangles of overlapping objects. To obtain the
last two terms root that center at zero, multiply by
\(V/4\), and enumerate its neighbors at all four vertices,
deduplicating translated neighbor sets. On these simple
bipartite graphs a degree-four object is a simple cycle
with multiplicity one determined by its vertex set. In
fact the edges between its two pairs of colors are the
four edges of the complete bipartite graph on those pairs.

Let P and U denote the resulting ordered disjoint pairs
and triples at combined degree and flux. Every physical
label decomposes uniquely into connected components, with
dimensions multiplying on disjoint vertex sets. Thus
\[
 R_{n,f}={\bf1}_{n=0,f=0}+C_{n,f}+P_{n,f}/2+U_{n,f}/6
                   \qquad (0\le n\le12).                       \tag{4}
\]
Both divisions are exact because ordering acts freely
on disjoint nonempty components. An independent reducer
calculates the sets of forbidden placements of a second
component by translation and counts admissible pairs after
excluding those meeting a first object in the triple.
It groups equal vertex sets of the same degree and flux
by summing all their multiplicities before testing overlaps.

### 5. Machine checks and the comparison

The registration is `6c478dcd` and the enumeration sources
are at `1ddc299d`. One program enumerates base-five words after
each of six possible first steps, checking the lifted
endpoint modulo L and the closing turn. Its CUDA kernels
compute the walks, seam sectors and the local fusion
multiplicities. The host sorts and deduplicates keys.
A separate CPU program written by Claude Sonnet joins
two half paths to a common endpoint, then takes the
difference of the weight-zero and weight-two coefficients
in the local SU(2) character Laurent polynomial. Each
integer-spin irreducible of positive spin contributes
equally to these two weights, a half-integer spin
contributes to neither, and the trivial representation
contributes one only at zero. This proves the independent
multiplicity formula.

At degree twelve the walk search has at most
\(6\cdot5^{11}\) candidates per fixed root. Each sorted
key has at most twelve link numbers below \(3\cdot14^3\).
The code for the positive label histogram uses base
sixteen, with at most twelve occurrences in a digit.
A fixed assignment has dimension at most
\(\prod_e(i_e+1)^2\le2^{2n}\), since the physical
block is contained in the unconstrained matrix element
space. This bound and the number of words fit the
individual counts in unsigned 32 bits and the sums of
rooted dimensions in unsigned 64 bits. Later reductions
use arbitrary precision integers and rational weights.
The CUDA batch guard and both programs' vertex tests
completed without failure.

The two CUDA runs and the independent ARM CPU run
agree on the SHA-256 digest of the 216,712,712-byte
ordered stream encoding **6,815,680** distinct rooted
labels with their sides, degrees, sectors, vertex
counts and ranks. All three text files are bytewise
equal with 240 walk rows, 330 connected profile groups
and 16,641 individual small keys for the overlap test.

Before enumeration the independent reducer's dictionary
was changed to retain translated coordinates in its
values. That edit placed an insertion outside its
inner loop. The first reduction stopped at an exact
divisibility check. `6654c57f` corrects only the indentation.
Both reductions were replayed on the **unchanged** three
machine outputs. The original producer result is identical
to the replay. The independent reduction now agrees
bytewise on all 288 side, degree and sector records.
The small table `ranks.txt` contains rows of the form
`a L n f C P U R D`. The registered per-sector conclusions
refer to these rows. The large individual streams are
outside version control.

| L | Rank at degree 4 | Rank at 6 | Rank at 8 | Rank at 12 | Upper at 12 |
|---:|---:|---:|---:|---:|---:|
| 4 | 240 | 2,560 | 71,640 | 30,917,520 | 37,426,640 |
| 6 | 648 | 4,860 | 267,948 | 111,342,654 | 124,312,590 |
| 8 | 1,536 | 11,264 | 1,301,952 | 880,297,984 | 931,717,632 |
| 10 | 3,000 | 22,000 | 4,738,500 | 5,503,827,000 | 5,674,504,000 |
| 12 | 5,184 | 38,016 | 13,849,056 | 26,158,051,440 | 26,634,130,992 |
| 14 | 8,232 | 60,368 | 34,537,356 | 100,311,214,360 | 101,468,669,232 |

These are sums over the eight sectors at **exactly**
the indicated total degree. All six predictions held.
At degrees four and six (1) is sharp in every tested sector.
The reason also follows directly on this geometry. Below
eight there can be only one primitive component and a
cyclically nonbacktracking word with a repeated vertex
would contain two closed subwalks of at least four steps
each. Each remaining word is a simple cycle giving rank
one. At degree eight the total majorant is strictly larger.
The largest connected-label multiplicities at degrees
eight, ten and twelve are 2, 4 and 5 at each tested side.
For \(L=14\) the ratio of the two degree-twelve counts is
\(36978378/36556565\). The independent walk counts also
reproduce R84b at side ten, including its winding terms.
Negative checks cover seam loss, invariant multiplicity,
orientation, cyclic closure, vertex exclusion and both
factorials.

### 6. Replay

Use `ledger/evidence/YM-R428c/circuits` and an existing absolute output directory OUT.
Run the CUDA commands on the two target devices with the
appropriate device substring, and the C++17 command on
a separate CPU. Place the resulting text files, digests
and the first binary output together. Each digest file
contains only the hex SHA-256 and a newline. Python
3.10 or later with assertions enabled is required.

```sh
nvcc -std=c++17 -O3 -arch=sm_86 circuits.cu -o "$OUT/circuits"
"$OUT/circuits" "$OUT/desktop.bin" "$DEVICE_A" > "$OUT/desktop.txt"
"$OUT/circuits" "$OUT/laptop.bin" "$DEVICE_B" > "$OUT/laptop.txt"
c++ -std=c++17 -O3 independent.cpp -o "$OUT/halves"
"$OUT/halves" "$OUT/mac.bin" > "$OUT/mac.txt"
for name in desktop laptop mac
do
    sha256sum "$OUT/$name.bin" | cut -c1-64 > "$OUT/$name.digest"
done
python3 -I -B circuits.py create "$OUT" > "$OUT/producer.txt"
python3 -I -B reduce.py < "$OUT/mac.txt" > "$OUT/independent.txt"
python3 -I -B circuits.py verify "$OUT" > "$OUT/verify.log"
cmp ranks.txt "$OUT/producer.txt"
HASHFILE="$PWD/results.sha256"
(cd "$OUT" && sha256sum -c "$HASHFILE")
```

## Not done / not checked

The finite census is for the electric Hilbert space. It
does not replace the need for an interacting trace bound.
The injection and connected enumeration received a Sol
paper check. Independent source audit of the all-degree
claim remains open. This study has no uniform weak-coupling
or continuum conclusion.
