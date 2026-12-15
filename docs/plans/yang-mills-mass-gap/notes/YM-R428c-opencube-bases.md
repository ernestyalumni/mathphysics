# YM-R428c K5c4a. Four exact adaptive seven-state constructions on the open cube

## What was checked

Take the physical SU(2) open cube, K5c1 at `8745f2a9`,
with \(M=S/2,\ H=K-uM\). At fixed trial rank seven, vary
the basis construction, series order up to five and link
projection. The RTX 3060 and RTX 3070 produced identical
241,920 modular triples. Centered reconstruction agrees
on all 8,640 raw scalars with an independent Mac mini
CPU calculation by integer recursions. The table contains
the three forms needed for the ordinary and Hamiltonian
Gram matrices. No claim about gap quality or retained
trace is inferred from matching this arithmetic.

The projection \(L_J\) keeps twice-spins through J on
each link. The number of distinct matrix coefficients
per link is \(\sum_{i=0}^J(i+1)^2\). The following table
counts changed triples out of 120 within each family
when advancing from the preceding cap. It does not
weight entries by their impact on the spectrum.

| J | Local states | B | V | U | C |
|---|---:|---:|---:|---:|---:|
| 1 | 5 | | | | |
| 2 | 14 | 86 | 91 | 91 | 91 |
| 3 | 30 | 60 | 60 | 60 | 60 |
| 4 | 55 | 37 | 37 | 37 | 37 |
| 5 | 91 | 18 | 18 | 18 | 18 |
| 6 | 140 | 7 | 7 | 7 | 7 |

The internal tensor renormalization dimensions in the
earlier O(3) work, these local dimensions, and the rank
of the trial subspace are three different costs.

## Constructions

Start with the constant and six elementary squares.
Represent the cubic decomposition by G,A,E,T with raw
squared lengths \(1,6,4,2\) as in K5c3. Both scalar
columns G and A are retained. E and T stand for all
two and three members of their respective irreducible
summands. Every construction and final cap is equivariant.
Thus one representative per nonscalar summand determines
the compressed forms.

**B, invariant graph.** Let P project onto the seven
starting columns and \(Q=1-P\). Seek a formal graph
\(B=P+X,\ X=QXP\), normalized by \(PB=P\).
Invariance gives \(HB=B(K_P-uPMB)\). For the coefficients
\(B_0=P,\ B_n=X_n\) at \(n>0\) this gives
\[
 K_Q B_n-B_n K_P=Q M B_{n-1}
        -\sum_{j=1}^{n-1}B_j P M B_{n-1-j}.                      \tag{1}
\]
This is the usual Bloch wave operator equation expanded
at a separated free subspace. We only form the indicated
polynomials. The Ritz test of these columns does not
require convergence of the infinite expansion at the
coupling tested.

**V, vacuum times marks.** Use (1) on the one-dimensional
vacuum space alone, now retaining the six free squares in
the complementary recursion. Multiply the resulting
vacuum polynomial by each seed character. These vacuum
coefficients have zero constant component at positive
orders.

**U and C, uncorrected and touch-reversed logs.** Use
the two leading log terms from the K1 equation,
\[
 g_1=S/12,\qquad
 g_2=\frac{12-K}{288K}\Pi S^2 ,
\]
where the inverse acts on the nonconstant part of the
function \(S^2\). This follows by expanding the vacuum
equation before normalization using
\(K(f^2)=2fKf-\Gamma(f,f)\).
U uses the Taylor coefficients through the chosen order
of \(e^{u g_1+u^2g_2}\) times each character. C uses the
same vacuum and reverses the sign of each log term that
touches the marked links, as in K5b at `20003d0b`.
This is a small-graph version with a global series cutoff.
It tests a specific finite prescription and does not
assume the large-volume estimates of K5b.

For a marked face, only the opposite face h is disjoint.
Its repeated-face adjoint term is the only untouched
term of \(g_2\). In particular every neighboring pair
touches the mark even after removing the shared edge
in the perimeter component. Writing \(X_h\) for face
multiplication, C uses
\[
 g_{1,f}=(2X_h-S)/12,\qquad
 g_{2,f}=-g_2-2(X_h^2-1)/1152.
\]
On the GPU a repeated face contributes
\((I-X_f^2)/1152\) before touch reversal. For a path
\(i\to j\to k\) with two adjacent distinct faces,
the weight on the product of its matrix entries is
\[
             [1+4(2K_j-K_i-K_k)]/11232 .                        \tag{2}
\]
The reader on the Mac sums face products and double
commutators. Indeed, on a neighboring unordered pair
\(X_f X_g\) decompose into the half perimeter
\(P_{fg}=(X_fX_g+[X_f,[K,X_g]])/4\) at energy 9 and
the remainder at 13. Their coefficients in \(g_2\)
are \(1/432,-1/1872\). Expanding this commutator and
summing over both orders gives (2). An opposite pair has
energy 12 and drops out. This calculation is independent
of the target coupling and does not input measured levels.

## Exactness

The coefficient of order n has degree at most \(4n+4\)
and individual label at most \(n+1\), with four units of
degree and one label unit less for a vacuum source.
This follows by the recurrences. The coupled terms in
(1) use lower orders, so the same bounds hold even for
the G source. At order five K5c1 covers all intermediates.
Projection is applied after constructing a coefficient.
For the magnetic form no discarded target can have
overlap with the left projected vector.

Use the integer scaling in the registration. The metric
has denominator dividing \((10!(6!)^3)^8\). One D factor,
\(D=420^4\), clears a face multiplication. One factor
\(24D\operatorname{lcm}(1,\ldots,96)\) per order covers
the effective block projection and the Sylvester inverse
or the Taylor recursion. The extra D covers the last V
mark. The checked double-height bound has 2,237 bits,
less than the 2,512-bit modulus. To see the height bound,
the inverse in (1) has norm at most \(1/3\) by integrating
\(e^{-tK_Q}Y e^{tK_P}\) over \(t>0\). Together with
\(\|M\|\le6\), the scalar majorant is bounded by
\(2^n\operatorname{Cat}_n\le8^n\). The vacuum-only version
uses a free separation six. Both log coefficients and
their touch variants have supremum norm below or equal to
one by the face, adjoint and perimeter expressions. The
resulting recursion and the marked supremum bound give
the common \(12\cdot8^n\) norm estimate. K on the support
is at most 96.

The controls passed, including every allowed parity zero,
normalization, saturation of the cap and annihilation by
P of positive-order B columns. The order-one overlap of
the vacuum with the uniform mark is one for V and U and
zero for B and C. The sign correction earns no claim
about the final Ritz energies from this cancellation
alone. A doubled loop of coefficient magnitude 16 has
metric \(1/256\), detecting the unweighted calculation.

## Reproduction

Use `ledger/evidence/YM-R428c/seven`, design `48470551`
and frozen sources `6a02eaa3`. The source inspection
corrected two indexing errors before any run. See
`review.md`. Build `seven.cu` as CUDA C++17, including
the K5c1 `opencube` directory for `cube.cuh`. Use the
verified graph from K5c1 on all hosts. The CPU command
is `python3 -I -B driver.py GRAPH ALL >integers.txt`.
On each device run `seven GRAPH CARD 1` with a unique
card name substring, gathering stdout as `desktop.pilot`
and `laptop.pilot`. In the output directory run
`python3 -I -B check.py pilot GRAPH >pilot.log`.
After passing all 2,880 comparisons, use 84 in place of
one, output extension `.full` and `check.py full GRAPH`
with stdout to `verify.log`. Use `results.sha256` to
verify the manifest. The complete rational table
`forms.txt` gives family, cap, left and right indices
\(4n+s\), followed by the Gram, K and S forms. It is
sufficient for a subsequent Ritz calculation.
