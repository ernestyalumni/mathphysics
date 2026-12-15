# YM-R428c C2. Exact higher-spin electric contraction on the 24-link torus

## Result

With the magnetic coupling **zero**, both GPU contractions and the
independent ARM quadrature agree on all 24,600 modular twisted
values. Reconstruction recovers the complete gauge-invariant ranks
and weighted traces in all eight center sectors on a periodic spatial
\(2^3\) slice. At twice-spin cap five there are 91 states per link
before projection and
\(125240822586883058699416087\) physical states in total. At cap nine
the latter number exceeds \(10^{36}\). A contraction on representation
labels evaluated the trace without storing a vector of that size.

At temporal coupling \(t=2.3898\), the proposed all-spin electric
purity is between 0.91833944 and 0.91833946 at four steps, and
between 0.99516443 and 0.99516445 at six. For the two registered
thresholds the first pass in the grid is six. The transfer
eigenvalue ratio itself is unchanged as the time increases.
At \(t=4\) both tests fail even at eight steps. The short spatial
size and absent magnetic action prevent an inference about the
interacting Wilson seed.

## Labels

**Reproduced** for the integer contractions, independent reductions
and directed decisions. **Conjectured** under the program convention
for the analytic comparison with the full electric trace.
**Inconclusive** for an interacting gap or continuum scaling.

## Evidence

The design is at `daa06854`, tensor and independent reader sources
at `bdaed5de`, and the producer and checks at `3a6b3a3e`.
No measurement preceded these commits.

### 1. Exact finite contraction

The electric convolution has eigenvalue \(a_i(t)=I_{i+1}(t)/I_1(t)\)
on each matrix element of twice-spin i. With one positive bond
from each site in each direction there are 24 distinct bonds.
Each simple cube edge corresponds to two positive bonds. At fixed
bond labels the physical multiplicity is the product over vertices
of the dimensions of the singlet subspaces of all incident factors.
Indeed the two endpoints of a Peter-Weyl block transform as the
representation and its dual. The gauge averages act separately on
the endpoint index spaces. SU(2) characters are real and the dual
has the same character. There are no additional free dimension
factors after this projection.

Let \(w_i\) be a nonnegative integer assigned per bond, possibly
depending on its axis. A seam uses exactly the four positive bonds
in that direction with source coordinate one. The twisted sum at a
mask m is the signed physical sum with sign \((-1)^{m\cdot f}\)
for flux f. Vertex Haar integration expresses it as a product of
one factor per **simple** cube edge joining two site variables g,h.
That factor for a direction with mask bit b is
\[
 \left(\sum_i w_i\chi_i(g)\chi_i(h)\right)
 \left(\sum_j(-1)^{bj}w_j\chi_j(g)\chi_j(h)\right).
\]
Both labels run through 0 to K. Each site uses Haar probability.
This identity supplies the second implementation independently of
the fusion algorithm.

Write \(N_{ij}^a={\bf1}_{|i-j|\le a\le i+j,\ i+j+a\ {\rm even}}\).
The character product rule
\(\chi_i\chi_j=\sum_a N_{ij}^a\chi_a\) follows from the finite
geometric series for \(\sin((i+1)\theta)/\sin\theta\).
Fusing the parallel pair gives the matrix
\[
 M_{ac}=\sum_{i,j}w_i(-1)^{bj}w_j N_{ij}^a N_{ij}^c,\qquad
 0\le a,c\le2K .
\]
The endpoint fusion labels need not be equal. The remaining vertex
integral is \(G_{abc}=N_{ab}^c\). For a horizontal square with
vertical labels i,j,k,l, its four-leg tensor is
\[
 H_{ijkl}=\operatorname{Tr}(G_i M_x G_j M_y G_k M_x G_l M_y).
\]
The GPU forms length-two paths and then the square. The two layers
are joined by \(M_z^{\otimes4}\). The costliest stored object has
\((2K+1)^4\) entries per twist and modulus. The full physical
transfer would be much larger. The reduction to this size uses the
two-cube geometry and the magnetic coupling being zero.

### 2. Independent finite-field integration

For the other contraction write \(u=2\cos\theta\) with probability
density \((2/\pi)\sin^2\theta\,d\theta\). The six factors meeting
a vertex have degree at most \(6K\) in u. Use \(N=3K+1\) nodes,
\(\theta_j=\pi j/(N+1)\), \(1\le j\le N\), and weights
\(2\sin^2\theta_j/(N+1)\). Through degree \(2N-1\) these integrate
exactly. On the polynomial basis \(\chi_i\), the weighted sum
reduces to the discrete sine inner product of modes 1 and \(i+1\).
It is one at \(i=0\) and zero at \(1\le i\le2N-1\) by the finite
geometric sum. This also proves the identity modulo an odd prime
P with \(2(N+1)\mid P-1\), using a root of exactly this order.
The formula for u is \(\zeta^j+\zeta^{-j}\) and the weight is
\([1-(\zeta^{2j}+\zeta^{-2j})/2]/(N+1)\). The independent reader
checks the root order and normalization. It first integrates out
each of the four odd cube corners and then sums over the four even
corners. No fused matrix enters this computation.

The input primes are distinct within each case and below \(2^{26}\).
Unsigned 64-bit inner products use at most 510 unreduced products
of two residues. The CPU reader also uses 128-bit reciprocal
multiplication for individual reductions. For \(x<P^2\),
\(\lfloor x\lfloor2^{64}/P\rfloor/2^{64}\rfloor\) underestimates
\(\lfloor x/P\rfloor\) by at most one. The code corrects the
remainder with an integer comparison. Every prime is tested by
trial division in the producer. The product of the moduli exceeds
\[
 \prod_{\text{24 bonds }e}\sum_i(i+1)^2w_{e,i},
\]
the unconstrained trace bounding the nonnegative sector totals.
The producer reconstructs twists modulo the product and then
inverts the eight-character transform. The second reader inverts
the transform at each prime and uses the explicit Chinese remainder
sum for each sector. Both verify the reconstructed residues.

### 3. Electric all-spin tail

For a period q let \(Z_q=\operatorname{Tr}_{\rm phys}D^q\), with
normalized electric convolution D and no magnetic factor. Write
\(Q=10^{45}\), \(S=10^{22}\) and
\(h_i=\lfloor Q a_i(t)\rfloor\) from YM-R428c H. The weights
for the transfer experiment are \(w_i=\lfloor S(h_i/Q)^q\rfloor\)
for \(i\le K\) and zero above. Denote the resulting total after
division by \(S^{24}\) by \(B_q\). This is a lower bound by
nonnegative invariant multiplicities. At label zero there is no
rounding. At each other retained label
\(0\le a_i^q-w_i/S\le q/Q+1/S\).

To bound the omitted contribution, expand a difference of products
of nonnegative label weights and bound it by a sum of single-bond
losses with the other weights exact. For a fixed bond the term
at label i uses a character product \(\chi_i(g_v)\chi_i(g_w)\)
at its endpoints in the vertex integral. All the **other** bond
functions at exact weights are pointwise nonnegative. Indeed each
is the Haar average over U of the positive q-fold central convolution
kernel evaluated at \(U^{-1}g_vU g_w^{-1}\), by Schur orthogonality.
Thus the integral with label i is at most \((i+1)^2\) times the one
with that bond deleted. The latter is at most \(Z_q\), since all
scalar label contributions are nonnegative and label zero has
coefficient one. This argument never takes a conditional average
in a signed twist.

Let A be the directed upper on \(\sum_{i>K}(i+1)^2a_i(t)\)
and \(r=(h_{K+1}+1)/Q\). Since \(a_i\) decreases with i, the
corresponding tail at period q is at most \(A r^{q-1}\).
With \(D_K=\sum_{i=0}^K(i+1)^2\), the result is
\[
 \frac{Z_q-B_q}{Z_q}\le
 \delta_q=24\left[A r^{q-1}+(D_K-1)(1/S+q/Q)\right].
\]
Use \(U_q=B_q/(1-\delta_q)\) when \(\delta_q<1\).
The omitted mass in each sector is between zero and \(U_q-B_q\).
The full electric purity has enclosure
\[
 \frac{B_{2q}}{U_q^2}\le\frac{Z_{2q}}{Z_q^2}\le
 \min(1,U_{2q}/B_q^2).
\]
The unrounded decisions at denominator d compare to
\(\exp(-1/d)\) using the alternating sums of orders nine and ten.
A missing upper withholds the test. The ordered ratios are
independent of this calculation. Every nonempty support uses at
least two bonds, since one nontrivial factor has no singlet.
The 12 fundamental bigons attain \(a_1(t)^2\). All other
non-vacuum eigenvalues are strictly smaller for \(0<t<\infty\).
Each single-axis flux contains four of these bigons.

### 4. Matched results

Full ranks include all eight sectors. The last column gives the
number of entries of one four-leg square tensor in the fused basis.

| K | Link dimension | Physical rank | Entries |
|---:|---:|---:|---:|
| 0 | 1 | 1 | 1 |
| 1 | 5 | 13251039 | 81 |
| 3 | 30 | 3824388566599498239 | 2401 |
| 4 | 55 | 46678864380643072565897 | 6561 |
| 5 | 91 | 125240822586883058699416087 | 14641 |
| 8 | 285 | 8677240195656756140321863823790951 | 83521 |
| 9 | 385 | 1032063856380409800520483167883163573 | 130321 |

For \(t=2.3898,K=9\), the following intervals round outward.
The column labeled q uses lattice time. The constant electric
eigenvalue is one throughout.

| q | Full electric trace | Purity at q | Both cost tests |
|---:|---:|---:|---|
| 2 | [3.79285576769, 3.79285576779] | [.07254317015, .07254317017] | fail |
| 4 | [1.04358826377, 1.04358826378] | [.91833944957, .91833944958] | fail |
| 6 | [1.00242682930, 1.00242682931] | [.99516443826, .99516443827] | pass |
| 8 | [1.00014188076, 1.00014188077] | [.99971630053, .99971630054] | pass |
| 12 | [1.00000048772, 1.00000048773] | — | — |
| 16 | [1.00000000167, 1.00000000168] | — | — |

At q=6 the per-sector traces are approximately 1.000001719916 in
the neutral sector, .0008070653694 for **each** single-axis flux,
.00000130302554 for each double-axis flux and
.00000000420074 for the triple flux. The single-axis states account
for most of the non-vacuum trace. The first excited eigenvalue
ratio is between .242149084269 and .242149084270 for all q.
At q=2 the total fractional loss bounds for K=5 and K=9 are below
.000188942 and \(2.534\,10^{-11}\), respectively. K=1 gives no
upper at that fixture. At q=6 the K=5 and K=9 retained totals agree
within \(10^{-12}\) relatively. This near equality concerns rounded
electric traces.

For \(t=.545\) both costs pass at q=2, with purity in
[.99213098,.99213100] at K=9. For \(t=4\) both fail at every
tested q through eight, with purity in [.97044005,.97044007] at
q=8. All six predictions held. The K=5 and K=9 main comparisons
agree. The quantity \(-\log(Z_{2q}/Z_q^2)\) is a comparison
on these electric boxes. It does not have the geometry and action
of YM-R56.

The two CUDA devices and independent ARM CPU reader returned
identical bytes for 3,075 modulus records with eight twists each.
Both reductions agreed on 56 sector vectors, 44 trace records and
24 purity decisions. The K=1 ranks and both weighted K=1 evaluations
also agree with the C1 histogram. Applying the seam to both parallel
bonds changed 29 of 29 fault records. Dropping the top fused label
also changed 29. Interchanging directions changed 14 asymmetric
records. A one-residue change was rejected. The comparison used
both isotropic and asymmetric controls to distinguish label swaps.

### 5. Replay

Run from `ledger/evidence/YM-R428c/cube`. OUT should be an absolute
output directory beside the H directory `all-spin` and the C1 directory
`su2`. The H producer and independent files and C1 desktop electric
histogram are required. Use a separate BUILD directory outside the
source, assertions enabled, and HASHFILE set to the absolute path of
the checksums. Compile the GPU executable on each target, selecting
the intended compatible GPU explicitly. Use the same input on each
machine, preserving its checksum. Transfer the results to OUT before
the reductions.

```sh
python3 -I -B cube.py create "$OUT"
nvcc -O3 -arch=sm_86 -std=c++17 fusion.cu -o "$BUILD/fusion"
"$BUILD/fusion" < "$OUT/input.txt" > "$OUT/desktop.txt"
# Repeat on the other device, naming the returned output laptop.txt.
"$BUILD/fusion" --both-seams < "$OUT/faults.txt" > "$OUT/both-seams.txt"
"$BUILD/fusion" --short-fusion < "$OUT/faults.txt" > "$OUT/short-fusion.txt"
clang++ -std=c++17 -O3 quadrature.cpp -o "$BUILD/quadrature"
"$BUILD/quadrature" < "$OUT/input.txt" > "$OUT/quadrature.txt"
python3 -I -B cube.py reduce "$OUT"
python3 -I -B independent.py "$OUT/metadata.txt" "$OUT/quadrature.txt" > "$OUT/independent.txt"
python3 -I -B cube.py verify "$OUT" > "$OUT/verify.log"
(cd "$OUT" && sha256sum -c "$HASHFILE")
```

The first desktop attempt selected an incompatible older device
by CUDA index and returned a kernel-image error before producing
data. Selecting the intended RTX 3060 by UUID resolved the launch
without source changes. The RTX 3070 ran the same source. The
independent quadrature and Chinese remainder reader were supplied
by Claude Sonnet 5.5 without the production outputs. Before freezing
the quadrature source, the coordinator changed the modular quotient
to integer arithmetic, required successful root and normalization
checks and limited the second-moment check to at least two nodes.
The one-node rule at K=0 only needs to integrate constants.

In the output, `rank` covers unweighted counts as well as weighted
integer numerators identified by metadata. The `trace` records
give lower and upper total, upper fractional loss and the two
endpoints of the leading non-vacuum ratio. The `purity` records
give lower and upper purity and strict pass, fail or undecided
flags \(1,-1,0\) at denominators 45 and 80. Endpoints use units
of \(10^{-24}\). An upper of \(-1\) is unavailable. The per-sector
file uses separate endpoints in the same units and gives each
sector the entire omitted allowance. These uppers must not be
summed as if the full omitted budget were incurred eight times.

## Not done / not checked

The trace contracts a class-function network over site gauges
because the transfer is a product convolution before projection.
A spatial plaquette multiplier couples different electric labels.
The fused calculation does not diagonalize that interacting
transfer. No spatial sequence, continuum extrapolation or
inference about the continuum vacuum is made.
No independent proof audit of the electric tail argument is
included. Its arithmetic uses the directed Bessel inputs of H.
