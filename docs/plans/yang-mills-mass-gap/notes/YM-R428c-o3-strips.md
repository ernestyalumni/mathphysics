# YM-R428c A2. Global adaptive O(3) trial states on rings through width 64

## Result

In the degree-one action \(1+3r\,s\cdot t\), at \(r=1/4\) and
width 64, the depth-two global Krylov update retains at least
**98.8403%** of the full period-six trace. The starting subspace
retains about 0.6641%. With the same updated states the retained
fraction at period two is only **0.01416%**. The scalar trial's
time-96 deficit still has an upper bound of about 19.52% from
the period-six calculation. All these fractions use the full trace
on that particular ring for their respective periods.

The behavior depends on coupling. At \(r=1/10\), width 64 and
period six, the scalar trial's deficit bound at time 96 is below
\(5.021\,10^{-7}\). At \(r=1/3\) the period-six upper bound on
the first excited ratio is still one. This is an exact finite
polynomial action with four local letters. It does not stand in
for the exponential O(3) action at a particular beta.

## Labels

**Reproduced** for the exact modular acquisitions, independent
extra-prime check, reconstruction and reduction. The primary
reader uses directed integer enclosures. The independent check
of the spectral calculation uses high precision without directed
rounding. **Conjectured** for the analytic interval argument
under the review convention. **Inconclusive** for continuum
scaling, the exponential O(3) gap and the Wilson seed.

## Evidence

The design is pinned at `dcad38bf`. CUDA, the directed reader
and both independent scripts are at `e108f70d`. The hardware ran
only after these commits. The finite-model meanings of the
compressed and full traces agree with A at `147f7ed1`.

### 1. Exact rotation with open boundaries

Use \(r=1/q\) for \(q=10,4,3,2\), unit sphere probability measure,
and local letters \(1,\sqrt{3r}\,s_x,\sqrt{3r}\,s_y,\sqrt{3r}\,s_z\).
The four-letter vertex multiplies its four letter functions and
integrates over the sphere. Any odd color count gives zero.
Multiplication by \(c=5q^2\) gives integer weights

| Pattern | Weight |
|---|---:|
| All empty | \(5q^2\) |
| Two identical nonempty | \(5q\) |
| Four identical nonempty | 9 |
| Two distinct identical pairs | 3 |

These follow from the second moment \(1/3\) and fourth moments
\(1/5,1/15\). The one-step row transfer T is real symmetric
and commutes with rotations, color reflections and translations.
As an integral of outer products against the spatial weight it is
positive semidefinite for \(q\ge3\). At \(q=2\) only the singular
values are used for the spectral comparison.

For \(L=4,8,16,32,64\) compute
\[
 S_p=\operatorname{Tr}T^p,\quad p=2,4,6,\qquad
 V_n=\langle e,T^n e\rangle,\quad
 H_n(d)=\langle x_0,T^n x_d\rangle,\quad n=1,\ldots,5 .
\]
The empty word is e, and \(x_i\) has only one x letter at site i.
Each stored numerator includes \(c^{nL}\) for its height n,
including on a torus. Rotating a closed array gives the trace
of the L-th power of a column of height p, with both horizontal
directions traced around the ring and the internal vertical
index periodic. All parity blocks are included.

For the open strip write A, B, C, D for columns of height n
with bottom and top letters \(00,x0,0x,xx\) respectively. On
unscaled columns,
\[
 V_n=\operatorname{Tr}A^L,\quad H_n(0)=\operatorname{Tr}(DA^{L-1}),
 \quad H_n(d)=\operatorname{Tr}(B A^{d-1} C A^{L-d-1})
 \quad(1\le d\le L/2).
\]
Spatial reflection gives the other distances. For each column
word keep the three parities of its color counts. A and D
preserve this mask, B and C toggle the x bit. This yields
rectangular products between the relevant pairs of blocks.

A nonzero vertex determines its fourth letter from any three.
In the connected graph of sites fix every internal edge outside
a spanning tree and all external letters. Tree edges are then
determined by leaf elimination or the assignment is impossible.
There are at most \(nL+1\) internal edges outside that tree,
including for the torus. All nonnegative weights are at most c.
Thus every numerator is at most \(4(4c)^{nL}\).
The prime list for each height and q has product strictly above
this bound at the largest L. All moduli are checked by trial
division. Integer CRT reconstruction with all residues checked
recovers the unreduced nonnegative integer.

Single vertex path products before reduction use at most
\(4\cdot500^6<2^{64}\), including the four closing choices.
On the device every residue is below \(2^{20}\). Dot products
have at most 1024 terms and traces of two matrices have at most
\(1024^2\) terms, so the unsigned 64-bit accumulations fit.
There is no floating-point matrix multiply on the GPU path.

### 2. Equal-rank power and Krylov updates

At momentum \(k=0,\ldots,L-1\) start with
\(L^{-1/2}\sum_i e^{2\pi\mathrm i k i/L}x_i\) and the two
other colors. Translation and reflection give the channel moments
\[
 m_0=1,\qquad m_n=\sum_{d=0}^{L-1}
       H_n(d)\cos(2\pi k d/L).
\]
For the empty channel use \(m_n=V_n\). For Pj use the Rayleigh
quotient \(m_{2j+1}/m_{2j}\) on the image under \(T^j\).
For Kj choose the largest algebraic Ritz value from
\[
 (m_{a+b+1})u=\mu(m_{a+b})u,\qquad 0\le a,b\le j.
\]
Keep one direction per channel. Use both colors in addition to x
and both real components of a nonexceptional momentum pair. The
whole rank is \(1+3L\), 193 at width 64. The methods P2 and K2
need the same moment table through height five. K2 also requires
a small pencil solve at each momentum. No truncation is applied
between transfer steps. This differs from the local density
update of B, which also used a different action and rank.

In the positive cases the Pj estimates cannot decrease by the
covariance argument in A. The Kj spaces are nested and include
the corresponding Pj direction. Thus the empty estimates and
the retained fractions cannot decrease on these comparisons.
For the signed case use the magnitude of the selected Rayleigh
value, retaining the largest algebraic choice for Kj as registered.

### 3. A bound using the exact triplet multiplicities

Write \(a\) for the empty-channel estimate and b for the largest
vector estimate, both in magnitude. At period p define
\[
 x=a^p/S_p,\quad y=b^p/S_p,\quad
 z=\sum_{\rm selected}|\mu|^p/S_p,\quad D=1-z.
\]
The sum includes the scalar once and each momentum three times.
A single vector trial at fixed k belongs to the polar-vector
isotypic subspace for the color rotations and reflections. On this
subspace T acts identically on the three color components of each
multiplicity eigenvector. Equivalently these components are
related by color permutations and separated by reflection parities.
The construction keeps the same Krylov coefficient vector in all
three. Distinct complex momenta are orthogonal. The empty channel
is an invariant scalar type.

Thus in the full singular spectrum one can mark a single scalar
and one triplet per momentum whose normalized p-th powers dominate
the corresponding lower estimates. Within each marked triplet
the three true powers agree. Any extra weight on one member
therefore costs three times as much from D. The sum of the
unmarked powers and the excesses on all marked values is D.
For ordered singular values \(\sigma_0,\sigma_1,\ldots\) set
\[
 U=\max(x+D,y+D/3),\qquad V=\max(D,y+D/3).
\]
It follows that \(\max(x,y)\le\sigma_0^p/S_p\le U\).
Only the marked scalar could exceed V, whereas at least three
singular values supply y. In particular
\[
 \frac{y}{U}\le(\sigma_1/\sigma_0)^p
 \le\min(1,V/\max(x,y)),\qquad
 1-(a/\sigma_0)^{96}\le 1-(x/U)^{96/p}.                        \tag{1}
\]
The comparison does not assume a triplet is the only possible
first excitation. Both the possibility of an unobserved scalar
and all momentum sectors are included. In a positive case taking
minus the log of the two ratio endpoints and dividing by p in
reverse order yields the corresponding interval in lattice units.

### 4. Directed evaluation

All widths are powers of two. Reflection and the signed half-angle
identity reduce each cosine to integer square-root enclosures with
denominator \(2^{608}\). Scale T by a positive power of two larger
than \(\sqrt{S_2}\). For each pencil, bound the two moment matrices
entrywise after this rescaling. For an interval Hankel matrix of
size s use its integer midpoint M and s times the largest error
r in an entry. Then \(M-srI\preceq H\preceq M+srI\) by the
row-sum norm bound. Test positive definiteness via leading principal
minors, verifying the Gram matrix first. A test of \(tG-B\)
for the moment matrices G and B gives an upper endpoint on the
largest generalized eigenvalue if the lower matrix is positive
definite. If the upper matrix is not positive definite it gives a
lower endpoint. Where an endpoint lands on a root, the neighboring
dyadics must certify the bracket. Every required test resolved.
The unscaled channel endpoints use \(2^{164}\) as denominator.
Fractions in (1) then use integer division outward with explicit
interval widths below \(10^{-16}\).

### 5. Decisions, negative tests and replay

The following are for width 64 and period six. The retained
fractions are rounded down and the time-96 deficit bounds are
rounded up. The ratio columns refer to the sixth power, rounded
outward. The last row uses the signed model.

| r | Update | Retained fraction | Ratio lower | Ratio upper | Deficit upper |
|---|---|---:|---:|---:|---:|
| 1/10 | P0 | 0.88914498639374 | 0.00000296388528 | 0.12470768848581 | 0.84746645058896 |
| 1/10 | K2 | 0.99999996863264 | 0.00000332514574 | 0.00000333560429 | 0.00000050200477 |
| 1/4 | P0 | 0.00664063897994 | 0.00002916477959 | 1 | 1 |
| 1/4 | P2 | 0.98817428808980 | 0.00455924836365 | 0.01394054766728 | 0.19869076987956 |
| 1/4 | K2 | 0.98840310541164 | 0.00456041573721 | 0.01366761232208 | 0.19523168216450 |
| 1/3 | K2 | 0.62379494346143 | 0.02237457794797 | 1 | 0.99999939044596 |
| 1/2 | K2 | 0.00761578805499 | 0.00049024054292 | 1 | 1 |

At \(r=1/4\), K2 gives the following width dependence at p=6.

| Width | Retained fraction | Ratio lower | Ratio upper | Deficit upper |
|---:|---:|---:|---:|---:|
| 4 | 0.99998239555867 | 0.00408087585868 | 0.00408689200000 | 0.00028523894787 |
| 32 | 0.99708398310173 | 0.00460815639003 | 0.00567796405307 | 0.04931314317359 |
| 64 | 0.98840310541164 | 0.00456041573721 | 0.01366761232208 | 0.19523168216450 |

All six registered predictions held. K2 strictly improved P2 in
the twelve positive comparisons above width four at period six.
Most of the gain over P0 at width 64 and \(r=1/4\) already came
from the two global powers. At that width and period two the K2
retained fraction is 0.00014161680679 rounded down. A large
difference between the two periods remains even when the starting
directions are adapted globally. Width four alone substantially
understates the later uncertainty.

The RTX 3060 and laptop RTX 3070 produced identical 14,410 rows
with 121,811 modular values. The independent Claude Sonnet 5.5
CPU script built dense columns by four-by-four matrix products
and checked all 1,500 fields modulo 65,521, a prime outside the
two GPU tables. In its matrix products the maximum length is
4096. Residues are below \(2^{16}\), so each nonnegative
binary64 dot product is below \(2^{44}\) and each stored
binary32 residue is an exact integer. The initial tensor
contractions and final trace reductions use integer sums. Both
periods two and four and all 48 power quotients at width four
also matched A exactly.

An independent incremental CRT and 90-digit Cholesky eigensolver
matched the explicit CRT sum and the interval reduction on every
one of the 1,900 records. All reconstructed integers were exact
matches. The largest discrepancy in the directed report fields
was one unit of \(10^{-14}\), as allowed in the registration.
Deleted residue, changed boundary, wrong scale, wrong triplet
multiplicity and removed loss checks all failed as intended.
The acquisition took about 28 seconds on the desktop and 15
on the laptop. The independent CPU contraction took about 129
seconds on one core. These times exclude compilation and are
specific to the two runs.

Use the frozen sources in `ledger/evidence/YM-R428c/strips` with
Python 3.10 or later, NumPy and mpmath. OUT is an absolute
existing directory with the archived adaptive/raw.csv under its
parent. Generate the same prime list on both machines. Run the
acquisition on each sm86 device with DEVICE set to desktop or
laptop and collect both text files in OUT.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -I -B strips.py primes > "$OUT/primes.txt"
nvcc -O3 -std=c++17 -arch=sm_86 strips.cu -o "$OUT/strips"
"$OUT/strips" < "$OUT/primes.txt" > "$OUT/$DEVICE.txt"
# After collection
cmp "$OUT/desktop.txt" "$OUT/laptop.txt"
python3 -I -B strips.py produce "$OUT/desktop.txt" > "$OUT/producer.txt"
python3 -I -B independent.py "$OUT/laptop.txt" > "$OUT/independent.txt"
python3 -I -B check_cpu.py > "$OUT/cpu.txt"
python3 -I -B strips.py verify "$OUT" > "$OUT/verify.log"
HASHFILE="$PWD/results.sha256"
(cd "$OUT" && sha256sum -c "$HASHFILE")
```

## Not done / not checked

This experiment tests a small local polynomial action and a
growing global rank. It does not extend the large-beta harmonic
cutoff or angular quadrature analysis of B. The two GPUs share
one implementation and the independent CPU contraction checks
one extra modulus. The independent spectral reader is a numerical
cross-check. There is no proof assistant verification of the code.
The deficit in (1) concerns one power of an energy estimate.
It gives no state-angle guarantee. At the upper endpoint one
there is no positive lower gap bound. No continuum extrapolation
or four-dimensional Wilson conclusion is supported.
