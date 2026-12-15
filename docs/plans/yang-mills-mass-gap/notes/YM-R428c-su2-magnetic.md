# YM-R428c C3. A controlled magnetic response on the 24-link Wilson slice

## Result

On the periodic spatial \(2^3\) SU(2) graph, the proposed full
Wilson comparison at temporal coupling \(t=2.3898\) and period
\(q=6\) gives the following **uniform** intervals for the spatial
coupling s.
\[
\begin{aligned}
 2\log Z_6(s)-\log Z_{12}(s)&<1/80 && (0\le s\le0.0125),\\
 2\log Z_6(s)-\log Z_{12}(s)&<1/45 && (0\le s\le0.015).
\end{aligned}
\]
At period four both tests fail throughout \(0\le s\le0.02\).
The proposed coefficient of \(s^2\) in the period-six cost is
between 0.002978221818629 and 0.002978221818703. A higher-order
error bound decides the positive change at \(s=0.00003\), but
the registered test at \(s=0.0001\) was inconclusive.

These intervals turn on all spatial plaquettes. Only the constant
and quadratic terms are contracted explicitly. Separate bounds
cover the omitted representations, rounding and higher magnetic
orders. The temporal and spatial couplings are very different.
In particular the lattice for the first comparison is \(6\times
2^3\), far from the isotropic \(6\times12^3\) target. No continuum
or target-box implication is claimed.

## Labels

**Reproduced** for the modular contractions, polynomial checks,
two independent arithmetic reductions and comparison to the
zero-field C2 data. **Conjectured** for the analytic proof under
the review convention. **Inconclusive** for continuum scaling.

## Evidence

The quadratic response was registered at `ab3c8bea` and the
separate remainder and interval decisions at `0038cfc1`. All
solvers were frozen at `df93e68b`. One digit of the C2 checksum
in the analysis was restored at `a10fff14` from the original
manifest after the first reduction stopped at the digest check.
The original electric files matched that manifest. No measured
input, decision or analytic expression changed.

### 1. Differentiating the physical transfer

Use the graph, distinct positive links, probability Haar measure
and three-bit electric sectors of C2 at `4ac059ee`. Let D be the
product of the Wilson temporal convolutions on gauge-invariant
states, with \(a_i=I_{i+1}(t)/I_1(t)\) on twice-spin i,
\(d_i=i+1\) and \(a_0=1\). For each of the 24 spatial
plaquettes P use the real multiplication operator
\(X_P=\chi_1(U_P)\), the **unscaled** fundamental trace. Put
\[
 M=\tfrac12\sum_P X_P,\quad
 T_s=e^{sM/2}D e^{sM/2},\quad
 Z_{q,f}(s)=\operatorname{Tr}_f T_s^q
           =\operatorname{Tr}_f (D e^{sM})^q.
\]
The last equality is cyclicity. All multipliers are bounded,
and D is positive trace class on this finite graph. Power series
can be multiplied and traced absolutely on compact s intervals.
The full trace \(Z_q\) sums all eight sectors.

A center flip on one spatial bond commutes with D, the gauge
projector and the sector projectors. It negates precisely the
characters of incident plaquettes. The first derivative at zero
vanishes, and a pair of different faces gives zero since their
physical bond sets differ. On the two-cube a wrapping face and
its translate can use the same vertices while using different
positive bonds. All 24 supports are distinct. For each single
face write
\[
 G_{q,d,f}(P)=\operatorname{Tr}_f(X_P D^d X_P D^{q-d}).
\]
The coefficient of \(s^2\), half the second derivative, is
\[
 C_{q,f}=\frac q8\sum_P\sum_{d=0}^{q-1}G_{q,d,f}(P)
       =q\sum_{a=0}^2\sum_{d=0}^{q/2}c_d
           G_{q,d,\pi^a f}(P_{xy}).                            \tag{1}
\]
For d=0 both derivatives act on one exponential. For nonzero
separation there are q ordered choices of the first time.
Here \(c_0=c_{q/2}=1\), otherwise \(c_d=2\), by cyclic
reflection. Translation preserves flux on physical states since
a displaced seam differs by a gauge transformation. Each
orientation has eight translates. The cyclic bit permutation
\(\pi\) supplies the three choices of orientation. A fixed
nonneutral flux need not give the same result in all three planes.

### 2. Local spin factors at a marked square

Work in a product Peter-Weyl basis with the vertex invariant
projection imposed. For fixed initial and final labels k,l the
two-time trace sums
\[
 a(k)^{q-d} a(l)^d\,
 \|P_l X_P P_k\|_{\rm HS}^2,\qquad
 a(k)=\prod_b a_{k_b}.
\]
This is nonnegative. Every spectator bond keeps its initial
label. At a marked bond the transition is \(i\to i'=i+e\),
\(e=\pm1,\ i'\ge0\). It changes parity on the whole plaquette
boundary, preserving flux. The initial color representation
matrix has Haar normalization \(\sqrt{d_i}\). Multiplying it by
one fundamental matrix gives the two Clebsch-Gordan maps at its
ends and the scalar \(\sqrt{d_i/d_{i'}}\) in the final normalized
basis. Thus the squared matrix element has the edge factor
\(d_i/d_{i'}\). No free magnetic-index degeneracy remains after
the vertex contraction.

For clarity consider one marked vertex where the two incident
active labels are i,l and shifts e,g. Identify incoming
representations with the usual unitarily equivalent SU(2)
duals. In particular the invariant contraction of one incoming
and one outgoing fundamental becomes the unnormalized two-spin
singlet \(\epsilon=|01\rangle-|10\rangle\), up to a phase.
The same-end conventions at other orientations are related by
the unitary alternating tensor, since inversion replaces an
entry by its dual with the two endpoints exchanged. Each edge
gets one representation at each endpoint. These identifications
do not change squared norms.

Write \(c_i=i(i+2)\) in this section only. For angular momentum
\(\mathbf J_i\) and Pauli matrices \(\boldsymbol\sigma\) the
orthogonal projector for the output of a single coupling is
\[
 P_{i,e}=\frac{(d_i+e)I/2+e\,\mathbf J_i\cdot
                  \boldsymbol\sigma}{d_i}.
\]
Indeed \(\mathbf J_i\cdot\boldsymbol\sigma\) has eigenvalues
\(i/2,-(i+2)/2\) on the two possible total spins, from their
quadratic Casimirs. The two singlet contractions are
\(\langle\epsilon,\epsilon\rangle=2\) and
\(\langle\epsilon,\sigma_u\otimes\sigma_v\epsilon\rangle
=-2\delta_{uv}\). Single Pauli means vanish.
On a channel of total twice-spin a of the two old active bonds,
\(\mathbf J_i\cdot\mathbf J_l=(c_a-c_i-c_l)/8\).
Sandwiching the two projectors between singlets therefore gives
the scalar
\[
 R_{i e,l g}(a)=\frac{U_{i e,l g}(a)}{4d_i d_l},\qquad
 U_{i e,l g}(a)=2(d_i+e)(d_l+g)-eg(c_a-c_i-c_l).              \tag{2}
\]
Here \(N_{il}^a=1\), where N denotes the triangle and even-sum
indicator. A forbidden output has zero norm. To see why this
calculation suffices, the incoming invariant space has one
singlet for each admissible a and each copy of that representation
in the spectators. The local map intertwines SU(2), so its image
is already in the outgoing invariant space. Summing over that
space in the squared matrix element is its squared norm.
The operator in (2) acts identically on spectator multiplicities.
Independence of the endpoint index spaces for fixed edge labels
then gives the product of vertex sums. The other four vertices
use ordinary invariant multiplicities.

At \(d=0\), D to the zeroth power is the identity. An initial
label at the cutoff must still be allowed to go to \(K+1\).
An artificial second cutoff would change the same-time term.

### 3. Integer contraction and independent evaluation

Take \(K=5,\ Q=10^{45},\ S=10^{22}\) and H's
\(h_i=\lfloor Q a_i\rfloor\). Use
\[
 w_i=\left\lfloor S(h_i/Q)^q\right\rfloor,\qquad
 w_{ie}=\left\lfloor S(h_i/Q)^{q-d}(h_{i+e}/Q)^d\right\rfloor .
\]
Fuse the four \(d_i/d_{i+e}\) edge factors with the four
denominators in (2). This leaves the product of four factors
\(1/(4d_i d_{i+e})\) on the active bonds. Take
\(b=4\operatorname{lcm}_{i,e}(d_i d_{i+e})=1680\).
Use integer weights \(bw_{ie}/(4d_i d_{i+e})\) on those bonds
and U at the corners. Use \(w_i\) on each of the 20 spectators.
Divide the final integer by \(S^{24}b^4\). The identity control
sets the active factors back to \(w_i\), the vertex U to one,
and b to one. This recovers the C2 calculation in a different
coupling order.

On the lower square containing \(P_{xy}\), index each simple
edge by \((i,e,t')\), where \(t'\) denotes the positive parallel
spectator's label. At a lower corner two such edges meet and v is
the total vertical label. The local coefficient before attaching
the two edge weights is
\[
 \sum_{a,j} N_{il}^a U_{ie,lg}(a) N_{t'u'}^j N_{jv}^a .
\]
The active bonds of the representative plaquette start at
coordinate zero in their directions. Only the parallel
spectator receives the corresponding seam sign. At the upper
corners and on the vertical pairs use the separate endpoint
fusion of C2. The device forms two length-two paths and closes
each square, then joins the four vertical indices with their
pair matrices. This requires at most 66 states along a lower
edge and eleven states at each vertical end.

The independent finite-field implementation uses 16 second-kind
Chebyshev nodes per site. The six incident initial labels give
degree at most 30 at a site. In particular the polynomial from
(2) is \(\sum_a N_{il}^a U_{ie,lg}(a)\chi_a\), of degree at
most \(i+l\), despite the temporary output at six. The finite
geometric-series argument of C2 proves exactness through degree
31 with a primitive root of order 34. The reader evaluates the
lower four-vertex factor as a cyclic trace on the eleven
active label-shift pairs and the parallel spectator weights
as separate character kernels. It integrates the upper cube
contribution by four independent changes of index.

A second independent check constructs the initial active pair's
highest weight at spin \(a/2\) from the polynomial
\[
 (XV-YU)^p X^{i-p}U^{l-p},\qquad p=(i+l-a)/2 .
\]
A monomial of degree i with Y exponent k has squared norm
\(1/\binom ik\). Tensor with the unnormalized singlet and combine
the signed terms before evaluating the norm. For the higher spin
the two maps are multiplication by X and Y. For the lower spin
they are \((-\partial_Y,\partial_X)/\sqrt{i(i+1)}\). These are
the two orthogonal coupling maps, as seen on normalized monomials
by their squared coefficients and the opposite relative sign.
Using the analogous maps on U,V reproduces all 341 integers in
(2) by exact rational arithmetic.

The 49 cases use 3,853 prime rows with primes below \(2^{25}\).
A signed contraction is reconstructed through all eight masks.
The modulus product exceeds \(4(91S)^{24}b^4\). This suffices
for the nonnegative sector numerators because the base dimension
is at most \(91^{24}\), the initial and final normalized
weights are at most one, and \(\|X_P\|^2\le4\). Inverting the
sign transform modulo the product therefore determines each
integer uniquely. The longest fused dot product has \(66^2\)
terms below \(2^{50}\) each, within unsigned 64-bit arithmetic.
The independent implementation uses at most 121 such products
before reduction. Its final weighted scalar sum reduces each term.

The RTX 3060, laptop RTX 3070 and independent ARM processor
produced **byte-identical files for all 30,824 modular values**.
The verifier also checks a preregistered two-prime subset per
case. The full file equality and hashes cover the rest. All 72
electric sector controls agree with C2 and the two independent
reconstructions agree on 576 report records. The signed magnetic
data keep the distinction between in-plane and normal flux.
For example at \(t=2.3898,q=6,d=1\) the two initial single-flux
values for \(P_{xy}\) are in
\([0.00006109307734847,0.00006109307734851]\) for x and
\([0.00004733499287211,0.00004733499287216]\) for z.

### 4. Unlimited spins and the active-bond error

Let \(A\ge\sum_{i>K}d_i^2 a_i\) be H's tail upper and
\(r_i=\min(1,(h_i+1)/Q)\). Put
\[
 \epsilon=1/S+q/Q,\quad
 e_0=A r_{K+1}^{q-1}+90\epsilon .
\]
If \(B_f\) denotes the normalized identity control and
\(B=\sum_f B_f\), the C2 argument gives
\(Z_q(0)\le Z^+=B/(1-24e_0)\) with positive denominator here.
Each sector at zero lies in
\([B_f,B_f+Z^+-B]\). This uses the exact nonnegative invariant
multiplicities, including all eight sectors.

For \(m=q-d\) define
\[
 g=A r_{K+1}^{m-1}r_K^d,\qquad
 H=g+\sum_{i=0}^{K}d_i^2 r_i^m r_{\max(0,i-1)}^d .
\]
Both the physical and finite magnetic terms use a nonnegative
sum of squared matrix elements. For an active bond at initial i
the true weight is at most
\(a_i^m a_{\max(0,i-1)}^d\). Its dimension-weighted tail is at
most g by monotonicity in i. A retained weight loses at most
\(\epsilon\) by the power-product telescoping inequality, since
all coefficients are in \([0,1]\). Thus the active weights and
losses have dimension-weighted bounds H and \(g+91\epsilon\)
respectively. The one-spectator loss uses \(e_0\), since label
zero is exact there.

For a family of fixed initial bonds the sum of physical
multiplicities with the exact electric weights \(a_i^q\) only
on the remaining bonds is at most \(Z_q(0)\) times the product
of the fixed \(d_i^2\). Indeed in the C2 site-character integral
each fixed factor is at most \(d_i^2\) in absolute value.
Each remaining bond factor is pointwise nonnegative by its
representation as the conjugation average of a positive q-step
kernel. The integral with the fixed bonds deleted is the
contribution with those spins zero and hence at most \(Z_q(0)\).

Now telescope the full product minus the finite one, using a
single loss and all other weights at their true values. First
bound the active weights by functions only of their initial
labels as above. Summing over all final states for a fixed
initial unit state costs at most \(\|X_P\|^2\le4\).
For a lost active weight, fix the four active initial labels
in the preceding multiplicity estimate. For a lost spectator
also fix the spectator label. Dropping the sector restriction
after the nonnegative expansion gives the resulting additive error
\[
 Y=4 Z^+\left[4(g+91\epsilon)H^3+20e_0 H^4\right].               \tag{3}
\]
This is an upper on the loss in a fixed sector **or** the total
for one marked plane and separation. For the total apply it only
once. The true G also obeys \(G_{q,d,f}\le4Z_{q,f}(0)\) by
weighted arithmetic-geometric mean on its two electric
eigenvalues and the two row and column norm sums. Use this
additional cap. No conditional probability with a signed
twist enters (3).

At \(t=2.3898,q=6\), the four Y values for separations zero
through three are at most \(1.712\,10^{-17},3.613\,10^{-17},
1.7455\,10^{-16},1.58024\,10^{-15}\). The full normalized
coefficient \(C_q/Z_q(0)\) lies in
\([20.24387688770722,20.24387688770727]\). Approximately
88.916% of this coefficient comes from equal times.
All six registered C3D predictions hold. Applying (1) and the
electric intervals gives the following outward bounds on
\(2C_q/Z_q(0)-C_{2q}/Z_{2q}(0)\), the coefficient in the full
cost. The interval at the shortest high-t fixture is much wider.

| t | q | Lower | Upper |
|---:|---:|---:|---:|
| 0.545 | 2 | 0.000139576710830 | 0.000139585001874 |
| 2.3898 | 2 | 0.375763332623126 | 2.899400905134418 |
| 2.3898 | 4 | 0.035385105608338 | 0.035385302612293 |
| 2.3898 | 6 | 0.002978221818629 | 0.002978221818703 |
| 4 | 8 | 0.043930011582653 | 0.043930011591989 |

### 5. Bounding every higher magnetic order

Use **independent** center flips of the 24 bonds, each applied
at all times. A monomial from the series for the q exponential
factors survives only if the subset of plaquettes of odd total
multiplicity has empty mod-two boundary. For a fixed list of
insertions, the absolute trace is at most \(Z_{q,f}(0)\).
Indeed \(X_P/2\) is a contraction and preserves every sector.
Schatten Hölder applied to the q factors on the given sector
uses \(\|D\|_q^q=Z_{q,f}(0)\). Grouping the products within a
single exponential introduces the usual multinomial coefficients,
since its multipliers commute. Summing the time assignments gives
\((q|s|)^n/n!\) for n copies of a given face. Only the parity of
the **total** count on each face is tested.

Let \(h_j\) now denote the number of closed subsets of j
plaquettes from C1. The nonzero coefficients are
\[
 (h_0,h_4,h_6,h_8,h_{10},h_{12},h_{14},h_{16},h_{18},h_{20},h_{24})
  =(1,6,8,111,120,532,120,111,8,6,1).
\]
These agree between both C1 archives and a new independent
elimination of the 24 boundary masks. In particular there is
no odd order. Equivalently the sign
\((-1)^{\sum_{b<a}v_b}\) on the positive a-bond from site v
negates every spatial plaquette at once. It preserves the
electric trace including each sector. Put \(x=q|s|\). The
absolute remainder after the quadratic term is bounded by
\(Z_{q,f}(0)\) times
\[
 {\cal R}(x)=\sum_j h_j\sinh(x)^j\cosh(x)^{24-j}-1-12x^2.        \tag{4}
\]
Subtract exactly the order-zero and order-two **majorant**
terms, without substituting the measured quadratic coefficient
for the one in (4). For comparison discarding the closed-support
condition but using the global sign symmetry gives
\({\cal R}_{\rm old}(x)=\cosh(24x)-1-(24x)^2/2\).

The untwisted total also has a positive Haar representation with
the original temporal factors. At zero spatial coupling insert
the exponential of the sum of all spatial half traces over the
q slices. All even powers of this real sum are nonnegative.
Thus the full trace has nonnegative remainder. We do not use
that lower sign on a single sector, whose projector is a signed
combination of twists.

Write \([L_0,U_0]\) for the electric trace interval,
\([L_c,U_c]\) for the coefficient interval from (1)–(3), and
R for a rational upper on (4) at the endpoint s. With \(y=s^2\)
the full trace lies in
\[
 [L_0+yL_c,\ U_0+yU_c+R U_0].
\]
For a single sector subtract \(R U_0\) also on the left and clip
the lower bound at zero. The computations use even powers through
120 and odd powers through 121 for cosh and sinh. For first omitted
degree k the series tail is bounded by its first term divided by
\(1-x^2/((k+1)(k+2))\). These denominators are positive even
with the old argument \(24x\) on the registered grid.
The elementary upper bounds are rounded **up** at \(10^{-65}\)
before taking powers. The remaining computations are rational.

For uniform decisions on the whole interval use
\({\cal R}(q\sqrt v)\le Rv/y\) for \(0\le v\le y,\ y>0\)
by positivity of the series of orders four and higher.
The normalized full response is between
\(1+v L_c/U_0\) and \(1+v(U_c/L_0+R/y)\). Therefore the
electric purity endpoints can be multiplied by the extrema of
\[
 \frac{1+vA}{(1+vB)^2}
\]
using the lower long and upper short slopes for the lower bound
and the other pair for the upper. The derivative has the sign
of \(A-2B-ABv\). Test both endpoints and the interior maximum
when present. At zero use C2 directly. To detect a change from
zero field compare the short response squared with the long
response itself, canceling the unknown electric purity.

### 6. Uniform decisions and limitations

The entries give the last tested endpoint through which the
electric decision is certified uniformly by this estimate.
The comparison is with \(\exp(-1/d)\) by the alternating sums
through orders nine and ten, as in C2. A pass means the purity
is strictly above this number. An exclusion means it is strictly
below. The two tests use the full trace. The largest grid point
is 0.04 and endpoints between grid points were not sought.

| t | q | Decision at zero | New 1/45 | New 1/80 | Old 1/45 | Old 1/80 |
|---:|---:|---|---:|---:|---:|---:|
| 0.545 | 2 | pass | 0.0400 | 0.0300 | 0.0125 | 0.0100 |
| 2.3898 | 2 | exclude | 0.0400 | 0.0400 | 0.0300 | 0.0300 |
| 2.3898 | 4 | exclude | 0.0200 | 0.0200 | 0.0050 | 0.0050 |
| 2.3898 | 6 | pass | 0.0150 | 0.0125 | 0.0030 | 0.0030 |
| 4 | 8 | exclude | 0.0050 | 0.0075 | 0.0010 | 0.0020 |

At \(t=2.3898,q=6,s=0.003\), the point purity lies between
0.9951484796642318 and 0.9952920981314412. The interval widens
at larger s. The period-six lower endpoint over \([0,0.0125]\)
is above 0.99027971903015, and over \([0,0.015]\) it is above
0.98497728274587. An unresolved next test says nothing about
whether the actual cost crosses the threshold there.

The first five C3R predictions passed. The sixth failed.
At \(t=2.3898,q=6,s=0.0001\) the quadratic change in the cost
is only about \(2.98\,10^{-11}\), while the long-box relative
remainder upper is \(1.576\,10^{-10}\). The sign of the
quadratic term alone would be insufficient at that s. The two
reductions agreed exactly on 1,786 records including all sector
and full traces, the uniform and point comparisons and both
remainder bounds. The negative controls rejected a missing
outgoing spin, both seam links signed, a plane permutation,
a missing mixed separation, a changed count, a missing
size-four support, the lost long-box remainder, a sector
substitution and a missing factor q.

### 7. Reproduction

From `ledger/evidence/YM-R428c/magnetic` use an absolute existing
OUT with the archived all-spin, cube and su2 directories as
siblings. Preserve the relative location of the C2 source at
`../cube/fusion.cu`. Use Python 3.10 or later with assertions
enabled. Build the CUDA executable separately for the two sm86
devices. Use the same input and collect their outputs in OUT.

```sh
python3 -I -B response.py create "$OUT"
nvcc -O3 -std=c++17 -arch=sm_86 magnetic.cu -o "$OUT/magnetic"
"$OUT/magnetic" --local > "$OUT/vertices.txt"
python3 -I -B polynomial.py > "$OUT/polynomial.txt"
"$OUT/magnetic" --both < "$OUT/fault.txt" > "$OUT/both.txt"
"$OUT/magnetic" --no-six < "$OUT/fault.txt" > "$OUT/no-six.txt"
# DEVICE is desktop or laptop
"$OUT/magnetic" < "$OUT/input.txt" > "$OUT/$DEVICE.txt"
# Independent CPU
c++ -O3 -std=c++17 quadrature.cpp -o "$OUT/quad"
"$OUT/quad" < "$OUT/input.txt" > "$OUT/mac-full.txt"
cmp "$OUT/desktop.txt" "$OUT/laptop.txt"
cmp "$OUT/desktop.txt" "$OUT/mac-full.txt"
awk 'NR==FNR{a[$1 SUBSEP $2]=1;next} (($1 SUBSEP $2) in a)' \
    "$OUT/sample.txt" "$OUT/mac-full.txt" > "$OUT/quadrature.txt"
python3 -I -B response.py reduce "$OUT"
python3 -I -B independent.py "$OUT/meta.txt" "$OUT/laptop.txt" > "$OUT/independent.txt"
grep '^basis ' "$OUT/independent.txt" > "$OUT/other-basis.txt"
python3 -I -B response.py verify "$OUT" > "$OUT/verify.log"
python3 -I -B continuation.py reduce "$OUT" > "$OUT/continuation.txt"
python3 -I -B other_continuation.py "$OUT/other-basis.txt" > "$OUT/other-continuation.txt"
python3 -I -B continuation.py verify "$OUT" > "$OUT/remainder.log"
HASHFILE="$PWD/results.sha256"
(cd "$OUT" && sha256sum -c "$HASHFILE")
```

Claude Sonnet 5.5 supplied the polynomial, quadrature, sector
reconstruction and continuation readers. Before freezing, the
coordinator made the quadrature input checks fail closed,
restored the identity control's row-specific b and the
full-trace lower convention, and required positive total
baselines. Codex Sol examined the local projector, symmetry,
derivative and large-spin arguments on paper. Neither the
independent programs nor the scoped paper review establish
the entire analytic proof.

## Not done / not checked

The estimates concern a fixed, very small spatial regulator
and strongly anisotropic couplings. This is not the N22
calibration, the two-site magnetic graph or an extrapolation
to the isotropic theory. It does not compute the nonzero-s
spectrum or prove a uniform gap. An independent proof audit
and formalization remain open.
