# YM-R428c C4. Conditioning a single link history sharpens the full Wilson trace

## Result

On the periodic SU(2) spatial cube of side two with temporal
coupling \(t=2.3898\), the proposed full-trace estimates are
\[
\begin{aligned}
 2\log Z_6(s)-\log Z_{12}(s)&<1/80 && (|s|\le0.04),\\
 2\log Z_6(s)-\log Z_{12}(s)&<1/45 && (|s|\le0.05),\\
 2\log Z_4(s)-\log Z_8(s)&>1/45 && (|s|\le0.06).
\end{aligned}
\]
For \(0<|s|\le0.001\) the first cost is strictly higher
than at zero. This resolves the sign that the earlier estimate
left open at \(s=0.0001\). All spatial plaquettes are turned on.
The time direction has coupling about 60 times the spatial
coupling even at the 1/80 endpoint. These are full-trace tests
on a fixed anisotropic graph. No statement on the continuum
or the target \(6\times12^3\) isotropic lattice follows.

## Labels

**Reproduced** for two exact arithmetic readers on the C3 and H
inputs. **Conjectured** for the mathematical argument pending
independent proof review. **Inconclusive** on scaling.

## Evidence

Start from C3 at `436213bd`. Keep its original sector estimates
and its failed C3R-6 sign test. This refinement uses positivity
of the untwisted sum over sectors throughout.

### 1. The conditional bound

In the Haar integral for \(Z_q(0)\), normalize to probability.
Give each of the 24 spatial faces P the random variable
\[
 u_P=q^{-1}\sum_{r=0}^{q-1}\chi_1(U_{P,r})/2,\qquad |u_P|\le1.
\]
The ratio \(Z_q(s)/Z_q(0)\) is the expectation of
\(\exp(qs\sum_P u_P)\). Translations and rotations act
transitively on the faces. Independent center flips on a
spatial link at all times kill a product of distinct faces
at second order. Therefore
\[
 {\mathbb E}u_P^2=\frac{C_q}{12q^2 Z_q(0)}\le\mu,\qquad
 \mu=\min(1,b/(12q^2)),\quad
 a=K/U,\quad b=J/L,
\]
where \([L,U]\) and \([K,J]\) enclose the electric trace
and its quadratic coefficient in C3.

Fix all temporal bonds and all spatial histories except that of
**one** physical bond of P. Its conditional law has the product
of the q incident temporal plaquette kernels as density up to
normalization. At each time the link variable can be changed by
independent fixed left and right rotations. Choose them recursively
to absorb the two temporal parallel transports of each step up
to the last. Haar measure is invariant. The closure leaves a
single fixed left-right translation B on the final seam. Thus
the conditional denominator with the standard electric normalization
is \(\operatorname{Tr}(D_1^q B)\), where \(D_1\) is the single
link convolution. B is unitary, commutes with every spin projection
and fixes constants. Each face insertion becomes multiplication
by \(M_X(V)=\chi_1(XV)/2\) for some fixed X. The reversed orientation
also has this form since the fundamental character is real,
invariant under inversion and cyclic.

Write \(P_i\) for a link spin projection, \(d_i=i+1\), and
\(a_i=I_{i+1}(t)/I_1(t)\). The kernel of \(P_i\) is
\(d_i\chi_i(VW^{-1})\). For \(M=M_I\), multiply the two
projection kernels and integrate the two M factors to get
\[
 \|P_i M P_j\|_{\rm HS}^2
 =\frac{d_i d_j}{8}\,{\bf1}_{|i-j|=1}.
\]
Indeed at fixed \(G=VW^{-1}\), integrating over W gives
\(\int \chi_1(GW)\chi_1(W)dW=\chi_1(G)/2\).
The remaining integral of \(\chi_i\chi_j\chi_1\) is the fusion
indicator. The two half traces give the other \(1/4\).
Rotations preserve each Hilbert-Schmidt norm.

For two insertions at lag \(l\le q/2\) put \(m=q-l\).
Move the seam into the longer arc, absorbing any translated
insertion into X. Blockwise Cauchy-Schwarz on
\(\operatorname{Tr}(P_i B M_X P_j M_Y P_i)\)
bounds its magnitude by the product of these two norms. Hence
the absolute numerator is bounded by
\[
 \sum_{i,j:\,|i-j|=1} d_i d_j a_i^m a_j^l/8.
\]
The zero lag is included with the complete intermediate identity.
The sum remains convergent there since \(\sum_i d_i^2a_i<\infty\).
The denominator is positive and is at least
\(1-\sum_{i\ge1}d_i^2a_i^q\). This uses only the unitary bound
on B inside each block, including all multiplicities.

Use the same upward bounds \(r_i\ge a_i\) and
\(A\ge\sum_{i>5}d_i^2a_i\) as C3. Define
\[
\begin{split}
 \delta&=\sum_{i=1}^5 d_i^2 r_i^q+A r_6^{q-1},\\
 H_l&=\sum_{\substack{0\le i\le5,\ j\ge0\\|i-j|=1}}
          d_i d_j r_i^m r_j^l/8
       + A r_6^{m-1} r_5^l/4 .
\end{split}
\]
The last term uses \(d_{i-1}+d_{i+1}=2d_i\) and monotonicity
of the electric weights. Count the q choices of the first
time and combine complementary lags. With \(c_0=c_{q/2}=1\)
and the other \(c_l=2\), the conditional second moment obeys
\[
 {\mathbb E}(u_P^2\mid\text{outside the bond history})\le
 g=\min\left(1,\frac{\sum_l c_l H_l}{q(1-\delta)}\right)
\]
when \(\delta<1\). Use \(g=1\) otherwise.
At \(t=2.3898\), the bounds on g are 1, 0.259534, 0.131959
and 0.061266 at periods 2, 4, 6 and 12 respectively.

### 2. From a mixed moment to a uniform bound

If P and Q differ, choose a bond in P absent from Q. The 24
physical supports are distinct even with the periodic parallel
links. Then \(u_Q^2\) is fixed in the preceding conditioning
and \({\mathbb E}u_P^2u_Q^2\le g\mu\). This also covers
faces sharing other bonds.

The C3 parity test leaves only monomials with a closed set of
odd face labels. A surviving mixed monomial of degree at least
four either contains two distinct squared factors or has at
least four odd labels. For the second alternative, retain four
distinct factors and use Cauchy-Schwarz on two pairs. Dropping
the others in absolute value is allowed since all factors have
modulus at most one. Both alternatives cost at most \(g\mu\).
A pure power of one face costs at most \(\mu\).

Let \(x=q|s|\), \(y=s^2\) and \({\cal R}\) be the closed-set
majorant of C3 equation (4). The single-face part is
\({\cal S}(x)=24(\cosh x-1-x^2/2)\). An upper for the relative
remainder is
\[
 T=\mu\{g{\cal R}(x)+(1-g){\cal S}(x)\}.
\]
The series of this majorant starts at degree four and has
nonnegative coefficients. For the lower bound, apply
\({\mathbb E}W^4\ge({\mathbb E}W^2)^2\) to
\(W=q\sum_P u_P\). Odd total moments vanish and higher even
moments are nonnegative. For the entire interval \(0\le v\le1\),
\[
 1+ayv+(ayv)^2/6\ \le\ Z_q(s\sqrt v)/Z_q(0)
       \ \le\ 1+byv+T v^2 .
\]
Setting g to one is the separate unconditional control.

Write \(n_0,n_1\) for the lower and upper response polynomials
at \(2q\), and \(d_0,d_1\) for the squared ones at q.
Multiply the electric purity endpoints by bounds on \(n_0/d_1\)
and \(n_1/d_0\), respectively. All denominator Bernstein
coefficients at degree four are positive. The value of a ratio
is a convex combination of the ratios of matching coefficients,
with weights proportional to the denominator coefficients times
the Bernstein basis. This gives the registered uniform enclosure.
The sign of the change in cost uses the electric cancellation.
For a positive test require all four degree-three coefficients of
\((d_0-n_1)/v\) to be strictly positive. For a negative test
use \((d_1-n_0)/v\) and strictly negative. Division removes
the common zero at zero. It multiplies coefficient i of the
degree-four difference by \(4/i\), for \(i=1,\ldots,4\).

### 3. Uniform endpoints and checks

Each pair of columns gives the last grid endpoint retaining the
decision at zero. The sign column gives the positive change on
the punctured interval. Thresholds compare the purity to
\(\exp(-1/d)\) as in C3. An exclusion is a strict inequality
in the direction of higher cost. These are sufficient ranges.
No crossing is inferred between grid points.

| t | q | Decision | g=1, 1/45 | g=1, 1/80 | Bridge 1/45 | Bridge 1/80 | Sign g=1 | Sign bridge |
|---:|---:|---|---:|---:|---:|---:|---:|---:|
| 0.545 | 2 | pass | .075 | .060 | .100 | .075 | .0003 | .001 |
| 2.3898 | 2 | exclude | .100 | .100 | .100 | .100 | .015 | .030 |
| 2.3898 | 4 | exclude | .040 | .040 | .060 | .060 | .001 | .005 |
| 2.3898 | 6 | pass | .035 | .025 | .050 | .040 | .0002 | .001 |
| 4 | 8 | exclude | .015 | .015 | .020 | .025 | .0005 | .002 |

For \(t=2.3898,q=6\) the full purity is at least
0.9906124162805108 throughout the 1/80 interval and at least
0.9824383968135409 throughout the 1/45 interval.
At \(|s|=0.0001\) it lies in
\([0.99516443823667560,0.99516443823703705]\).
The lower endpoint at zero exceeds 0.99516443826645911.

The design was frozen at `0d0bb817` and the two readers at
`30db683d`. The stricter input check added during review read
the terminating newline as a spurious empty row on the first
attempt. At `1d9b7521` the reader was changed to iterate over
physical lines. All nine rows have 14 fields. The same input
and both readers were rerun. All 522 records matched between
the Codex implementation and Claude Sonnet's separate rational
reader. All six predictions held. Negative controls rejected a
wrong spin multiplicity, a lost single-face term, lost overlap
suppression, an incorrect Bernstein coefficient and a reversed
sign. Spin and electric inputs are pinned by digest. Rounding
of the hyperbolic upper bounds follows C3. Decisions precede
outward reporting at \(10^{-20}\).

From `ledger/evidence/YM-R428c/bridge` with OUT an existing
absolute directory with siblings magnetic, all-spin and su2,
use Python 3.10 or later with assertions enabled.

```sh
python3 -I -B bridge.py create "$OUT" > "$OUT/producer.txt"
python3 -I -B independent.py "$OUT/input.txt" > "$OUT/independent.txt"
python3 -I -B bridge.py verify "$OUT" > "$OUT/verify.log"
HASHFILE="$PWD/results.sha256"
(cd "$OUT" && sha256sum -c "$HASHFILE")
```

## Not done / not checked

The new remainder argument uses a positive probability measure and
has no claimed extension to a signed projection onto one flux.
It does not compute an individual eigenvalue. Independent
arithmetic agreement does not verify the proof. C3, H and the
conditional estimate remain subject to source audit.
