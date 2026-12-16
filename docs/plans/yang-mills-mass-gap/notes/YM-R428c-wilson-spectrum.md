# YM-R428c I. Four-link bounds for the Wilson trace and individual eigenvalues

## Result

Use the same finite rational Wilson polynomial as YM-R428c H at
`3f4d6070`. On the \(6\times12^3\) box at \(\beta=2.3898\), the
proposed absolute cost error at twice-spin cutoff eight is below
\(6.195\,10^{-6}\). The dimension per link before gauge projection
is 285. At cutoff nine the cost error is below \(8.849\,10^{-9}\).
This controls removing the higher spins and rounding the retained
coefficients on all faces.

There is a separate bound for **each ordered eigenvalue ratio**.
At cutoff eight, if a ratio s in the finite model satisfies
\(s^3\ge1/2\), the change in the scaled rate \(-6\log s\) from
the original is below \(9.292\,10^{-6}\). No estimate of s is used
in obtaining this conditional tolerance. In particular, this is no
measurement of a gap. The new ratio bound also applies to ordered
eigenvalues within each of the eight flux sectors, always using
the leading eigenvalue of the full transfer as denominator.

## Labels

**Reproduced** for independent arithmetic on the archived H inputs.
**Conjectured** for the paper proof under the program convention.
**Inconclusive** for the physical seed and continuum mass gap.

## Evidence

The design is at `6c0fe405` and the two readers at `91438e4b`.
Use the definitions of H, in particular
\(f_z=(1-z)f+zF\) and the uniform bound on the one-link average
\(b_1\) after a marked face is removed. In the full polynomial
comparisons assume \(\eta<1\), and put
\[
 \tau_m=A b_1^m+R,\qquad L=2p,\qquad E=3L^3=24p^3,\qquad p\ge2.
\]
The symbol T below refers to the physical one-step transfer with
\(L^3\) spatial sites. Use probability Haar integration and the
per-face normalization of H. The leading eigenvalue may change
under this normalization, but all ratios in a given transfer
and the two-volume cost are unchanged.

### 1. Integrating the boundary of a deleted face

Establish \(N_i\ge0\) by the positive transfer argument in H (1).
Return to the original, ungauged product Haar integral. In the
measure of \(N_0\), any set of boundary links sharing no other
plaquette is conditionally independent given its complement.
Every such link occurs just once in each of five remaining factors.
The tilted-link estimate of H therefore supplies one \(b_1\) factor
for each integrated link in a character of label \(i>K\). The
matrix averages multiply **inside** the character trace.

If both directions of the marked face have length at least three,
no other face contains two of its links. An adjacent pair determines
its face by the directed positive bonds. For an opposite pair, the
other choice of transverse displacement could connect the same two
bonds only for a period of two. Thus all four links can be used. In
a face with one axis of length two, the two long-direction bonds
also belong to the complementary face in the same plane. Retain
one of these bonds in the conditioning and integrate the other
and both short-direction bonds. This supplies three factors.
The short-direction bonds are distinct positive bonds. No self-loop
is present.

With face counts as in H, the following improves H (3).
\[
 |\kappa-\kappa_K|\le
 \begin{cases}
  48p^4(\tau_3+\tau_4),&p=2,\\
  96p^4\tau_4,&p\ge3 .
 \end{cases}                                                     \tag{1}
\]
For \(p=2\) three of the six orientations in the small box have a
short direction. The doubled small-box log deficit is bounded by
the first line. The large-box log deficit is at most
\(96p^4\tau_4\), which is smaller. Both deficits have the same sign.

### 2. Comparing spectra during interpolation

For the fixed spatial side \(L\ge4\), at parameter z write
\(T=hDh\), where h is the square root of the spatial product and D
is the product convolution of the temporal weights. Denote the
leading physical eigenvalue by \(\lambda\). For **each** integer
time length \(q\ge3\), (1)'s per-face derivative argument gives
\[
 0\le-\partial_z\log\operatorname{Tr}T^q\le 2 q E\tau_4 .
\]
Here there are E spatial and E temporal faces per time step.
Integrate on any subinterval of \([0,1]\), divide by q and use
\((\operatorname{Tr}T^q)^{1/q}\to\lambda\) for positive trace class
T. This proves
\[
 0\le\log\lambda(z_1)-\log\lambda(z_2)
 \le 2 E\tau_4(z_2-z_1),\quad z_1\le z_2.                       \tag{2}
\]
The monotonicity of the full top is important for the lower sign
in the ratio comparison. We make no such monotonicity assumption
for subleading eigenvalues.

Suppress z and denote derivatives by dots. Let
\(L_s=\sum_{P\ {\rm spatial}}\dot f_z(U_P)/f_z(U_P)\) act by
multiplication. Then
\[
 \dot T=h\dot D h+(L_sT+T L_s)/2,\qquad -\dot D\ge0 .            \tag{3}
\]
Each term in \(-\dot D\) has one positive single-link Fourier
difference operator and the other unchanged positive convolutions.
We now prove two quadratic form estimates for physical unit vectors v.
\[
 0\le-\langle v,T h\dot D h T v\rangle\le E\tau_4\lambda^3,
 \qquad |\langle v,T L_s T v\rangle|\le E\tau_4\lambda^2 .        \tag{4}
\]
The middle weights differ in the two estimates.

**Temporal insertion.** Mark the one affected link on the central
step of the three-step product. Insert a vertex gauge average on
this step. It acts identically on physical states and commutes
with each single-link projection, D and h. For one term with label
i in the difference, the central charged kernel is
\(d_i\chi_i(X_e^{-1}g_a Y_e g_b^{-1})\) for spatial configurations
X,Y on the two internal rows and the integrated site gauges g.
Bound the exterior wavefunctions by their absolute values. For
the measure with this face deleted, hold fixed all variables other
than \(X_e,Y_e,g_a,g_b\). Each spatial link sees four spatial faces
and one other temporal face. Each site gauge occurs on the five
other incident spatial bonds of the central step. Only the marked
bond connects a and b since \(L\ge4\). No factor left involves
two of these four variables. They are therefore independent
under this conditioning, with the same five-factor estimate as
in section 1. This is the reason for inserting the central gauge
average even when the incoming functions are already physical.

For \(i>K\) bound the absolute kernel integral by \(d_i^2 b_1^4\)
times the corresponding deleted-face integral. For retained labels
use \(d_i^2\). Summing with the nonnegative difference coefficients
gives at most \(\tau_4\langle |v|,T B_0 T|v|\rangle\) per bond.
The modulus of a physical function is gauge invariant even when
its center character changes. The spin-zero step \(B_0\) satisfies
\(0\le B_0\le T\) on this space. This proves the first bound of
(4). The conditioning uses a positive reference measure before
taking the absolute bound on the **averaged** character. Taking
an absolute value inside that average would lose the estimate.

**Spatial insertion.** For a face P in the middle row of two steps,
\(h^2 L_s\) contributes the derivative at P times all its other
spatial factors. After deletion the four links of P have three
remaining spatial faces and two neighboring temporal faces each.
All four can be integrated at fixed exterior rows. Writing
\(h_0^2=\prod_{P'\ne P}f_z(U_{P'})\) on the spatial slice gives
an upper bound per face of
\[
 \tau_4\langle |v|,hD h_0^2 D h|v|\rangle
 \le \tau_4\|hD h_0\|^2
 \le \tau_4\lambda\,\lambda_{\rm del},
 \qquad \lambda_{\rm del}=\|h_0D h_0\|.
\]
The last inequality factors through \(\sqrt D\) on the physical
space. To show \(\lambda_{\rm del}\le\lambda\), compare the traces
at every integer period \(q\ge3\). The left model has the same
spatial face deleted at every time. Rotate one axis of that face
into the role of time. All deletions now occur on **one** rotated
step, at different bonds indexed by the former time coordinate.
They replace a subset of the product convolutions on that step
by their constant projections. These commute on different links,
and the retained constant eigenvalue is one. The modified step,
with the rotated half weights on both sides, is thus between zero
and the ordinary step in the quadratic form order. The other
rotated steps are identical positive powers of the ordinary one.
Taking the trace preserves the comparison. Taking q-th roots and
the limit proves the norm inequality. We have not compared h and
\(h_0\) pointwise. This proves the second bound of (4).

### 3. A ratio interval including degeneracies

At each z order the eigenvalues \(\lambda_j\) of T, either on the
whole physical space or in any fixed center sector. In both cases
set \(r_j=\lambda_j/\lambda\), with the full physical top in the
denominator. The sector projections are fixed along the path since
the cutoffs use whole representations and the spatial action is
invariant under a seam flip. The operator path is norm differentiable
with bounded derivative on this compact interval by positivity of
the weights, the finite number of factors and uniform convergence.
Min-max makes its ordered eigenvalues Lipschitz. The full top stays
strictly positive by the constant-vector test and continuity.

At a differentiability point with \(\lambda_j>0\), its derivative
is bounded by the extrema of the quadratic form of \(\dot T\) on
its unit eigenspace. To see this even at a multiple eigenvalue,
the spectral distance to the rest of the spectrum is positive.
An ordered nearby unit eigenvector has component outside the old
eigenspace of order the parameter change by applying the old
reduced resolvent to its eigenvalue equation. Its expectation of
the old operator therefore changes from \(\lambda_j\) only to
second order. The derivative bounds follow by the norm expansion.
Thus it suffices to use (3) and (4) with unit eigenvectors.
Inserting \(Tv=\lambda_j v\) on each side in (4) gives
\[
 -E\tau_4(\lambda^3/\lambda_j^2+\lambda^2/\lambda_j)
 \le\dot\lambda_j
 \le E\tau_4\lambda^2/\lambda_j .
\]
The upper bound uses the sign of the temporal derivative. Combining
with (2) gives almost everywhere
\[
 -3E\tau_4(1+r_j)
 \le (r_j^3)^{\cdot}
 \le 3E\tau_4(r_j+2r_j^3).
\]
At \(r_j=0\) the derivative of its cube is zero by Lipschitz
continuity. Integration therefore includes a rank loss at the
finite endpoint. Put \(r=r_j(0), s=r_j(1)\). Since ratios are
in \([0,1]\), the proposed interval is
\[
 \boxed{\max(0,s^3-9E\tau_4)\le r^3
             \le\min(1,s^3+6E\tau_4).}                         \tag{5}
\]
A verified interval for s can replace s by its appropriate lower
and upper endpoints. If the upper endpoint after the addition is
strictly below one for the second eigenvalue, it gives a positive
lower gap bound on that regulator. If the lower endpoint is zero,
there is no finite upper rate from this estimate. For \(s^3\ge1/2\)
and \(9E\tau_4<1/2\), the mean value theorem gives
\[
 |{-p\log r}-({-p\log s})|
 \le G=\frac{3pE\tau_4}{1/2-9E\tau_4}.                         \tag{6}
\]
The hypothesis is useful near a gap of order \(1/p\) in lattice
units. It has not been checked on numerical eigenvalues here.

### 4. Discarded trace and an electric-only vacuum estimate

Take the exact electric cutoff with unmodified spatial interaction
from H section 4. Write \(S=hD P_K h\), \(J=T-S\ge0\) and let k
be the rank of S. No pointwise condition on a truncated weight
is required in this section. Use the four-link argument at z zero
in the marked trace of H (4), with \(m=3\) at \(p=2\) and \(m=4\)
otherwise. This gives
\[
 0\le1-\frac{\operatorname{Tr}S^p}{\operatorname{Tr}T^p}
 \le U=p E A B^m,\qquad
 \frac{\sum_{j\ge k}\lambda_j(T)^p}{\operatorname{Tr}T^p}
 \le U                                                        \tag{7}
\]
where indexing starts at zero. The second inequality follows from
\(\lambda_j(S)\le\lambda_j(T)\). There is a stronger observation
for just this last spectral tail. By excluding the range of S and
the first j eigenvectors of J in min-max, as in YM-R411,
\(\lambda_{k+j}(T)\le\lambda_j(J)\). Scalar Jensen in an eigenbasis
of J gives \(\operatorname{Tr}J^p\le\operatorname{Tr}JT^{p-1}\).
Thus **the tail alone** is bounded by \(U/p\). The registered
arithmetic retains the more conservative U, which controls the
loss in the retained eigenvalues as well.

Applying the first estimate of (4) to the single-link electric tails
at z zero gives \(0\le T J T\le E A B^4\lambda^3 I\). In particular,
\[
 0\le1-\lambda_0(S)/\lambda\le E A B^4 .
\]
The power four applies even when the thermal period is two because
both internal rows of an open three-step product are available.
More generally, on the span of the first \(j+1\) eigenvectors of
T with \(r_j>0\), every vector w equals \(Tv\) with
\(\|v\|\le\|w\|/(r_j\lambda)\). It follows by min-max that
\(\lambda_j(S)/\lambda\ge r_j-E A B^4/r_j^2\).
The comparison (5) instead uses the full polynomial and separately
normalizes each operator by its own vacuum.

### 5. Matched arithmetic

The 969 rows from H were compared between the two archived readers.
The new readers received the four directed input integers for each
row. One uses an integer polynomial for \(b_1\) and the other uses
rational arithmetic throughout. All 969 bound records and 51
selections matched. Faults in the short-axis exponent, the two
cube endpoints and the factor of p were detected. The six
predictions held. The first run with a relative directory stopped
before reading its inputs. The replay used absolute paths and
unchanged code.

The first two columns of K values below use \(1/360\) for the
full cost. The next three use \(10^{-6}\) independently for the
cost (1), the conditional scaled rate (6), and the electric
trace loss U in (7).

| p | Beta | H2 | New cost | Cost \(10^{-6}\) | G \(10^{-6}\) | U \(10^{-6}\) |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 2.04 | 8 | 7 | 8 | 8 | 7 |
| 6 | 2.27 | 9 | 7 | 9 | 9 | 8 |
| 8 | 2.37 | 9 | 8 | 9 | 9 | 8 |
| 16 | 2.60 | 10 | 9 | 10 | 10 | 9 |
| 32 | 3 | 12 | 10 | 11 | 11 | 11 |
| 64 | 4 | 14 | 12 | 14 | 14 | 13 |
| 6 | 2.3898 | 9 | 8 | 9 | 9 | 8 |
| 8 | 2.4734 | 9 | 8 | 9 | 9 | 9 |
| 2 | .545 | 3 | 3 | 4 | 4 | 4 |
| 128 | 8 | 22 | 21 | 22 | 22 | 19 |

For \(p=6,\beta=2.3898\), here are conservative upward displays
of the separate sufficient expressions. A value exceeding one
for a fraction bound can of course be capped at one.

| K | Link dimension | Cost (1) | Conditional G | Electric U | Electric vacuum |
|---:|---:|---:|---:|---:|---:|
| 5 | 91 | 2709 | unavailable | .19916 | .03320 |
| 7 | 204 | .013441 | .020366 | .00003377 | .000005627 |
| 8 | 285 | .000006195 | .000009292 | .000000241 | .00000004013 |
| 9 | 385 | \(8.849\,10^{-9}\) | \(1.328\,10^{-8}\) | \(1.189\,10^{-9}\) | \(1.982\,10^{-10}\) |
| 10 | 506 | \(1.993\,10^{-11}\) | \(2.989\,10^{-11}\) | \(4.152\,10^{-12}\) | \(6.920\,10^{-13}\) |

Run from `ledger/evidence/YM-R428c/spectral` with assertions enabled.
Use an absolute existing directory OUT beside the H output directory
named `all-spin`. Use the absolute path HASHFILE for the I checksums.

```sh
python3 -I -B compare.py create "$OUT"
python3 -I -B independent.py "$OUT/input.txt" > "$OUT/independent.txt"
python3 -I -B compare.py verify "$OUT" > "$OUT/verify.log"
(cd "$OUT" && sha256sum -c "$HASHFILE")
```

The row outputs after p, \(10^4\beta\), K are the cost bound,
the amounts subtracted and added in (5), G, U and the electric
vacuum bound. Rounding is upward in units of \(10^{-24}\).
Selections use exact comparisons and record both budget
denominators before the three caps. A value of \(-1\) withholds
a comparison. The additional reader was written by Claude Sonnet
5.5 without producer results. Codex Sol reviewed the independence
of the four links, the rotated deletion, the two derivative
estimates and the sign needed in (5) on paper.

## Not done / not checked

This is a proof candidate pending independent end-to-end review.
The calculations here and in H bound the change from replacing
one action by another. No physical spectrum or partition function
of the finite model on a large box was computed. The link cap
does not describe the total number of states on the slice.
In particular (5) alone cannot control a sum over many states.
The error of any further factorization, eigensolve or tensor
compression must be accounted for separately. The marked estimates
do not imply that any particular Wilson family attains the seed
of YM-R56, or that a nonzero physical gap survives the continuum
and infinite-volume limits.
