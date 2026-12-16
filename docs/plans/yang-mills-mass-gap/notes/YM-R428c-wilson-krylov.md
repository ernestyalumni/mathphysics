# YM-R428c J. Vacuum error without an assumed gap and eight-sector trace errors

## Result

On a periodic Wilson box with spatial side \(L=2p\ge4\) this note
proposes two finite-volume results, both applicable at arbitrary
isotropic coupling after an appropriate choice of cutoff.

1. Choose the cutoff and depth of a neutral Krylov space so that
   its largest Rayleigh quotient supplies at least \(1-1/d\) of
   the original leading eigenvalue raised to power p. This controls
   a vacuum energy approximation without assuming a gap.
2. Bound the absolute change of the entire distribution of electric
   flux when replacing every Wilson face by a rational polynomial.
   This includes small nonzero sectors without dividing by a small
   sector weight. It requires a separate trace computation.

At \(p=6,\ \beta=2.3898\), the proposed cutoff eight (285 states per
link before gauge projection) controls the change of the normalized
flux distribution in total variation by \(4.259\,10^{-6}\).
The sufficient Krylov degree for the \(10^{-3}\) vacuum test is
134,478, even after improving the estimate of the initial overlap.
This is much smaller than the sufficient plain power estimate of
41,666,448, but still very costly. Neither number is a necessary
iteration count. No such iterates or interacting partition values
on this box were computed.

## Labels

**Reproduced** for the independent numerical evaluations of the
error bounds and depth comparisons. **Conjectured** for the paper
argument, dependent on YM-R428c H and I. **Inconclusive** for the
interacting seed value and any continuum conclusion.

## Evidence

Use the normalized original and rational weights f and F of H at
`3f4d6070` and the interpolation \(f_z=(1-z)f+zF\).
Assume H's positivity condition \(\eta<1\). For any fixed finite
coupling it is possible to meet this condition by taking the cap K
and coefficient accuracy large enough. The computations retain the
specific \(10^{45}\) rounding grid of H. Use the per-face bounds
\(\tau_3,\tau_4\) of I at `7044cd42`. Write
\[
 V=L^3,\quad E=3V,\quad
 R=2pE\tau_4,\quad A=pE\tau_4,\quad
 B_t=pE\begin{cases}\tau_3 &p=2,\\\tau_4&p\ge3,\end{cases}
 \qquad W=A+B_t.
\]
There are E temporal and E spatial faces per step. For the full
physical top \(\lambda\) and the finite top \(\lambda_K\), I (2)
gives \(0\le p\log(\lambda/\lambda_K)\le R\). For the ordinary
period-p traces \(Z,Z_K\), the marked-face derivative in H and I
gives \(0\le\log(Z/Z_K)\le W\). The distinction for \(p=2\)
applies to the finite period, even though the top comparison can
use traces of arbitrarily long period at the fixed spatial size.

### 1. An overlap bound improved by gauge averaging

Work entirely with the finite model for this step. Let h be the
positive square root of the spatial product of F. Let D be the
product of the temporal convolutions by F, and \(T_K=hDh\) on
the gauge-invariant Hilbert space. Every coefficient is nonnegative,
the constant coefficient is one and F is strictly positive pointwise.
The kernel after averaging over vertex gauges is strictly positive.
The top eigenvector \(\psi\) can be chosen strictly positive and
normalized. A sign-changing real eigenvector at the top would
strictly increase its quotient upon taking absolute value. Thus the
top is simple and belongs to the neutral sector by symmetry. The
same elementary argument applies to the original model.

Set \(v=h/\|h\|_2,\ C=F(1),\ I_3=\int F^3\) with probability
Haar measure, where 1 denotes the group identity. Then
\(0<F\le C,\ C\ge1,\ I_3\ge1\).
The constant projection lies below D, so
\(\lambda_K\ge\|h\|_2^2\). A uniform bound M on the gauge-averaged
convolution kernel gives
\[
 \lambda_K\le M\left(\int h\psi\right)^2,\qquad
 |\langle v,\psi\rangle|^2\ge 1/M .                              \tag{1}
\]
For fixed spatial configurations X,Y that kernel is
\[
 \int\prod_{e=(a,b)}
 F(X_e^{-1} g_a Y_e g_b^{-1})\prod_a dg_a .
\]
The elementary estimate is \(M_0=C^E\). Keep a spanning tree of
the spatial graph and bound all other factors by C. Integrating
tree leaves first gives exactly one on each tree edge, hence
\(M_1=C^{E-V+1}\).

For a sharper bound take the equally weighted orbit of any tree
under translations and coordinate permutations. Each edge occurs
in the fraction \(\gamma=(V-1)/E\) of the trees. The integrand
is the geometric mean over the orbit of products on those trees,
each factor raised to \(1/\gamma\). Hölder's inequality and leaf
integration give the upper bounds
\[
 \left(\int F^{E/(V-1)}\right)^{V-1}
 \le C^{3} I_3^{V-1}=:M_2 .                                    \tag{2}
\]
Here \(E/(V-1)=3+3/(V-1)\). Every tree coefficient is obtained
from the positive scalar weight. No inequality on individual
magnetic spin amplitudes is used. In SU(2),
\[
 C=\sum_i (i+1)^2\tilde a_i,\qquad
 I_3=\sum_{i,j,k\ {\rm admissible}}
       (i+1)(j+1)(k+1)\tilde a_i\tilde a_j\tilde a_k ,
\]
where the ordered triple satisfies the triangle inequalities
and has even sum. This follows by multiplying two characters
and applying orthogonality to the third.

### 2. A trial space that needs no input gap or top eigenvalue

Let \(\rho_j\) be the largest Rayleigh quotient of \(T_K\) on
\(\operatorname{span}\{v,T_Kv,\ldots,T_K^j v\}\).
These spaces grow with j, so the quotients cannot decrease.
Use \(0<\theta<1\). In the proof alone normalize the spectral
parameter by the unknown \(\lambda_K\). With \(\mathcal T_j\)
the degree-j Chebyshev polynomial of the first kind put
\[
 P_j(x)=
 \frac{\mathcal T_j(2x/(1-\theta)-1)}
      {\mathcal T_j((1+\theta)/(1-\theta))}.
\]
The value at one is one. On \([0,1-\theta]\) the squared
magnitude is at most \(4e^{-4j\sqrt\theta}\) since
\(\operatorname{arccosh}((1+\theta)/(1-\theta))
 =2\operatorname{artanh}\sqrt\theta\ge2\sqrt\theta\).
The trial \(P_j(T_K/\lambda_K)v\) has squared norm at least
\(1/M\) by (1). In its Rayleigh deficit the spectral part above
\(1-\theta\) costs at most \(\theta\) times that norm squared.
The remaining part costs at most the stated squared supremum,
using the unit norm of v. Consequently
\[
 1-\rho_j/\lambda_K
 \le\theta+4 M e^{-4j\sqrt\theta}.                               \tag{3}
\]
For \(T_K^j v\) alone the last term can be replaced by
\(M e^{-2j\theta}\), using \(1-\theta\le e^{-\theta}\).
There is no need to know the spectral normalization for the
actual Krylov maximization. The polynomial in (3) only witnesses
what is possible in that space.

The moments \(m_k=\langle v,T_K^k v\rangle\) are rational.
For \(k>0\), the numerator is an open chain of k temporal layers
and \(k+1\) spatial rows with complete weights F. The half powers
pair on internal rows and with h from v at the two ends. The
denominator is the one-row integral of \(h^2\). The finite Haar
moment rule of H applies to both. At \(k=0\) use one. Thus the
matrices \((m_{a+b}),(m_{a+b+1})\), \(0\le a,b\le j\), are
rational. Remove exact dependencies in the Gram matrix before
solving. The largest generalized eigenvalue can be algebraic.
For example rational bisection and a positive semidefiniteness
test on the pencil give verified intervals given the moments.
The construction can require moments through \(2j+1\).
A general floating-point normal-equation solve would not by
itself give an enclosure.

Set \(\theta=1/(4pd)\), choose \(R\le1/(2d)\), and choose j
with \(4M e^{-4j\sqrt\theta}\le\theta\). Since \(1-e^{-x}\le x\)
for \(x\ge0\), Bernoulli's inequality and (3) give
\[
 0\le1-\rho_j^p/\lambda^p\le R+2p\theta\le 1/d.                \tag{4}
\]
This controls the energy error raised to period p. It does not
bound the angle of a state to the leading eigenfunction of
either model. At zero coupling the starting direction is exact.

A finite trace and the variational result, if computed, can also
bound the original **excited fraction**. Define
\(t=1-\rho_j^p/Z_K\) and \(u=1-\lambda^p/Z\). Then
\[
 \max(0,t-1/d)\le u\le\min(1,t+W).                              \tag{5}
\]
Indeed \(\rho_j^p/Z_K\ge(1-1/d)\lambda^p/Z\) and
\(\lambda^p/Z\ge e^{-W}\rho_j^p/Z_K\).
These comparisons include every sector. Intervals on \(\rho_j\)
and \(Z_K\) require outward substitution, with strictly positive
trace lower bound for division. Even a small vacuum error can
coexist with a large excited fraction. One cannot use (4) in
place of a calculation of t.

### 3. Flux probabilities with no individual lower bound

For \(w\in(\mathbb Z/2)^3\), let \(U_w\) implement the chosen
spatial seam flips. At each z let
\[
 Z_w(z)=\operatorname{Tr}(U_w T(z)^p),\qquad
 Z_f^{\rm sec}(z)=\tfrac18\sum_w(-1)^{w\cdot f} Z_w(z).
\]
The untwisted trace is \(Z_0(z)\), so \(Z_0(0)=Z\) and
\(Z_0(1)=Z_K\). The sector projections are fixed along the path
and commute with T, giving nonnegative sector traces. The twisted
trace also has a pointwise positive lattice integral. Insert the
flips at a temporal seam. This multiplies some plaquette holonomies
by a central sign. These sign changes preserve all the conditional
tilt bounds since \(q\mapsto-q\) is orthogonal and the relative
pointwise error bound holds for either sign. The twists have no
effect on a spatial plaquette as a whole.

For each derivative insertion, delete that face first. Its twisted
deleted partition is at most the ordinary deleted partition in
absolute value. Here are the two trace arguments at any common z.

- With a temporal deletion, write the trace as
  \(\operatorname{Tr}(U_w B_0 T^{p-1})\) with the positive operator
  \(B_0\) of H. The center action commutes with the marked step
  even if the twist was placed there.
- For a spatial deletion use
  \(C_z=\sqrt D h^2\sqrt D,\ C'_z=\sqrt D h_0^2\sqrt D\), where
  \(h_0^2\) omits the specified face and h and D now depend on z.
  The prime here denotes deletion. By cyclicity the trace is
  \(\operatorname{Tr}(U_w C'_z C_z^{p-1})\). Both operators
  are positive and commute with the seam flips.

In either case the trace with the unitary is bounded by the trace
without it, by sandwiching the marked positive operator between
two equal half powers of the other one. The ordinary deleted
trace is at most \(Z_0(z)\). For a spatial deletion **rotate the
untwisted box** to put that face into a temporal step and use
H (1). There is no need to assert \(C'_z\le C_z\).

In the twisted deleted measure the absolute value of the averaged
higher character at this face is bounded as in I by the product
of four link bounds, or three for a temporal face at \(p=2\).
This uses the original positive integrand with the twist and the
same boundary geometry. No sign condition on the averaged higher
character is needed. The absolute derivative contribution per
face is bounded by \(\tau_m Z_0(z)\).
Write \(a_s(w),a_t(w)\) for minus the spatial and temporal
derivative contributions integrated over z, divided by **Z**.
Using \(Z_0(z)\le Z\) gives
\[
 |a_s(w)|\le A,\qquad |a_t(w)|\le B_t.
\]
In the untwisted trace each part of the loss is nonnegative.
For temporal loss we have more. Its inverse Walsh transform
is nonnegative in **each sector**, since each one-link
coefficient difference yields a positive marked step and we
can take the positive sandwich separately within that sector.

Let H now denote the inverse Walsh transform in this section.
Write \(\pi_f=Z_f^{\rm sec}(0)/Z\) and
\(\pi_{K,f}=Z_f^{\rm sec}(1)/Z_K\). Then
\[
 \pi-\pi_K=H a-a(0)\pi_K,\qquad a=a_t+a_s.
\]
The temporal part is the difference of two nonnegative measures
with the same mass at most \(B_t\). Its total variation distance,
defined by the maximum over events, is at most \(B_t\).
For any event S of size n, the spatial contribution in absolute
value is at most
\[
 A\left[\left|n/8-\pi_K(S)\right|+
   \tfrac18\sum_{w\ne0}\left|\sum_{f\in S}(-1)^{w\cdot f}\right|\right].
\]
Use \(\max(n,8-n)/8\) on the first term. For sizes one to seven
the maximum unscaled sum over nonzero w is respectively
7, 6, 9, 8, 9, 6, 7. These numbers can be checked by enumerating
the 254 nonempty proper subsets. The maximum sum with the first
term is \(14/8\). Consequently
\[
 \boxed{\|\pi-\pi_K\|_{\rm TV}\le
       \min(1,B_t+7A/4).}                                      \tag{6}
\]
This applies to every event including a single flux sector.
If the finite distribution is known one can keep the actual
first term in the event bound. A small absolute error may still
be a large relative error in a rare sector. The positive vacuum
trial by itself supplies no nonzero-sector amplitudes.

### 4. Directed arithmetic and verification

The preregistration is at `cc48a3bc` and both readers at
`91ae3573`. Let \(m(x)=\lceil\log_2(x^{256})\rceil\). The
integer estimates of \(256\log_2 M_i\) are
\[
 b_0=E m(C),\qquad b_1=(E-V+1)m(C),\qquad
 b_2=3m(C)+(V-1)m(I_3).
\]
For a selected b put \(t_b=b/256+\lceil\log_2(16pd)\rceil\).
Since \(e^{347/500}>2\) by the positive exponential series,
\((347/500)t_b\ge\log(4M/\theta)\). Take the least integer
j with \(4j\sqrt\theta\ge(347/500)t_b\) for (3). For the plain
power column use \(2j\theta\ge(347/500)t_b\) with the best b.
This compares two sufficient inequalities with the same slack.
Use integer squares, dyadic comparisons and exact fractions for
every choice. A reader requiring known moments up to \(2j+1\)
should not interpret j as the work to form the moment sequence.

At \(1/d=10^{-3}\) the planning boxes and the additional
\(p=6,\ \beta=2.3898\) check gave the following. K is the
first cap satisfying the vacuum allocation. Every listed K also
satisfies the short trace and TV tolerances in that row.

| p | Beta | K | Raw kernel | One tree | Tree average | Plain power |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 2.0400 | 7 | 76,198 | 50,965 | 27,441 | 6,941,931 |
| 6 | 2.2700 | 8 | 339,006 | 226,222 | 127,037 | 39,360,764 |
| 8 | 2.3700 | 8 | 955,463 | 637,229 | 364,173 | 130,290,476 |
| 16 | 2.6000 | 9 | 11,512,542 | 7,675,408 | 4,546,150 | 2,300,190,130 |
| 32 | 3.0000 | 10 | 143,208,630 | 95,472,995 | 59,369,346 | 42,481,245,807 |
| 64 | 4.0000 | 12 | 1,924,402,493 | 1,282,935,887 | 865,838,766 | 876,167,227,200 |
| 6 | 2.3898 | 8 | 351,524 | 234,570 | 134,478 | 41,666,448 |

At the last point \(R=W\le3.098\,10^{-6}\). For \(1/d=10^{-6}\)
the joint cap there rises to nine with degree 4,261,064 and
TV bound \(6.084\,10^{-9}\). At \(p=2,\ \beta=0.545\) the joint
cap for the same tolerance is four with degree 22,649. Specialized
strong-coupling estimates can be far cheaper than this universal
test. At \(p=64,\ \beta=4\) the \(10^{-6}\) test gives degree
27,380,253,610. There is no case here for brute-force propagation
to this worst-case depth.

All six predictions passed. The producer uses the SU(2) triple
multiplicities. The independent Claude Sonnet 5.5 reader cubes
the polynomial in the fundamental trace and uses the semicircle
moments \(\binom{2m}{m}/(m+1)\) at order \(2m\), zero at odd
orders. This follows from the scalar coordinate law on the
unit three-sphere after scaling by two. Before freezing, the
coordinator corrected its seven-column input guard, literal row
tag and domain check on the moment logarithm. All 969 rows and
51 selections matched byte for byte. Negative checks rejected
the wrong period-two exponent, a changed tree exponent, omission
of the flux factor and a depth smaller by one.

From `ledger/evidence/YM-R428c/krylov` with an absolute existing
OUT and the archived all-spin and spectral directories as siblings
of OUT, run

```sh
python3 -I -B krylov.py create "$OUT" > "$OUT/producer.txt"
python3 -I -B independent.py "$OUT/../spectral/input.txt" > "$OUT/independent.txt"
python3 -I -B krylov.py verify "$OUT" > "$OUT/verify.log"
HASHFILE="$PWD/results.sha256"
(cd "$OUT" && sha256sum -c "$HASHFILE")
```

## Not done / not checked

This is a resource and error calculation. It uses the
normalizations, positive interpolation, derivative bounds and
geometry of H and I. It is independent of the D expansion.
Codex Sol checked the paper arguments for the Krylov estimate,
tree averaging and the sector comparison. Cross-family proof
review and formalization are still open. Truncating a tensor
network further during the Krylov or trace calculation introduces
additional errors requiring their own control. The formulas do
not establish that any of the listed physical boxes passes a
purity test, or that a continuum mass gap exists.
