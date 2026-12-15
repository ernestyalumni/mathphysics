# YM-R428c L6d. Loss of the full thermal trace under repeated spin projections

## Result

Take spatial side L even, \(L\ge4\), \(E=3L^3\),
\(\beta\ge1\), and **integer** time \(p\ge2\).
Use the isotropic Wilson transfer \(T=\sqrt V D\sqrt V\)
from L6a on the physical SU(2) Hilbert space, with no
twist and **all** electric flux sectors. Let \(Z_p=\operatorname{Tr}T^p\),
\(\rho_p=T^p/Z_p\), \(P=P_J\) the rectangular twice-spin
cutoff on the spatial links, \(x=J+1\), and put
\[
 F_p=\operatorname{Tr}(P\rho_p),\qquad
 R_p=\frac{\operatorname{Tr}(PTP)^p}{Z_p},\quad
 B_\beta(x)=\int_0^x\operatorname{arsinh}(v/(6\beta))\,dv,\quad
 H_\beta(x)=x\log(1+x/\beta).
\]
These are different observables. \(F_p\) inserts one
projection around a periodic ring. \(R_p\) inserts the
same projection at every time. We propose
\[
 1-4pE e^{-B_\beta(x)}
 \le 1-p(1-F_p)\le R_p\le F_p\le1,\qquad
 B_\beta(x)\ge H_\beta(x)/24.                                   \tag{1}
\]
For fixed \(0<f<1\) and \(2\le p\le E^a\) with fixed
finite \(a>0\), the least J for \(R_p\ge f\) satisfies
\[
 c_f\log E \le H_\beta(J+1)\le C_{a,f}\log E.                   \tag{2}
\]
The lower bound uses [R83d](YM-R83d-uniform-plaquette-curvature.md)
at `0df688ba` only for its neutral total action moment.
The upper estimate on discarded weight uses no curvature
input. The proof concerns this specified projection at
each time boundary. The repeated trace and every Ritz
value are computed before any numerical compression.

For any \(b\ge0\), each ordered physical eigenvalue
\(\lambda_i\ge e^{-b}\lambda_0\) and corresponding
compressed eigenvalue \(\mu_i\) satisfy
\[
 1-4E e^{2b-B_\beta(x)}
       \le\mu_i/\lambda_i\le1 .                               \tag{3}
\]
The same holds in each individual electric flux sector
using the same **full** threshold. There is no lower
assumption on the partition fraction of that sector.
Zeros can pad the compressed list.
This extends the spin-moment approach of
[K4f](YM-R428c-wilson-growing-cutoff.md) to a different
sandwich, with isotropic time and a matching lower
order in (2).

## 1. The full thermal tail

Extend physical densities by zero to the full link
space. For one-link left rotation \(U_t\) of L6b,
\(\operatorname{Tr}(U_t\rho_p)\) is a circle Fourier
series with nonnegative weights. The reduced
density is invariant under independent endpoint gauges,
so the weights are uniform on the magnetic weights of
each twice-spin. At real t the trace is the integral
of the kernel of \(T^p\) with the gauge projection
and a relative shift of its marked endpoint link by t.

Represent each projected step by averaging over
one independent gauge transformation applied to its
second argument. These are precisely the temporal
link variables of the Wilson integral. Use equal
and opposite half shifts of the two end copies of
the marked link. This only changes the integration
variable at real t. At \(t=2i\tau\), the two copies
are in **different** temporal weights because \(p\ge2\).
Each copy contributes four half spatial weights and
one temporal weight. Each normalized trace involving
that copy alone is a real unit linear functional of
its quaternion before continuation. The modulus of
the shifted integrand is at most the unshifted
integrand times \(\exp(6\beta(\cosh\tau-1))\).
Use the complex linear extension of the quaternion
trace and of inversion on the unit quaternions.
The finite integral is entire in the shift and has
the same periodicity by analytic continuation.
Contour shifting its Fourier coefficients gives an
absolutely convergent expansion on each bounded
strip. This proves (3) of
[L6b](YM-R428c-wilson-global-spin.md) with the thermal
spin probabilities, including the case of two
distinct parallel temporal bonds at \(p=2\).

The magnetic-weight tail and union bound in that
note give \(1-F_p\le4E e^{-B_\beta(x)}\).
To compare the repeated trace, Jensen's inequality
in an orthonormal Ritz basis gives
\(\operatorname{Tr}(PTP)^p\le\operatorname{Tr}(PT^p)\).
In the other direction put \(Y=T^{1/2}PT^{1/2}\).
It has the same positive eigenvalues as PTP.
In an eigenbasis of T apply scalar Jensen to the
diagonal of \(Y^p\), then the tangent inequality
at each \(\lambda_i\). Summing gives
\[
 \operatorname{Tr}Y^p\ge Z_p+
 p\operatorname{Tr}[(Y-T)T^{p-1}]=Z_p[1-p(1-F_p)] .
\]
This completes (1) and proves the upper order in
(2) by solving \(H_\beta(x)\ge24\log(4Ep/(1-f))\)
and rounding up as in L6c.

## 2. Necessity for the same compression

The position law of \(\rho_p\) is the marginal on
one slice of the neutral periodic Wilson integral.
The disjoint-star argument of
[L6c](YM-R428c-wilson-star-cutoff.md) applies to this
position law. At a selected center there are four
spatial plaquettes and two temporal plaquettes.
For \(p=2\) the latter still use separate temporal
links. No plaquette contains two selected centers.
Conditional on everything away from these centers,
their dependence is a positive product with exactly
the field bounds of L6c. Integrating out the other
slices just makes a positive mixture. The one-link
lower density bound survives in the same way.
Hence
\[
 R_p\le F_p\le \exp\{-cE e^{-C(\beta+H_\beta(x))}\}.             \tag{4}
\]

For the remaining regime use the full neutral
curvature moment of R83d on the \(p\times L^3\)
torus. Write \(S_0\) for the sum of the ordinary
plaquette costs over spacetime. We only need
\(\mathbb E e^{\beta S_0/2}\le e^{C pL^3}\).
To localize it to a *single time* put
\(A=D^{1/2} V D^{1/2}\) and
\(A'=D^{1/2} V^{1/2}D^{1/2}\), on physical states.
Cyclic products and Schatten Hölder give
\[
 \mathbb E_{\rho_p} V^{-1/2}
 =\frac{\operatorname{Tr}(A'A^{p-1})}{\operatorname{Tr}A^p}
 \le\left(\frac{\operatorname{Tr}(A')^p}{\operatorname{Tr}A^p}
       \right)^{1/p}
 \le e^{CL^3}.
\]
Indeed the numerator inside the power changes all
spatial couplings by the same factor one half, and
the inserted positive cost is bounded by half the
full cost times beta. The temporal normalization
is unchanged. No evenness of p is used.

The spatial site reflections of L6a hold on this
finite cylinder. Copy the single face using the
closed unit cube template with exponent \(\beta/4\).
Each copied face occurs at most twice, yielding
\(\mathbb E_{\rho_p}\exp(\beta\phi_p/4)\le e^C\),
where the subscript on \(\phi\) here denotes a face.
Thus the simultaneous-cap argument of L6b goes
through with the exponent in the bad-event bound
halved. For example use \(r^2=4\pi^2\log m/\beta\)
and \(m\le\exp[\beta/(4\pi^2)]\). For mixed states
apply the same overlap argument to a purification
and its normalized projection on the physical
factor, as in §4 of L6c. The cap norm is unchanged
by the auxiliary identity. At bounded E, the single
cap also gives \(x\ge c_f\sqrt\beta\): take
\(r=K_f/\sqrt\beta\) so the bad-event probability is
below \(f/4\), and use that the constant diagonal of
the link projector equals its rank \(O(x^3)\).
The cap restriction has squared norm at most that
rank times the cap measure \(O(r^3)\). Bounded beta
is absorbed in the constant. This shows the required
lower order through any fixed \(\log E\le A\beta\),
and (4) supplies the rest.

## 3. Ordered spectral window

For a unit v in the indicated window write \(v=Tw\),
\(\|w\|\le e^b/\lambda_0\). Use the full product
kernel on the invariant w. At the same link shift
as L6b the pointwise modulus is bounded by
\[
 |v(R_{i\tau}u,y)|\le
 e^{3\beta(\cosh\tau-1)}(T|w|)(u,y).
\]
The full product operator has norm \(\lambda_0\)
by strict positivity and gauge invariance. Squaring,
integrating and using L6b therefore gives
\(\|(I-P)v\|^2\le d=4E e^{2b-B_\beta(x)}\),
uniform over unit superpositions. There is no
multiplicity factor.

For \(d<1\), P is injective on the span of the
first \(i+1\) such ordered vectors (numbering from
zero). For unit v in this span,
\[
 \frac{\langle Pv,T Pv\rangle}{\|Pv\|^2}
 \ge \lambda_i\,\frac{|\langle v,Pv\rangle|^2}{\|Pv\|^2}
 = \lambda_i\|Pv\|^2 .
\]
The min–max principle proves (3). Center translations
commute with P and T so the argument restricts to
each sector. For \(d\ge1\) the bound is vacuous.
In particular the error of a log ratio between
two levels in the window is at most \(-\log(1-d)\)
when \(d<1\). This is an error enclosure, without
a claim about where the physical gap itself lies.

## 4. What is still required

On the physical aspect \(L=2p\) with
\(\beta\) comparable to \(\log L\), (2) puts the
common cutoff at order beta for fixed relative
accuracy. A sufficiently large constant gives
vanishing errors also in the scaled ordered rates
within any fixed window. The number of unreduced
link states is of order \(\beta^3\). These are
local Hilbert dimensions of one discretization.
The dimensions needed to contract its tensors can
be much larger. No bound on that contraction cost,
on a renormalized operator, or on a continuum mass
follows from an estimate of omitted spins alone.
