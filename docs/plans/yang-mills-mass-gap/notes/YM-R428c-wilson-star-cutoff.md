# YM-R428c L6c. The volume cost of a rectangular cutoff even at fixed beta

## Result

Retain the notation and ordinary Wilson vacuum of
[L6b](YM-R428c-wilson-global-spin.md) at `4f9741e1`.
For every fixed \(0<f<1\) and every even spatial side
\(L\ge4\), \(\beta\ge1\), the following is a proposed
two-sided estimate uniform in volume and coupling:
\[
 c_f\log E\ \le\ H_\beta(J_f+1)\ \le\ C_f\log E,\qquad
 H_\beta(x)=x\log(1+x/\beta),\quad E=3L^3.                       \tag{1}
\]
It completes the rectangular **vacuum fidelity** criterion
for the symmetric transfer with the spatial weight on its
two faces. In particular the cutoff has order
\(\log E/\log\log E\) at fixed beta. The proof below
uses one-link probability densities and hence applies
also to a mixed-state projection specified in §4.

L6b treats \(\log E\le A\beta\) for each fixed A.
Its upper tail proves the upper bound of (1) everywhere.
To see the effect of integer rounding, choose y with
\(H_\beta(y)=24\log(4E/(1-f))\), so \(y\ge1\), and
round up to at most \(2y\). Then
\(H_\beta(2y)\le4H_\beta(y)\).
We prove an additional absolute estimate
\[
 F_J\le\exp\{-c E\exp[-C(\beta+H_\beta(J+1))]\}.                 \tag{2}
\]
If \(F_J\ge f\), this requires
\(C(\beta+H_\beta(J+1))\ge\log E-O_f(1)\).
When \(\log E\) exceeds a sufficiently large fixed
multiple of beta depending on f, this gives the lower
bound in (1). Otherwise apply L6b and
\(\log(1+s)\ge s/(1+s)\) at the lower cutoff in (2)
of that note.

## 1. Separation from a polynomial

Let \(u\in S^3\) and use probability surface measure.
Suppose the probability density h has the form
\[
 h(u)=\int e^{a\cdot u}\,d\nu(a),\quad \nu\ge0,\quad
 |a|\le6\beta,\quad a\cdot g\ge\beta                            \tag{3}
\]
for some unit g. Then for every probability density q
which is a polynomial on the sphere of degree at most N,
\[
 \int |h-q|\ge
 \exp[-C(\beta+H_\beta(N+1))].                                  \tag{4}
\]
The statement permits arbitrary mixtures in the indicated
cone, and \(\nu\) has mass at most one by normalization
and Jensen.

To prove it, average over the unit two-sphere of v
perpendicular to g and define periodic functions
\[
 F(t)=\sin^2 t\ \mathbb E_v h(g\cos t+v\sin t),\qquad
 Q(t)=\sin^2 t\ \mathbb E_v q(g\cos t+v\sin t).
\]
Both have mean \(1/2\) by the \(S^3\) radial formula.
Q is a trigonometric polynomial of degree at most
\(M=N+2\). Each Fourier coefficient of their difference
has modulus at most \(\epsilon=\int|h-q|\). F is entire.
Put \(b=\beta+M\), \(R=256b/\beta\), \(\tau=\log R\).
For \(|w|\le1/20\), the real part of the continued
sphere argument at \(t=\pi+w+i\tau\) is
\(-\cosh(\tau)(g\cos w+v\sin w)\). Its dot product
with a is at most \(-\beta\cosh(\tau)/2\) by (3).
Thus
\[
 |F(\pi+w+i\tau)|\le R^2 e^{-\beta R/4}\le e^{-50b}.             \tag{5}
\]

On the lines of imaginary part \(\pm(\tau+1)\)
we have \(|F|\le(eR)^2\exp(6e\beta R)\le e^{4200b}\).
Shift individual Fourier contours to these lines.
On the line of height \(\tau\), the terms with
\(|j|>K=\lceil5000b\rceil\) have total modulus below
\(e^{-790b}\), since they are bounded by
\(e^{4200b-|j|}\) each. The remaining difference between
F and Q is bounded there by \((2K+1)R^K\epsilon\), apart
from this tail.

For completeness, the supremum of \(Q(t+i\tau)\)
over real t is at most \(e^{20M}\) times the supremum
on the arc \(|t-\pi|\le1/20\). Multiply by \(e^{iMt}\)
and interpolate the resulting polynomial of degree
at most 2M at \(2M+1\) equally spaced arc points.
Writing \(\ell=1/10\), the denominator for node j is
at least \((\ell/(\pi M))^{2M}j!(2M-j)!\)
by the chord distance bound. Numerators are at most
\(2^{2M}\). Summing the interpolation factors and
using \((2M)!\ge(2M/e)^{2M}\) gives the stated constant.
The mean on the shifted line is still \(1/2\), so
\[
 \tfrac12 e^{-20M}\le
 e^{-50b}+e^{-790b}+(2K+1)R^K\epsilon .
\]
This proves (4), since
\(b\log(256b/\beta)\le C(\beta+H_\beta(N+1))\).
For this last estimate split \(N+1\le\beta\) and
\(N+1>\beta\). No sign assumption on the Fourier
coefficients of h was needed.

## 2. Many disjoint stars

A star consists of one spatial link and all the other
links of the four faces containing it. It has at most
13 links. Choose \(m\ge cE\) pairwise disjoint stars.
For example, greedy selection discards at most
\(13^2\) possible centers at each step, since
membership in a closed star is symmetric. Let
\(u_1,\ldots,u_m\) be their centers and y all other
links. No spatial plaquette contains two centers.

Call a star good if each of its four spatial staple
unit vectors has dot product at least \(3/4\)
with the quaternion identity g. A staple vector
means the linear coefficient of its normalized
plaquette trace as a function of the central link.
This event uses only y. Requiring all the surrounding
links to lie in a fixed sufficiently small Haar ball
about the identity suffices. The choice of a fixed
frame here is permitted for a probability estimate
in the original tensor product.

For the vacuum density \(h_{\rm full}=\Psi^2\), write
both factors using the positive integral equation
\(T\Psi=\lambda\Psi\). With y fixed, this gives a
positive mixture of products
\(\prod_i\exp(a_i\cdot u_i)\).
Each central link occurs in four whole spatial weights,
counting both halves, and two temporal weights.
The spatial linear coefficient is fixed by y. The
two temporal terms together have norm at most \(2\beta\).
Thus \(|a_i|\le6\beta\) and at each good star
\(a_i\cdot g\ge(4\cdot3/4-2)\beta=\beta\).
When conditioning on y and any previous centers and
integrating over remaining centers the new mixture
weights stay positive. The conditional density at
every good center therefore satisfies (3).

For any single spatial link, conditional on all the
others, the same mixture formula with \(|a|\le6\beta\)
gives density at least \(e^{-12\beta}\) relative to Haar.
The bound persists with less conditioning by averaging.
Consequently each star is good with conditional
probability at least \(p_*=c_0 e^{-144\beta}\) given
the success or failure of earlier stars. Indeed its
at most twelve surrounding links are disjoint from
the earlier events. Require each in turn to be in
the fixed ball. This uses no independence of stars.

## 3. From a local test to the whole overlap

Let q be the position probability of a normalized
trial in \(P_J\). It may also be the position
probability of a density matrix supported on \(P_J\).
Given y and any previous centers, its conditional
one-center density, after integrating over the later
centers, is a polynomial of degree at most \(2J\).
Each spin-n/2 matrix coefficient is a restriction
of a polynomial of degree n, and taking a squared
modulus and integrating preserves the stated bound.
Null histories may use a uniform conditional density.

For probability densities a and b define their affinity
as \(\int\sqrt{ab}\). Cauchy–Schwarz on
\((\sqrt a-\sqrt b)(\sqrt a+\sqrt b)\) gives
an upper bound \(1-\|a-b\|_1^2/8\).
By (4) at \(N=2J\), every good conditional pair
has affinity at most \(1-d\), where
\[
 d=c_1\exp[-C_1(\beta+H_\beta(J+1))].
\]
Use \(H_\beta(2x)\le4H_\beta(x)\) to absorb the degree
factor. Integrate the conditional joint affinity
from the last center backward. At fixed y each good
star contributes the same factor bound for every
previous history. If \(G(y)\) stars are good, the
conditional affinity is at most \((1-d)^{G(y)}\).
Cauchy–Schwarz over y now gives
\[
 \left(\int\sqrt{h_{\rm full}q}\right)^2
 \le\mathbb E_{h_{\rm full}}(1-d)^{2G(y)}
 \le[1-p_*(1-(1-d)^2)]^m .
\]
For the last step success probabilities conditional
on earlier outcomes are bounded below by \(p_*\).
In particular this bounds the squared overlap with
every such trial, proving (2).

## 4. Mixed states

The reasoning in §§2–3 uses only the positive mixture
with the displayed field bounds, conditioning and
normalization. If \(\rho\) is a density operator with
this position law, put \(F=\operatorname{Tr}(P_J\rho)\).
For \(F>0\) take the density \(P_J\rho P_J/F\) as the
trial. Its position law q satisfies
\(\int\sqrt{h_{\rm full}q}\ge\sqrt F\).
Indeed expand \(\rho\) as a sum of outer products
of vectors with the square roots of the eigenvalues
included. Use the original and projected lists as
vector-valued wave functions. Their normalized inner
product is \(\sqrt F\), bounded by the integral of their
pointwise norms. Therefore (2) bounds F as well.

The constants in this argument are intentionally
large and cannot set practical ranks at moderate L.
The result identifies the eventual cutoff order. A
full heat-trace application also needs control of
the repeated projections and of the regime of L6b.
