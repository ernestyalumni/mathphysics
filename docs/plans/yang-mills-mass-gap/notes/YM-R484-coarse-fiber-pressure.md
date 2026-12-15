# YM-R484. A volume-uniform saddle pressure for the exact Wilson fiber

Assume the R483b coercivity and uniform stationary-chart
bounds at c360d45d. Let \(N\) be the number of free fine
links and \(H_*=H_W(u^*(W))\) after fixing the coarse
observations. In fixed dimension \(d\ge2\), for all
periodic even \(L\ge4\), all sufficiently small
\(\sup_E \operatorname{dist}(W_E,1)\), and \(\beta\ge1\),
the proposed bound is
\[
 \left|F_\beta(W)-\beta H_* -\frac12\log\det D_W
    -\frac{3N}{2}\log\frac{\beta}{2\pi}+N\log c_0\right|
     \ \le C_d N\beta^{-1/(d+2)}.                      \tag{8}
\]
Here \(D_W\) is the \(3N\)-dimensional Hessian at the
constrained saddle and \(c_0=1/(2\pi^2)\) is the Haar
density at zero in unit-quaternion exponential
coordinates. This is a bound on the free energy, uniform
per link. It does not assert a differentiated error.

## 1. Centered pressure and lower bound on its partition

Write \(y_e\) for the minimizing logarithm of \(U_e u_e^{*-1}\),
\(H(y)=H_W(e^y u^*)-H_*\), and \(Q(y)=\frac12 y^\mathsf T D_Wy\).
By R483b, \(c\|y\|^2\le H(y)\le C\|y\|^2\) globally.
The Hessian \(D_W\) has spectrum in \([2c,2C]\). Bounded
third derivatives in each plaquette give
\[
 |H(y)-Q(y)|\le C\sum_e |y_e|^3.
\]
All constants below depend on \(d\), with a fixed uniform
choice of the small-boundary neighborhood.

Let \(\gamma_\beta\) be the centered Gaussian with covariance
\((\beta D_W)^{-1}\) on \(\mathbb R^{3N}\). For each scalar
coordinate set \(y_j=\delta\tanh(x_j/\delta)\) with a fixed
\(\delta\) such that the image per link stays inside the
Haar exponential ball. In this image the Haar Jacobian
satisfies \(J(y_e)\ge c_0 e^{-C|y_e|^2}\). The product
coordinate Jacobian has \(\log|\det dy/dx|\ge-C\|x\|^2\).
Also \(|x_j-y_j|\le C|x_j|^3\) and \(|y_j|\le|x_j|\).
Bounded Hessian range implies
\(\mathbb E_\gamma|Q(y)-Q(x)|\le C N/\beta^2\)
by Cauchy--Schwarz and Gaussian moments. The cubic term
has expectation at most \(C N/\beta^{3/2}\).

Use the change of variables of this bounded coordinate
map on a subset of the original integral. Divide by
the Gaussian partition \(Z_Q=c_0^N(2\pi/\beta)^{3N/2}
(\det D_W)^{-1/2}\) and apply Jensen to the resulting
expectation of the exponential. It gives
\[
 \log \int e^{-\beta H(y)}dU\ \ge\ \log Z_Q-CN/\sqrt{\beta}.
                                                        \tag{9}
\]

## 2. Block upper bound with an averaged deterministic comparison

Partition the fine tails of all links into periodic
coordinate bricks of side at most \(B\). When \(L>B\),
choose interval lengths between \(B/2\) and \(B\) up to
integer rounding, and average over all cyclic shifts of
the partition. When \(L\le B\) use one brick. For a
partition \(a\) define \(H_a(y)=\sum_{T\in a}H(y_T)\),
where \(y_T\) vanishes outside brick \(T\). If all free
links of a plaquette belong to one brick, that centered
plaquette contributes equally to both sides. The constant
and linear terms cancel on every plaquette, even across
brick boundaries. A bounded second derivative estimate
charges each crossing only \(C\sum_{e\in p}|y_e|^2\).

A given plaquette crosses with probability \(O_d(1/B)\)
under the shift average. Consequently
\(\overline H_a(y)\le H(y)+C\|y\|^2/B\le(1+C'/B)H(y)\).
Convexity of the exponential yields
\[
 \int e^{-\beta H(y)}dU
       \ \le\ \operatorname{Avg}_a
             \int e^{-b H_a(y)}dU,\qquad
 b=\beta/(1+C'/B).                                     \tag{10}
\]
Each integral on the right factors by bricks, including
the Haar factors. There is no probabilistic large-field
assumption in this comparison.

For a brick with \(M\le d B^d\) free links, its restricted
energy \(H(y_T)\) has the global coercivity above and
its Hessian \(D_T\) is the corresponding principal
block of \(D_W\). If all \(|y_e|\le r\), the cubic
estimate bounds the energy below by
\((1-Cr)Q(y_T)\). Since \(J(y_e)\le c_0\), this part is
at most the block Gaussian partition at \(b\) times
\(e^{CMr}\). For at least one \(|y_e|>r\), use
\(e^{-b H(y_T)}\le e^{-c b r^2/2}e^{-c b\|y_T\|^2/2}\).
The integral divided by that block's Gaussian partition
is at most \(C_1^M e^{-c b r^2/2}\) since \(D_T\le 2C I\).
Take \(r=\beta^{-1/(d+2)}\) and \(B\) of order
\(\eta_d\beta^{1/(d+2)}\) with \(\eta_d>0\) small.
For large \(\beta\), \(M\log C_1\le c b r^2/4\).
Thus each nonempty brick's log partition differs above
its block Gaussian by at most
\(CMr+e^{-c'b r^2}\). These estimates absorb every
bounded \(\beta\) after an enlargement of \(C_d\).

The determinant of \(\bigoplus_T D_T\) differs in its
log from \(\log\det D_W\) by \(O_d(N/B)\). Their
difference has rank bounded by the number of degrees
of freedom in a fixed-width boundary layer, both have
spectrum in the same compact positive interval, and
integration of the trace derivative along their convex
segment bounds the log determinant difference by a
constant times that rank. In the single-brick case the
difference is zero. Replacing \(b\) by \(\beta\) in the
Gaussian prefactor also costs \(O_d(N/B)\).
Hence (10) gives the other side of (8). The proof does
not use a volume-uniform full-field Taylor chart.

The estimate can be used for uniformly small unselected
coarse fields, including noncommuting observations, because
R483b makes both the saddle and its coercivity uniform
on that set. A follow-up would require derivative
control for the normalized Gibbs integral on this family,
rather than taking derivatives of (8) without a bound.

## Antecedents

Chatterjee, *The leading term of the Yang–Mills free
energy*, J. Funct. Anal. 271 (2016), 2944–3003,
Theorem 2.1 and §4, proves the leading Gaussian weak-coupling
free-energy asymptotic for unconditioned (U(N)) boxes.
The proof also uses separated blocks and localized Gaussian
approximations. Equation (8) here addresses the SU(2)
straight-path conditional fiber over small coarse fields and
uses uniform coercivity about the constrained stationary field.
[Chatterjee, arXiv:1602.01222](https://arxiv.org/html/1602.01222)

The group-valued block fiber with product Haar, global
coercivity relative to a reconstructed field, and bounds on
its conditional partition were established in dimension four
by Bhattacharjee, Bhattacharya, Lockwood and Romanov,
arXiv:2610.00341v5, §12.2, Theorems 12.21 and 12.23.
The comparison in (8) uses the full Hessian at the stationary
field as its determinant reference. The composition obstruction
for this straight-path map in their Proposition 12.24 also
applies to (8). [Source, v5, §12.2](https://hexagonmath.org/pdf/2610.00341v5#page=81)
