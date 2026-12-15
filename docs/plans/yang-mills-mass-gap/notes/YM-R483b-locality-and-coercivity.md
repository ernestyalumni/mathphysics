# YM-R483b. Locality and global coercivity of the constrained fine saddle

R483 uses a compatible forest at every factor-two coarse
root and fixes both halves of each observed coarse edge.
The results here give volume-independent constants for the
local quantitative geometry. They leave the full thermal
Laplace remainder in R483 (1) open in growing volume.

## 1. Coercivity from a local path comparison

Extend a free one-form by zero on forest and prescribed
edges. For a fine free edge \(e:x\longrightarrow y\),
first traverse the forest from the coarse root \(a(x)\) to
\(x\), then \(e\). If \(x,y\) belong to one cell, compare
with the forest path from \(a(x)\) to \(y\). Otherwise
the edge crosses in direction \(\mu\). The comparison path
takes the prescribed two-link step from \(a(x)\) to
\(a(y)=a(x)+2\hat\mu\), then the forest to \(y\).
Each pair of paths is a permutation of the same monotone
coordinate steps within a brick of side at most two. At
most a dimension-dependent number of adjacent swaps turn
one into the other. Each swap inserts one oriented
plaquette, conjugated by the partial path in the group
case. All comparison links have value one at unit coarse
data. This argument is local also across the periodic seam.

The number and reach of plaquettes in each comparison
are bounded by constants of \(d\). Each plaquette occurs
in a bounded number of comparisons. The triangle inequality
and Cauchy--Schwarz thus give the two volume-independent
bounds
\[
 C_f^*C_f\ \ge c_d I,\qquad
 H_0(U)=\sum_p[1-\tau(U_p)]\ \ge\
       c'_d\sum_{e\ {\rm free}}\operatorname{dist}(U_e,1)^2.
                                                        \tag{4}
\]
Here use the bi-invariant unit \(S^3\) distance and
\(1-\cos\theta\ge 2\theta^2/\pi^2\) for \(0\le\theta\le\pi\).
The curl operator norm also has a dimension-dependent
upper bound by its row and column degrees.

## 2. A uniform small boundary chart with global energy excess

The inverse \(G=(C_f^*C_f)^{-1}\) has exponentially decaying
entries. Choose \(A\) at least the norm upper bound on
\(D_0=C_f^*C_f\). Then
\[
 G=A^{-1}\sum_{j\ge0}(I-D_0/A)^j.
\]
The \(\ell^2\) norm of the \(j\)-th term without \(A^{-1}\)
is at most \((1-c_d/A)^j\), and the entry at discrete
distance \(r\) vanishes if \(j<r/R_d\), where \(R_d\)
is the fine range of \(D_0\). Summing over shells gives a
uniform \(\ell^\infty\) operator bound for \(G\).

Allow arbitrary noncommuting prescribed \(W_E\) with
\(\max_E \operatorname{dist}(W_E,1)\le \epsilon_d\).
In a chart of free link logarithms \(x\), apply
\(x\mapsto x-G\nabla_xH_W(x)\). At unit links its derivative
is zero. Each site of \(\nabla_x H_W\) involves a bounded
number of group arguments. The \(\ell^\infty\) operator norm
of the derivative of the map on a sup ball of radius
\(C_d\epsilon_d\) is therefore at most \(1/2\) for small
enough \(\epsilon_d\). Its value at zero is bounded by
\(C_d\max_E \operatorname{dist}(W_E,1)\), uniformly in
the number of sites. The contraction has a unique
stationary solution \(u^*(W)\) in that ball. This also
gives uniform stability for the linearization in the
source sup norm.

Write a general free-link field as \(U_e=e^{y_e}u_e^*(W)\)
with each \(|y_e|\le\pi\). Let
\(\Phi(y)=H_W(e^y u^*)-H_W(u^*)-H_0(e^y)\).
Then \(\Phi(0)=0\) and \(\nabla\Phi(0)=0\).
Throughout the straight path from \(0\) to \(y\), every
plaquette contribution to its Hessian differs from the
unit-background Hessian by at most \(C_d\epsilon_d\).
This uses bounded derivatives of the exponential and
group multiplication on these bounded coordinates.
Each row has bounded degree, so the operator norm of
the entire Hessian difference is at most \(C_d\epsilon_d\).
Thus \(|\Phi(y)|\le C_d\epsilon_d\sum_e|y_e|^2\).
By (4), reducing \(\epsilon_d\) gives the global
energy excess
\[
 H_W(U)-H_W(u^*(W))
 \ \ge\ (c'_d/2)\sum_{e\ {\rm free}}
                  \operatorname{dist}(U_e,u_e^*(W))^2. \tag{5}
\]
Any ambiguity in choosing a minimizing logarithm at
\(-1\) leaves the bound valid. The same argument yields
a volume-independent upper quadratic bound on the
energy excess, by smoothness and stationarity. This
proves uniform isolation and uniqueness of the
constrained minimizer with genuinely non-Abelian data.
It controls the energy relative to the minimum. Bounds
on normalized joint rare-event probabilities need
further comparison of the partition factors.

## 3. Locality and low-momentum form of the one-loop term

For each coarse edge \(E\), write \(h_E,\theta_E\) for
linear response to a unit Abelian source at \(E\).
From the bounded-range curl and the inverse estimate
they decay exponentially away from \(E\), uniformly in
volume. The polarization of \(Z_\parallel,Z_\perp\) in
two sources \(E,F\) is a sum of finite-range entries
proportional to products of local values of \(h_E,h_F\).
The polarization of \(M\) is linear and each \(M_E\)
has finite edge range with exponentially small entries
away from \(E\). Formula R483 (3) therefore has a quadratic
kernel \(B_L(E,F)\) satisfying
\[
 |B_L(E,F)|\le C_d e^{-c_d \operatorname{dist}(E,F)}.
                                                        \tag{6}
\]
In the two-factor trace \(\operatorname{tr}GM_E GM_F\),
the insertions and the \(G\) entries form a path carrying
exponential weights. Spend half of the exponent on the
distance between \(E\) and \(F\), and sum the remaining
weights independently over each position. The same proof
with an \(\ell^1\) sum applies to the one-factor traces.

At fixed offsets, replace each \(G\) and each response by
its first \(O(L)\) Neumann terms before forming each local
coefficient. Choose the proportionality sufficiently small
that the union of paths connecting the insertions has
diameter less than \(L/2\). The truncated terms then agree
with the infinite periodic fiber. The omitted sums are
\(O(e^{-c L})\) up to a polynomial in \(L\), absorbed into
the exponent. With (6), this yields exponential convergence
of the finite kernel to the periodized infinite kernel
in row-sum norm. It also applies to fixed moments of the
kernel and the corresponding symbol derivatives.

Exact invariance of the constrained partition under
coarse gauge changes gives a Ward relation. At the unit
field its first derivative is zero by constant color
conjugation, since a single color vector has no invariant
component. The Hessian annihilates infinitesimal coarse
gradients. In the Abelian family the same follows directly
by coarse phase shifts. Taking first the leading \(\beta\)
and then the constant coefficient in (1) gives this
identity separately for both Hessians. The hypercubic
reflections and coordinate permutations hold for the
observed products and hence for their conditional density,
independently of the chosen forest section.

For the infinite-volume one-loop symbol use coarse
link-centered coordinates and let \(k\) denote coarse
momentum. Exponential decay gives analyticity. With
the gradient vector \(\bigl(2i\sin(k_\mu/2)\bigr)_\mu\),
the Ward identity implies \(\widehat B(0)=0\) by taking
limits along every axis. Central inversion gives an even
symbol near zero. Reflections and permutations restrict
the degree-two diagonal terms to
\(a k_\mu^2+b\sum_{\nu\ne\mu}k_\nu^2\), and the
off-diagonal terms to \(c k_\mu k_\nu\).
The leading Ward identity sets \(a=0\) and \(c=-b\).
Thus
\[
 \widehat B(k)=b\bigl(|k|^2I-kk^{\mathsf T}\bigr)
                   +O_d(|k|^4).                        \tag{7}
\]
For finite \(L\) up to exponential corrections this
gives a uniform bound by the squared coarse curl on
nonconstant modes. At constant coarse connections,
closed winding holonomy can affect the finite-volume
determinant. Equation (6) and the periodization comparison
bound its per-mode effect exponentially in \(L\).
Neither those locality statements nor (7) give the sign
of \(b\) or the renormalization of a sequence of blockings.

The local path comparison and the paper derivation of
the R483 determinant were independently checked in
the Codex audit. A cross-family proof review is pending.

## Relation to the straight-path estimates in the literature

Bhattacharjee, Bhattacharya, Lockwood and Romanov,
*Explicit Lattice Yang–Mills Mass Gap for Every Compact
Simple Group Reducing the Continuum Gap to One Cube*,
arXiv:2610.00341v5, §12.2, use the same straight-path
fiber with product Haar. Theorem 12.21 proves an explicit
global coercivity bound relative to their reconstructed
coarse field, and Theorem 12.23 gives partition and
flat-fiber second-moment bounds. Equation (4) here is
their flat case in four dimensions, also obtained here
by local path swaps. The centering of (5) uses the actual
stationary Wilson minimizer for small prescribed data.
Proposition 12.24 in that paper exhibits deterioration
under repeated straight-path blocking, a limitation of the
observation map used here. [Source, v5, §12.2](https://hexagonmath.org/pdf/2610.00341v5#page=81)
