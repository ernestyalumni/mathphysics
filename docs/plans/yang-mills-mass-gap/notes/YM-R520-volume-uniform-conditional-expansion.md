# YM-R520. Uniform higher conditional coefficients by local integration by parts

Use the fixed straight-path SU(2) fiber at any coarse field
of sufficiently small plaquette curvature. Assume the
stationary Hessian and global excess of R516 and the
normalized log moments of R518. Write \(t=\beta^{-1/2}\)
and \(X=t^{-1}\log(U(U^*)^{-1})\) in the rooted link
coordinates. Let \(D\) be the stationary Hessian, \(G=D^{-1}\),
and \(Z_G\) the centered Gaussian of covariance \(G\).
For each fixed truncation order this note gives an asymptotic
expansion of local polynomial expectations, with error
uniform in size, mark positions and coarse holonomy.
The construction also applies to interpolating centered
local energies with the same uniform comparison and
a fixed interpolation parameter in \([0,1]\).

## 1. Polynomial calculus

For a real polynomial \(P\) in the scalar components
of the scaled links let \(|P|_1\) be its absolute
coefficient sum in monomials. At each fixed degree
the true and Gaussian \(L^p\) norms are uniformly
bounded by a constant times \(|P|_1\). Use Hölder
on each monomial and the single-link exponential
moments. This norm also permits controlled sums of
local polynomials with decaying coefficients.

Let \({\cal L}_G=G:\nabla^2-X\cdot\nabla\).
A polynomial solution \(f_P\) of
\[
             {\cal L}_G f_P=P-\mathbb E_G P
\]
is minus the integral of the centered Ornstein–Uhlenbeck
semigroup. On a monomial it preserves the set of
coordinates and has degree at most the degree of
\(P\). For degree at most \(d_P\),
\(\lvert f_P\rvert_1\le C_{d_P}|P|_1\).
Indeed the transition substitutes
\(e^{-s}X+(1-e^{-2s})^{1/2}Z_G\) for \(X\);
every nonconstant coefficient decays at least as
\(e^{-s}\), and the difference of the constant from
its Gaussian value decays as \(e^{-2s}\).
Gaussian moments of the finite coefficient collections
are bounded by degree and the uniform covariance norm.
Linearity then proves the coefficient norm bound.

Write \(F=G\nabla f_P\). The finite-range stationary
Hessian and its positive lower bound give the uniform
absolute row and column sums of \(G\) as in R516.
Hence the sum over link components of the coefficient
norms of \(F_e\) is \(O_{d_P}(|P|_1)\). The same holds
for \(\operatorname{div}F\) and \((DX)\cdot F\).

## 2. Local Stein identity and expansion

Write the scaled energy \(t^{-2}(H(tX)-H(0))\).
Its quadratic part is \(Q(X)=X^T DX/2\). For any
fixed \(K\), let \(H_j(X)\) be the degree-\(j\)
Taylor polynomial term in the unscaled centered
action, expressed in the variable \(X\).
For \(1\le j\le K\) let \(J_j(X)\) be the
coefficient of \(t^j\) in the negative log product
Haar factor. The \(J_j\) are sums of single-link
terms, zero at odd \(j\). For example
\(J_2=\sum_e |X_e|^2/3\) in the unit quaternion
metric. Define
\[
      {\cal K}_j P
            =\sum_e F_e\cdot \nabla_e(H_{j+2}+J_j).
\]
Each action derivative is a bounded-coefficient sum
from the neighboring plaquettes, and the Haar
derivative is single-link. Thus \({\cal K}_j\) maps
degree at most \(d_P\) into degree at most \(d_P+j\)
and its coefficient sum is bounded by \(C_{d_P,j}|P|_1\).

Apply exact integration by parts with the vector
field of R497b form \(\chi(t|X_e|)F_e\) in each
link \(e\), a smooth radial \(\chi=1\) around zero
and vanishing at a fixed radius below \(\pi\).
The cutoff of one coordinate is independent of
all the others. The density in \(X\) is proportional to
\(e^{-t^{-2}(H(tX)-H(0))}\prod_e j(tX_e)\).
After subtracting the Gaussian drift \(DX\),
the derivatives of the scaled action and negative log
Haar on a cutoff link are
\[
      \sum_{j=1}^K t^j\nabla_e(H_{j+2}+J_j)
                      + O(t^{K+1}{\cal R}_e(X)).
\]
Here \({\cal R}_e\) is bounded by a fixed polynomial
in the absolute values of the neighboring \(X\)'s.
The action Taylor bound uses the full principal
coordinate chart for neighboring links. The Haar
Taylor derivative is needed only on its own cutoff
support. Terms discarded on removing the cutoff
from the polynomial coefficients, as well as its
explicit derivative term, have expectations of order
\(O_{K,d_P}(e^{-c\beta}|P|_1)\) by the R518 moments
and Cauchy–Schwarz. The summability uses the preceding
bound on \(F\) and its derivative. This proves
\[
 \mathbb E_\nu P
   =\mathbb E_G P+\sum_{j=1}^K t^j
          \mathbb E_\nu{\cal K}_jP
      +O_{K,d_P}(t^{K+1}|P|_1).                         \tag{1}
\]
The sign follows from
\(\operatorname{div}F-(DX)\cdot F={\cal L}_G f_P\):
the excess negative log density gradient moves to
the right-hand side.

Iterating (1) a finite number of times gives
\[
 \mathbb E_\nu P=\sum_{n=0}^K t^n C_n(P)
              +O_{K,d_P}(t^{K+1}|P|_1),\qquad
 C_0(P)=\mathbb E_G P,\quad
 C_n(P)=\sum_{j=1}^n C_{n-j}({\cal K}_jP).               \tag{2}
\]
At each level the degree and coefficient constants
are bounded for the fixed order. This estimate
does not require convergence as \(K\to\infty\).
If \(P\) has definite parity under \(X\mapsto-X\),
then \({\cal K}_j\) changes it by \((-1)^j\).
Consequently every coefficient in (2) of odd
resulting parity is zero. In particular the first
correction for local even polynomials is of order
\(\beta^{-1}\).

Gaussian integration by parts rewrites \(C_1(P)\)
as \(-\operatorname{Cov}_G(P,H_3)\): it is the
pairing of \({\cal L}_G f_P\) with the cubic action
with its sign reversed. The coefficient formula above
supplies an absolutely summable expression even
when \(H_3\) is an extensive sum. The argument is
local in the marked polynomial and applies also
to families with bounded coefficient sums.

For the interpolation from \(Q\) to the exact centered
action and from the flat log density to the Haar
factor, include \(s\in[0,1]\) in every \(H_j\) for
\(j\ge3\) and every \(J_j\), retaining the same \(D\).
R518 applies with uniform constants because the classical
excess remains between fixed positive quadratic bounds and
the base factor \(j^s\) has a uniform upper bound and a
uniform positive lower bound on small coordinate balls.
The order-\(j\) operators used in (2) then acquire the
factor \(s\). This argument requires no assumed flat or
sparse structure of the coarse background.

The comparison gives local asymptotic coefficients in
one exact hard-observation fiber. It does not imply that
a sequence of coarse induced actions has the same Hessian,
convergent expansions at a growing order, or a gap in the
ordinary physical transfer.
