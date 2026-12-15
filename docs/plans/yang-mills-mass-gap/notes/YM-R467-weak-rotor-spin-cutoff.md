# YM-R467. Sufficient weak-coupling spin cutoff for low rotor levels

Fix a finite spatial SU(2) rectangle. Use the positive shifted
Hamiltonian \(H(u)=K+uV\), where \(K=-\Delta/2\) and
\(V=\sum_P(1-\eta_P\tau(U_P))\ge0\) is the fundamental
plaquette potential, with any fixed spatial center signs.
All extents are at least two. Fix a physical electric
sector and a low spectral window \(E\le C_0\sqrt u\).
Let \(H_J\) be the Ritz compression to twice-spin label at
most \(2J\) on every link, with the same gauge and sector
projections. For every \(\epsilon>0\) and \(M>0\),
\(J=\lceil u^{1/4+\epsilon}\rceil\) suffices for the levels
in this window to satisfy
\[
            0\le E_j(H_J)-E_j(H)\le C_{M,\epsilon}u^{-M}
                                                                  \tag{1}
\]
for all large u on the fixed graph. The constants depend on
the chosen finite mesh, energy-window constant, and powers.
In particular the spin truncation can resolve the scale
\(u^{1/3}\) in R466. The bound gives a sufficient local
Peter–Weyl cutoff. It supplies no efficient spatial
contraction and no uniform cutoff along a continuum trajectory.

## Derivative bounds on the entire low subspace

Write \(h=u^{-1/2}\), \(G_h=H/u=h^2K+V\), and let
\(P_h\) project onto energies at most \(C_0 h\).
For each integer k, the covariant derivatives on the product
link group satisfy the operator norm estimate
\[
             \|(h\nabla)^kP_h\|\le C_k h^{k/2}.          \tag{2}
\]
For k=0 this is immediate. For the induction use energy on
\(v=h^k\nabla^k\psi\), with \(\psi\) in the low spectral
subspace. The covariant rough Laplacian provides the
quadratic form \(\|h\nabla v\|^2/2\) with the same
multiplication V. Computing this energy by commuting the
derivatives past \(G_h\) gives an eigen-subspace term of size
\(O(h^{k+1})\|\psi\|^2\), since \(G_h\psi\) stays in the
same subspace with norm bounded by \(C_0h\|\psi\|\).
The commutator of the rough Laplacian with k covariant
derivatives has curvature terms of order at most k.
Its scaled terms in the energy are
\(O(h^{k+2})\|\psi\|^2\) by (2) at the lower orders.

The largest potential term is bounded by
\[
 C h\int|v|\sqrt V\,|(h\nabla)^{k-1}\psi|
   \le \tfrac12\int V|v|^2+C'h^2\|(h\nabla)^{k-1}\psi\|^2.
\]
Here \(|\nabla V|^2\le C V\). This follows either by a
short geodesic descent and the uniform Hessian bound on a
compact link manifold, or by differentiating the sum of
squared plaquette chord distances. Each remaining j-fold
potential derivative, j≥2, carries \(h^j\). By the
induction its energy term is at most
\(C h^{j+k/2+(k-j)/2}\|\psi\|^2\) and hence
\(O(h^{k+1})\|\psi\|^2\). Absorb the first half of the
positive potential to finish the next derivative bound.
The case k=0 has no commutator. In particular, for any r
and normalized low vector,
\[
   \|K^r\psi\|\le C_r u^{r/2},\qquad
   \|R_J\psi\|^2\le C_r u^r/J^{4r},                      \tag{3}
\]
where \(R_J\) projects onto modes with some twice-spin label
at least J-1. The last estimate uses the link Laplacian
eigenvalues \(n(n+2)/2\).

## Smooth electric-spin trial filter

Take a real diagonal filter F on Peter–Weyl labels as the
product over links of one Lipschitz function of n/J, equal
to one through 1 and zero from 2 onward. It lies between
zero and one and commutes with K, site gauge projection
and all electric cuts. Its range can be used as a trial
inside the sharp label-cap Ritz compression.

A fundamental face multiplier changes at most four
twice-spin labels by one unit each. For each of the at most
sixteen fixed shift patterns its matrix block has norm
bounded by the norm of the face multiplier. This is
because its input and output representation blocks at fixed
shift are separately orthogonal. On that block the
filter difference is bounded by \(C/J\), and the double
commutator has coefficient equal up to sign to the square
of that difference. It vanishes unless the input and
output both have some label at least J-1. After summing
the face terms,
\[
 \big|\langle\psi,[F,[H,F]]\psi\rangle\big|
              \le C_L u J^{-2}\|R_J\psi\|^2.              \tag{4}
\]

For a vector in the span of the first j+1 eigenvectors
in the chosen sector put \(E=E_j(H)\). The exact identity is
\[
 \begin{aligned}
 q_H[F\psi]-E\|F\psi\|^2
  &=q_H[\psi]-E\|\psi\|^2\\
  &\quad+\Re\langle(F^2-I)\psi,(H-E)\psi\rangle
     +\tfrac12\langle\psi,[F,[H,F]]\psi\rangle .
 \end{aligned}                                                \tag{5}
\]
The first difference is nonpositive. The middle term
is supported in the high-label projection in both slots.
Apply (3) to \(\psi\) and to \((H-E)\psi\), which
lies in the same low spectral subspace with norm at most
\(C_0\sqrt u\|\psi\|\). The total error is at most
\[
 C_r\left(\sqrt u\,u^r J^{-4r}
                  +u^{r+1}J^{-(4r+2)}\right)\|\psi\|^2 .
\]
On this span \(\|F\psi\|^2\ge
(1-C_r u^r J^{-4r})\|\psi\|^2\), so the filtered trial
has the full dimension. At \(J\ge u^{1/4+\epsilon}\)
the two terms are O(\(u^{1/2-4r\epsilon}\)) and
O(\(u^{1/2-(4r+2)\epsilon}\)). Choose r at fixed
\(M,\epsilon\) and apply min-max. This proves (1).

This argument is distinct from the small-magnetic and
finite-temperature truncation comparisons of R428c K4d and
K4e. It uses the nonnegative shifted energy, high regularity
on a low spectral window, and the finite representation
bandwidth of the Wilson plaquette multiplier. It does not
certify errors due to further tensor compression of the
retained space. That compression must control excited-state
approximations and not just the vacuum-dominated trace.
Status: author proof pending independent source review.
