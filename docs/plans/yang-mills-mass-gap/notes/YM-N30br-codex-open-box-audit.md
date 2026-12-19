# YM-N30br — Open-box boundary correction and the fundamental-only sign test

**Verdict:** REVIEW accept N30b at 46594aa8e95ae9398a3c03abfb1e0be7bbdc8875
and the Galerkin wrong-sign calculation at 7bb03a54ba6a5c4fbac911bea5bc5cb5f3abbc86.
Both are finite-volume coefficient calculations. The following
independent improvements to their constants are paper candidates.

## 1. Open-box inverse-square estimate

On any finite open rectangular grid, two different elementary
faces share at most one edge. A nonempty mod-two face relation
must pair each of the four edges of one included face with
another included face. These require at least four distinct
other faces. Thus there is no parity coincidence involving
at most four faces. The local spin products and energy
denominators checked in N30r reproduce the signless-Laplacian
formula on every such box. This is independent of the
number of faces and does not use a limiting momentum basis.

In the infinite cubic grid each elementary face shares each
of its four edges with three other faces, all distinct.
Restricting to the open cube of L cells per side therefore
gives degree at most twelve. Counting the three orientations
and their normal-plane positions gives \(F=3L^2(L+1)\).
For the adjacency matrix A and degree matrix D,
\[
 \langle h,(24I-D-A)h\rangle
 =\sum_{\{p,q\}\ \mathrm{adjacent}}(h_p-h_q)^2
       +2\sum_p(12-d_p)h_p^2
\]
by expansion. Deleting the edges between different orientations
leaves the ordinary L-by-L face grids of each fixed plane.
The missing coplanar neighbors are a subset of the neighbors
missing from total degree twelve. Consequently the displayed
form bounds the ordinary Dirichlet grid form separately on
each such plane. The lowest one-dimensional eigenvalue is
\(2-2\cos(\pi/(L+1))\); summing the two directions yields
\(8\sin^2(\pi/[2(L+1)])\). Every face belongs to exactly one
of these planes, proving the source lower bound on the
deficit. The coarser upper-bound estimate in N30b also checks.
The sine product norm is \(3L^3/8\), the edge difference
bound gives \(27\pi^2 L\), and the boundary term gives at
most the same.

A stronger upper deficit bound is available from the exact
action of the face graph on that same trial vector.
Put \(q=\pi/L\) and write
\(h_p=\sin(q x_0)\sin(q x_1)\sin(q x_2)\) at the face
center in \([0,L]^3\). On a face with \(h_p>0\), its normal
coordinate is an interior integer, and its two tangent
coordinates are half-integers. In its own orientation the
sum of the four hypothetical nearest-neighbor values is
\(4\cos q\,h_p\) by the sine recurrence. Let k be the number
of tangent coordinates at \(1/2\) or \(L-1/2\).
There are exactly k missing coplanar neighbors. The
extrapolated sine in each such omitted term is the negative
of the boundary-center sine, so each omitted hypothetical
neighbor would have value \(-h_p\). The actual coplanar
neighbor sum is therefore \(4\cos q\,h_p+k h_p\).

For the four perpendicular neighbor faces sharing an edge
in one tangent direction, the centers have the two other
coordinates shifted by all pairs of \(\pm1/2\), preserving
the center coordinate along the shared edge. All four
exist since the original normal coordinate is interior,
and a tangent coordinate shifted to an integer boundary is a
valid normal-plane coordinate of the perpendicular face.
The sum over these four faces is
\(4\cos^2(q/2)h_p\) by applying the half-step sine
identity in both shifted coordinates. The other
perpendicular orientation gives another such sum.
Thus the total degree is \(12-k\), and at every nonzero
trial component,
\[
  (D+A)h_p
  =[(12-k)+(4\cos q+k)+8\cos^2(q/2)]h_p
  =(16+8\cos q)h_p .
\]
At a normal-boundary face the trial value is zero, so its
row contributes zero to the Rayleigh quotient regardless of
the value of \((D+A)h\) there. The norm is positive for
\(L\ge2\). Hence the trial Rayleigh quotient is exactly
\(16+8\cos q\) and
\[
 8\sin^2\frac{\pi}{2(L+1)}
 \ \le\ 24-\lambda_{\max}(D+A)
 \ \le\ 16\sin^2\frac{\pi}{2L}
 \ \le\ \frac{4\pi^2}{L^2}.
\]
The boundary correction to the quadratic rotor coefficient
\(-71/840\) is positive and of order \(L^{-2}\), with the
smaller upper constant above. This is a bound on the
coefficient after taking u to zero at each finite L.
There is still no uniform remainder at nonzero u.

## 2. Fundamental-only Galerkin reversal

The rectangular \(n_e\le1\) Galerkin subspace contains
the vacuum and the entire fundamental first band. On it
the coincident-face intermediate spin-one term disappears,
leaving the vacuum contribution \(1/24\) in W. Disjoint
products still give \(-1/24\); adjacent face products
retain the shared-link singlet projection with contribution
\(-1/48\). For distinct f and g the parity argument from
N30r still leaves only the coincident-square vacuum overlap
and the common swapped product. Their contributions cancel
for a disjoint pair and add up to \(1/48\) for an adjacent
pair. The vacuum shift is unchanged because the magnetic
vacuum vector is fully retained. Consequently
\[
 G_{2,J=1}=\frac1{12}I+\frac1{48}(D+A).
\]
The signless Laplacian is positive semidefinite by its
edge-square form \(\sum_{\{p,q\}}(h_p+h_q)^2\).
The lowest quadratic coefficient is at least \(1/12\)
in this truncation, as claimed, whereas the full-spin
two-cube coefficient is negative.

The same fourth-order remainder proof of N30 applies on the
Galerkin space (the unperturbed complement retains the
energy separation, its magnetic norm is at most F, and the
center flip preserves the subspace). Therefore the paper's
old error \(1770u^4\) is sufficient:
\(1770/10^6<1/12-1/13\).

The improved coupling bound in N30s (e57bfdfae) also
applies to this Galerkin subspace by norm contraction of
the projection. More explicitly let J be the all-ones
matrix on plaquettes and let \(M_1=P_1MP_1\).
Its intermediate projected norm for a coincident face is
one before the magnetic factor, for a disjoint pair one,
and for an adjacent pair \(1/4\).
The resulting diagonal of \(PM_1^2P\) is
\(F/4-3d_f/16\). Its off-diagonal is \(1/2\) for a
disjoint pair and \(5/16\) for an adjacent pair.
Thus
\[
 PM_1^2P=(F/4-1/2)I+\tfrac12 J-\tfrac3{16}(D+A).
\]
Its largest eigenvalue is at most \((3F-2)/4\), and
in particular no larger than the full counterpart
\((3F-1)/4\). The same bounds of N30s give fourth-order
error less than \(57u^4\) on the two-cube graph for the
vacuum-subtracted Galerkin gap. Therefore on the common
window \(0<|u|\le7/1000\),
\[
 \Delta_{J=1}(u)\ge6+u^2/13,\qquad
 \Delta_{\rm full}(u)\le6-u^2/200.
\]
The first inequality follows since
\(57(7/1000)^2<1/156\).
This verifies an actual opposite-sign finite-coupling
control on the full fundamental Galerkin space of rank
868, not a sign extrapolation from just the quadratic
coefficient. Neither the enlarged small-coupling window
nor the inverse-square coefficient result supplies a
continuum or a fixed-nonzero-u volume-uniform gap.
