# YM-R529. A globally invertible averaged SU(2) blocking chart

Work on a periodic four-dimensional fine lattice with even extents at least
four. Use the factor-two partition into cells. Each oriented positive
coarse bond has a disjoint group of fine links crossing its interface.
Choose one distinguished crossing and a probability vector on any
nonempty subset of the other crossings. There is a smooth
gauge-equivariant blocking map whose derivative at a flat interface is
the prescribed convex average, provided the distinguished crossing has
strictly positive weight. The exact fiber is a product chart with a
finite-range Jacobian. At small coarse curvature it has a uniformly
coercive stationary center, including the Jacobian in the conditional
energy at sufficiently large beta.

The statements concern one blocking step. Section 5 gives a variant
that also preserves time reflection positivity for half-supported
coarse observables.

## 1. The interface map

Choose a fixed spanning tree in each cell and set its links to the
identity by fine gauge changes equal to the identity at the cell
roots. The independent variables are the remaining internal links
and all crossing links; their reference measure is product normalized
Haar. This follows by successive Haar changes of variables along each
tree. A crossing link \(V_j\) is the path from the source root to
the crossing, across the interface, and back to the target root.
Different positive coarse bonds use disjoint crossing groups, even
on two-cell periodic directions.

For \(g=\cos r+n\sin r\) write \(\ell(g)=f(r)n\), where \(0\le r\le\pi\)
and \(n\) is a unit imaginary quaternion. Choose \(f(r)=r\) near zero,
\(f=0\) for \(r\ge r_*\), and \(0\le f(r)\le r,\ |f'|\le1\).
For example, take a symmetric mollification of the odd extension
of a piecewise linear tent which starts with slope 1, ends with
slope -1, and then stays zero. Choose the mollifier radius smaller
than the width of either linear part and choose the tent support
strictly below \(r_*\). Consequently \(\ell\) is smooth, conjugation
equivariant, and odd under inversion. In the unit round metric
its differential norm is bounded by the larger of \(|f'|\) and
\(|f|/\sin r\) on the support, hence by \(K=r_*/\sin r_*\).

Fix \(0\le\lambda<1\), choose \(r_*\) so \(\kappa=\lambda K<1\), and set
\[
 F=\sum_{j>0}\omega_j\ell(V_0^{-1}V_j),\qquad
 W=B(V)=V_0e^{\lambda F}.                                      \tag{1}
\]
The weights sum to one. Coarse gauge transformations take \(B\)
to \(g_a B g_b^{-1}\). If every crossing is \(A\), the differential
at \((A,\ldots,A)\), in right log coordinates, is
\((1-\lambda)dV_0+\lambda\sum_{j>0}\omega_jdV_j\).
For instance \(\lambda=7/8\) and seven equal weights give the equal
average of eight fine crossings.

For fixed \(V_j\) with \(j>0\) and fixed \(W\), the equation
\(V_0=W\exp(-\lambda F(V_0))\) is a contraction with constant
\(\kappa<1\) in the round metric. Indeed, the exponential from
imaginary quaternions to the group is 1-Lipschitz by the integral
formula for its differential and the norm invariance of translations.
The map \(V_0\mapsto B\) differs in its differential, after right
translation, from an isometry by a term of norm at most
\(\kappa\). Its singular values therefore lie between \(1-\kappa\)
and \(1+\kappa\). The unique inverse is smooth by the inverse
function theorem. All its derivatives of any fixed order are
uniformly bounded, since each inverse lives on a single compact
interface and the first derivative is uniformly invertible.

## 2. Exact Haar disintegration

Write \(z\) for all non-tree links except the distinguished
crossings and set \(U=U(W,z)\) by the inverse in Section 1.
Let \(J_b\) denote the positive absolute Jacobian of the outgoing
map at coarse bond \(b\). Then in tree-gauge variables
\[
 \mathrm dU=\prod_b \mathrm dW_b\ \prod_e\mathrm dz_e\
                  \prod_b J_b(W_b,z_b)^{-1},
 \qquad (1-\kappa)^3\le J_b\le(1+\kappa)^3.                     \tag{2}
\]
The Haar factors from the tree gauges integrate to one for invariant
observables. In particular the ordinary Wilson conditional energy
on this exact fiber, up to a constant independent of \(z\), is
\[
 H_{\beta,W}(z)=H(U(W,z))+\beta^{-1}\sum_b\log J_b(W_b,z_b).
                                                                    \tag{3}
\]
The signs follow by writing the full density as \(e^{-\beta H}\)
times the factor in (2). Every Jacobian term and its derivatives
have fixed range. The coarse law uses the integral of this same
conditional density. For a sign check, if all followers equal
\(A\) and \(V_0=Ae^x\) is in the linear log core, the outgoing
map is \(Ae^{(1-\lambda)x}\). Its volume Jacobian at
\(r=|x|\) is
\[
   J=(1-\lambda)\frac{\sin^2((1-\lambda)r)}{\sin^2 r},
\]
with value \((1-\lambda)^3\) at zero. The factor in the conditional
density is its reciprocal.

## 3. Relative nonlinear coercivity

Let \(U,U'\) have the same value of \(W\) and suppose every fine
plaquette of \(U'\) has angle at most \(\epsilon\). In the common
tree gauge write \(D_U\) and \(D_P\) for the \(\ell^2\) distances
of all positive non-tree links and all same-base fine plaquettes.
We claim
\[
                      D_U\le C(D_P+\epsilon D_U).              \tag{4}
\]

For an internal non-tree link, closing its path by the cell tree
gives a contractible loop with bounded length, supported in its cell.
For a crossing at an interface the path for \(V_0^{-1}V_j\) is
contractible inside the union of the two adjacent cells. Use
the lift to adjacent cells across a torus seam. Each loop is a
product of bounded conjugates of fine plaquettes: in the lifted
rectangular brick, reorder steps along different axes by commuting
them across unit squares, then cancel backtracking steps. Only
bounded-length templates occur. If a swap places the plaquette
at a different corner, include the bounded change-of-base path
in its conjugator. Thus each fine link or plaquette
appears in uniformly many of these words.

Compare a factor \(CPC^{-1}\) in the two configurations. Changing
the plaquette costs its own distance. Changing its conjugator at
the comparator plaquette costs at most
\(C_0\epsilon\,\mathrm{dist}(C,C')\) by writing \(P'=1+(P'-1)\)
and using the chordal metric. The conjugator distance is bounded
by the sum of link distances along its fixed word. By the triangle
and bounded overlap, the \(\ell^2\) distances of the internal links
and of all interface relatives are at most \(C_1(D_P+\epsilon D_U)\).

The shared value of \(W\) in (1) implies, separately at each interface,
\[
 \mathrm{dist}(V_0,V'_0)
 \le\lambda K\sum_{j>0}\omega_j
             \mathrm{dist}(V_0^{-1}V_j,(V'_0)^{-1}V'_j).
\]
The distance of any other crossing is bounded by this anchor
distance plus its relative distance, even if it is absent from the
average. This proves (4). At sufficiently small \(\epsilon\), (4)
and the uniform equivalence between chordal and round distance
bound below the relative plaquette action
\(\sum_p[1-\tau(P_p(U)P_p(U')^{-1})]\) by \(c\|d(z,z')\|_2^2\).
The converse bound follows from bounded derivatives and overlap.
Here \(\tau=\operatorname{Re}\) in the unit quaternion convention.

## 4. Uniform conditional minimum

Take the copied reference with all internal links identity and
each crossing in group \(b\) equal to \(W_b\). It satisfies (1).
Reference fine plaquettes are identity or coarse plaquettes. If
the coarse plaquette angles are at most \(\epsilon_0\), then the
sup gradient of \(H\) at the reference is \(O(\epsilon_0)\).
Equation (4) gives a uniform positive Hessian for the relative
plaquette cost at the reference. The actual Hessian differs from
it in operator norm by \(O(\epsilon_0)\): the difference pairs
each second plaquette derivative with a reference plaquette minus
the identity. Its row and column sums are bounded by the same
estimate by finite range. The Jacobian contributes \(O(1/\beta)\).

The reference Hessian of (3) is thus a finite-range matrix with
spectrum in \([c,C]\) independent of volume. Its inverse has
exponentially summable rows by the rescaled Neumann series: the
\(n\)-th power has radius \(O(n)\), Euclidean norm at most
\((1-c/C)^n\), and rows supported on \(O((1+n)^4)\) links. The
gradient at the reference is bounded by \(C(\epsilon_0+1/\beta)\).
In product log coordinates use the fixed inverse Hessian Newton
map. The uniform third-derivative and row-sum bounds give a
contraction on the sup ball of that radius times a sufficiently
large constant, after shrinking \(\epsilon_0+1/\beta\).
The constrained stationary field \(U^*\) has fine plaquette
angles \(O(\epsilon_0+1/\beta)\). Its Hessian and its local
mixed derivatives in \(W,z\) give exponentially localized
first responses to individual coarse-link variations.

To see global minimality, use principal log increments \(y\)
of \(z\) from the stationary point. Subtract the relative
plaquette cost with comparator \(U^*\) from
\(H_{\beta,W}(z)-H_{\beta,W}(z^*)\).
This difference and its first derivative vanish at zero.
On the entire product principal ball its Hessian has row and
column sums at most \(C(\epsilon_0+1/\beta)\). For the action
part use the stationary plaquette minus identity as a factor;
for the Jacobian use its bounded derivatives on the compact
interface. Taylor integration along \(s y\) and (4) give
\[
   c\|y\|_2^2\le H_{\beta,W}(z)-H_{\beta,W}(z^*)\le C\|y\|_2^2.
                                                                    \tag{5}
\]
The upper bound also follows directly from the full Hessian
bound. Principal-log ambiguity at the cut causes no issue for
the own-link distance comparison. This proves uniqueness of
the global minimum and uniform quadratic excess. Setting
\(1/\beta=0\) proves the same result for the conditional classical
energy.

## 5. A time-reflection-compatible choice

Use a single translated spatial tree template on the even-time
slice of every cell, and attach every odd-time site by its vertical link to the corresponding
even-time site. For a coarse spatial bond use only even-time
crossing paths, with the root trees in that slice. For a coarse
temporal bond each of its crossing paths consists of the even-time
spatial tree path, two temporal links on the same spatial strand,
and the reverse spatial tree at the endpoint. Use the same weights
on every time translate and the same path as anchor in both
orientations. In particular one may average four spatial paths
and eight temporal paths with respective anchor weights \(1/4\)
and \(1/8\). The remaining spatial crossings are retained in \(z\).

Under time reflection through any integer fine-time slice mapping
coarse slices to coarse slices, each spatial path maps to the
corresponding spatial path and each temporal path to the inverse
of the corresponding temporal path. By oddness and conjugation
equivariance of \(\ell\),
\[
 B(V_0^{-1},\ldots,V_{m-1}^{-1})
    =V_0^{-1}\exp(-\lambda\operatorname{Ad}_{V_0}F)
    =B(V_0,\ldots,V_{m-1})^{-1}.
\]
Consequently the pullback commutes with these reflections.
On tori of fine temporal period divisible by four, choose either
the two even or the two odd fine-time reflection planes. A coarse
observable supported on bonds whose anchor and every active
path stay in the designated fine half pulls back to that half. The ordinary fine Wilson
reflection positivity therefore gives the reflected square
inequality for these observables in the pushed-forward coarse
law. In particular temporal bonds crossing an odd reflection plane
are outside this half-supported algebra. This uses only fine reflection
positivity and equality of
the pullback measures. It gives no lower bound on the coarse
physical spectral edge.

## Source comparison and pending checks

The covariant copied section and cutoff path averaging already
appear in [One Cube Estimate, v7](https://hexagonmath.org/2610.00341v7).
Its Theorems 363 and 367 give regular-field Hessian and covariance
estimates on a cutoff-average chart. In §XIII C, Theorems 440
and 441 (printed pp. 243–244) also prove the global projected
anchor contraction and determinant bound, and Proposition 444
(printed p. 246) gives its exact product inverse-Jacobian Haar law.
For SU(2) their projected imaginary quaternion is precisely (1)
with (f(r)=sin r) and the corresponding paths and weights.
Consequently the global inverse and Haar law are established
constructions. Here (1) uses a radially clipped version on
disjoint interface groups, and Sections 3–5 concern relative
curved-comparator coercivity, the conditional minimum including
the Haar determinant, and the specified temporal reflection geometry.
The straight-path precursor
is R516. For Wilson reflection positivity see
[Osterwalder and Seiler](https://doi.org/10.1016/0003-4916(78)90039-8).
A source-level independent review is pending. Iterating the map
would require relative coercivity and normalized estimates for
its induced action, followed by a separate physical infrared bound.
