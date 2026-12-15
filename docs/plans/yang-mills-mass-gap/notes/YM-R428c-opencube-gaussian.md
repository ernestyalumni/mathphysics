# YM-R428c L5a. A relative Gaussian transfer estimate on growing open boxes

## Scope and result

Consider isotropic Wilson SU(2) on an open spatial cube
with L edges on each side, L>=1, all boundary links
integrated, with the usual temporal step. Use probability
Haar measure, normalized temporal convolution and the
shifted half spatial weight at each endpoint. Write
\(V=(L+1)^3,\ E=3L(L+1)^2,\ q=E-V+1\), and use t for
equal Wilson beta. One face costs \(t(1-\mathrm{Tr}(U)/2)\).
Both the temporal and spatial normalizations are specified
below. The physical projection is on **all** vertex gauges.
In the estimates below C and c stand for absolute
positive constants unless otherwise specified.
The indices 1,2,3 label the three spatial axes.

There are absolute positive constants c,C such that, for
\(t\ge C L^8\), the following comparison holds. Identify
the rooted transfer \(K_t\) and the Gaussian \(G\) of §2
on a common space, using zero extension for the compact
coordinates. Let \(\gamma=\|G\|\). Then
\[
   \|K_t-G\|/\gamma\ \le C L^4/\sqrt t.                 \tag{1}
\]
For any fixed \(a>0\) the same estimate, with a constant
depending on a, holds in Schatten p norm divided by
\(\gamma\) for \(p\ge\max(2,aL)\). Both bounds hold after
projection onto global color singlets. A less sharp
Schatten estimate valid for all even integers p>=2 is
\[
    \|K_t-G\|_p\le C(L^4/\sqrt t)\,\|G\|_p.              \tag{2}
\]
All constants may be increased between displays. The
scale \(L^8\) is a sufficient condition of the proof. It
is not an estimate of the crossover. The argument
below is a paper derivation pending independent review.

The first consequence for the **physical** step \(T_t\)
with gap \(m_L(t)=-\log(\lambda_1/\lambda_0)\) is
\[
 m_L(t)=4\operatorname{arsinh}
   \left(\sqrt 2\sin\frac{\pi}{2(L+1)}\right)+O(L^4/\sqrt t).
                                                               \tag{3}
\]
Increase C in the hypothesis so the logarithm is stable.
In particular \(L\,m_L(t)\to 2\sqrt2\pi\) when
\(L\to\infty\) and \(t/L^{10}\to\infty\).
At L=1 the limiting ratio is \((3-2\sqrt2)^2\).
The estimate gives a growing-volume regime with a
**closing lattice gap**. It does not estimate a
renormalized mass and does not apply at the expected
logarithmic running of the bare inverse coupling with
the inverse spatial mesh.

## Precedents

[YM-R80a](YM-R80a-open-cube.md) gives the compact
Laplace limit at each fixed box and time period and
computes the open transverse modes. Its
[audit](YM-R80ar-open-audit.md) and
[YM-R83](YM-R83-growing-gaussian-spatial-gluing.md)
concern ordered limits. Theorem 2 in u/whitelok,
[How the gauge-invariant decay rate changes with the width of an open SU(2) Wilson tube](https://rstation.ai/problems/yang_mills/papers/9)
(v1, December 4, 2026), compares kernels on open
two-dimensional cross sections. It addresses the
exponentially small Gaussian vacuum by relative
kernel comparison and obtains a simultaneous area
window. Our spatial section is three-dimensional.
There are dependent faces even on one elementary
cube. We use a triangular subset for localization
and retain **all** faces in the quadratic form.
A Gaussian translation bound is used to control
the nonlinear errors relative to the vacuum.
An independent Sol calculation on the single cell
identified the same limiting two-quantum level.
No claim of historical priority is made.

## 1. Rooted coordinates and the compact kernel

Use the axial spanning tree with all direction 1 links,
direction 2 links in the plane of first coordinate zero,
and direction 3 links on the line of first and second
coordinates zero. Root at the origin. Chords are the q
remaining independent SU(2) variables. Fixing the tree
by vertex transformations with identity at the root
leaves probability product Haar on chords, since
successive Haar translations eliminate the tree
variables. The remaining root action is simultaneous
conjugation. Write \(\Pi\) for its Haar average.

Let \(\phi(g)=1-\mathrm{Tr}(g)/2=|g-1|^2/2\) in unit
quaternions, with Euclidean chord length. Put
\(J_t=\int\exp(-t\phi(g))\,dg\). Let X and Y be
two tree-gauge configurations and \(Z_v\) the temporal
gauge variables with \(Z_{\rm root}=1\). For oriented
edges \(e=(v,w)\) set
\[
 S=t\left[\sum_e\phi(X_e Z_w Y_e^{-1} Z_v^{-1})
    +\tfrac12\sum_f\{\phi(X_f)+\phi(Y_f)\}\right].
\]
The rooted kernel is \(J_t^{-E}\int e^{-S}\prod_v' dZ_v\).
Indeed evaluating the electric convolution on rooted
invariants integrates the rooted gauge transformation of
the second endpoint. The shifted spatial multipliers are
gauge invariant. The product commutes with root conjugation.
Rooted and full transfers are positive self-adjoint
operators by positivity of electric coefficients and the
half-weight sandwich. The positive physical eigenvalues are exactly
the nonzero eigenvalues of \(K_t\Pi\).

In coordinates \(U=\exp(i\sigma\cdot x/\sqrt t)\),
\(|x|<\pi\sqrt t\), the Haar element is
\(b_t\,j_t(x)\,dx\), where \(b_t=(2\pi^2 t^{3/2})^{-1}\)
and \(j_t=(\sin(|x|/\sqrt t)/(|x|/\sqrt t))^2\).
Use the square root of this density at both endpoints to
embed the rooted space isometrically into \(L^2(\mathbb R^{3q})\).
Write x,y for the chord arrays and z for the \(V-1\)
temporal arrays. This identification intertwines the
root action with ordinary rotations. The kernel becomes
\[
 (b_t/J_t)^E \int_{\rm chart} e^{-S}
        \prod_e' (j_t(x_e)j_t(y_e))^{1/2}
        \prod_v' j_t(z_v)\,dz .                            \tag{4}
\]
The endpoint product is over chords. It is zero outside
the chart. The exponent E on the scalar factor follows
from \(q+V-1=E\).

Uniformly at large t,
\(J_t=b_t(2\pi)^{3/2}(1+O(1/t))\). To see the rate,
\(1-\cos\theta\ge 2\theta^2/\pi^2\) on the chart.
The error in its scaled quadratic approximation is at
most \(C|x|^4/t\), and \(|j_t(x)-1|\le C|x|^2/t\).
A common Gaussian majorant for both exponentials,
the mean value theorem and the Gaussian tail outside
the chart give the asserted relative error in this
one-factor integral.

## 2. Gaussian with the right scalar

Use C for insertion of zero tree coordinates in this
section, D for the root-pinned gradient \(z_w-z_v\)
and B for oriented plaquette curl. All act colorwise.
Define
\[
 Q=\tfrac12\|C(x-y)+Dz\|^2+
       \tfrac14(\|BCx\|^2+\|BCy\|^2),\qquad
 G(x,y)=(2\pi)^{-3E/2}\int_{\mathbb R^{3(V-1)}}e^{-Q}\,dz .
                                                               \tag{5}
\]
This is a strictly positive quadratic form Q. The only
curl-free fields are exact by simple connectivity, and
an exact field vanishing on the tree is zero. Let U
be an orthonormal cycle frame for \(\ker D^T\).
The square matrix \([C,D]\) has determinant of absolute
value one, by restriction to tree rows and the pinned
tree incidence determinant. Orthogonally splitting
cycles and gradients gives
\[
  |\det(U^T C)|\sqrt{\det D^TD}=1
\]
per color. Integrating z in (5) produces the factor
\((\det D^TD)^{-3/2}\). This cancels the volume change
upon the unitary transformation to \(w=U^TCx\) and
\(w'=U^TCy\). Thus G is the exact normalized product of
Gaussian convolutions of variance one sandwiched with
\(\exp(-\|BUw\|^2/4)\) on each side. There is no
volume-dependent scalar missing in the comparison.

## 3. Localization and the price of the excluded region

Use the following q oriented faces as coordinates for
the purpose of **bounds**. Take all 12 and 13 faces
(here 12 means the plane of axes 1 and 2), and the
23 faces in the plane of first coordinate zero.
The first two lists are consecutive differences of
transverse links along direction 1, and the last is
a difference of direction 3 links along 2 on the
base plane. Starting with the base plane, these
face holonomies reconstruct each chord by at most
2L successive multiplications, using a simple
path without a repeated face. The map to the selected
holonomies preserves product Haar, by triangular
translations and possibly inversions. The linear map
to the selected curls has determinant of modulus one.
These properties hold even though all face variables
together are constrained.

Let \(\xi\) range over individual real scalar entries
of x,y,z. There are \(N=3(2q+V-1)\le6E\) of them.
On the chart, uniformly in all entries,
\[
 |\xi|^2\le C L S .
\]
This follows by the bi-invariant angle triangle
inequality along each reconstruction and Cauchy,
using the lower bound on \(1-\cos\theta\) above.
For z use the unique tree path from the root,
of length at most 3L. Along every tree edge the
temporal plaquette reduces to a difference of
the two vertex variables. Exactly the same path
argument on the linear variables gives on all
of Euclidean space
\[
 |\xi|^2\le C L Q .                                      \tag{6}
\]

Two uniform Hilbert–Schmidt controls are useful.
Before coordinate scaling,
\(\|K_t\|_2^2=\mathrm{Tr}(K_t^2)\). In its positive
two-step integral keep only the selected spatial
faces on each slice and all tree temporal terms
on each of the two transitions. Each spatial face
now has full weight t from the two halves.
The tree differences are independent Haar in each
rooted vertex integral. The remaining integral
is \(J_t^{2q+2(V-1)}\), canceling \(J_t^{-2E}\).
Thus \(\|K_t\|_2\le1\). The identical linear argument
gives \(\|G\|_2\le1\). All uses here are on the
rooted space, before the color projection.

The nonnegative compact kernel restricted inside
the integral to \(S>R\) is bounded by \(e^{-R/2}\)
times the same integral at t/2, with the original
Jacobian and normalization. This is the transfer at
t/2 expressed in the chart scaled with t, multiplied by
\((J_{t/2}/J_t)^E\). Thus its Hilbert–Schmidt norm is
at most \(e^{-R/2+C E}\). For the Gaussian integral
with \(Q>R\), the same estimate follows by comparison
with \(Q/2\) and coordinate dilation, with scalar
\(2^{3E/2}\). These bounds also hold for smaller
measurable parts by monotonicity of the integral of
the squared kernel.

## 4. Error on a common region

Take any \(R\ge A E\), with A a sufficiently large
absolute constant to be fixed in §6. Require
\(L\sqrt{ER/t}\le\epsilon_*\), a small absolute
constant. This leaves at least the first level
\(R=A E\) for \(t\ge C L^8\).
Keep the **union** of \(Q\le R\) and the chart
subset where \(S\le R\). By (6) and its compact
counterpart, throughout this union every scalar
entry is bounded by \(C\sqrt{LR}\). The smallness condition controls
\(LR/t\), so every three-vector is inside the chart
with angle less than one. Outside the union each
integrand has the tail bound of §3.

Put
\[
 M=\left(\sum_{\xi}|\xi|^4\right)^{1/2},\qquad
 \epsilon=L\sqrt{E R/t}.
\]
Here \(M\le C\sqrt E L R\) on the union and
\(\epsilon\le\epsilon_*\) by hypothesis.

For a product of at most four unit quaternions in
scaled exponential coordinates, its difference from
one, multiplied by \(\sqrt t\), differs from the
signed linear sum of its three-vectors embedded as
imaginary quaternions by at most
\(C\sum |x_i|^2/\sqrt t\), summing only the factors
of that product. This follows by Taylor expansion
with bounded Hessian, with inversion realized by
a sign. Take the Euclidean norm of the errors over
all spatial and temporal terms, including the
square roots of their weights \(1/2\) or \(1/4\)
in the squared quaternion distances. Bounded
incidence gives
\[
 |\sqrt S-\sqrt Q|\le C M/\sqrt t .
\]
One of the two action roots is at most \(\sqrt R\),
and \(M/\sqrt t\le C\epsilon\sqrt R\). Accordingly
\[
 |S-Q|\le C \sqrt{R/t}\,M .
\]
The absolute sum of log density corrections is
at most \(C\sqrt E M/t\) by Cauchy and the chart
angle restriction. The scalar normalization in
(4) contributes at most \(C E/t\). Write D for
the logarithm of the full compact to Gaussian
integrand ratio on this common region (the
gradient matrix is no longer used). Then
\[
 |D|\le C\epsilon\left(1+\frac M{L\sqrt E}\right).       \tag{7}
\]

A uniform maximum estimate in (7) would lose powers
of L. Instead fix any sufficiently small absolute
\(b>0\) and write \(u_\xi=|\xi|^2/L\) and
\(h=(N^{-1}\sum u_\xi^2)^{1/2}\). Then
\(M/(L\sqrt E)\le\sqrt6 h\). For \(\epsilon\) sufficiently
small depending on b, the mean value theorem gives
\[
 |e^D-1|\le C_b\epsilon\cosh(bh)
    \le \frac{C_b\epsilon}{N}\sum_\xi e^{b|\xi|^2/L}.    \tag{8}
\]
The first inequality absorbs a linear factor times
\(e^{bh/2}\) into \(\cosh(bh)\). The second uses
convexity of \(v\mapsto\cosh(b\sqrt v)\) on nonnegative
v, immediate from its series. This is an average
over scalar coordinates with constants independent
of their number.

## 5. Gaussian translation estimate

First recall an elementary domination fact. If a
Hilbert–Schmidt kernel H in absolute value is bounded
by a nonnegative Hilbert–Schmidt kernel F, then
\(\|H\|_p\le\|F\|_p\) for the operator norm and for
each **even** integer p>=2. The former follows by
testing absolute values. The latter follows by
expanding the cyclic integral for
\(\mathrm{Tr}[(H^*H)^{p/2}]\) and taking absolute
values, with F in the same alternating order.
The all-nonnegative integral is finite by the
Hilbert–Schmidt bound, or by truncation and Tonelli.
No general entrywise monotonicity for other p
is needed.

For \(d=1,1/2\) let \(G_d\) be the unprojected kernel
defined by (5) with \(dQ\) in the exponential, retaining
the same prefactor. For either d, replacing its
integrand by \(e^{b|\xi|^2/L}e^{-dQ}\) for one
real coordinate gives a kernel with norm at most
\(C\|G_d\|_p\), uniformly in the coordinate, dimension
and \(1\le p\le\infty\), with a small absolute b.
In finite dimension these Gaussian operators are
trace class, as is also seen from §7.

Indeed let \(Q(v)=v^T H v/2\) in all variables
\(v=(x,y,z)\) and \(\xi=f^T v\). By (6),
\(f^T H^{-1}f\le C L\). With a real parameter u,
completing the square gives
\[
 -d Q(v)+u\xi=-d Q(v-u H^{-1}f/d)
               +u^2 f^T H^{-1}f/(2d).
\]
The z translation disappears upon integration.
Translations at x and y need not agree, but they
act by left and right unitaries. Each tilted kernel
thus has norm \(e^{u^2 f^T H^{-1}f/(2d)}\|G_d\|_p\).
Average over u distributed as a centered real
Gaussian of variance \(2b/L\). For b sufficiently
small the displayed factor has bounded expectation.
The Gaussian moment generating identity, positivity
and the triangle inequality give the claim. In
particular the average in (8) over **all** coordinates
has the same cost as this one-coordinate estimate.

## 6. Sum of the errors

For a positive constant A let
\(R_j=2^j A E,\ \epsilon_j=L\sqrt{E R_j/t}\).
Take the largest J>=0 with
\(\epsilon_J\le\epsilon_*\), possible by increasing
the constant in \(t\ge C L^8\). Let \(\mathcal U_j\)
be the union in §4 with R set to \(R_j\). On
\(\mathcal U_0\), (8) and §5 dominate the absolute
kernel error by a nonnegative kernel of norm at most
\(C\epsilon_0\|G\|_p\) in each of the operator and
even Schatten norms. We have extended the nonnegative
Gaussian majorant to unrestricted z.

On \(\mathcal U_j\setminus\mathcal U_{j-1}\) for
\(1\le j\le J\), the exponential \(e^{-Q}\) in the
majorant is at most
\(e^{-R_{j-1}/2}e^{-Q/2}\). Apply §5 with d=1/2.
A simultaneous dilation of x,y,z shows that
\(\|G_{1/2}\|_p=2^{3E/2}\|G\|_p\).
After division by \(\|G\|_p\) these costs sum to at most
\[
 C\epsilon_0\sum_{j\ge1}2^{j/2}
       \exp(-2^{j-1}AE/2+(3E/2)\log2)\le C'\epsilon_0 .
\]
For the remaining region use §3 on each term
separately, bounding every p>=2 norm by the
Hilbert–Schmidt norm. By §7,
\(\|G\|_p\ge\gamma\ge e^{-C_0 E}\). Take A large
enough to absorb this loss and the previous
exponential constants. The last relative error
is at most \(2e^{-R_J/4}\le C\epsilon_0\), since
\(2^{J/2}\epsilon_0>\epsilon_*/\sqrt2\) and
\(R_J=2^J A E\). This choice of A is independent
of the small constant used in (8). The hypothesis
on t can be set after making both choices.

We have proved (1) and (2) as
\(\epsilon_0=\sqrt A L E/\sqrt t=O(L^4/\sqrt t)\).
All bounds at this stage concern the rooted transfers.
Compression to simultaneous rotational invariants
cannot increase the error in any of these norms.

## 7. Modes and comparison of ordered eigenvalues

For the interval of L edges the nonzero squared
singular values of the difference are
\(s_k^2=4\sin^2(\pi k/(2(L+1)))\), \(1\le k\le L\).
The edge Gram matrix is tridiagonal with diagonal
2 and neighbors −1. Use the corresponding paired
vertex and edge modes and the constant vertex mode
\(s_0=0\) in each direction. At a triple
\(k\in\{0,\ldots,L\}^3\), the available edge
components have \(k_i>0\). The gradient is the
vector s of those singular values. The curl is
exterior multiplication by s, so its Gram form
on these components is \(|s|^2I-ss^T\). Thus,
if r components are available, there are
\((r-1)_+\) transverse spatial modes of stiffness
\(\mu=\sum_i s_{k_i}^2\). This is the free spatial
boundary convention of R80a.

For one real oscillator of stiffness \(\mu\), the
kernel is
\[
 (2\pi)^{-1/2}\exp[-(x-y)^2/2-\mu(x^2+y^2)/4].
\]
Its eigenvalues are \(e^{-(n+1/2)\omega}\) for
\(n=0,1,\ldots\), with \(\cosh\omega=1+\mu/2\).
Indeed the Gaussian \(e^{-(\sinh\omega)x^2/2}\)
is an eigenfunction by completing the square,
with eigenvalue \(e^{-\omega/2}\). Conjugating
by it and dividing by this scalar yields a
Gaussian transition with conditional mean
\(e^{-\omega}x\) and constant variance
\(e^{-\omega}\). On the polynomial filtration
its diagonal is \(e^{-n\omega}\), and the
orthogonal Hermite polynomials are complete
in the stationary Gaussian space.

Each spatial mode carries three colors. Consequently
\(\gamma=\exp(-\tfrac32\sum_{\rm modes}\omega)\)
and \(e^{-C_0 E}\le\gamma\le1\) because \(0<\mu\le12\).
The ground state is rotationally invariant. The
lowest stiffness is \(8\sin^2(\pi/(2(L+1)))\)
with three spatial copies. One creation operator
transforms as a color vector, with no singlet.
At two quanta the invariant tensors are the six
symmetric pairings of the three lowest spatial modes,
contracted in color. No state with three or more
quanta can have this energy. Thus the first physical
excited ratio of G is \(e^{-2\omega_{\min}}\) with
multiplicity six. The ordered singular and eigenvalue
bounds after projection now follow from (1) and
min-max at every index. Since
\(e^{-2\omega_{\min}}\ge (3-2\sqrt2)^2>0\),
the logarithm is stable uniformly once the error
constant times \(L^4/\sqrt t\) is sufficiently small.
This proves (3). It does not assert that interaction
preserves the sixfold degeneracy.

Finally for \(p\ge a L\) the unprojected Gaussian
satisfies
\[
 \log(\|G\|_p/\gamma)
 =-\frac{3}{p}\sum_{\rm modes}\log(1-e^{-p\omega})
 \le C_a/p.
\]
Indeed \(\omega\ge c|k|/(L+1)\) on the full band
and the nonzero integer triples have multiplicity
at most two. The exponential summation is finite
after extending the positive sum to the octant.
For any real \(p\ge\max(2,aL)\), take the greatest
even integer \(p'\le p\). Then \(p'\ge p/2\).
Use \(\|K_t-G\|_p\le\|K_t-G\|_{p'}\), (2) and the
last estimate at \(a/2\) to get the promised
Schatten bound. This use of an even exponent avoids
any unproved monotonicity in kernel entries at odd p.

## Limits of the method

The triangular reconstruction and the lower bound
on the Gaussian stiffness both use open space.
Periodic flat holonomies invalidate that localization
argument, as illustrated by [R81](YM-R81-periodic-weak-coupling.md).
Even for open space (1) has a polynomial volume
loss. No interchange with a trajectory where
t grows only logarithmically is justified. In
particular a nonzero gap on one fixed open cell
is compatible with the closing gap in (3).
