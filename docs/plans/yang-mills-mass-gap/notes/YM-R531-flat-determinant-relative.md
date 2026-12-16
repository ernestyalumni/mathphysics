# YM-R531. Relative control of the flat one-loop determinant remainder

Consider the exact straight factor-two Wilson constraint of R483 and
the classical small-curvature stationary field of R516. On a coarse
torus, let \(D_L(W)\) be the constrained fine Hessian in the
orthonormal product Haar coordinates at the stationary field.
Write \(B_L\) for the coarse-link Hessian of
\(\tfrac12\log\det D_L(W)\) at \(W=1\). The flat constrained
operator has the uniform spectral floor and finite range in R483.
We use the normalized quaternion action of R516.

There is a real constant \(b\) and a real infinite-lattice
translation-invariant operator \(R_\infty\) with exponential
locality such that
\[
             B_\infty=b\,d_1^*d_1+R_\infty,\qquad
  |\langle A,\widehat R_\infty(k)A\rangle|
     \le C |\widehat k|^2\langle A,\widehat{d_1^*d_1}(k)A\rangle.
                                                                   \tag{1}
\]
Here \(d_1\) is the ordinary coarse plaquette curl and
\(\widehat k_\mu=2\sin(k_\mu/2)\).
After periodization the actual torus operator \(B_L\) differs
in each absolute block row sum by \(O(e^{-c L_{\min}})\).
On cubic tori the corresponding relative error on nonzero
momenta is \(O(L^2e^{-cL})\). Constant torus holonomy variations
require separate treatment. On rectangular tori the elementary
relative conversion costs \(L_{\max}^2\) instead of \(L^2\).

## 1. Gauge invariance and exponentially local diagram kernels

The determinant at the stationary point does not depend on the
tree-gauge section. A change of section gives a smooth Haar
volume-preserving diffeomorphism of the independent variables
at fixed coarse data, since both sections express the same
conditional Haar measure as product normalized Haar. At a critical
point the Hessian transforms by congruence, and the absolute
determinant of the change of tangent frame is one. This last
statement uses orthonormal log frames at the stationary point
in both charts. Coarse gauge changes and lattice signed
permutations preserve the straight-path constraints. Hence the
determinant has those symmetries even when a computational
tree gauge has fewer symmetries.

At the flat field set \(G=D^{-1}\).
The first derivative of the stationary fine field with respect
to a coarse link is \(G\) applied to a bounded local source.
Its second derivative is obtained by applying \(G\) to a sum
of local second and third derivatives contracted with the first
responses. This is the twice differentiated equation
\(\nabla_z H(W,z_*(W))=0\).
The flat constrained \(D\) is finite range and uniformly
positive. The same Neumann expansion as in R516 supplies
exponentially summable kernels for \(G\) on tori and the
infinite lattice. The coarse Hessian of the determinant is
the connected expression
\[
        (B_L)_{ab}=\tfrac12\operatorname{Tr}
                  [G D_{ab}-G D_a G D_b],                       \tag{2}
\]
where the derivatives of \(D(W)\) include the motion of
the critical point and its local orthonormal frames.

Each term obtained by the preceding differentiation expands
into a finite connected diagram with external marks \(a,b\),
finite-range vertices, and \(G\)-edges. This holds also for
the \(z_{*,ab}\) term: the local vertex of its source connects
the two differentiated insertions before the final \(G\).
To bound the row sum with distance weight, spend a fixed
fraction of the propagator exponents on a path connecting
\(a,b\), and sum a spanning tree of the remaining exponential
kernels. There are finitely many vertices per diagram.
Consequently each kernel has uniformly exponentially summable
rows. The sums define \(B_\infty\) without using a determinant
of an infinite matrix.

For a torus obtained by quotienting the repeated cells,
\(G_L\) is exactly the periodization of \(G_\infty\): applying
\(D_L\) to the convergent periodized kernel gives the periodic
identity. Replace all propagators in a diagram by these image
sums, lift one anchored spanning tree beginning at \(a\),
and sum over the lift of \(b\). If all remaining edge displacements
are consistent with that lift, these terms are precisely the
periodized infinite diagram. An inconsistent term contains
a cycle carrying a nonzero period. Its sum of lengths is at
least \(L_{\min}\), with the bounded finite-range vertex lengths
included. Spend a smaller fixed fraction of the propagator
exponents on the winding cycle and sum the remaining kernels
by the same spanning tree estimate. The difference has absolute
row sums at most \(Ce^{-cL_{\min}}\). This argument is at
\(W=1\); it does not compare finite and infinite functions
uniformly on arbitrary coarse backgrounds.

## 2. The flat Ward identity fixes the quadratic term

Global SU(2) conjugation acts by the irreducible real adjoint
representation on each log variable. Therefore the first
derivative vanishes at \(W=1\) and the Hessian is scalar
in color. Differentiating local gauge invariance at this
stationary point gives \(B_L d_0=0\) on every torus, where
\(d_0\) is the coarse gradient. Passing to the exponentially
local limit gives \(B_\infty d_0=0\).

Use Fourier amplitudes centered at the middle of the bond.
In these frames let \(K_{\mu\nu}(k)\) denote the Hessian
symbol for one color. Coarse reflections act by coordinate
reflections on \(k\), with a sign for each reflected link
orientation. Thus \(K_{\mu\mu}\) is even in every coordinate
and \(K_{\mu\nu}\), \(\mu\ne\nu\), is odd in \(k_\mu,k_\nu\)
and even in the others. The symbol is analytic near zero
by exponential locality. Self-adjointness and simultaneous
inversion imply it is real symmetric on real \(k\).
Signed permutations identify the coefficients on each orbit.

The Ward identity is \(K(k)\widehat k=0\). Its term of degree
one forces the constant diagonal to vanish. The most general
quadratic term has diagonal
\(a k_\mu^2+b\sum_{\nu\ne\mu}k_\nu^2\) and off-diagonal
\(h k_\mu k_\nu\). The degree-three part of the Ward identity
forces \(a=0,\ h=-b\). All cubic terms vanish by the reflection
parities. Hence the difference from \(bQ(k)\), where
\(Q(k)=|\widehat k|^2I-\widehat k\widehat k^T\),
has norm \(O(|k|^4)\) near zero. Both operators annihilate
the gradient direction. On its orthogonal complement \(Q\)
is exactly \(|\widehat k|^2 I\). This proves (1) near zero.
The bounded symbols and the positive minimum of
\(|\widehat k|\) outside a neighborhood of zero extend it
to the Brillouin zone. Exponential locality of the remainder
follows by subtracting the finite-range curl square.

The same Ward identity holds for the periodized and the
finite operator on the torus. On nonzero momenta convert their
absolute difference using
\(|\widehat k|\ge2\sin(\pi/L_{\max})\). At \(k=0\) both
the gradient vector and \(Q\) vanish, and gauge invariance
alone imposes no bound by \(Q\). A nonzero exponentially
small finite-volume toron response is consistent with (2)
and has a finite-mesh control in R490.

## 3. A route to a certified value of the coefficient

For a transverse unit source and \(k=q\hat e_1\), the
coefficient \(b\) is the coefficient of \(q^2\) in the
matching Hessian entry, in the normalization of (2). R490
computes the relevant finite-mesh Taylor jet algebra.
R485 estimates the coefficient by a small external momentum
difference. They give empirical sign and size information
in their recorded normalizations.

One way to convert a finite mesh jet into a certified
integral uses the analytic internal symbol rather than
subtracting nearby externally shifted floating-point results.
In coarse cell Fourier variables let
\(D(p)=\sum_r D_r e^{ip\cdot r}\) and let \(m>0\) be a
rigorous flat spectral floor. For any \(\rho>0\) such that
\[
     \sum_r\|D_r\|(e^{\rho |r|_1}-1)\le m/2,
\]
the inverse norm on the closed strip
\(|\operatorname{Im}p_\mu|\le\rho\) is at most \(2/m\).
Use the analytic continuation of the Laurent symbol;
conjugates at real momentum are continued by reversing phases
and taking the corresponding matrix transpose. The diagram
jet integrand \(f(p)\) then has an explicit strip bound \(M\)
from finite coefficient sums and the differentiated inverse
formula. If the bound is used at a strip endpoint, take a
slightly narrower strip for the contour shift if needed.
Its Fourier coefficients are bounded by \(M e^{-\rho |r|_1}\).
Consequently the normalized cubic \(n^4\) trapezoid error is
at most
\[
           M\left[\left(\frac{1+e^{-\rho n}}
                                {1-e^{-\rho n}}\right)^4-1\right].
\]
This follows by summing the alias coefficients whose indices
are nonzero multiples of \(n\) in each component. The expression
is a certificate when paired with outward-rounded finite mesh
data and a useful computed \(M,\rho\). The coefficient is
not certified numerically here. A coarse strip from only the
global bound on \(D\) may be impractical; a validated local
resolvent bound or interval quadrature can tighten it.

## Relation to the scale problem

This is a first-step, exactly-flat determinant statement. It
isolates the locally irrelevant remainder after subtracting
the actual soft Maxwell coefficient. It is compatible with
matching the same quadratic coefficient against the actual
blocked reference instead of the bare coarse plaquette:
if that reference has a nonzero Maxwell coefficient, match
that coefficient first and apply the same symmetry argument.
The estimate is stronger at small nonzero external momentum
than an absolute Hessian bound.

Gauge-invariant transverse vacuum polarization and the
background-field calculation are established. For the latter
see [Bałaban's background propagators](https://doi.org/10.1007/BF01238811)
and the expression for a local relative defect in
[One Cube Estimate, v7, Theorem 652 and Corollary 663](https://hexagonmath.org/2610.00341v7).
R517 compares their hypotheses. That whole-tower condition
also requires relative bounds at nonflat backgrounds, control
over the full zone, and summability of the next corrections
under the actual induced laws. Equation (1) alone supplies
none of those across-scale bounds. Independent proof and
source review are pending.
