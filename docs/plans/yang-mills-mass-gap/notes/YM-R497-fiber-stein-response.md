# YM-R497. A centered Stein control for the Wilson fiber response

The R491 pilot measured its target as a difference of a
large second derivative mean and a large score square.
The finite trajectories gave a large apparent half change
in four dimensions, even where their full mean agreed with
the Gaussian reference. This construction subtracts a
zero-mean Wilson term that removes the leading Gaussian
fluctuation exactly.

Use the flat conditional fiber and the Abelian R491
source. Let \(H_s(y)\) be the centered energy over the
right-translated Haar coordinates at the stationary
field \(u^*(s)\). Write \(x=\sqrt\beta\,y\),
\(D=D_0\), \(G=D^{-1}\),
\(A=D''_0/V_c\), and \(B=D'_0/\sqrt{V_c}\) for the
full real color-resolved matrices. At zero source the
energy gradient and its first two source derivatives
vanish at \(y=0\). Hence the leading sampled response is
\[
 B_G(x)=t(x)-s(x)^2,\qquad
 t=\tfrac12 x^TAx,\quad s=\tfrac12 x^TBx.
\]
A global color rotation reverses the source color,
preserves \(G\), and conjugates \(B\) to \(-B\).
Thus \(\operatorname{tr}(GB)=0\). The Gaussian reference
is
\[
 b_G=\mathbb E_G B_G
        =\tfrac12\operatorname{tr}(GA)
          -\tfrac12\operatorname{tr}(GBGB).
\]

## 1. Exact Gaussian cancellation

Use the covariance-preconditioned Gaussian generator
\(\mathcal L_G f=\operatorname{tr}(G\nabla^2f)-x\cdot\nabla f\).
Put \(C=BGB\) and
\[
 f(x)=-\tfrac12 t(x)+\tfrac14 s(x)^2+\tfrac14 x^TCx .
                                                        \tag{30}
\]
For a homogeneous quadratic \(x^TMx\),
\(\mathcal L_G(x^TMx)=2\operatorname{tr}(GM)-2x^TMx\).
Since \(\nabla s=Bx\),
\(\mathcal L_G(s^2)=-4s^2+2x^TCx\). Substituting in
(30) gives the pointwise identity
\[
                    \mathcal L_G f=B_G-b_G.             \tag{31}
\]

## 2. An exact zero-mean term under the Wilson law

Let \(\chi(y)\) be any smooth cutoff supported away
from the boundary in the product of radius-\(\pi\)
logarithm balls, equal to one near the origin. Take
the vector field \(V(x)=\chi(x/\sqrt\beta)\,G\nabla f(x)\).
The scaled-coordinate Gibbs density is proportional
to \(\rho_\beta(x)=e^{-\beta H_0(x/\sqrt\beta)}
 \prod_e J(x_e/\sqrt\beta)\) with Haar Jacobian \(J\).
Define
\[
 \mathscr S_\beta f=\nabla_x\cdot V+
                    V\cdot\nabla_x\log\rho_\beta .
                                                        \tag{32}
\]
Integration of \(\nabla_x\cdot(\rho_\beta V)\) gives
\(\mathbb E_{\rm Wilson}\mathscr S_\beta f=0\).
The cutoff removes every log-chart boundary term.
The density derivative in (32) uses the full energy
and Haar Jacobian, so this is an exact finite-beta
identity for the stationary conditional Gibbs law.

Therefore the response estimator \(B_\beta-\mathscr S_\beta f\)
has the same Wilson expectation as \(B_\beta\).
No fitting to an observed mean or Gaussian substitution
in the expectation is needed. An additive Gaussian
approximation for the divergence term without its
actual Wilson density derivative would not give
that identity.

## 3. Implementation and fixed-graph variance rate

In quaternion exponential coordinates a directional
derivative at \(y\) can be obtained by differentiating
\((\cos |y|,\operatorname{sinc}(|y|)y)\).
Use the derivative on every directed free edge in
each plaquette product when evaluating the energy
term in (32). Equivalently evaluate the actual
right-invariant force and apply its exponential
Jacobian. The Haar derivative within the cutoff
is \(2(\cot r-1/r)y/r\), \(r=|y|\), with its smooth
limit at zero.

One can compute the divergence in (32) as
\[
 \chi\big[-\operatorname{tr}(GA)/2
     +(Bx)^T G(Bx)/2+\operatorname{tr}(GC)/2\big]
 +\nabla_x\chi\cdot G\nabla f.
\]
Both \(G\) and the two derivative matrices have useful
coarse momentum structure. The alternating source
makes \(B\) exchange two coarse characters while \(A\)
preserves each character. Inverting the ordinary
covariance requires only the real finite parity blocks.

For fixed finite graph and \(\beta\to\infty\), the
controlled observable converges in Wilson \(L^2\)
to \(b_G\) with error \(O(\beta^{-1/2})\).
In the good chart use the bounded fourth and higher
local derivatives to compare the scaled Gibbs force
with \(Dx\), the sampled response with \(B_G\), and
the Haar force with zero. All polynomial moments of
scaled coordinates needed in these products are
uniform by R487. On the complement of the fixed
cutoff neighborhood, the same exponential moment
bounds give an exponentially small contribution,
including the bounded force on the support of the
cutoff. Away from that support the Stein term
vanishes and the uncorrected response is bounded by
a fixed graph-dependent polynomial in beta.
Thus the controlled single-draw variance is
\(O(\beta^{-1})\) on each fixed graph. This statement
does not estimate the correlation time of a Markov
sampler or its finite-trajectory equilibrium error.

This construction modifies an estimator of a local
conditional-fiber Hessian, with no result on the
unconditioned physical transfer spectrum.
