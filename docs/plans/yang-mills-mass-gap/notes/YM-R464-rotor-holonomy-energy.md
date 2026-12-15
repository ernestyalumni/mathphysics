# YM-R464. Rotor magnetic vacuum ordering and large-u coefficient

Fix the spatial periodic rectangle with sides at least two.
Normalize the rotor as
\[
 H_m(u)=-\tfrac12\Delta_{SU(2)^{E}}-u\sum_P\eta_P\tau(U_P),
\]
on site-gauge-invariant states, with each SU(2) factor the unit
three-sphere and with the canonical spatial magnetic background
m. Write \(E_m(u)\) for its ground energy. In the Wilson parameter
convention of R456, one has
\[
 E_m(u)=\lim_{t\to\infty}-t\log\lambda_m(u/t,t).               \tag{1}
\]
Thus \(E_m(u)\ge E_{m'}(u)\) at \(u>0\) for each deletion
of incident bits as in R463. For the ordinary comparison and
nonzero m, equality can occur only at isolated positive u, and
the difference is positive at sufficiently large u on each
fixed rectangle.

For a three-vector of phases \(\theta\) define
\[
 S(\theta)=\sum_{0\le k_j<L_j}
     \sqrt{\sum_{j=1}^3 \left(2-2\cos((2\pi k_j+\theta_j)/L_j)\right)} .
\]
Let \(\theta^{(1)},\theta^{(2)},\theta^{(3)}\) denote the
three simultaneous adjoint holonomy phases of a projectively
flat minimum in background m, one vector for each color. As
\(u\to\infty\) with the rectangle fixed,
\[
 E_m(u)-E_0(u) = \sqrt u\,
     \sum_{a=1}^3 [S(\theta^{(a)})-S(0)] + o(\sqrt u).         \tag{2}
\]
All three summands are strictly positive for nonzero m.
This describes the background vacuum difference. The low
neutral excitations above the ordinary ground state need a
separate analysis.

## Time-step limit and analyticity

For fixed t set \(D_t\) to the product electric convolution
with eigenvalues \(a_n(t)=I_{n+1}(t)/I_1(t)\) on a single link.
On finitely supported Peter–Weyl modes \(t(1-D_t)\) converges
to \(-\Delta/2\) by the fixed-order large-argument expansion
(NIST DLMF §10.40). At fixed t, \(0<a_{n+1}(t)<a_n(t)\).
The integral representation of \(I_\nu\) and integration by
parts give \(I_{\nu+1}/I_\nu\) as the mean of x under the density
proportional to \(e^{tx}(1-x^2)^{\nu-1/2}\) on \([-1,1]\).
On modes with some link label at least J, the free term is at
least \(t(1-a_J(t))\), tending to \(J(J+2)/2\).

With \(M_m=\sum_P\eta_P\tau(U_P)\), the operator
\(t(1-\sqrt{D_t}e^{uM_m/t}\sqrt{D_t})\) equals the free term
minus a uniformly bounded strongly convergent perturbation
tending to \(uM_m\). The variational upper bound uses a finite
Peter–Weyl core. Normalized bottom eigenvectors have bounded
electric form expectations. The high-label bound makes them
precompact by finite-dimensional exhaustion. On a convergent
subsequence, the lower bound follows by restricting the free
energy to any finite cutoff before passing to the limit and
then removing the cutoff. The perturbation converges in its
quadratic form by strong bounded convergence and convergence of
the vectors. The bottom eigenvalues therefore converge as in
(1), since \(-t\log\lambda=t(1-\lambda)+o(1)\) for the
resulting top eigenvalues. The physical projection commutes
with all the factors.

The rotor has compact resolvent and a strictly positive full
ground state. Positivity improvement implies uniqueness and hence
gauge invariance. At each real u this is a simple isolated analytic
eigenbranch of a bounded perturbation in u. Nonnegativity of
\(E_m-E_0\) on \((0,\infty)\) follows from (1) and R463.
Equation (2) ensures a nonzero analytic difference. Every positive
zero is isolated and has even order. On cubic lattices R456 gives
strict positivity also at sufficiently small positive u.

## Harmonic leading term at the minima

Put \(V_m=\sum_P(1-\eta_P\tau(U_P))\) and \(h=u^{-1/2}\).
Shift by the common classical minimum and divide by u to obtain
\(-h^2\Delta/2+V_m\). For a nonnegative smooth potential V on a
compact Riemannian manifold, the bottom energy divided by h tends
to the minimum of \(\frac12\operatorname{tr}\sqrt{\operatorname{Hess}V}\)
over the zero set. A local proof covers degenerate minima.
Near a minimum split tangent coordinates into the positive Hessian
block y and its kernel z. In a small fixed chart the y-Hessian
dominates the positive block minus any prescribed small tolerance.
The implicit function theorem makes the local minimum in y a
smooth function of z, and its potential is nonnegative. Taylor
expansion about that local minimum gives the harmonic lower bound
in y for every fixed z. In a sufficiently small chart the kinetic
metric dominates a factor near one times the Euclidean metric.
Conjugating the volume density produces an O(h²) error. Use a finite
IMS cover of the compact zero set and the strictly positive
potential on its complement. For the upper bound take a
localized Gaussian with width \(h^{1/2}\) in y and a bump with
width \(h^\rho\) in z, \(1/3<\rho<1/2\). The cubic Taylor
error and the kinetic energy in z are o(h). This takes each
small neighborhood fixed before sending h to zero.

Flat minima exist. Put constant quaternions q_j on seam links
in direction j and identity elsewhere, with commutators
\([q_i,q_j]=(-1)^{m_{ij}}\). Choose a pair with a nonzero bit
as two orthogonal imaginary units. The last holonomy can be
chosen as their product with the two exponents selected by
the remaining commutation signs. At any flat minimum the
fundamental holonomies obey the same relation, from transport
around the coordinate planes. Its adjoint connection is flat.
In orthonormal quaternion tangents the Hessian is
\((d_1^{\rm Ad})^*d_1^{\rm Ad}\), since the half trace at a
signed identity face loses one half of the squared covariant
plaquette variation. In twisted Fourier variables the curl
wedges with the vector \(e^{iq_j}-1\), with
\(q_j=(2\pi k_j+\theta_j)/L_j\). For a nonzero vector it
has two nonzero singular values equal to
\(\sqrt{\sum_j|e^{iq_j}-1|^2}\) and one zero value.
The zero vector contributes no frequency. The trace over
the complexification equals the real tangent trace.
Gauge directions only supply zero frequencies. The full and
physical ground energies coincide by uniqueness.

With m=0 the fundamental holonomies commute and the adjoint
phases are \(0,\theta,-\theta\). When m is nonzero an
anticommuting pair has adjoint half-turns about orthogonal
axes. Each common eigenline gets a negative sign from at
least one of those half-turns. The remaining commutation signs
determine the third adjoint holonomy in that basis, so the
three phase vectors are the same up to relabeling at every
minimum.

## Positivity of the phase cost

Use the heat integral for the square root. The one-dimensional
heat sum has the exact representation
\[
 \sum_{k=0}^{L-1}e^{-2s+2s\cos((2\pi k+\theta)/L)}
   = L e^{-2s}\sum_{n\in\mathbb Z}I_{nL}(2s)e^{in\theta}.
\]
For s>0 it is strictly largest at phase zero modulo \(2\pi\),
as all the Bessel coefficients are positive. The
three-dimensional heat sum factors. Subtracting heat sums in
the square-root integral yields \(S(\theta)>S(0)\) at every
nontrivial phase. The ungauged harmonic minimum in the
untwisted case is attained at central holonomies. The twisted
harmonic cost is strictly bigger and gives (2). The time-step
and harmonic estimates use fixed spatial extents. Their
errors need separate control in a joint continuum limit.

Classical finite-volume comparisons include Hansson, van Baal
and Zahed, *Chromomagnetic Energy of SU(2) Gauge Fields on the
Torus*, Nucl. Phys. B 289 (1987), 628–644, and González-Arroyo
and Korthals Altes, *The Spectrum of Yang-Mills Theory in a
Small Twisted Box*, Nucl. Phys. B 311 (1988), 433. Daniel and
collaborators, Phys. Lett. B 251 (1990), 559, compare the small
twisted box spectrum on the lattice. These are sources for the
physical setting and twisted modes. Whether (2) is explicitly
stated there remains a source-check item. No priority claim
is made here.
