# YM-R468. Parity separation in the quartic Yang–Mills zero-mode operator

Use \(Q_N\) from R466 and scale to \(N=1\). Write
\(X=(y_1,y_2,y_3)\) and \(G=X^TX\). The simultaneous
color-rotation-invariant subspace splits under \(X\mapsto-X\).
Let \(\nu_{\rm odd,0}\) be its lowest odd level. Then
\[
 \nu_0\le\frac{27}4,\qquad
 \nu_{\rm even,1}\le\frac{41}4,\qquad
 9(81/32)^{1/3}\le \nu_{\rm odd,0}\le\frac{567}{40}.
                                                               \tag{1}
\]
In particular the first gauge-invariant excitation is even, and
its distance below the odd sector is at least two in these
units. The bounds scale by \(N^{-1/3}\) as in R466.
This identifies one symmetry of the first zero-mode excitation.
Its spatial angular momentum and precise energy may require
further information.

## 1. Determinant and the dimension shift

For \(X\in\mathbb R^{d\times3}\), let
\[
 Q^{[d]}=-\tfrac12\Delta_X+
     2\sum_{i<j}(G_{ii}G_{jj}-G_{ij}^2).
\]
An odd SO(3)-invariant polynomial in d=3 is the determinant
times an O(3)-invariant polynomial in G. The O(d)-invariant
polynomials in either d=3 or d=5 are polynomials in G.
These are the orthogonal and special orthogonal first
fundamental theorems, see Weyl's invariant theorem and the
standard diagonal-action formulation in Mendes–Radeschi,
arXiv:2012.07914.

At full rank the pushforward of dX to G has density
proportional to \(\det(G)^{(d-4)/2}\) on positive definite
3 × 3 matrices. This is the rectangular real Gram Jacobian:
use a positive-diagonal triangular QR factorization, whose
X Jacobian is \(\prod_i R_{ii}^{d-i}\), and
\(G=R^TR\), with Jacobian \(2^3\prod_i R_{ii}^{4-i}\).
Thus multiplication by \(\det X\) in d=3, with constant
normalization of the two quotient measures, is a unitary
map from O(5)-invariant functions of G in d=5 to the
odd invariant functions in d=3.

In symmetric gradient convention use
\(df=\operatorname{tr}(D_G f\,dG)\). The radial
Laplacian on functions of G has an order-two part independent
of d, and its order-one term is \(2d\operatorname{tr}D_G f\).
The chain rule gives this dependence since the second
derivatives of the Gram entries contribute \(2d\) on each
diagonal and zero off the diagonal. On invertible 3 × 3 X,
\(\nabla_X f(G)=2X D_G f\),
\(\nabla_X\det X=\det X\,X^{-T}\), and
\(\Delta_X\det X=0\). Hence
\[
 \Delta_{3}(\det X\, f(G))
        =\det X\,[\Delta_{3} f(G)+
                     4\operatorname{tr}D_G f]
        =\det X\,\Delta_{5}f(G).                         \tag{2}
\]
The potential is the same function of G on both sides.
The identity extends to the self-adjoint operators by
form closure on invariant polynomial-Gaussian functions.
Finite Hermite sums approximate Schwartz functions in
Schwartz norms. Averaging over the compact groups and
projecting onto a parity preserve the finite Hermite spaces.
The invariant theorem and the common Gaussian factor
therefore give matched form cores, including at rank-deficient
matrices. This yields unitary equivalence of odd d=3 and
O(5)-invariant d=5 sectors.

## 2. Odd lower bound from a linear radial oscillator comparison

For d=5, allocate \(-\Delta_{y_j}/4\) in each column to
the potential pair with its cyclic predecessor. At fixed
predecessor, the resulting four-dimensional transverse
oscillator has bottom \(2\sqrt2|y_i|\). This gives the
operator lower bound
\[
          Q^{[5]}\ge\sum_{i=1}^3
                    (-\Delta_{y_i}/4+2\sqrt2 |y_i|).
\]
For the five-dimensional operator \(-\Delta+r\), the
radial form on the half-line after the radial density
transform is \(-\partial_r^2+2/r^2+r\). Higher angular
momenta add nonnegative terms. The positive function
\(\phi=r^2\exp(-b r^{3/2})\) gives by the ground-transform
quadratic inequality the lower bound
\[
 \inf_{r>0}\left[(1-9b^2/4)r+(27b/4)r^{-1/2}\right].
\]
Take \(b=\sqrt2/3\). The infimum is
\(3(81/64)^{1/3}\). Scaling the kinetic and linear coefficients
back multiplies a one-column energy by \(2^{1/3}\).
Summing the three column bounds gives \(9(81/32)^{1/3}\).
The inequality can be checked on smooth compact radial
functions away from zero and extended by the form core.

## 3. Even comparisons and odd upper bound

Use \(\varphi_\alpha=\exp[-\alpha\operatorname{tr}G/2]\)
and \((G_{11}-G_{22})\varphi_\alpha\) in d=3. They lie
in distinct spatial rotation representations, scalar and
traceless symmetric rank two. Their mutual Hamiltonian
and inner-product matrix entries vanish. Gaussian moments
give respective Rayleigh quotients
\[
       \frac{9\alpha}4+\frac9{\alpha^2},\qquad
       \frac{13\alpha}4+\frac{15}{\alpha^2}.
\]
With \(\alpha=2\), their two-dimensional even Ritz
compression gives the first two upper bounds in (1).
In d=5 the invariant Gaussian has energy
\(15\alpha/4+30/\alpha^2\). Take \(\alpha=5/2\)
and use (2) for the odd upper bound. Finally
\(9(81/32)^{1/3}>49/4\), by cubing positive sides,
so the two symmetry windows are strictly separated as
claimed.

This is an analysis of the finite-dimensional quartic
zero-mode Hamiltonian. Its use for the compact rotor
requires the weak-coupling spectral identification and
the corresponding parity covariance. Its use for a
shrinking spatial mesh requires a separate argument.
## 4. Exact Gaussian matrix check

The test in R468a ran two frozen programs. The desktop program at
source pin `611adf2a` recursed on invariant Gram moments. The Mac
program at source pin `98a0b859`, authored independently by Kimi,
expanded polynomials and derivatives in Cartesian coordinates.
Each emitted 330 reduced rational rows. Both exited successfully and
their output bytes agreed, with SHA-256
`79c965aa52defebfb200dd0c2d09a0fc7e485734413957b330e5f87030f6e01b`.
The reader checks the determinant normalization
(3/(4\alpha^3)), the three one-vector energy quotients in section 3,
and the vanishing scalar-to-traceless cross entries. The ten test
polynomials include one linear dependence. Matrix evaluation checks
the tested polynomial forms. The self-adjoint identification and
odd lower bound are separate analytic steps awaiting source review.
