# YM-R428c C7b. The sign changes persist for the true Wilson step

## Proposed theorem

Use the periodic SU(2) model of C7a at `33b3271d`
with even spatial side \(L\ge6\), temporal coupling
\(t>0\), \(x=I_2(t)/I_1(t)\) and \(\kappa=-\log x\).
Keep a fixed nonzero parameter \(\xi\) and vary t
with
\[
                s=\alpha(t)\xi,\qquad \alpha=(1-x^4)/8.
\]
Write \(\Delta_1,\ldots,\Delta_N\) for the first
\(N=3L^3\) true log energies relative to the true
vacuum, including physical multiplicities.
There is an absolute radius \(\xi_0>0\) such that
for \(0<|\xi|<\xi_0\) the following claims hold.
The bottom \(\Delta_1\) and the mean of these N
energies each return to the value \(4\kappa\)
**exactly once** over \(0<t<\infty\). Each is
strictly above it before its return, and strictly
below afterwards. The two returns obey
\[
 \begin{split}
        t_{m,L}(\xi)&=t_m+O(\xi^2),\\
        t_{a,L}(\xi)&=t_a+O(\xi^2),
 \end{split}
\]
uniformly in L, with \(t_m\) near 1.3063801
and \(t_a\) near 2.3647037 from C7a. In particular
they remain distinct. The top of this band stays
strictly above \(4\kappa\) for every t in the same
window. These statements use the entire physical
transfer with no spin cutoff. Neither a radius
for a simulation nor a numerical enclosure for a
nonzero-\(\xi\) return follows from the asymptotic
notation.

**Corollary on the isotropic line.** As \(s=t=\beta\)
decreases to zero, every energy of this first band
satisfies uniformly
\[
          \Delta_i=-4\log x+\beta^2/8+O(\beta^4).
\]
This is a strong-coupling statement. It recovers
the common second coefficient \(2x^2\) of the
classical glueball expansion, as quoted for the
two zero-momentum branches by
[Langelage, Münster and Philipsen, equation (29)](https://arxiv.org/abs/0805.1163).
The fixed-\(\xi\) assertion and this corollary
concern different paths.

## Labels and inputs

**Conjectured** pending source review. Use C7a's
scalar sign proof, the Wilson ratios and periodic
logarithm of K3a at `92d59987` and K3b at
`4ea6a8a2`, the K6 group calculation at `37670cf0`,
the positive majorants of K7 §1 at `23c9bae3`
and the first minimum of K8a at `482104f7`.
This note adds the end \(t\downarrow0\), where
normalizing a generator by \(\kappa\) would
collapse the free spectral separation in the
one-step difference. It also supplies a uniform
derivative near the two finite roots.

## Evidence

### 1. A uniform analytic chart down to small t

At real t and small complex \(\xi\), let
\(U_\xi\) be the period map of K3b in the
ground ratio, **modulo constants**, with the
Haar constant removed. At real coupling its
nonzero eigenvalues are precisely the nonvacuum
physical ratios as in K5 §4. Use phase
\(0\le\tau\le1\), not normalized time in this
section. Write
\[
             y'=-Ky+\mathcal D(\tau)Ky,\qquad
          k_\gamma\ge4\kappa\quad(\gamma\ne0).
\]
We claim a uniform bound on the rescaled step
\[
                 \|x^{-4} U_\xi\|_{\mathcal A}
                              \le e^{C|\xi|}.                    \tag{1}
\]
The norm on maps here is induced by K1's physical
Fourier sum norm on the quotient.

Use the positive lists of the logarithm in K7 §1
on the full periodic lattice. Define \(R(\tau)\)
as the sum of the electric norms of all individual
log terms at phase \(\tau\), multiplied at order n
by \(|\xi|^n\), divided by \(\kappa N\).
These lists are transitive. Thus the same value
is obtained on any one edge after division by
\(\kappa\). The majorant with coefficients
\(c_2=1,c_3=2,c_n=2^{n-3}\) for \(n\ge4\),
\(F(z)=\sum_{n\ge2} c_n z^n/n!\), gives
\(\sup_\tau R(\tau)\le R_*\) on a fixed disk,
where \(F'(R_*)<1/5\), for instance the disk of
K7b §1 at `f98936dc`. Moreover
\[
 \|\mathcal D(\tau)\|\le F'(R(\tau)),\qquad
 \int_0^1 R(\tau)d\tau\le
       \frac{|\xi|}{4\kappa}+\int_0^1 F(R(\tau))\,d\tau .
\]
For the second bound the leading term has budget
\(|\xi|e^{-4\kappa\tau}\). At a nonlinear merge,
the scalar periodic inverse on block \(\gamma\)
has positive kernel of integral \(1/k_\gamma\).
Multiply by \(k_\gamma\) and integrate over the
output phase before summing. This charges the
integral of the input norm, bounded at each phase
by the same one-edge multilinear sum as K7.
Absolute convergence permits this operation.
Thus \(\kappa\int R\le C|\xi|\) by absorption,
and \(\kappa\int_0^1\|\mathcal D(\tau)\|d\tau
\le C|\xi|\) since \(F'(z)/z\) is bounded
on the interval. The ratio Dini estimate now
gives \(\|U_\xi\|\le
\exp(-4\kappa+4\kappa\int\|\mathcal D\|)\).
This proves (1), including for complex spatial
perturbations.

At \(0<t\le1\) use \(S_\xi=x^{-4}U_\xi\).
The free diagonal on the N faces P is one.
On the rest of the quotient it is at most
\(x^2\le x(1)^2<1\). By Cauchy applied to (1),
\(\|S_\xi-S_0\|\le C|\xi|\) on a smaller disk,
with no factor diverging as \(t\downarrow0\).
Take a fixed circle about one excluding zero and
the rest of the diagonal. Its projection \(R_1\)
and frame \(J=R_1|_P(P R_1|_P)^{-1}\) are analytic
with uniform bounds. In particular the shifted
matrix
\[
                \mathcal E_L=P(-\log S_\xi)R_1 J
\]
uses only the logarithm on this circle, by the
restricted contour calculus. At real coupling it
has precisely the first-band shifts
\(\Delta_i-4\kappa\). This identification follows
from the free separation and the physical
correspondence and continuity, or the K7b
first-band separation. There are three states
per momentum as at zero coupling by translation
and continuation.

For fixed t the quotient frame is the projection
of the full first Riesz frame of K6 modulo
constants, since P kills constants and the
vacuum is a separate invariant line. Thus the
matrix coefficient is the K6 one in the same
coordinates, converted to unscaled log energies.
The center flip makes the whole matrix even in
\(\xi\) and acts by \(-1\) on P. We obtain
\[
      \mathcal E_L=
         \xi^2\alpha^2(a\mathbf1+bG)+O(\xi^4)                  \tag{2}
\]
in induced column norm, uniformly for \(0<t\le1\).
Here G is shared-link adjacency. The order-n
coefficients have the same linear-in-order
locality and stabilization as K8a. Multiplication
of the step by the scalar \(x^{-4}\) does not
add support. The quotient removes just the
constant block at each projection.

On each momentum the column estimate induces a
Euclidean matrix norm bound with an absolute
factor. The leading matrix in (2) is Hermitian.
Its extreme eigenvalues therefore bound all the
true shifts up to the norm error by the resolvent
test. To see also the matching with multiplicity,
use the union of disks about the three leading
eigenvalues of radii between twice and three
times the norm error. The Neumann test on the
outer boundaries holds throughout linear
interpolation to the exact matrix. Root counts
persist on each component, of diameter at most
eighteen times the error. This proves an ordered
\(O(\xi^4)\) bound across degeneracies. In
particular all shifts are positive in this
small-t range for sufficiently small nonzero
\(\xi\), since \(\alpha^2 m\) has a strictly
positive minimum also after extending to \(t=0\).
When \(s=t=\beta\), both x and w are \(O(\beta)\)
by their Bessel series. Thus
\(a=1/8+O(\beta^2),\ b=O(\beta^2)\) and
\(\xi=O(\beta)\), proving the corollary.

### 2. A joint analytic bound near a positive temporal coupling

For \(t\ge1\) use the K8a normalized matrix
\(B_L(\xi,t)\) on the full first group in
ground coordinates. Uniformly there,
\[
          B_L-4\mathbf1
        = \xi^2 \frac{\alpha(t)^2}{\kappa}
                      (a\mathbf1+bG)+O(\xi^4).                  \tag{3}
\]
To establish uniqueness of a crossing, a uniform
value estimate alone is insufficient. We show that
the remainder has the same order after one t
derivative on a neighborhood of any fixed
\(t_*>0\). Here \(t_*\) will be either root from
C7a. Use a small complex disk about this real t
and a possibly smaller disk in \(\xi\).

Put \(k_i=L_i(t_*)\) for reference electric
costs. One can choose the temporal disk so that
simultaneously for \(i\ge1\),
\[
    c k_i\le\Re L_i(t),\qquad |L_i(t)|\le C k_i,
              \qquad k_i\asymp i\log(i+1).                     \tag{4}
\]
Indeed factor
\[
 I_{i+1}(t)=\frac{(t/2)^{i+1}}{(i+1)!}
       \sum_{j\ge0}\frac{(t^2/4)^j}{j!(i+2)\cdots(i+j+1)} .
\]
The sum is \(1+O(1/i)\) uniformly on any bounded
complex disk, by the exponential series. This
ensures nonvanishing for all large i, away from
the zero of the factored power. Shrink around
the positive center for the remaining finitely
many orders including one. Take the logarithms
with real values at the center. Their derivatives
are \(O(i+1)\) by the factored form and Cauchy
on a slightly smaller disk. The factorial and
(4) at the center, or the K3a increment formulas,
give (4) throughout a common smaller disk.

For complex t define the one-edge a-linear
logarithm defect on polynomials by its algebraic
product identity. In the K3a convention it is
\[
 -\sum_{J\subseteq\{1,\ldots,a\}}(-1)^{a-|J|}
         \left(L_e(t)\prod_{j\in J} f_j\right)
                          \prod_{j\notin J} f_j ,
\]
where the multiplier on the empty product is
zero. If any input has label zero on e the
terms cancel in pairs. Otherwise for one block
per input the output label of a partial product
at e is at most \(m=\sum_j i_j\). By (4)
its electric multiplier costs at most
\(C m\log(m+1)\). The product norm estimate and
the \(2^a\) terms give an upper
\[
              C_1^a\prod_{j=1}^a
                              k_{i_j}\|f_j\|_{\mathcal A}.       \tag{5}
\]
In detail, take \(i_*=\max i_j\). Bound
\(m\log(m+1)\) by
\(a i_* (\log a+\log(i_*+1))\).
The maximal input pays \(i_*\log(i_*+1)\)
and each other cost is bounded below by a
positive constant. The remaining factors are
absorbed by increasing \(C_1\).
This coarse bound needs no positive jump
measure at complex t.

The periodic inverse on a block has kernel
\(e^{-v L_\gamma(t)}/(1-e^{-L_\gamma(t)})\)
on \(0\le v\le1\), of absolute integral at most
\(1/\Re L_\gamma(t)\le C/k_\gamma\).
Thus K3b's phase-norm argument with the fixed
real reference costs and (5) gives a scalar
majorant with linear term \(C|\xi|\) and
nonlinear terms bounded by
\(\sum_{a\ge2}C_2^a R^a/a!\). The linear term
uses \(s=\xi(1-e^{-4\kappa(t)})/8\) and the
bounded phase factors. The majorant converges
near zero and its differentiated drift is
\(O(|\xi|)\) relative to the reference costs.
Both facts follow by the analytic implicit
equation at zero, with the same transitive
per-link budgets as in K7 §1. All coefficients
are finite sums of analytic integrals, and
the majorants are independent of volume.

For the ratio evolution, integrate
\(k_\gamma |e^{-\tau L_\gamma(t)}|\) in future
time and use the same constant in (4).
The Volterra argument of K6 (8) gives joint
analyticity and a norm perturbation \(O(|\xi|)\)
of the one-step operator, uniformly in volume.
For precision on analyticity, the diagonal
free semigroup and its reference-cost time
integral have uniform bounds on a slightly
larger disk. The blockwise Cauchy bounds in
the supremum norm and integrated sum norm
give operator-valued analyticity there on
smaller disks. The Volterra series converges
geometrically in the integrated norm. Its
endpoint gives the desired bounded operators.

The free step is itself uniformly close to the
free one at \(t_*\) upon further shrinking the
disk. Its diagonal derivative is bounded by
\(C k_\gamma e^{-c k_\gamma}\).
Use contours about the free group at the
center, away from zero and the other eigenvalues,
and the local logarithm there, dividing by the
nonzero \(\kappa(t)\). This gives the jointly
analytic K6 frame and \(B_L\), with a uniform
bound. The formulas agree with (3) on the
real interval. Evenness and the two Cauchy
bounds now give the asserted \(O(\xi^4)\)
derivative of the remainder.

### 3. Classification along the stated path

By K8a the bottom at \(t\ge1\) is on the
zero-momentum constant-orientation line,
uniformly for small nonzero \(|\xi|\).
Cubic symmetry preserves that line. The mean
of the whole group is its trace divided by N.
Thus both divided functions
\[
  \frac{\Delta_1-4\kappa}{\kappa\xi^2},\qquad
  \frac{N^{-1}\sum_{i=1}^N\Delta_i-4\kappa}{\kappa\xi^2}
\]
are respectively \(\alpha^2 m/\kappa+O(\xi^2)\)
and \(\alpha^2 a/\kappa+O(\xi^2)\).
The error in their derivatives has the same
order near their respective zeros by §2.
The trace divided by dimension and the scalar
on the invariant line are bounded functionals
in the induced norm.

At each simple zero of its leading term, choose
a small closed interval where the derivative
stays strictly negative and bounded away from
zero, with opposite endpoint signs. Take the
two intervals disjoint. On the complement of
the corresponding interval in \(1\le t\le\infty\)
each leading term stays away from zero. This
uses the nonzero limits at infinity from K6
(3). The derivative bound ensures exactly one
true root in each interval, and the mean value
theorem gives the stated \(O(\xi^2)\) displacements.
Similarly the largest leading coefficient
\(\alpha^2 h/\kappa\) is bounded away from zero
on this compactified domain. Use the momentum
\((\pi,\pi,\pi)\), where all three leading
eigenvalues are that coefficient, to give a
strict positive shift somewhere in the band.
Together with §1 this proves the claims for
every \(t>0\). At \(\xi=0\) all shifts vanish
identically and uniqueness would be false.

## Independent checks and limits

A Sol paper review checked the finite-t analytic
continuation, the integrated drift and an alternate
argument with the three symmetric polynomials of
the scaled shifts. The direct rescaled contour in
§1 uses the stronger operator bound (1).
The same review supplied a short check on C7a's
polynomial P. Indeed
\[
 (1-x^2)(1-11x^2+8x^3)-P(x)
 =x^3(1-x)^2\left[18(2/3-x)^2+3x(1-x)^2(x+4)\right].
\]
The cubic factor \(1-11x^2+8x^3\) on the left
is negative on \([3/8,1]\) by its derivative
and endpoint values. This independently checks
the lower-edge sign beyond \(3/8\).

The C7a arithmetic does not test the joint analytic
radius or the remainder here. A source audit is
pending. The path at fixed \(\xi\) is anisotropic
at large t. Neither the persistence of these two
sign changes nor the strong-coupling corollary
settles the weak-coupling isotropic gap.
