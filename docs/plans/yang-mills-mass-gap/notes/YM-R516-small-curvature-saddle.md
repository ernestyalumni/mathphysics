# YM-R516. A uniform constrained saddle at small coarse curvature

Fix the exact straight factor-two coarse field \(W\) in
the SU(2) Wilson fiber on a periodic fine torus with
even extents at least four. Suppose the coarse
plaquette angles are at most \(\varepsilon\), for
sufficiently small dimension-dependent \(\varepsilon\).
There is a unique constrained minimizer \(U^*(W)\),
within \(O(\varepsilon)\) in sup distance of the
covariant reference lift of R507. The energy excess
from that minimizer is bounded above and below by
the sum of squared free-link displacements, with
constants independent of the number of links and of
coarse winding holonomies.

## 1. Existence and covariance of the stationary branch

Use the R507 lift \(U^\circ(W)\), whose reference
fine plaquettes are identity or a coarse plaquette.
Its free-gradient in unscaled log coordinates has
sup norm at most \(C_d\varepsilon\). For each incident
plaquette, a derivative pairs an imaginary quaternion
with a reference word of angle at most \(\varepsilon\).
The free Hessian \(D^\circ\) there has a uniform
positive lower bound and finite range by R507, and
a uniform norm upper bound by bounded incidence.
A Neumann series as in R483b therefore gives an
exponentially decaying inverse with uniformly bounded
absolute row and column sums. Use left logarithms
at \(U^\circ\).

The map \(y\mapsto y-(D^\circ)^{-1}\nabla H_W(e^y U^\circ)\)
maps a sup ball of radius \(C\varepsilon\) into itself
and has Lipschitz norm at most one half there. The
difference of the Hessians from \(D^\circ\) has
block row sums at most \(C_d\|y\|_\infty\), and the
gradient bound controls the center. Thus it has
exactly one zero of the gradient in the ball.
Its displacement and every fine plaquette angle at
the solution are \(O(\varepsilon)\).
By covariance of the reference, the stationary
branch transports under each coarse gauge. The
stationary Hessian is uniformly positive and its
inverse satisfies the same local bound. Along an
admissible local coarse deformation a derivative of
the minimizer solves that local Hessian equation with
a finite-range source near the changed coarse edges.
The moving \(U^\circ(W)\) frame adds only a finite-range
term to the coordinate derivative. This gives
exponentially localized first classical responses.

## 2. Nonlinear relative curvature comparison

For any two fields \(U,V\) in the same prescribed
fiber, assume all fine plaquettes of \(V\) have angle
at most \(\epsilon_1\), where \(\epsilon_1\) is small
and uniform. For the positive free link \(e\) use the
same fixed-path quotient as R507,
\[
            U_e(U_e^\circ)^{-1}
         = \prod_j B_j(U)P_j(U)^{\pm1}B_j(U)^{-1}.       \tag{1}
\]
The right side has a bounded number of factors with
bounded path lengths. The comparison for \(V\) has
the same prescribed denominator \(U_e^\circ\).
The distance between the left sides is exactly
\(\operatorname{dist}(U_e,V_e)\).
For each factor, first change \(P_j(U)\) to \(P_j(V)\)
while holding its conjugator fixed. This costs
\(\operatorname{dist}(P_j(U),P_j(V))\), also for
inverted plaquettes. Then change the conjugator.
For a unit quaternion \(P\) of angle at most \(\epsilon_1\),
\[
 \operatorname{dist}(CPC^{-1},DPD^{-1})
             \le C_d\epsilon_1\,\operatorname{dist}(C,D).
\]
Use the chordal formula, write \(P=1+(P-1)\), and
apply the product triangle inequality to the \(P-1\)
term, then the uniform equivalence of chordal and
sphere distances. The conjugator distance is bounded
by the displacements along the common path, with
fixed links contributing zero. The seam convention
and bounded overlaps are those of R507. The product
triangle inequality, finite lengths, and an \(\ell^2\)
sum over \(e\) consequently give
\[
 \left(\sum_e\operatorname{dist}(U_e,V_e)^2\right)^{1/2}
 \le C_d\left(\sum_p\operatorname{dist}(P_p(U),P_p(V))^2\right)^{1/2}
    +C_d\epsilon_1
       \left(\sum_e\operatorname{dist}(U_e,V_e)^2\right)^{1/2}.
\]
The link sums are over free links. Absorb the last term
and apply the angle-square estimate to conclude
\[
 \sum_p[1-\tau(P_p(U)P_p(V)^{-1})]
                 \ge c_d\sum_e\operatorname{dist}(U_e,V_e)^2. \tag{2}
\]
This is global in \(U\); only comparator plaquettes
must have small curvature.

## 3. Global energy excess at the stationary field

Take \(V=U^*(W)\) and write \(U_e=e^{y_e}V_e\)
with each \(|y_e|\le\pi\). Put \(P_p(y)=P_p(U)\)
and \(P_{p,0}=P_p(V)\). The difference between the
actual energy excess and the relative cost of (2) is
\[
  E(y)=\sum_p \tau\bigl((P_p(y)-P_{p,0})
                                 (P_{p,0}^{-1}-1)\bigr).
\]
It vanishes at zero. Its first derivative vanishes
there because the actual energy is stationary and
the relative cost has zero derivative at its
identity reference. On the full product principal balls
its Hessian has absolute block row and column sums at
most \(C_d\varepsilon\): the factor \(P_{p,0}^{-1}-1\)
is \(O_d(\varepsilon)\) and the plaquette derivatives
are uniformly bounded. Taylor integration along
\(t y\) gives \(|E(y)|\le C_d\varepsilon\sum_e|y_e|^2\).
Use (2) and further shrink the curvature threshold.
It follows that
\[
 c'_d\sum_e|y_e|^2
 \le H_W(e^y V)-H_W(V)
 \le C'_d\sum_e|y_e|^2.                                \tag{3}
\]
The upper bound follows from the uniform full Hessian
bound and stationarity. The ambiguity at the log cut
leaves the energy statements valid by continuity.
The lower bound proves global uniqueness of the
stationary branch as the constrained minimizer.

The minimized classical action is comparable to the
coarse Wilson action. The upper trial \(U^\circ\) has
energy \(2^{d-2}\sum_{P}(1-\tau(W_P))\) by its crossing
plaquettes. The lower bound follows for every fine
field with those coarse values from the four
transported plaquettes in each coarse square, the
angle-square inequality and bounded incidence of those
templates. This is a one-step classical comparison.
Equation (3) does not compare the normalized
fixed-background partition factors in arbitrarily
large volumes. Conditional tails, multiscale
stability of the induced action and the physical
infrared estimate still require additional inputs.

For the general background-field method see
[Bałaban's variational problem](https://doi.org/10.1007/BF01229381)
and the straight-path fiber in the
[October constructive study, §12.2](https://hexagonmath.org/pdf/2610.00341v5#page=81).
The proof here concerns this direct copied lift and
the global relative plaquette comparison for one
straight-path step.

## Relation to published work

[One Cube Estimate, v7](https://hexagonmath.org/2610.00341v7), Theorem 347 and Proposition 348, gives global chordal and classical action comparisons on the straight-path fiber, including the flat case with unrestricted holonomy. The estimate here is a relative excess around the stationary fine field at small nonzero coarse curvature. R517 compares the hypotheses in detail.
