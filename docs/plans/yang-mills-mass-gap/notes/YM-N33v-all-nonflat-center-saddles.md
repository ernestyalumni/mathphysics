# YM-N33v. Every nonflat center field is a global SU(2) saddle on the open unit four-cube

## Result

The strict global saddle mechanism of N33t extends to
**every** center link configuration on the open unit
four-cube with at least one negative plaquette, including
any discrete low-temperature local minimum on that
geometry. In the ordinary SU(2) Lie algebra norm used
in N33t, the smallest physical Hessian eigenvalue in
each color is at most \(-170/77\) for the dimensionless
plaquette cost. Such a center field can escape to a
strictly lower cost by finite legal single-link updates
with arbitrarily small excess energy above its starting
cost. This does not classify noncentral stationary fields
or establish an escape path all the way to vacuum.

This is a finite paper argument, independently checkable
using the positive Hessian spectrum in N33t. No numerical
test or physical mass-gap inference.

## 1. Projection onto exact two-cochains

Let \(d_1\) be the ordinary curl from positive-edge to
oriented elementary-plaquette cochains on the open unit
four-cube, with unit Euclidean cell weights. Define
\(P=d_1d_1^\dagger\), the orthogonal projection onto the
space of exact plaquette cochains, where the dagger is
the Moore--Penrose inverse. Its rank is 17, the
nonconstant physical linear 1-form dimension in
N33t. The hypercube has 24 plaquettes. Axis permutations
and coordinate reflections act transitively on the
unoriented plaquettes, and on oriented cochains their
action is by signed permutation, intertwining \(d_1\)
with the corresponding edge transformation. Thus
\(P_{pp}\) is the same for every plaquette. Since
\(\operatorname{Tr}P=17\),
\[
                         P_{pp}=17/24 .                        \tag{1}
\]

At any center link field \(z_e=\pm1\), centrality gives
the exact linearized Hessian formula of N33t with the
actual plaquette signs:
\[
       H_z=d_1^* W_z d_1,\quad W_z=\operatorname{diag}(z_p).
\]
This acts identically on the three colors and kills
linearized vertex-gauge directions. It does not
require uniform face orientation signs. Let \(p\) be
any negative plaquette and choose the physical
one-color test vector \(A=d_1^\dagger e_p\), where
\(e_p\) is the unit plaquette coordinate. Its curl is
\(g=P e_p\), so
\[
 \|g\|^2=P_{pp}=17/24,\quad g_p=P_{pp}=17/24,\qquad
 \langle A,H_z A\rangle
   =\|g\|^2-2\sum_{q:z_q=-1}|g_q|^2
   \le 17/24-2(17/24)^2=-85/288 .
\]
Other negative plaquettes can only decrease this
quadratic test value.

The norm of \(A\) is also constant when \(p\) is
varied, by the same symmetries and pseudoinverse
invariance. Sum its squared norm over plaquettes:
\[
 \sum_p\|d_1^\dagger e_p\|^2
   =\operatorname{Tr}[(d_1^*d_1)^{-1}|_{\rm phys}]
   =6/4+8/6+3/8=77/24 .
\]
The final equality is the positive vacuum spectrum
independently diagonalized in N33t. Dividing by
24 gives \(\|A\|^2=77/576\). The Rayleigh bound is
therefore
\[
                  \lambda_{\min}(H_z|_{\rm phys})
                   \le -170/77 .                              \tag{2}
\]
In particular this is a genuine negative direction
after removing linearized gauge variations, with
three independent copies in the color coordinates.
Equation (2) refers to the quotient by the linear
vertex-gradient space; it does not require a
smooth nonlinear quotient at the central stabilizer.

## 2. Continuous local escape in the actual update geometry

Use a fixed unit imaginary quaternion \(X\) to
realize the above one-color vector \(A\) in the
link Lie algebras. The continuous path
\(U_e(t)=z_e\exp(t A_e X)\) has energy
\[
 E(U(t))=E(z)+\tfrac12 t^2\langle A,H_z A\rangle+O(t^3).
\]
Consequently for a sufficiently small positive
\(t_0\), every path point at \(0<t\le t_0\) has
strictly smaller energy than the starting point.
The endpoint has a fixed positive energy drop.

For any positive excess tolerance \(\eta\),
partition \([0,t_0]\) into sufficiently short
steps and, at each step, update the finitely
many individual links one at a time to their
values at the next mesh point of this path.
All these individual changes are choices in
the existing outgoing-link vertex updates.
The intermediate configurations are uniformly
close to the continuous path as the time
partition is refined. Uniform continuity of
the finite Wilson action on its compact
configuration space then bounds the energy
at every intermediate step by \(E(z)+\eta\).
The endpoint is unchanged, of lower energy.
Hence the infimum of the maximum energy
excess, over finite legal block paths from
the center field to a specified lower-energy
neighbor, is zero.

The discrete Z2 barrier calculation of N32d
retains its own scope and may yield a genuine
positive exponent there. Its nonflat center
minima cannot be imported as continuous SU(2)
local energy traps on this cube. The zero
local escape barrier here does not rule out
noncentral minima or establish a uniform
heat-bath gap.

## 3. Dimension and boundary scope

On the open unit \(d\)-cube all plaquettes
are still equivalent under cube symmetries.
The rank of \(d_1\) is
\((d-2)2^{d-1}+1\) and there are
\(\binom d2 2^{d-2}\) plaquettes. Thus their common
projection diagonal is
\[
        P_{pp}=\frac{4(d-2)+2^{3-d}}{d(d-1)} .
\]
It exceeds \(1/2\) for \(d=2,3,4,5,6\),
giving the same strict-saddle conclusion
for every nonflat center field there by
the sign-curl test. At \(d\ge7\) this
particular one-plaquette estimate no longer
suffices. The finite bound also uses the
open unit-cube symmetry and leverage
ratio: on a periodic four-dimensional
torus the exact-curl projector has
diagonal \((V-1)/(2V)<1/2\) for \(V\)
vertices, since the four constant
harmonic 1-forms are omitted in addition
to gradients. Thus (1) cannot simply
be transferred to a periodic or continuum
regulator.

No new measurement is included. The
result only concerns the specified finite
ordinary Wilson energy landscape.
