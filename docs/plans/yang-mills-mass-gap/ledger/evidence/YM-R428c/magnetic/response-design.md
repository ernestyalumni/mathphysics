# YM-R428c C3D. Exact quadratic magnetic response on the periodic spatial two-cube

## Measurement definition

Use C2 at 4ac059ee, K=5 (91 single-link states), Q=10^45,
S=10^22. Keep every physical positive bond, including the two
distinct bonds on each simple edge. For t=.545 use q=2,4.
For t=2.3898 use q=2,4,6,8,12. For t=4 use q=8,16. Use the
archived H floors h_i and tails from both readers. Keep every
electric-flux sector f. Freeze C3R separately for the nonzero
magnetic continuation. No large Cartesian Wilson box or
continuum inference is part of this measurement.

Let D be the normalized product convolution on the Gauss space.
Let X_P be the fundamental trace around one elementary plaquette,
M=sum_P X_P/2 over 24 spatial plaquettes, and
  Z_qf(s) = Tr_f[(D exp(s M))^q].
The second derivative at zero equals q/4 times the sum over faces
and separations d=0 through q-1 of
  G(P,q,d,f)=Tr_f(X_P D^d X_P D^(q-d)).
The first derivative and cross-face terms vanish by independent
spatial bond signs. Work at 0<=d<=q/2 and use reflection, counting
both interior separations. All 8 translates in one plane agree at
fixed flux. Compute the xy plane at origin on the lower square.
For the other two orientations permute the flux bits, without
equating different orientations within a nonneutral sector.
With G denoting this xy calculation and f^(a) cyclic permutations,
the coefficient of s^2 in Z_qf(s) is
  C_qf = q sum_{a=0..2} sum_{d=0..q/2} c_d G(q,d,f^(a)),
where c_d=1 at both ends and 2 otherwise.

## Spin contraction

Use base (longer propagation) labels 0<=i<=K. On 20 spectator
bonds the integer weight is w_i=floor(S(h_i/Q)^q). On the four
active bonds the new label is i'=i+e, e=-1,+1 with i'>=0,
including K+1 at the top. In particular keep K+1 at d=0.
Use w_ie=floor(S (h_i/Q)^(q-d) (h_i'/Q)^d).
Put d_i=i+1, c_i=i(i+2), b=4 lcm_{i,e}(d_i d_i').
The integer active weight is b w_ie/(4 d_i d_i').
At a vertex where adjacent active labels i,l have shifts e,g
and their four spectator representations couple to twice-spin a,
multiply the spectator multiplicity by N_il^a times
  U=2(d_i+e)(d_l+g)-e g(c_a-c_i-c_l).
Here N is the usual Clebsch-Gordan indicator. U is zero on
forbidden outgoing channels. Prove the formula including all
dimension and orientation factors before relying on the reduction.
At the other four vertices use ordinary invariant multiplicity.
Normalize by S^24 b^4. In the identity control d=-1 make i'=i,
use w_i alone, U=1, b=1 and the same unfused lower geometry.
The control must equal the C2 integer numerator in each sector.

Sign the spectator parallel link, never the active bond, for an
in-plane twist and the positive z bond starting at z=1 for a z
twist. Keep all eight signs and all eight sectors. Use modular
contraction on the desktop GPU and repeat on the laptop GPU if
available. Use distinct primes below 2^25 with 34 dividing p-1
and a product above 4 (91 S)^24 b^4. This bounds all nonnegative
sector numerators by the rank estimate and ||X_P||^2<=4.
Require check of coefficient divisibility, overflow, residue range
and exact integer reconstruction at each twist after sector inversion.

An independent finite-field quadrature of the site characters must
check the contractions at at least two primes per case including
every separation and the identity control. Use 16 nodes, enough for
degree 30. Separately compare the local coefficients against
explicit coupling of symmetric polynomial states. Use a blind reader
from a second model family to reduce every CRT integer and recompute
the error decisions. No data supplied before the code is frozen.

## Full-spin and rounding bounds

Use the individual C2 K=5 electric lower B_f and upper
B_f+Zup-sum B_f, with Zup=C2's total upper, without replacing
a flux by a Hamming-weight total. For G each finite value is a
lower. Put m=q-d, r_i=(h_i+1)/Q clipped at one, eps=1/S+q/Q,
D_K=91, A the H upper on sum_{i>K} d_i² a_i(t). Use
  e=A r_(K+1)^(q-1)+(D_K-1)eps
  g=A r_(K+1)^(m-1) r_K^d
  B=sum_{i=0..K} d_i² r_i^m r_max(i-1,0)^d + g.
The additive upper for lost G, also valid after summing all
sectors in a fixed plane, is
  Y=4 Zup [4(g+D_K eps) B^3+20 e B^4].
Prove it using a sum over initial labels, the squared trace
multiplier norm, and deletion of the marked electric bonds.
Apply the additive estimate once for the total and separately
for each sector. Also cap the true G by four times its sector
electric trace. Do not sum eight error bars to get the total.
Use an all-sector row f=8 for the total.

## Decisions

Compute all nine rows of each trace and its coefficient.
At all five available doubling pairs also compute the coefficient of s² in the full cost
  2 C_q/Z_q(0) - C_(2q)/Z_(2q)(0).
Report lower and upper endpoints to 10^-20 outward using exact
rational comparisons. Check the sign before rounding. Test these
predictions without retuning the lattice, d weights or K.

1. The s² coefficient for q=6 at t=2.3898 lies strictly between
   18 and 24 after division by its zero-field trace.
2. At that point the total coefficient interval has width <10^-6.
3. Its zero-separation contribution accounts for more than 80%
   of the full coefficient and less than 99%.
4. The full cost coefficient there is nonzero with a decided sign.
5. At t=.545 and q=2 the normalized trace coefficient exceeds 6.
6. One-link flux in the plane and transverse to the plane have
   different d=1 responses at t=2.3898, q=6. Demand disjoint
   enclosures for f=1 and f=4.

Reject a missing K+1 channel in the local test, a changed orientation,
a lost separation, a changed seam and corrupted arithmetic. Report
any discrepancy. All tests and readers are frozen before the runs.
Use one nice 15 core per machine and less than 2 GiB host and GPU
allocation each. Limit GPU work to 30 minutes per machine and
the independent CPU verification to 45 minutes per machine.
