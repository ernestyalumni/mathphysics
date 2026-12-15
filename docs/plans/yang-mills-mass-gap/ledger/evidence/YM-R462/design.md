# YM-R462. Primitive Wilson trace error and Walsh calibration

Use R454's sealed 160 exact rows, SHA-256
`01ed3a83ea8822024bb861afc69ee0086f37269c17689c994406c908ea1049fb`.
Transform by the unnormalized Walsh matrix to synthetic primitive
twist traces at periods one through four. Treat period eight
only as a held target, not a witness input. Scale all moments by
the nominal ungrouped first trace to the corresponding power.
Keep cases A B C Z, eps 0,1/10000,1/1000,1/100,1/20, tags
0 (ordinary), 1..7 (single cut), 8 (full), in that loop order.
Primitive nonnegative central weights have intervals
[trace/(1+eps),trace*(1+eps)]. Do not substitute the R459
independent sector intervals for this primitive error model.

Build the R459 Gaussian lower and Lobatto upper polynomials
from the exact central grouped data as in R459. For the
Lobatto support use the upper group fourth moment from the
primitive Walsh envelope, clipped above if the ordinary
upper trace is smaller. If a group has zero central mass but positive
feasible upper mass, use the identically zero lower polynomial and
the upper polynomial M^4 y^3. This pair remains valid on [0,M].
An exactly zero upper moment contributes zero. Use common witnesses across the three
error-propagation variants below. In the secant and tangent
replace the bounds on the fourth moment B by the primitive
ordinary interval and take the tangent at the same central B.
Compare each candidate by 100 rational bisection steps and
integer endpoints at scale 10^12 with outward rounding, retaining
the trivial lower zero and upper one.

1. Transform the primitive box to independent group boxes
   using interval arithmetic. Clip lower group masses at zero.
   Group coefficients keep the common fourth-moment term.
2. Bound the linear sum in the primitive trace box directly
   via the Walsh adjoint and take the tighter bound from 1 or 2.
3. For one cut, enforce the exact two-axis feasibility triangle
   and take the tighter bound from all three methods. For the
   other tags repeat variant 2.

Emit 180 rows
`WALSH CASE EPS TAG BOX_LO BOX_HI COMBINED_LO COMBINED_HI FEAS_LO FEAS_HI`.
Require both independent families' rational calculations to
agree at 12 places or retain overlapping bisection intervals
on any decimal boundary. Require every reported interval to
enclose the held trace purity. Zero error must recover the
corresponding exact R459 rows. Predict strict improvement of
variant 2 over variant 1 by at least 1e-6 in at least one
nonconstant case under nonzero primitive error. No prediction
that a lower endpoint certifies a numerical threshold under
this different error model. One niced CPU per reader, 3 minutes,
no new gauge acquisition.
