# YM-R428c K3b. Magnetic kicks in finite Wilson time

## Scope and proposed proof

Keep K3a fixed at e15b1d32. For even periodic spatial cubes
L>=4 with N=3L^3 links take the full gauge-invariant Wilson
transfer e^(sM/2) D(t) e^(sM/2). Use K3a's exact semigroup
with continuous phase in [0,1] and the kick e^(sM) at phase
zero. Set k=L_1, theta=8-3 L_2/k, d=1-a_1^4, w=8|s|/d.
The log of a leading vector, modulo constants, is to satisfy
a periodic integral equation in the sum of blockwise time
suprema of the graph norm divided by k N. For the proposed
norm radius R let
  F=R²/2 + z R³/6 + v (exp(2R)-1-2R-2R²-4R³/3)/16,
  delta=F'=R+z R²/2+v (exp(2R)-1-2R-2R²)/8.
The basic controls use (z,v)=(2,2) or
(sqrt(2 theta),theta). Sharpen by computing the exact
second-order *upper bound* on the log from the nonconstant
part of the repeated and adjacent fundamental squares.
Predicted second coefficient 27/64-15 theta/128,
so the sharpened correction is p=5/64+15 theta/128.
If w<=R, w-pw²+F(R)<=R, delta<1, prove an all-sector
bound on the physical transfer log gap of 4k(1-delta).
Use p=0 without the sharpening. Check the domain, constants,
time regularity, smoothness, positive leading state, norm of
the ratio derivative and uniformity in the even spatial size
separately. The limit t→∞ at s=u/t should recover K1's
continuous-time constants. This is a fixed spatial mesh.

## Directed controls

Take the two identical radial reader files from K3a,
SHA-256 f49c94ac68df461617c356affe5c0b76752c4ce104c7332a905817ac50f3baad.
For t=n/10000, let r and h be their first ratio and log
floors at 10^24 and lo,hi their theta endpoints at 10^16.
Use k=h/10^24, d=1-((r+1)/10^24)^4 in all lower estimates.
For an extra n=0 row representing the Hamiltonian limit
use d*t=6 and t*k=3/2, theta=0. Output the dimensionless
t times gap there. Compare these three variants.

* a=0 uses z=v=2,p=0.
* a=1 uses v=hi/10^16, z rounded UP from sqrt(2v) at
  10^-16 and p=0.
* a=2 uses a=1 but p=5/64+15 lo/(128*10^16).

Use R=j/10000 for j from 0 through 9999. Evaluate exp(2R)
from terms zero through 28 plus term 29 divided by
1-2R/30, all exactly. Use this upper for F and delta,
then round each upward separately at 10^-18. Preserve
exact p. Use the first j with w<=R, delta<1 and
w-pw²+F<=R. If none report unresolved. Check monotonicity
of R-F on the eligible grid for search or use full scan.
Output j and floor(10^16 times 4k(1-delta)), or -1 0.
Exact comparisons before the final rounding.

At all t use u=t|s|=i/1000 for i=0..450 plus 1/256,
1/128,1/64,1/32,1/16,1/8. For finite t also test the
absolute |s| in {1/10000,1/1000,1/200,1/100,1/50,1/40,
1/32,1/25,9/200,1/20,t}, the R98 endpoint
1/(64 ceil(6(1+t))) and the proposed universal endpoint
1/(4(t+6)). Deduplicate equal u within each n.
Test the two rational universal implications for all t
using a=0 at (w,R)=(1/3,11/20),(4/15,2/5), and prove
1-a_1^4 >= 6/(t+6). Record F, delta at the two radii.
Test the second coefficient by assembling the two local
contributions independently at all endpoints, including
theta=0 and 2. Test any universal or transfer statement
only with the correct temporal or dimensionless units.

Use one low-priority core. Freeze both implementations before
execution. Require independent exact agreement, keep failures
and check negative fixtures for a missing kick denominator,
a dropped cubic term, the missing factor four in the free
gap, inconsistent R eligibility, a wrong adjoint coefficient
and an inverse rounding of exp. No empirical interpolation
and no physical continuum inference.

## Predictions

1. The basic inequalities at the universal endpoints pass
   with delta<=.93 and delta<=.59, respectively. The first
   window includes the R98 finite-step window at all t.
2. The sharpened bound at t=2.3898 passes through s=.04
   with positive gap and gives a gap >2.5 at s=.01. It
   is unresolved at s=.05. No isotropic grid point passes.
3. At t=256 the sharpened bound passes at u=.38 and
   fails at .4. The first variant does not reach u=.26.
4. In the Hamiltonian limit the last accepted thousandth
   is .390 in the sharpened test, .374 or .375 without
   the correction in a=1, and <=.252 in a=0.
5. The finite-t sharpened test reaches u=1/4 at t>=16
   on the registered grid. Its domain contains the other
   variants. A failed test is not evidence of gap closure.
