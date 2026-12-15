# YM-R459. Registered Gaussian and Lobatto calibration

Use the sealed R454 exact period and electric-sector stream
with SHA-256
`01ed3a83ea8822024bb861afc69ee0086f37269c17689c994406c908ea1049fb`.
Use input periods one through four only for inference. The exact
period eight determines the held-out purity. Compare grouping tags
0 (ordinary), 1..7 (two groups by parity of cut mask and sector
index), 8 (all sectors). At t=4 use epsilon 0,1/10000,1/1000,1/100,1/20.
Moment intervals are central/(1+epsilon), central*(1+epsilon).
Use a single common scaling for all groups in a case, the ungrouped
period one moment. Below, all symbols refer to normalized moments.

From the central moments in each nonzero group, use q² for the
degree-four lower divisor if D>0, its real roots are nonnegative,
and use the fourfold mean node if D=0. A zero group contributes
zero. Choose the upper support M as the smallest dyadic multiple
of 2^(-40) whose fourth power is at least the upper fourth-period
trace of the group. Form the Lobatto divisor with its central
interior node when well-defined; use M/2 if the denominator
vanishes. Check 0≤c≤M before use. The primary and independent
implementations must compute the same polynomials from the
registered choices. A missing consistent interval or failed
exact sign test fails the run.

For both witness polynomials use independent signed moment
intervals. Report ordinary interval-division lower and upper
purity endpoints. For lower correlation use the secant of B²
on [B_lower,B_upper]; for upper use the tangent at the exact
central B. For each, binary search for 100 steps on [0,1],
using the verified interval endpoints after combining coefficients
of B. Start lower at 0 and upper at 1 from trivial purity bounds.
Take the best endpoint combining interval division and the
linear test. Round lower endpoints down and upper endpoints up
to 12 decimal places. Compare 180 exact four-endpoint records
(case, uncertainty, group tag). Flag any failure to contain the
held-out purity. When a bisection enclosure touches a decimal
boundary the two readers may return adjacent digits if the
underlying interval overlap is proven.

Predict fully resolved Gaussian exact lower bounds dominate
coarse exact bounds, and Gaussian recovers the exact target
purity for a two-distinct-eigenvalue transfer with eigenvalues
1 and 8/25 under the scalar grouping. Predict the shared-moment
lower test strictly improves the plain lower term in at least
one nonzero-error nonconstant fixture, using the same witness.
Combinations with R452 and R458 are diagnostic, not new gates.
The tests involve a collapsed gauge fixture and an abstract
transfer only. Freeze both readers before arithmetic. One
niced CPU each under three minutes, no GPU.
