# YM-R428c C3R. Remainder for the 24-link magnetic continuation

## Registration independent of the C3D response

Use every C3D period and all eight sectors plus the full row.
Use the same temporal couplings. Put s=i/100000 for i in
0,1,3,10,30,100,200,300,500,750,1000,1250,1500,2000,2500,3000,4000.
There is no adjustment of grid after seeing the derivative.
The spatial weight is exp(s sum_P chi_1(P)/2), with the original
temporal convolutions normalized to constant eigenvalue one.
Compute the complete electric baseline before any continuation.
At s=0 require agreement with C2 in every sector using its K=5
budget. Higher-spin and Taylor errors are separate.

Use the C1 closed-support counts h_j, including the empty support.
Check the archived faces file and independently obtain h_j from
the 24 physical boundary masks by linear algebra or enumeration.
For x=q|s| compare the sector-relative absolute remainder bounds
  Rold=cosh(24x)-1-(24x)^2/2,
  R=sum_{j=0..24} h_j sinh(x)^j cosh(x)^(24-j) -1-12x^2.
The second exploits the vanishing of every insertion list whose
total spatial boundary is nonempty modulo two. Schatten Holder
bounds each surviving list by that sector's electric trace. Prove
the full cost and signs including the factor 1/2 in the character.
The full untwisted trace has nonnegative even Taylor terms by its
positive integral, so subtract no Taylor remainder on its lower
endpoint. For each sector retain both signs.

Use rational upper series for exp, cosh and sinh as needed. For
definiteness take cosh partial even powers 0..120 or sinh odd
powers 1..121, add the first omitted term divided by
1-x^2/((k+2)(k+1)) with k that first omitted degree. This also
applies to Rold with argument 24x. Round each of these elementary
uppers upward to a multiple of 10^-65 before raising to powers.
Retain exact fractions after that step. Check x=0 separately.
Report both relative upper remainders rounded up to 10^-20.

At each point use C3D's exact intervals L0,U0 for Z(0) and Lc,Uc
for its coefficient. For f=8 the full trace interval is
  [L0+s^2 Lc, U0+s^2 Uc+R U0].
For f=0..7 lower the left endpoint by R U0, clipped at zero.
For each available doubling use the full trace to enclose purity
Z_(2q)(s)/Z_q(s)^2. At denominators 45 and 80 compare to exp(-1/d)
by C2's alternating 9th and 10th partial sums. Mark 1 for pass,
-1 for fail, 0 for undecided. Decide separately whether the cost
increased (1), decreased (-1) or remains unresolved (0) relative
to the exact electric cost by comparing the square of the short
response ratio with the long response ratio. Use
  1+s^2 Lc/U0 <= Z(s)/Z(0) <= 1+s^2 Uc/L0+R
for the total. Do not subtract two independently rounded costs.

Uniform positive and negative decisions on all 0<=|s'|<=s use
y=(s')² and R(q|s'|)<=R(q s)y/s² from the nonnegative series.
Use the electric purity interval times
  (1+y b_long)/(1+y b_short)^2,
with lower b=Lc/U0 or upper b=Uc/L0+R/s² in the appropriate order.
For the lower bound take both endpoints. For the upper take both
and any interior stationary point. At s=0 use the electric limits.
Clip upper purity at one. Repeat the uniform tests with Rold
as a control. Compare actual rational decision fields before
rounding. Report the first contiguous series of uniform results
matching the definite s=0 decisions. An unresolved point makes
no assertion about the true threshold.

1. At t=2.3898, q=6 both seed thresholds pass uniformly through
   at least s=.003 under R.
2. At the same fixture both do not pass the uniform tests at .04.
3. At t=2.3898, q=4 both tests fail uniformly through s=.003.
4. At t=4, q=8 the test for 1/80 fails uniformly through s=.002.
5. At t=2.3898, q=6 the R uniform range for 1/80 extends to at
   least twice the last passing Rold grid value.
6. At t=2.3898, q=6 the sign of the full cost change is determined
   at s=.0001.

Output every sector and full trace and all point and uniform purity
intervals outward at 10^-20. A second model-family reader must match
the full reduction. Reject a missing size-four support, deletion of
the long-box remainder, a changed sector and a lost factor of q.
Use no enlarged spatial torus, isotropy or continuum inference.
