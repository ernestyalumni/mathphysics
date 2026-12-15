# YM-R428c H. A finite rational Wilson network at arbitrary bare coupling

## Preregistration

Compare the positive polynomial cutoff in YM-R22 with a different
sufficient bound for the **same** full Wilson short-side cost.
Use the original SU(2) isotropic action, periodic geometry
p times (2p)^3 and (2p)^4, all spins and fluxes before truncation.
This run evaluates rigorous error formulas. It does not compute
the two full partition functions.

Inputs are (p, 10000 beta). Start with the six R22 planning points,
then the N21 and N19 comparison boxes, strong-coupling controls,
and larger-coupling stress tests. The latter are planning fixtures.
They do not describe a measured scaling trajectory.

    4 20400
    6 22700
    8 23700
    16 26000
    32 30000
    64 40000
    6 23898
    8 24734
    2 0
    2 3520
    2 5450
    2 6000
    2 10000
    2 23898
    16 40000
    64 60000
    128 80000

Use every twice-spin cap K=0 through 56, with single-link dimension
D=sum_{i=0..K}(i+1)^2. Select the smallest passing K separately
for absolute cost budgets 1/360, 1/10^6 and 1/10^10. Use <=.
Record unavailable results as -1. No fitting or interpolation of
decisions between planning points.

## Sufficient expressions to test

Normalize the one-plaquette function f by the Haar mean c=2 I1(b)/b
where b=beta. Use a_i(b)=I_{i+1}(b)/I1(b) with a0=1. At b=0 take
c=1 and a_i=0 for i>0. At each retained i>0 round a_i down to
a multiple of 1/Q with Q=10^45. Keep a0 exactly. Truncate all higher
coefficients. Label i enters f as (i+1) a_i times its character.

Compute the following canonical quantities, rounding UP to multiples
of 1/Q, requiring exact rational enclosures of each rounded integer.

    A = sum_{i>K}(i+1)^2 a_i(b)
    B = a_{K+1}(5b)
    C = exp(b) c

Also record floor(Q a_K(b)). The identity for the full sum at the
identity group element is exp(b)/c. Verify rounding by two independently
written programs. R=(D-1)/Q bounds the aggregate retained rounding,
or R=0 for b=0. Let eta=C(A+R).

H0. Change only the temporal weights, using exact retained coefficients.
A positive trace comparison and deletion of the marked weight give
an upper relative loss q E A B^2 at period q=p or 2p with
E=3(2p)^3. The upper relative eigenvalue loss is E A B^2.
Select by the absolute cost bound y/(1-y) for y=48 p^4 A B^2<1.
There is no pointwise positivity requirement for this compressed
electric operator. Its spatial interaction remains untruncated.

H1. For a full rational approximation of every face require eta<1.
Along simultaneous linear interpolation, the loss in log partition
per face is at most A+R by positivity of every marked spin insertion.
The upper absolute cost error is 96 p^4 (A+R).

H2. For the same rational approximation require eta<1. Put
b1=min(1,(B+(1+eta)^5-1)/(1-eta)^5).
The proposed improved upper absolute cost error is
96 p^4 (A b1^2+R). For any marked plaquette use a long axis
inside the plaquette as time, even when p=2, so both endpoints
can be integrated conditionally. In the normalization with this
plaquette deleted, each endpoint's five remaining plaquettes form
one tilt distorted by at most five relative factors. Derive both
signs of the cost comparison and check the physical projection.
The nonnegative transfer comparisons concern the full torus.
No sector-by-sector relative claim is planned.

For every K output the common base integers and upward 10^-24
roundings of H0, H1, H2 and the H0 vacuum bound, with -1 on a
failed gate. Test choices on exact rational expressions.

## Predictions and faults

1. H2 passes at a strictly smaller degree than the six R22 orders
   (19,21,22,25,28,35) at 1/360 on every matching fixture.
2. At p=6, beta=2.3898, H2 passes 1/360 at K<=14 while K=5
   fails. A 96-dimensional single-link cap cannot reach that
   comparison by this estimate.
3. At p=2, beta=.545, H2 passes 1/360 at K<=5.
4. At p=6, beta=2.3898, H2 lowers the first passing degree by
   at least two relative to H1 at 1/360.
5. At p=128, beta=8, H2 reaches 10^-6 at K<=40.
6. On each positive-beta fixture H2 is no worse than H1 where
   both are defined. All methods give zero error at beta zero.

Freeze an independent reader from a different model family before
the run. Require agreement on all input roundings, bounds, gates
and choices. Test faults for omitted dimension multiplicity, one
endpoint instead of two, and the doubled-box factor. A failed
prediction changes no threshold. If directed enclosures land
on different rounding cells, refine the precision and record the
change before rerunning. Compare the directed formulas separately
from the proof audit. The result cannot by itself decide a seed
or a continuum gap.
