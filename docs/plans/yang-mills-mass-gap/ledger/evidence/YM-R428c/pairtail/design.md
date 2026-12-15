# L3d. Opposite-face comparison for the omitted D cost

## Question and prediction

Use the [L3c](../recoupling/design.md) verified squares
at `3da83d7c`. In L2c the positive electric remainder
was bounded by the largest omitted D alone. Here the test
is whether keeping two whole opposite face factors
in an upper comparison suffices to reduce that cost.
Call the equal couplings \(11949/5000,3,4\) cases
0,1,2. For the first two take \((d,J)=(20,4)\).
For case 2 take \((12,4),(14,4),(16,4),(18,4),(20,4),(20,5)\).
Use all three axes and all three comparison terms.

Before contracting, predict that the new bound beats
the elementary electric bound by at least fourfold
at 4 for d=20,J=4. The stricter target is a replacement
cost at or below \(1.80\cdot10^{-7}\) at that cut. Test
it as an open decision. If it fails, report the required
change in the path cost instead. Report the updated
upper ratio at each cut, including all allowances.
A strict value below one for beta 4 is the positive
gap decision. Failure to cross one is inconclusive.

## Matrices

Let G consist of exactly those complete cube words of
total label at most 28 with \(n>d\) or maximum link
label above J. The separate far tail includes every
degree at least 30. Use \(W=10^{30}\) for this
calculation. At each beta define \(S^\pm,E^-\) by the
series in [L3b](../surface/design.md), retaining the
same orders 80, 81, 160 and factor two, but now allow
arguments through 12. Compute
\[
 b_i=\lceil W S_i^+(\beta)/S_0^-(\beta)\rceil,\qquad
 c_s=\lceil W(s+1)S_s^+(3\beta)/E^-(3\beta)\rceil
\]
for \(0\le i\le7,\ 0\le s\le14\), taking \(b_0=W\).
The far cost in W units is
\(T=\lceil b_2^6b_3^6/W^{11}\rceil\) by balancing
above degree 28. For a word u put
\(D_u^+=\lceil\prod_{e} b_{u_e}/W^{11}\rceil\).
For the L3c squares P put
\[
 f_r(x,w)=\left\lceil
      \sum_s c_s\lceil W\sqrt{P(r,x,w,s)}\rceil/W
                  \right\rceil.
\]
Use the symmetric half for both orientations and zero
for a missing entry.

For each axis a use the L3c chart, cycling the axes so
that a is first. Write \(r_a(u)\) for its four connectors
and \(x_{a0}(u),x_{a1}(u)\) for its two opposite faces.
The integer nonnegative matrix is
\[
 M_{uv}= D_v^+\sum_{a:r_a(u)=r_a(v)}
       \prod_{t=0,1} f_{r_a(u)}(x_{at}(u),x_{at}(v)).
\]
It has scale \(3W^3\). Its physical comparison follows
from pointwise AM–GM for the three opposite pairs,
then absolute values and similarity by the square
root of the rounded D. Use arbitrary-precision integers.
No sign cancellations. Do not apply AM–GM after a
noncommuting projection.

## Two computational routes

On the desktop evaluate on the 48-symmetry orbit
representatives, grouping by the complete destination
orbit and exact integer weight. Check all eight planar
symmetries of the input face square or upper tables and
the cube chart. On ARM64 apply the factored matrices
directly at fixed connectors with the excluded words
set to zero, or use an independently coded equivalent
full comparison. The independent reader starts from
the Racah data, not the first contracted table.

For both programs start \(v_u=1\), set \(y=Mv\) and
at each k=0,...,4 compute
\[
 B_k=\max_u\left\lceil\frac{y_u}{3W^2 v_u}\right\rceil,
 \qquad v_u^{\rm next}=1+\lfloor W y_u/\max_w y_w\rfloor.
\]
Require positive denominators. Output case, d, J, k,
population of G, maximum \(D_u^+\) in G, \(B_k,T,B_k+T\).
Both readers must match all 40 rows. Any positive trial
yields a candidate, with minimum \(B_k+T\) winning.
Use the smaller of this and the L2c elementary D cost
in the final comparison. No convergence assumption or
extrapolation. No previous exit charge may be removed.

In L2c `r32/bounds.txt` match the same beta and cuts.
Take the L3b vacuum lower and the strongest L2c vacuum
lower at this beta from the B record of L3b `values.txt`.
Use their maximum as denominator in \(10^{45}\) units.
The numerator is \(U_1+E_{\rm num}+E_{\rm path}
+\min(E_D,\min_k(B_k+T))\) in \(10^{30}\) units.
Round the ratio up on the \(10^{30}\) grid, clipping
at one, and report the integer margin before clipping.
Check this final arithmetic independently. No use of a
new result before the corresponding comparison succeeds.
Use one low-priority CPU per host after fresh samples,
pins and claims. No periodic or continuum inference.
