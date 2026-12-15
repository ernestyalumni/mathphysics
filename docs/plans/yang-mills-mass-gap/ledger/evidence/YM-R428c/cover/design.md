# L4d. Covering every equal Wilson coupling through four on one open cube

## Registered objective and predictions

Test strict separation for all 0<beta<=4 with an
explicit ratio upper, using the 27-point
[L4a grid](../grid/design.md), the
[L4b costs](../rectangles/design.md) and the
[L4c lower estimates](../twotrial/design.md).
No assumption that the true ordered ratio is
monotone in beta. This is the ordinary, full
physical SU(2) Wilson step on a single open
spatial cube with no infinite-volume claim.

Predict a strict ratio upper below one for every
interval. As a stretch test require a common upper
below 3/4. At the isolated equal point beta=4
predict a strict improvement on L3d, a bound
below 0.70, and a ratio lower above 0.01. Test
whether an earlier spatial comparison point
improves any upper, and whether L4c beats L2c
in any lower. Publish the full worst case and
every unresolved interval. No post hoc mesh
or error change within this test.

## Mixed finite data

Let i index the temporal t and j the spatial s in
the grid, from 0 through 26. Use all j<=i plus
j=i+1 where available, 404 ordered pairs. Use
[L2c](../hopgap/design.md) at R=32 and d=16 J=4
on the 1922 retained words in all 89 orbits. Keep
the L2c sufficient statistics and enclosure formulas
including all six physical face comparisons, the
same powers, path and rounding error budgets,
the degree-26 elementary electric control and
the zero-path and ungrouped diagnostics. Use
the electric argument i on every external weight.
Use j for the magnetic columns, Poisson tails and
the last remainder. Record i,j instead of the
single beta index. Use both prior independent
reductions, reading desktop and ARM64 outputs.
Require equality on every integer and exact
reproduction of all L2c d=16 J=4 R=32 diagonal
overlaps. A mismatch or inconsistent interval
stops the corresponding use.

## From grid data to intervals

Use all equal pairs x=y and consecutive x,y=x+1.
For this paragraph x and y index grid points
and H=10^30 for L2c quantities, W=10^45 for L4c.
Let p(t,s) denote numerical plus grouped return
allowance, and U0,U1 and R0,R1 denote L2c finite
upper and lower estimates, before all costs. The
positive omitted electric cost E(x,y) is the least
of the elementary estimate at y and all L4b
estimates whose interval contains [x,y]. At each
of the levels k=0,1 use
\[
 L_k=\max\{L^{4c}_k(x,y), (W/H)(R_k(x,y)-p(x,y)),0\},
\]
\[
 B_k=(W/H)\left[E(x,y)+
        \min_{j\le x}(U_k(y,j)+p(y,j))\right].
\]
The two minima are independent. Use first index
for ties. Also record the upper with j fixed at
x, and the result with no L4c contribution. Do
not omit the genuine return or far-tail cost.
Require \(0<L_k\le B_k\) and valid ordering.
Use
\[
  \lfloor H L_1/B_0\rfloor,\quad
    \min(H,\lceil H B_1/L_0\rceil)
\]
as final integer endpoints. Intersecting with
legacy equal-point bounds is optional only as
a consistency check, never to tighten an interval.
Require both endpoints of the equal-point
certificates to be consistent with adjacent
intervals. Use an independent reducer on the
decision and report every case.

For 0<beta<=1/2 use the untruncated upper on
the second eigenvalue D1(beta)^4 from girth four,
where D1=I2/I1<=beta/4 by the positive series.
Jensen on the constant trial gives a vacuum
lower exp(−6 beta). Thus 27/4096 is a valid
upper on that whole range by e<3. This step uses
no floating evaluation. Report the worst upper
over the 26 closed intervals and this initial
piece. A positive separation implies the lattice
gap exceeds or equals \(2(1-\rho)/(1+\rho)\)
using that common upper ratio. Strict bounds
are to be rounded outwards.
