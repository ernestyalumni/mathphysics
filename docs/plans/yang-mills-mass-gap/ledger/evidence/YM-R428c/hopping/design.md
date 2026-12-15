# YM-R428c C7. Signs of the three-dimensional Wilson plaquette shifts

## Pre-run design

Use the periodic physical SU(2) Wilson transfer on even
cubes of side at least six, at spatial coupling s near
zero and temporal coupling t positive. Test the exact
quadratic time-step coefficient of K6 at `eca8fe87`
and K8a at `d2a05af0`. Units are **temporal log gap
per squared s**. These are not gap enclosures at a
named nonzero coupling. A true spectral sign argument
requires a separate remainder estimate.

Write \(x=I_2(t)/I_1(t)\), \(w=I_3(t)/I_2(t)\),
\(F(z)=z/(1-z)\). With \(U=F(x^4),V=F(x^2),
W=F(x^3 w),Y=F(w^4)\), take
\[
 \begin{split}
 a&=1/8+(7/2)U-(3/4)V-(9/4)W-Y/4,\\
 b&=U/4-V/16-3W/16,\\
 m&=a+12b,\qquad h=a-4b .
 \end{split}
\]
These correspond to the mean, hopping, lower edge
and upper edge of the second shift. Also test
\(c=((1-x^4)/8)^2\) times each of the four
coefficients for the signed perturbation variable
\(\xi=8s/(1-x^4)\). Keep the four signs distinct.

### Arithmetic

One reader uses backward continued fractions with
interval terminal ratios in [0,1]. Another model
family uses the positive Bessel sums with geometric
tails. Determine the unique floors of \(10^{30}x\)
and \(10^{30}w\) at the prescribed knots, use the
corresponding closed rational intervals and compare
all resulting records. Positive-term Bessel ratios
may equivalently use separate truncation bounds with
higher internal precision. If a requested floor is
not resolved, report the failure, amend the precision
and replay before interpreting. Use exact rationals
for all formula and sign operations after the floors.

1. **Small-t and large-t controls.** For \(x\le3/8\)
   the decreasing contribution of V alone dominates
   the increasing U in m by
   \(26x^2<3(1+x^2)^2\). The W and Y terms decrease
   m further. For the other half use \(w>x^{5/3}\)
   by K3a, hence \(x^3w>x^5\), and drop the negative
   Y term. Multiplying the resulting m upper by
   \(8(1-x^4)(1-x^5)\) gives
   \(P(x)=1-12x^2+39x^4-37x^5+12x^7-3x^9\).
   Test strict negativity of \(P(x)/(1-x)\) on
   \([3/8,1]\) by signs of all coefficients of
   \((1+y)^8 (P/(1-x))((A+B y)/(1+y))\)
   for \(y\ge0\) on each of eight equal subdivisions
   [A,B]. Clear \(\,64^8\) denominators. Test
   \(a>0\) at \(x\le3/8\) using
   \(a\ge1/8-(3/4)V+U\).
   For \(t\ge64\) require \(a<0,\ h>0\) using
   \(v=L_2/\kappa\in[263/100,8/3]\),
   \(\kappa\le1/42\) and
   \(1/y\le\coth(y/2)/2\le1/y+y/12\).
   In obtaining v use the lower
   \(1+(5/3)(63/64)(1-25/(24\cdot64^2))\).
   The large-t scalar controls are upper for \(\kappa a\)
   and lower for \(\kappa h\) using reciprocal terms
   at v maximizing or minimizing the expression,
   respectively, and all positive error magnitudes
   at \(v=8/3,\ \kappa=1/42\).

2. **Continuous middle.** For t in [1,64] start from
   [1,2], [2,4], [4,8], [8,16], [16,32], [32,64].
   Use increasing x,w and exact interval evaluations
   of the displayed linear combinations of U,V,W,Y,
   combining like terms before enclosure. Certify h
   strictly positive and one of the following in order
   of precedence. A means lower a positive, B means
   upper a negative, D means upper derivative of a
   negative. Bisect any unresolved cell left first
   to depth 24. At the depth limit mark X and make
   no sign conclusion. For the derivative, use
   \(x'=1-x^2-3x/t,\ w'=1-w^2-5w/t\) by ordinary
   independent interval substitution and clamp each
   lower to zero using K3a. Then evaluate the sum
   of four terms
   \[
    \frac{14x^3x'}{(1-x^4)^2}
     -\frac{3xx'}{2(1-x^2)^2}
     -\frac{9(3x^2x'w+x^3w')}{4(1-x^3 w)^2}
     -\frac{w^3 w'}{(1-w^4)^2}.
   \]
   Check every endpoint and exhaustiveness. The grid
   must show \(x(1)<3/8,\ a(1)>0,\ a(64)<0\).

3. **Roots and grid.** For each of m and a bisect
   the integer interval from \(10^{18}\) through
   \(64\cdot10^{18}\) at times divided by \(10^{18}\).
   Use the lower integer midpoint, retaining the
   positive and negative endpoint until adjacent.
   Require strict signs at every decision, including
   the two endpoints. On the K3a temporal grid
   \(t=n/10000\) for n in
   \(2500,5450,10000,20000,23898,40000,80000,160000,
   320000,640000,1280000,2560000\), compare unique
   floors at scale \(10^{18}\) of the eight quantities
   in the specification. Record ratio floors as well.
   Include exact grid checks for \(b<0,\ h>0\).
   Check the analytic free coefficient \(1/8\)
   for m, a and h at \(x=w=0\), and the scaled rotor
   limits \((a,b,m,h)/t\to(-11/840,-1/168,-71/840,9/840)\).
   Compare x and w floors on the grid to the already
   recorded K3a outputs at their coarser scale.

### Predictions and decision

C7-1. The polynomial and large-t comparisons pass.
C7-2. All middle cells resolve, with a unique downward
zero of a. Any zero must be in a D cell.
C7-3. The first-edge coefficient m has exactly one
positive zero, between 1 and 2, strictly before the
zero of a, predicted between 2 and 4.
C7-4. The top h is strictly positive throughout.
C7-5. At \(t=2.3898\) the lowest shift is negative.
The mean sign there is left open.
C7-6. At the first grid point m is positive. At
the last point omitting the repeated-adjoint term
would make the mean positive. A missing one of the
twelve neighbors must change the computed bottom.

Every stated numerical decision requires agreeing
independent reductions. Retain failed predictions.
The proof that these coefficients apply to the
true low spectrum requires the cited analytic
arguments and separate review. This test has no
isotropic or spatial continuum implication.
