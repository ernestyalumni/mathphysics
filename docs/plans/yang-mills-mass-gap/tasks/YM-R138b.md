# YM-R138b | One short-axis jump and many cube steps

## Objective

Improve on the limiting local entropy threshold of YM-R138 by comparing two different paths to a larger box. Use the sharp order-\(r\) power sum at fixed collision in the initial long slice, with \(r\) near \(6/5\). In a separate estimate of the full cube partition, grow each of its four directions in unit steps on the short-side scale. Keep all physical seed and continuum hypotheses explicit.

## Forecast

The proposed conclusion for any symmetric positive rectangle system with common positive trace approximants is
\[
 m\ge16384,\quad K_m\le61/1000
 \quad\Longrightarrow\quad K_k\le591/10000
 \quad\text{for some integer }m\le k\le9m/2.
\]
Expect each jump \(m\mapsto\lceil6m/5\rceil\) to remove at least \(1/4000\) while the cost is above \(591/10000\). Eight jumps would suffice.

Write \(L,\phi,H_2,b\) as in YM-R138. Put
\[
 a=3/100,\ u=63/2000,\ W=4/125,\ A=351/100,\ M=16384,\quad
 r=6/5,\ R=r+1/M .
\]
Predict all of
\[
 \phi(a)<591/10000,\quad \phi(u)>61/1000,\quad
 3b(W)(1+1/M)<A,\quad L(u)<A,
\]
\[
 (R-1)(A-L(u))+3b(W)/M<\log(W/u),\qquad R^8<9/2.
\]
For \(B_r(w)=2\log(1+w^r)-r\log(1+w^2)\), expect \(\phi(w)-R^3 B_r(w)\) to decrease for \(a\le w\le u\). Use \(a^{1/5}>495/1000\), \(u^{6/5}<16/1000\) and a direct derivative bound. Finally expect
\[
 \phi(u)-R^3 B_r(u)-(R^4-1)H_2(W)>1/4000.
\]
Use the concave tangent at \(1/32\) to bound \(u^{1/5}\) above by \((1+(32u-1)/5)/2\).

## Decision

Test the signs by direct rational intervals from the log series and independently from integral bounds. Require strict inequalities and overlapping intervals. Commit the predictions and the two methods before checking. A failure is reported with the offending expression. A mathematical argument is required for the jump, the path of mixed rectangles and the change of length in the conclusion. No lattice observations are involved. Independent review is required before reliance, and the initial physical allowance itself is outside this calculation.
