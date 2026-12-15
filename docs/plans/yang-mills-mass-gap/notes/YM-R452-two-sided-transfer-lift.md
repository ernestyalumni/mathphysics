# YM-R452. Two-sided ordinary lift with electric-sector upper bounds

R449 used lower bounds from electric sectors to start the ordinary lift and replaced every unknown denominator in a transverse update by one. The charge input also supplies upper bounds at the same larger-time edges. They can enter the denominator and can be propagated backward through the longitudinal squaring inequality. This gives a directed interval method with no magnetic background.

## Basic upper endpoints

At fixed transverse box let \(p_e(t)=\operatorname{Tr}(P_eT^t)/\operatorname{Tr}T^t\) be the electric weights. At any integer t,
\[
 P(t)=\frac{\operatorname{Tr}T^{2t}}{(\operatorname{Tr}T^t)^2}
       \le \sum_e p_e(t)^2.
\]
This is the established sector upper bound of R12 and Q02: on each block the square trace is bounded above by the square of the trace. In the basic-box measurement one already gets \(p_e(2t)\) from the same signed electric inputs as R449. Consequently the new upper endpoint for \(P(2t)\) is available before measuring any side \(4n\). More sectors weakly decrease the sum of squares. A single involution gives the two-block upper endpoint and may be enough. Uniform grouping guarantees all bounds are valid in the same sector convention.

## Interval closure

Use the ordinary quantities \(P_i(x)=Z(D_i x)/Z(x)^2\). All lie in \((0,1]\). For distinct i,j,
\[
 P_i(D_j x) P_j(x)^2=P_i(x)^2 P_j(D_i x).
\]
View this as an interval constraint on four positive variables, applying the identity solved for each variable, with interval products, division and positive square roots. The operations reverse endpoints in denominators. A zero lower denominator gives no useful upper bound on that update. The exact positive numerator can still be bounded from below when the upper denominator is positive. Retain the intersection with the previous interval and with \([0,1]\).

For the pair \(P=P_i(x),P'=P_i(D_i x)\), standard collision and interpolation give
\[
 P'\ge \max\{P,\ 1-\tfrac12(P^{-1}-1)^2\}.
\]
Both functions increase on \(0<P\le1\). If an upper bound \(U'\le1\) for \(P'\) is already known, a valid backward bound is
\[
 P\le\min\left\{U',\ \frac1{1+\sqrt{2(1-U')}}\right\}.
\]
The reciprocal uses the lower square-root endpoint when rounding. This formula follows by keeping the nonnegative branch of \(P^{-1}-1\). It can combine the charge upper endpoint at \(2t\) with the purity at t. It does not assume that a low charge weight controls the internal neutral purity.

Start the four-dimensional finite grid with known ordinary basic ratios and the R449 lower and above charge upper endpoints on their second doublings. Apply interval updates outward on a fixed rational grid. Each update contains the true quantity by induction. A finite number of sweeps remains valid even without convergence, and an empty interval signals an inconsistent input or a faulty update. The ordinary cube lower endpoint follows from the product over a path and the last-leg lower endpoints directly. The product also supplies a lower bound on any last leg, since every other directional purity is at most one.

## Evidence and limits

These are author derivations pending independent source and arithmetic review. The exact existing \(\mathbb Z_2\) table can test whether denominator information recovers any significant error budget. There is no assumption that it is enough for a threshold. The method remains conditional on input enclosures for the original action at a successful physical length.
