# YM-R462. Keep the twist traces shared in a purity certificate

In a fixed time direction, the electric sectors of an ordinary
Wilson transfer are
\(a_e=2^{-d}\sum_z(-1)^{e\cdot z}Z_z\), where \(Z_z\) are
primitive ordinary and electric-inserted traces and \(d=3\).
Many transfer purity certificates become linear combinations of
sector moments once the witness polynomials and candidate purity
are fixed. R459 uses the upper secant and lower tangent of the
squared ordinary fourth-period trace, which is shared with the
spectral numerator.

At each input period, take one sector coefficient vector c,
repeating each coefficient on the charge states in its group.
Then
\[
 \sum_e c_e a_e=2^{-d}\sum_z
                  \left(\sum_e(-1)^{e\cdot z}c_e\right)Z_z .    \tag{1}
\]
Bound the right side over the original trace intervals. Add all
coefficients of the shared ordinary trace before selecting either
of its interval endpoints. For scalar grouping only the ordinary
trace occurs, and for grouping by one cut only that cut and the
ordinary trace occur. This follows exactly from the supports
of the Walsh transforms of the grouping functions. Coarse groups
require only their indicated primitive traces.

For fixed coefficients the primitive box is the exact domain
of the interval minimization before imposing sector positivity.
Replacing it by independently Fourier-transformed sector
intervals without positivity discards dependence and can only
widen the bound. If the new sector intervals also impose
nonnegativity, neither separate-box method need contain the
other. Use both, or impose positivity in the primitive domain.
For one cut, use the original two-axis interval rectangle
intersected with \(Z_0\ge|Z_z|\). The vertices are the
feasible original corners and the boundary intersections
with \(Z_z=\pm Z_0\). A linear form is minimized and
maximized at those vertices. In the fundamental Wilson path
integral primitive electric-twisted weights are positive, so
the lower boundary is redundant when the trace interval itself
is positive. Both boundaries remain valid in the abstract
positive-transfer construction.

For a complete split the general feasible set is
\[
 \ell\le Z\le u,\qquad HZ\ge0,
\]
where \(H\) is the character matrix. Any nonnegative vector
added as a multiplier of the sector constraints gives a
rationally checkable lower or upper certificate using (1).
One can search such multipliers numerically, verify the bound
exactly with the original interval endpoints, and keep the
best verified result. The first control uses the exact
two-axis domain for one cut and the primitive box plus the
sector box for the full split. It does not require a numerical
linear program.

This change affects the measurement-error budget applied to
the same Wilson trace identities. It does not make noisy
partition ratios an equilibrium interval, and provides no
cutoff-uniform estimate by itself.
