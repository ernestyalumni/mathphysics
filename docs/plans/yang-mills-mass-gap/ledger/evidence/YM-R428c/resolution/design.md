# K5c6c. Two resolution controls for the open cube

Use the same input digests, exact tags and cut conventions
as K5c6a `0bb5f9d2` and K5c6b `23d2779d`. Do not alter
any of the preceding classifications or trials.

1. Revisit the control where omitting the scalar Hamiltonian
   cross term was invisible on the \(10^{-18}\) grid. Take
   the two raw scalar columns at \(c=2,d=20,J=5\), indices
   76 and 77. Keep the full Gram matrix in both cases.
   Compare both eigenvalues to the mutated ones at precisions
   18,24,30,36,42,48 and 60 decimal places. Require the
   earlier equality at 18. Predict distinguishable at 36 and
   higher. Report the first tested separating grid, if any,
   and the interval for the signed difference at 60. Check
   the sign of the determinant difference analytically.
2. Quantify the change made by the E projector to the rounded
   input in each of the 57 cases at all five caps. Compare
   the single-vector energy ratio on \(v=Uw-y\) and on
   \(2v-I_\rho v-I_\rho^2v\), where \(U=10^{18}\), using
   exact rational arithmetic and K5c1's graph. The unprojected
   ratio is a scalar diagnostic. It cannot be interpreted as
   a valid doublet compression without the symmetry check.
   Measure the squared relative weight of the removed
   component \(a=(v+I_\rho v+I_\rho^2 v)/3\).
   With the cap applied throughout and \(e(v)\) denoting the
   quotient, check
   \[
      |e(v)-e(v-a)|\le 120\,\|a\|^2/\|v\|^2 .
   \]
   This follows from symmetry, orthogonality and spectrum
   in \([-12,108]\) for the truncated forms. Predict
   the maximum energy change is less than \(10^{-23}\).
   Require a nonzero change on at least one input.
   This does not estimate effects on ill-conditioned
   linear combinations of columns or on other graphs.

The independent reader will use the K5c6b inertia routine
for the two eigenvalues, and an independent graph reduction
for the E checks. Require identical integer rows, ordered
first by decimal precision, then by cut d, coupling in
increasing order and cap. For E convert both signed energy
values and the squared relative weight to floors at
\(10^{60}\), and the absolute difference to a ceiling
at that scale. Keep an exact bit for zero and both bound checks.
Keep a digest and compact human-readable summary of the
results, including any failed prediction. Use one niced
CPU, with fresh monitor and coordination entries.
