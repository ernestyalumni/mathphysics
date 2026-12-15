# L4c. Two ordered lower bounds from one trial space

For the 27 spatial parameters in [L4a](../grid/design.md),
evaluate the [L3b](../surface/design.md) two symmetric
33 by 33 interval matrices A, B. They respectively enclose
the numerator with V at the spatial s and the denominator
with inverse D at the temporal t. Use the original 278
nonzero coefficients on the 435 products in L3a and
the same two independent contraction algorithms. Check
every field for all 15147 upper triangular records. The
ten old matrices must replay exactly. Use the same decimal
scale H=10^45 on the matrices and the eigenvalue decisions.

## Trial vectors

At each index i in the new grid, use the five L3b
equal-argument inverse iterations at full height 6,
starting with e0. Keep L3b normalization and rounding,
including the common 10^20 coefficient on e0. Add a
sixth direction 10^20 times e1, the orbit sum of one
nontrivial fundamental face. These are trial coefficients
only. Their evaluation does not assume convergence or
a certified inverse iteration. Require reproduction of
the old vectors at the ten overlapping grid points.
Do not reoptimize with information from the ratios.

## Lower estimates

Evaluate all 15 pairs of the six directions for each
t=grid[i] and s=grid[j] where j=i or j=i+1 (when present).
For a symmetric interval [L,U] in H units let
M=L+U and r_i=sum_j(U_ij−L_ij). For the numerator
take A−=M−diag(r) and for the denominator B+=M+diag(r).
These are form enclosures at scale 2H. In each pair
use the two exact compressed 2 by 2 matrices a and b.
Require positive b diagonal and nonnegative determinant,
and skip a zero determinant pair. For independent pairs,
let d=det b, h=det a and
c=a00 b11+a11 b00−2 a01 b01.
With D=H²(c²−4dh), take the lower values

    l0 = max(0,floor((Hc+floor(sqrt(D)))/(2d)))
    l1 = max(0,floor((Hc−ceil(sqrt(D)))/(2d))).

The two largest bounds in their own order over all
admissible pairs supply lower bounds on the first and
second all-spin eigenvalues for the mixed evaluation.
The maximizing pair may differ by eigenvalue. Report
also the control pair (0,5) and the single-vector
bound using direction four and the same enclosures.
Use lexicographic order for ties.

Require an independent second reduction of all 795
pair decisions from the other matrix data and the
specified trial vectors. Stop on inconsistent data.
Predict strictly positive second lower bounds in
all 53 cases and for the diagonal beta=4 a vacuum
bound above 4.70e−6. Test the prediction of a factor
two gain in the second bound over the (0,5) pair at
beta=4. There is no ratio conclusion without an
independent upper on the opposite eigenvalue. These
are small open-box calculations with no spatial
extrapolation.
