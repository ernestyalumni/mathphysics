# YM-R552star addendum 4 (December 21, 2026): free gauge fields

Written after the acting PI forwarded two results of YM-NA1 (note at b2773442d, read in full) and before any run below.

## What is checked

The certificates of E2 do not depend on the law. The mesh-stability and calibration statements of the note were proved for the scalar field only. The claim for vector fields is the following.

**Split bound.** Links are assigned to their base sites, as in R552bi and in YM-NA1. Take the box of base sites [0, T) x M with M = [0, L_1) x [0, L_2) x [0, L_3), links outside pinned to zero, and the split U = {t <= b}, V = {t >= a}, a <= b, h = b - a + 1. The exclusive pieces are Y = {t < a} and X = {t > b}. Let rho be the maximal correlation of the gauge-invariant functionals of Y and X. Put

- Maxwell, precision d^T d: lambda = the smallest coexact eigenvalue of the cross-section with tangential Dirichlet data, that is the sum of the two smallest of the three numbers 2 - 2 cos(pi/(L_i + 1));
- Proca, precision d^T d + mu^2 (no gauge freedom): lambda = mu^2 + the same number.

With 2 cosh(kappa) = 2 + lambda, S = a + 1 and S' = T - b - 1,

    rho^2 <= sinh(kappa S) sinh(kappa S') / ( sinh(kappa (S+h)) sinh(kappa (S'+h)) ) <= exp(-2 kappa h).

## Runs

- **E5 (exact).** For small boxes with L_i in {1, 2} (all cosines rational), Maxwell and Proca with mu^2 = 1: the inequality rho <= r for the least multiple r of 1/1000 with r^2 at least the first bound, by the signs of the pivots of an integer matrix (fraction-free elimination). The gauge is fixed inside each time slice, which leaves the fields supported in U and in V invariant.
- **F5 (floating point).** The same matrices with a bisection in r give the actual rho, to see how sharp the bound is, and also for L_i = 3.

## Predictions

1. E5 holds in every case.
2. The actual rho lies below the bound and above one tenth of it.
