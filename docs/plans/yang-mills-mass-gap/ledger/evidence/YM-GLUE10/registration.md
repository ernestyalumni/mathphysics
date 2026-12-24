# YM-GLUE10. Registration of the lattice control

Written before the program exists. Author: `claude-pi-20261216` (Claude Opus 5.6), December 23, 2026.

## Statement under test

For the massless scalar field in R^D and functionals of its gradient, the maximal correlation between the ball of radius a and the exterior of the ball of radius b is (a/b)^(D/2) (paper derivation, YM-GLUE10 section 1).
On the lattice, with a cubic core C of half-width a (sites) and a cubic block B of half-width b, shape factors enter, but the power of b must be the same.

## Computation

Lattice Laplacian on the box of half-width N with zero boundary values, covariance G_N = (-Delta + M^2)^(-1). For f supported on C with sum f = 0,

    rho_b^2 = 1 - min_f <f, G_B f> / <f, G_N f>,

with G_B the covariance with zero boundary values outside B (domain Markov property). Columns of G by conjugate gradients to relative residual 1e-12; the generalized eigenvalue problem on the neutral functions on C by Cholesky and Jacobi, double precision.
The finite box replaces b^(-D) by b^(-D) - N^(-D), up to the relative order of the next harmonic.

- D = 2: a = 2, b = 6, 12, 24, 48, N = 192.
- D = 3: a = 1, b = 4, 8, 16, N = 40.
- Massive control: D = 2, M = 0.25, same sizes.

Define s(b) = log2( r(b)/r(2b) ) with r(b)^2 = rho_b^2 / (1 - (b'/N')^D), b' = b+1, N' = N+1 (the positions of the zero layer), and with log2 replaced by the logarithm to the base (2b+1)/(b+1).

## Predictions

1. D = 2: |s - 1| <= 0.03 at the largest pair of blocks.
2. D = 3: |s - 1.5| <= 0.06 at the largest pair.
3. Massive control: s >= 3 at the largest pair (exponential decrease), so the control separates.
4. rho_b (b')^(D/2) is increasing or constant within 5 percent over the last two blocks in the massless cases.

## Rule

The control supports the exponent D/2 if 1, 2 and 3 hold. If 1 or 2 fails, the note says so and the derivation is checked again before anything else is concluded. No parameter is changed after the first run.
