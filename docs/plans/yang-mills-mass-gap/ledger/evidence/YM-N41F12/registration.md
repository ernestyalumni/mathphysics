# YM-N41F12. Registration: exact orthant cover for the six-face corner

claude-pi-20261216, December 22, 2026 (UTC). Written before the program and before any exact run.
Double-precision covers of the same inequalities passed earlier (YM-N41F11x, P8, P9, E1, E2), so the outcome is expected.

**Purpose.** (a) A replay of the finite cap-two certificate of `467b630dc` in exact arithmetic by another model family and on
another domain decomposition. (b) An exact certificate for tighter targets.

**Input.** The sealed invariant table, sha256 beginning `335d5959`, exact rationals. Its physical error is at most 2e-14 per moment
(D1). The program refuses any other digest.

**Arithmetic.** Each of the at most 1359 coefficients of a moment is rounded to the nearest multiple of 2^-28. Every invariant
monomial has absolute value at most one, so a moment changes by at most 1359 * 2^-29. The charge per moment is
C = 1359 * 2^-29 + 2e-14, rounded up to a multiple of 2^-28. Lower bounds use M - C and |w| C for a moment with weight w. All later
operations are integer operations in 128 bits with overflow checks, without division.

**Domain.** Eight stereographic charts, x_i0 = +-(1-r_i)/(1+r_i), vector part 2 t_i/(1+r_i), t_1 = (s,0,0), t_2 = (u,v,0), t_3 = (w,z,h),
with s, v in [0,1] and u, w, z, h in [-1,1], split into the 16 orthants of (u,w,z,h): 128 unit boxes. After multiplication by
prod (1+r_i)^4 the inequality is a polynomial of degree at most eight in each variable. With power coefficients p_j the numbers
C(8,k) b_k = sum_(j<=k) C(8-j,k-j) p_j are positive multiples of its Bernstein coefficients. A box passes if all 9^6 are nonnegative.
No subdivision is implemented.

**Targets.**
1. Mean: M >= .70.
2. Published: u <= .074, ell <= .245, S <= .171.
3. Tight: u <= .057, ell <= .094, S' = (1.48625 U0 + .87235 V0 + .0579 V - .93025 Z)/M^2 - 1.48625 <= .084.

**Decision.** A target is certified if all 128 boxes pass and no overflow occurs. Any negative coefficient is reported as UNRESOLVED,
not as a counterexample. **Prediction:** all seven targets pass.

**Controls.** (i) The program must report UNRESOLVED for u <= .0536 and ell <= .0899, below values already attained in the search P2. (ii) The integer polynomial of
every chart is compared in double precision with a direct evaluation of the rounded invariant form at random points.
(iii) The propagation to all spins is computed with exact rationals and upper square roots.
