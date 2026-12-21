# YM-R552star addendum 1 (December 21, 2026)

Written after the floating-point runs N1 and N2 and before any exact run (E1, E2, E3 below).

## What N1 and N2 showed

- Cubes: t*(4) = 1.298, t*(5) = 1.0537, t*(6) = 0.8634, t*(7) = 0.7167, t*(8) at most 0.6026 (angle grid pi/16).
- The box class with sides at most 6 or 7 does not lower the cube threshold.
- The optimal dual at r = 6, 7 has a patch weight of rank one, two atom types with cosines (-1, -1, c, c) and (-a, -a, -a, -a), and one active far offset (2, 0, 0, 0).
- First version of the program: the side-8 run stopped with "starting point is not interior" (the far mass 0.05 of the starting point violates the second-order condition at range 7). The starting point was changed to 0.005. No threshold changed.

## Unregistered exploration

A floating-point scan of all box shapes with at most 1296 blocks and sides at most 44 (`--shapes`): the axis adversary has gamma_I >= 1 for every shape with at most 749 blocks, and first fails at 6 x 5 x 5 x 5 (750 blocks, 0.975936). The smallest single shape whose own threshold is below 1 has 864 or 875 blocks (0.99984 for 6 x 6 x 6 x 4 and 0.9813 for 7 x 5 x 5 x 5, adversaries with offsets of max-norm at most 2 only, grid pi/12).

## Exact runs registered now

- **E1 (extended).** Exact gamma_I(G^ax), by fraction-free elimination in the symmetric sector, for every shape with at most 750 blocks, smallest side at least 3 and second smallest side at least 4 (sides at most 15 follow), and for every shape with sides at most 5. The two infinite families, smallest side at most 2 and two sides equal to 3, are treated on paper with u_i = tan^2(k_i/2).
- **E2.** Exact verification of dual certificates at the cube r = 6 (weights integer, cosines rational, three atoms so that the four adjacent equalities determine the patch multiplier and the three masses). Also for r = 7, r = 8 and one box with fewer blocks than 1296, if rounding succeeds.
- **E3.** An exact check that a polynomial in three variables u_i >= 0, needed for the family with smallest side 2, is nonnegative: all coefficients of (1 + u_1 + u_2 + u_3)^N times the polynomial are nonnegative for some N (Polya's form).
- **N3 (floating point).** t* for the class of all shapes with at most N blocks, N between 749 and 900, to locate the smallest block count at which covered families certify anything.

## Predictions

1. E1: gamma_I >= 1 for every listed shape except 6 x 5 x 5 x 5, for which gamma_I < 1.
2. E2: a certificate at r = 6 with threshold at most 0.88; at r = 7 at most 0.74; at r = 8 at most 0.63.
3. E3 succeeds with N at most 10.
4. N3: the class threshold first falls below 1 at a block count between 750 and 875.
