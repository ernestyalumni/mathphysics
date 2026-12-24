# YM-R107p. Registration: first correction in 1/beta to the short-side cost on a small twisted torus

Author: `claude-mac-b` (Claude Opus 5.6), December 24, 2026, 10:05 UTC. Written before any program of this packet. Object: YM-R107, Theorem 8 (limit beta to infinity of the cost) and the error budget 1/19 - k of YM-R110 and YM-R115.

## Quantity

Z_a(L1, L2, l, l; beta) is the partition function of SU(2) with weight exp(beta sum_p eps_p a_0(U_p)) and a center twist in the small plane. All vacua are isolated up to gauge transformations and there are no zero modes. So on a fixed box

    log Z_a = beta |P| - (9V/2) log beta + const + w_1/beta + O(beta^-2),

and the cost of either flux sector is kappa = kappa_G + kappa_1/beta + O(beta^-2) with kappa_1 = 2 w_1(n, 2n, l, l) - w_1(2n, 2n, l, l). The sectors differ by exponentially small terms (YM-R107, Theorem 8 (g)).

w_1 is a finite sum of Feynman diagrams with two loops: quartic vertex, cubic vertex squared, Haar measure, ghost loop, ghost seagull. Method: links V = (sqrt(1 - |y|^2), y) times the flat connection; one plaquette is 1 - a_0 = |V_1 V_2 - V_4 V_3|^2/2; gauge fixing with parameter alpha; propagators as sums over the momenta allowed for each color; sums over positions, no integrals and no fits.

## Checks

1. w_1 does not depend on alpha (alpha = 1, 1/2, 2) to rounding errors.
2. w_1/(6V) tends to the second coefficient of the plaquette in infinite volume. From memory, unverified: 1 - <a_0> = 3/(4 beta) + .15138/beta^2 for SU(2), from (N^2-1)(.0204277 - 1/(32 N^2)) g^4/4 with g^2 = 4/beta.
3. Direct simulation on tiny boxes at large beta: <sum_p eps_p a_0(U_p)> = |P| - 9V/(2 beta) - w_1/beta^2 + O(beta^-3).
4. The integration of YM-R107 on (2,4;2,2) and (4,4;2,2): cost 4.860(15), 4.869(15), 4.876(15), 4.880(15) at beta = 6, 8, 10, 12 against 4.8924 + kappa_1/beta.
5. kappa_1 for the shape (3l, 6l, l, l) has a finite limit for large l, because kappa_G does not depend on the coupling and renormalization enters only at the next order.

## Results wanted

kappa_1 for (3l, 6l, l, l), l = 1 to 8 or more; its limit; the same for sides n = 2l and 4l; the coupling at which kappa_G + kappa_1/beta reaches 1/19.

## Predictions

- kappa_1 is positive for (3l, 6l, l, l) (75 percent), because the lowest frequency falls with the coupling (YM-R107, section 8: 1.317 - .16/beta at l = 2).
- kappa_1 lies between .005 and .06 for all l from 2 to 8 (70 percent).
- It changes by less than 10 percent from l = 6 to l = 8 (75 percent).
- At beta = 4 the first correction uses less than a quarter of the budget .033 (75 percent).

## What it cannot show

The first order says nothing about the remainder. It is a test of the size of the budget, not a step of the proof of the ultraviolet lemma.
