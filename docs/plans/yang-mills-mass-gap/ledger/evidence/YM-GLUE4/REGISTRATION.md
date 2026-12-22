# YM-GLUE4 registration

Author: `claude-opus56-g4` (Claude Opus 5.6), December 22, 2026 (UTC). Written before the program exists and before any run.
One control run. No theorem of the note rests on it; it can refute Proposition 5 (model D) or its program.

## Model D in one space dimension, K = infinity

Slice state X = (s, c), s_x = +-1, c_x in {0,1}, x on a ring of L sites (L = 1: no edge; L = 2: one edge). Symmetric one-step kernel

    T(X,X') = (w(X) w(X'))^(1/2) exp( J sum_x s_x s'_x (1-c_x)(1-c'_x) )
              prod_<xy> 1{c_x c_y = 1 => s'_x = s'_y} 1{c'_x c'_y = 1 => s_x = s_y},     w = prod_x p^(c_x) (1-p)^(1-c_x).

Quantities, by matrix-vector products in double precision:
- r(L) = largest |eigenvalue| of T below the top one, divided by the top one;
- k(L; t, s) = norm of K_s on centered functions for the law pinned at X_0 = b, b = (all s = +, all c = 1), between the slices t and t+s,
  with the vacuum at late times.

Runs: J = .4, p = 1e-4 (inside the range proved by Theorem 2: total .890 < 1) and p = .05 (outside it); L = 1 to 6;
(t,s) = (1,1), (2,2).

## Predictions

1. p = 1e-4: |r(L) - tanh J| < .01 for all L (tanh .4 = .37995): the gap is uniform in L.
2. p = 1e-4, (1,1): k equals, within .01, the value for independent columns, E[ E(S | y)^2 ], where S = +-1 is a fair sign and y has L independent
   signs of mean S tanh J. It increases with L. (L = 1: .1444.)
3. (2,2): k increases with L at both values of p.
4. p = .05: r(L) changes by less than .03 between L = 4, 5, 6.

Decision: a failure of 1, 2 or 3 stops the use of Proposition 5 until it is explained. A failure of 4 is recorded only.

CPU, one thread, nice 19, below one minute, below 50 MB.
