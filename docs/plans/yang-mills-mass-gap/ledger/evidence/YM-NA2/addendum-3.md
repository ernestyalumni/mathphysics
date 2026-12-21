# YM-NA2. Addendum 3: corrections found by the cluster checks

Written after the pair checks C1 to C3 of the cluster engine and before any cluster other than the pair was run. Three errors in formulas were found by the checks and corrected.

1. **Transport of the trial functions** (first C1 run, `cluster-check-run1.txt`: c = -6.77 instead of +0.0320). In the forest T_i of a block, the quadratic trial functions also have higher-order terms. For the second-order term N_2 of X_l this adds sum_{a<b} (psi_b x_a - psi_a x_b) to the covariance of X_l with u_0. With this term, flat pins reproduce the pair program to all eight printed digits in every random choice of forests.
2. **Norm term for typical pins** (`cluster-check-run2.txt`). If the lowest eigenspace is degenerate, lambda_1 does not vanish on it, and second-order degenerate perturbation theory contains the extra term - lambda_1 V_1, with V_1 the first-order change of the norm. It was missing in the pair program too. **This changes the pin averages c_pins of the registered pair runs** by -0.0035 (e = (1,1,1,1)) and -0.0028 (e = (1,1,1,0)) at (2,1). No sign changes. The flat-pin values are not affected. The pair runs with pins are repeated.
3. **Trace over the eigenspace.** For typical pins, a change of forest rotates the lowest eigenspace at first order, so only the average over an orthonormal basis of the eigenspace is invariant. All pin averages are now this average. For the pair program the average over the pins already gives it, because its functions live on the exclusive parts, whose slices do not mix.

After these corrections (`cluster-check-final.txt`), at (2,1): the average over the eigenspace of the exterior-pin sum is -0.06196527 for e = (1,1,1,1) and -0.08082301 for e = (1,1,1,0), for two independent random choices of all forests. The pair program gives +0.06196527 and +0.08082301 for the correlation, which is the same with the opposite sign convention. Pure-gauge pins give zero to 1e-8.

The production plan, the decision rule and the predictions of addendum 2 are unchanged.
