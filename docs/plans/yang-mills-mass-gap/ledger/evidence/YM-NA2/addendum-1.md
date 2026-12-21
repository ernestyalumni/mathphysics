# YM-NA2. Addendum 1, after the first test run and before any production run

Output of the first run: `tests-run1.txt`. No block-pair geometry had been run.

1. **T1 passed** (extrapolated -0.27216553, one-loop -0.27216553).
2. **T2 was uninformative.** In the registered five-link model the plaquette variances are all equal, so the exact shift and the one-loop shift are both zero, and the relative criterion is 0/0. Replacement: integer multiplicities w = (w1, ..., w5) on the five plaquettes. The law stays a product of Bessel functions. T1, T2 and T3 are run for w = (1,1,1,1,1) and w = (2,1,3,1,2). The criterion is 1e-4 relative, or 1e-8 absolute when both values are below 1e-8.
3. **T3 failed, and the failure is an error in the second-order formula for pins.** The mixing sum excluded the whole top eigenspace. For an index I in the top space the first-order matrix element is a_I + b_I. The combination a_I - b_I belongs to the pair (U_I, -V_I), whose unperturbed value is -rho_0, not +rho_0. It must be kept, with the contribution (a_I - b_I)^2 / (4 rho_0) inside the braces of the formula for c. This is the general term [(a+b)^2/(rho_0 - r) + (a-b)^2/(rho_0 + r)]/2 at r = rho_0 without its first part. The flat-pin formula is not affected, since there r = rho_i rho_j < rho_0.
4. The production plan, the decision rule and the predictions are unchanged.
