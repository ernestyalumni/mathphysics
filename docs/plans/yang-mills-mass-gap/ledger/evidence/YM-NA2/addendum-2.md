# YM-NA2. Addendum 2: the cube gate and the crossing-covered star

Written after the pair-gate runs at (2,1), (3,1), (3,2), (4,1) and before any code for block clusters. Reason: the acting PI redirected the packet. YM-CROSS (a50c6558a) finds that the corner-pair deviation tends to the ultraviolet constant 1/2, so the pair gate is kept only as a check of that claim. The main question is now the r = 4 cube gate g_4, and the smallest family of blocks whose interior crossings are all covered.

## 1. Quantity

For a finite set I of block indices, D_I = union of V_i, A = sum_{i in I} Q_i, and flat or typical pins outside D_I, let g_I be the smallest eigenvalue of A on functions orthogonal to constants. Then g_I = g_0 + c_I/beta + O(beta^-2) on the branch that starts at the lowest linear function u_0. **Sign convention: c_I > 0 improves the gate, c_I < 0 worsens it.** For a pair, c_I = -c_flat of the registration.

*Smallest covered family.* The three blocks {00, 10, 01} in a plane leave the crossing of two upper faces on the boundary of the union uncovered. The four blocks {0,1}^2 cover all interior crossings. So the smallest covered family that contains a corner pair is I = [2] x [2] x [1] x [1].

*Formula.* Let phi be the lowest Gaussian eigenfunction as a field, normalized by phi^T Q phi = 1.

    c_I = [sum_i E Var_i(u_0) - g_0 Var(u_0)]_2 - < F, (S - g_0)^{-1} F >,

- [.]_2 is the one-loop coefficient. In the conditional variances the background from outside the block has the covariance of the full law, so tadpoles carry the full propagator D, and the bubble carries D D - G_i G_i with G_i = D - D_i.
- F is the cubic vertex between u_0 and the quadratic functions, and S is the action of A on them. This term always lowers the gate.
- Typical pins add the covariance of the background from outside D_I, and a mixing with the other linear functions, which also lowers the gate.

*Gauge.* For a cluster no single spanning forest makes every block update a resampling of its own remaining links. Each block is therefore treated in its own forest T_i. The function u_0 is fixed in a common forest T, and it is a nonlinear function in the coordinates of T_i: X_l = log(g_p U_l g_q^-1), with g the T-path holonomies. The second- and third-order terms of this logarithm enter the one-loop coefficient and F. The final c_I must not depend on T or on T_i.

## 2. Checks before production

- **C1.** The cluster engine on the pair I = {0, e} at (2,1), with forests T for which the nonlinear transport terms do not vanish, must return -c_flat and minus the pin sum of the pair program to 1e-6 relative (limit set by the iterative solver).
- **C2.** Two random choices of all forests give the same c_I to 1e-6 relative.
- **C3.** Pure-gauge pins give zero second-order change.

## 3. Production

(n, h) = (2, 1) unless stated.

- Stars and their thickenings: [2,2,1,1] (also at (3,1)), [2,2,2,1], [2,2,2,2].
- Growth in the number of blocks: [2,1,1,1], [3,1,1,1], [4,1,1,1]; [3,3,1,1], [4,4,1,1].
- Typical pins for the clusters that fit the memory cap.
- The cube [4,4,4,4] at (2,1) has 22148 link variables. The quadratic sector then has about 2.5e8 dimensions and does not fit. A direct treatment is attempted only if an upper bound from trial functions turns out to be decisive. Otherwise its sign is an extrapolation and is labeled so.

## 4. Decision rule

- The sign for a cluster is called if |c_I| exceeds 1e-5 and ten times the forest discrepancy.
- **Gate worsens (direction unfavorable to Q_B)** if c_I < 0 for the largest clusters computed, for flat and typical pins, for the Wilson and the Manton action. **Improves** if c_I > 0 for all of these. **Mixed** otherwise.
- For [4,4,4,4] a sign is stated only as conjectured, and only if c_I/g_0 is monotone in the cluster size with the same sign at the two largest sizes of each series.

## 5. Predictions

- P7. C1 to C3 pass.
- P8. For flat pins c_I/g_0 decreases as the cluster grows (r = 2, 3, 4 in one and in two directions). Reason: the lowest mode compares fluctuations at the cluster scale with conditional fluctuations at the block scale, and asymptotic freedom makes the first relatively larger. Confidence 65 percent.
- P9. c_I < 0 for typical pins on every cluster. Confidence 75 percent.
- P10. The sign for flat pins on the star [2,2,1,1] is positive, as for the pair. Confidence 55 percent.

## 6. Resources

As before: one core, nice 19, address space cap 500000 KiB, no GPU. Estimated 1 to 2 hours in total.
