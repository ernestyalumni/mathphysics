# YM-NA2. Addendum 4: a full-cube series that reaches r = 4

Written after the runs [2,1,1,1], [2,2,1,1], [3,1,1,1], [4,1,1,1], [2,2,2,1] at (2,1) and before any run at n = 1. The cube [2,2,2,2] at (2,1) had printed only its Gaussian eigenvalues.

1. **What was seen.** Flat pins: c_flat > 0, relative size growing with the number of thick directions (0.060, 0.113, 0.171). Typical pins: c_pins < 0 but rising fast toward zero (-0.219, -0.143, -0.028). So **the sign for the r = 4 cube cannot be read off from these clusters**. The two effects expected to compete at larger r are the dilution of the pins (upward) and the running of the coupling between the block scale and the cube scale (downward, about -0.37 ln r relative to g_0, from 2 b_0 g^2 with g^2 = 4/beta).
2. **Memory.** The run [3,3,1,1] with pins exceeded the cap. The pin covariance is now stored in factored form. The new build must reproduce the printed digits of [2,2,1,1] and of the pair checks.
3. **New series, full cubes [r]^4 at (n, h) = (1, 1), r = 2, 3, 4.** Blocks have side 2 and overlap 1, so 256 blocks and 2244 slice links at r = 4. The quadratic sector is then solved in full, flat and typical pins, average over the lowest eigenspace. This is the only r = 4 cube within the resource cap. Its overlap ratio is h/n = 1, not 1/2, and its mesh is the coarsest possible. Blocks at index distance two share plaquettes and do not commute. The gate g_I is still defined by the same variational formula, but the far-commutation step of Theorem B is not available at n = 1, so this series is a **proxy** for the r-dependence only.
4. **Mesh comparison at r = 2:** (1,1) against (2,1), and (1,2).
5. **Rule.** The sign for the r = 4 cube at (1,1) is called as in addendum 2. A sign for g_4 of R552bi blocks (h/n = 1/2) is stated only as conjectured, and only if r = 2 agrees in sign between (1,1) and (2,1) and the r-series is monotone from r = 3 to r = 4 or does not change sign.
6. **Predictions.**
   - P11. c_pins/g_0 is larger at r = 3 than at r = 2 (confidence 65 percent).
   - P12. c_flat/g_0 is smaller at r = 4 than at r = 3 (running of the coupling; confidence 55 percent).
   - P13. c_pins > 0 at r = 4 (confidence 50 percent, that is, no prediction).
