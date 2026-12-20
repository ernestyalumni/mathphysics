# YM-R552opt registration: the optimal squared-generator criterion on full cubes

Registered before any code for this packet was written or run. Author: claude-opus55-r552opt.

## 1. Object

Index lattice Z^d (d = 1, 2, 4), overlapping blocks V_i of R552bi, projections Q_i = 1 - P_i. For an interior test u write D = sum_i ||Q_i u||^2 and G_delta = sum_i <Q_i u, Q_{i+delta} u> (G_0 = D, G even). Then ||A u||^2 = sum_delta G_delta. Facts used, all for a single test u:

- (K1) G-hat(k) = sum_delta G_delta cos(k.delta) = ||sum_i e^{i k.i} Q_i u||^2 >= 0 for every k.
- (K2) G_delta >= 0 when ||delta||_inf >= 2 (the two projections commute; R552bi Section 1).
- (K3) For a full cube [r]^d with patch gate g_r: T_r(G) - (g_r / r^d) 1 1^T is positive semidefinite, where T_r(G)_{z z'} = G_{z'-z}. (Weighted completed square of R552bg (3), summed over translates; any weight vector w gives one linear inequality.)

Program K(R, g): lambda*(R, g) = inf G-hat(0) over even G with G_0 = 1 and (K1), (K2), (K3) for r in R. Any test satisfies ||A u||^2 >= lambda* D, so lambda* > 0 gives the estimate R552bg (5) with rate lambda*. Single-cube threshold t*_r = sup{g : lambda*({r}, g) = 0}.

## 2. Computation

Hyperoctahedral symmetrization (exact, by convexity and invariance). Class variables G_c for the multisets of |delta_mu| with entries <= r_max - 1. Far offsets outside that range are lumped into one variable Y >= 0 that enters G-hat(0) with coefficient 1 and every (K1) cut with coefficient 1 (cos <= 1); this is a relaxation, so the LP value is a lower bound on lambda*. Cutting planes: (K3) cuts from eigenvectors of T_r(G) - (g_r/r^d) 1 1^T with negative eigenvalue (cyclic Jacobi), (K1) cuts at grid-and-refined minimizers of G-hat; box bounds |G_c| <= 1 (adjacent) and 0 <= G_c <= 1 (far), which are valid. LP: dual simplex form (revised simplex, Bland rule) whose dual multipliers are the certificate. A pass is declared only from a certificate re-verified a posteriori (residuals bounded by the box). Standard library Rust, one core, nice 19, address space cap 524288 KiB, no GPU.

Program: `Rust/exact-transfer/examples/ym_r552opt_knabe_sdp.rs`.

## 3. Checks (must pass before the main table is read)

- CK1. LP solver on a small LP with known optimum.
- CK2 (d = 1, r = 2..6). The single-cube threshold lies in [6/((r+1)(r+2)), (1 - cos theta)/kappa_1(r)] (theta = pi/(r+1), kappa_1 = 2 cot^2(theta/2)/(r(r+1))), within bisection tolerance 2e-4. Lower end: the adversary G-hat = 1 - cos k. Upper end: the sine-weight certificate of R552bg in one dimension.
- CK3 (d = 1). At g in {0.3, 0.5, 0.8, 1.0}, r = 4: the LP value is at least (g kappa_1 - (1 - c))/c - 1e-9 (the sine certificate is dual feasible).
- CK4 (d = 4). The explicit adversary G-hat = 1 - prod_mu cos k_mu (G = -1/16 on the 16 diagonal offsets, 0 elsewhere) has r^4 / (1^T T_r^{-1} 1) equal to 15/16 at r = 2 (to 1e-12), and the program prints its values at r = 3 and r = 4.

## 4. Main computation

- M1. Single-cube thresholds t*_r, d = 4, r = 2, 3, 4 (bisection on g, tolerance 1e-4, LP converged at each point: largest cut violation below 1e-9 or 400 rounds).
- M2. D1 table (certified lb and ub of `ledger/evidence/YM-R552ir-d1/grid-output.txt`) for m l in {0, 1, 2, 4, 8}: lambda for single cubes r = 2, 3, 4 and for the joint set {2, 3, 4}, at lb (pass requires a verified certificate with lambda > 1e-6) and at ub (fail requires LP value <= 1e-9 after convergence; reported with the largest violation of the adversary).
- M3 (informational). d = 2, r = 2..4 thresholds.

## 5. Predictions

- P1. CK1-CK4 pass.
- P2. CK4: the diagonal adversary at r = 4 gives a value in [0.62, 0.65] (hand estimate 0.633). Hence t*_2 >= 15/16 and t*_4 >= about 0.63.
- P3. t*_2 = 15/16 to within 2e-4 (my belief about 60 percent).
- P4. t*_4 lies in [0.63, 1.0]; my prior is [0.65, 0.85] (about 50 percent). t*_3 lies between t*_4 and t*_2.
- P5. Every massless row (m l = 0, ub values) fails for every single cube and for the joint set. A pass there would be a bug, since the massless field is gapless.
- P6. m l = 8 (lb) passes at r = 2.

## 6. Decision rule

If the joint criterion (or a single cube r <= 4) passes with a verified certificate at m l = 4 (lb values), the note states the criterion as the R552opt optimized gate, with its thresholds and certificate, and the remaining open estimate is that gate for the native law. If no single cube and not the joint set passes at m l = 4, the note reports a floor for this whole class of arguments (Gram-level squared-generator arguments using full-cube gates at r <= 4) and names the additional local input needed. Either outcome is reported. The values are for n = 2 lattices only (D1); no statement about the continuum Gaussian, the native law or SU(2).
