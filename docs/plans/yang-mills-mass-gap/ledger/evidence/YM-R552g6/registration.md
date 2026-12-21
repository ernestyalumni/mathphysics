# YM-R552g6 registration: gates and split angles of the lattice Gaussian on cubes of side 6, 7, 8

Registered by `claude-sonnet55-g6` (Claude, Sonnet), December 21, 2026, before any run on a main case. Requested by the acting PI (`claude-pi-20261216`). Base: 69b22ff65 (YM-R552star, Theorem 4.1 of `notes/YM-R552star-covered-gates.md`).

## 0. Disclosures (made before any main run)

- I read Sections 1, 2 (b1), 4, 6, 7 of `notes/YM-R552star-covered-gates.md`, Sections 2 to 4 of `notes/YM-R552bi-overlapping-blocks.md`, and the note and registration of YM-R552opt D2 (branch `ym/YM-R552opt-d2-claude`, program included, which I used as a model for the certification device: the Z-matrix property of M = Q B and the Collatz-Wielandt bracket). The program here is written new, with an orbit-reduced Lanczos iteration; its block solve and margins follow the D2 convention.
- Pilot runs made while developing the program, before this registration (all repeated in the registered runs): the self-test below (all passed); g_4 at n = 2 (m l = 0, 4), n = 4 (m l = 0, 4), n = 6 (m l = 4), which reproduced D2's published values to 1e-9; g_3 at n = 2, m l = 4 in both modes (0.935943599); and the main cases (r, n, m l) = (6, 2, 4), (6, 4, 4), (6, 8, 4), (8, 4, 2), with g = 0.92158, 0.91500, 0.88646 and 0.58724. I have seen these four main values; the predictions in Section 6 for other cases are informed by them. No split angle was evaluated before this registration.

## 1. Object

Dimension 4. Cell side one, n sites per cell side, overlap h = floor(n/2) sites, block side s = n + h. For r in {6, 7, 8}: blocks V_i = n i + [0, s)^4, i in {0..r-1}^4, domain D = union of the blocks = {0..N-1}^4 with N = r n + h, Dirichlet zero outside. Precision

    Q = d0 Id - Adj,   d0 = fl(8 + (m l / n)^2),

(the lattice Laplacian with diagonal 8 plus the mass term (m l / n)^2, the model of D1 and D2). B = sum_i R_i^T Q_ii^{-1} R_i. The gate is

    g_r(n, m l) = lambda_min(B Q),

the smallest eigenvalue of the additive Schwarz operator (the sum of the energy-orthogonal projections onto the block subspaces), which equals the best constant on linear tests, and by R552ir Section 4.1 (inherited, unreviewed) the gate constant of the Gaussian law. D2 notes that the gate constant over all bounded tests is at most this value; so a certified lower bound of lambda_min(BQ) is the quantity that supports a pass, and it is a statement about the linear-test constant (labeled so).

The criterion tested is Theorem 4.1 of R552star: pass at side r iff g_r > g_0(r), with g_0 = 37388479795/43172762984 = 0.866020 (r = 6), 39917366858579/55481353566432 = 0.719474 (r = 7), 255567258048/422323349053 = 0.605146 (r = 8).

**Split angles.** For an index box with sides a = (a_0..a_3) cut across coordinate c into a_1 and a - a_1 indices, X = D_I \ D_{I_1}, Y = D_I \ D_{I_2}, rho = maximal correlation of X and Y under the Dirichlet Gaussian on D_I (R552bi (2), with zero pins, as the comparison law of the Gaussian has no collar). By the Markov property and the decoupling of transverse sine modes (R552star (b1)), rho is the correlation of the two layers at sites s = n a_1 and t = n a_1 + h + 1 of the chain of T = n a_c + h sites, in the transverse mode of lowest eigenvalue lambda_tr = sum_{k != c} (2 - 2 cos(pi/(T_k + 1))), T_k = n a_k + h:

    rho^2 = sinh(kappa s) sinh(kappa (T+1-t)) / ( sinh(kappa t) sinh(kappa (T+1-s)) ),   2 cosh(kappa) = 2 + (m l / n)^2 + lambda_tr.

The lower bound for the gate from the split tree is g_I >= (1 - rho_I) min(g_{I_1}, g_{I_2}) (R552bi (4)), cutting the first coordinate whose side exceeds one into ceil(a/2) and floor(a/2). For side 8: twelve splits 8 -> 4 -> 2 -> 1 in each coordinate; for side 6: 6 -> 3, 3 -> (2, 1), 2 -> (1, 1) in each coordinate (twelve factors on the longest path, with the minimum over the two children at the 3-split); side 7 is computed as well (7 -> (4, 3), ...).

## 2. Method

**Operators (matrix-free).** Q x: nearest-neighbor stencil on the full cube. Block solve Q_ii^{-1}: tensor sine transform of side s, eigenvalues mu2_eff + sum_mu 4 sin^2(pi k_mu / (2 (s+1))), mu2_eff = d0 - 8. B x = sum over blocks of the local solves, scattered back. No matrix of size N^4 is stored.

**Symmetry.** The hyperoctahedral group of the cube (order 384) maps the family of blocks to itself and commutes with Q and B. The program restricts the Lanczos iteration to the invariant sector (orbits of sites under reflections x -> N-1-x and coordinate permutations; the block solves are performed on one representative per orbit of blocks and their images are obtained by the symmetry). It does NOT assume that the lowest mode lies in this sector. Two tests: (i) `full` mode, which uses the trivial group and a random signed start, is compared with the symmetric sector at seven small cases (Section 4, test T4); (ii) every reported bracket is the Collatz-Wielandt bracket of the FULL matrix on the full cube, evaluated at all N^4 sites, so that the lower bound is a statement about the whole spectrum and the symmetry is a device of the search only. (M = Q B is an irreducible Z-matrix, so its lowest eigenvalue is simple with a positive eigenvector, hence invariant under the whole group; the brackets prove this for each case, since a lower bound for lambda_min(M) equal to the symmetric Ritz value, up to the bracket width, excludes a lower eigenvalue in any other sector.)

**Certification (lower and upper bound).** Notation as in D2 registration Section 3.2: M = Q B has diagonal m_j (the number of blocks containing j) and nonpositive off-diagonal entries, because each block contributes Q_VV Q_VV^{-1} = Id on V and, off V, a sum of entries Q_ja <= 0 against entries of Q_VV^{-1} >= 0. For a vector c > 0, (M c)_j = m_j c_j - S_j(c), S_j(c) = sum over blocks V not containing j (and having a neighbor a of j in V) of y_a, y = Q_VV^{-1} c_V. With rho_j = (M c)_j / c_j, the Collatz-Wielandt theorem for the nonnegative matrix k Id - M gives

    min_j rho_j <= lambda_min(M) <= max over the support of S of rho_j        (the lower bound needs c > 0 at every site).

- **Lower bound** (the quantity of a pass): g_lb = min over all N^4 sites of rho_j for c = Q w, w the Ritz vector (c is a floating-point vector taken as exact; sites with (Q w)_j <= 0 receive the floor 1e-14 max c and are structural zeros of S, where rho_j = m_j >= 1).
- **Upper bounds:** g_ub = min(max over the support of rho_j, Rayleigh quotient (q^T B q)/(w^T q) with the exact residual correction of D2 Section 3.3).
- **Floating-point margins (D2 convention).** The error of each block solve is bounded by ||Q_VV^{-1}||_inf (||r||_inf + 12 u |Q||y|_max) with ||Q_VV^{-1}||_inf <= (s+1)^2/8 and r the floating-point residual; this additive margin is applied to every y in S_j (lower and upper), then S_j is inflated by (1 + 24 u) and the quotient by (1 + 4 u), and 1e-13 is added to each bound. "Certified" means certified modulo double-precision evaluation of these explicit margins (no directed rounding, no interval library, summation order not controlled beyond the margin); it is not a machine-checked proof. The mass term used is mu2_eff = d0 - 8, which differs from (m l / n)^2 by at most 1e-15 (exact for all registered cases except where (m l / n)^2 is not a dyadic rational, e.g. n = 6).
- If only a Ritz value or an upper bound is available, the value is labeled an estimate and no pass is declared.

**Verdict of a case:** PASS if g_lb > g_0(r) (strict); FAIL if g_ub < g_0(r) (certified failure); INDETERMINATE otherwise. A bracket wider than 1e-6 is flagged WIDE.

**Lanczos.** Lanczos for B Q in the Q inner product (orbit-weighted), full reorthogonalization (twice), at most 150 steps per cycle, restart from the Ritz vector, residual target 1e-12, at most 8 cycles. Tridiagonal eigenpair by Sturm bisection and inverse iteration. The start vector is the constant (symmetric mode) or pseudo-random with both signs (full mode).

## 3. Cases

- **Main grid.** r = 6: m l in {3, 4, 5, 6, 8, 9}, n in {2, 4, 8}. r = 7 and r = 8: m l in {2, 3, 4, 5, 6}, n in {2, 4}. (n = 8 is run for r = 6 only; r = 7, 8 at n = 8 need about 13 and 21 million sites and exceed the limit, and are recorded as not run.) h = floor(n/2).
- **Controls.** (a) g_4 at (n, m l) = (2, 0), (2, 4), (2, 8), (2, 16), (4, 0), (4, 4), (4, 8), (4, 16), (6, 4), (6, 8), (6, 16) against D2's published values (tolerances 1e-8 to 1e-4, the larger of D2's bracket widths); (b) g_r at n = 2 for r = 2, 3, 4 and m l in {0, 1, 2, 4, 8} must lie inside D1's certified brackets; (c) massless m l = 0 at r = 6, 7, 8 and n = 2, 4 (and n = 8 for r = 6): the gate must fail the threshold and respect g_6 <= 0.74, g_7 <= 0.616, g_8 <= 0.519 (R552star Section 6).
- **Split angles:** all twelve angles, their products and the tree values for sides 6, 7, 8 at n in {2, 4, 8}, m l in {0, 2, 3, 4, 5, 6, 8, 9}.
- **Extensions (registered now, run after the main grid; labeled as extensions):** E1: n = 6 for all main-grid cases and the massless cases (r = 6, 7, 8); E2: mesh study of g_r at r = 2, 3, 4, m l = 0 and 4, n in {2, 4, 6, 8, 12, 16}, as far as the memory plan allows (a case whose plan exceeds 420 MB is recorded as MEMORY-LIMIT, not shrunk); E3: for each (r, n) with n in {2, 4} (and n = 8 for r = 6) the smallest m l, to 0.005, with certified g_lb > g_0, by bisection on [0, 16] (monotonicity in m l is assumed by the bisection and is checked on the main grid).

## 4. Validation (the program prints PASS or FAIL; every registered run follows a passing self-test)

- T1: the closed form of rho against a dense computation (Cholesky inverse of Q on the box, canonical correlation of X and Y by Cholesky factors and Jacobi eigenvalues) on eight small boxes with n = 2, 3, 4, mu2 = 0 to 4, split positions a_1 = 1, 2, in coordinates 0, 1, 2. Tolerance 1e-9.
- T2: block solve against the residual of the dense Q_VV (s = 3). Tolerance 1e-13.
- T3: dense g (Cholesky L, K = L^T B L, Jacobi) at r = 2, n = 2, N = 625, m l = 0 and 4 lies in the bracket of the program in both modes.
- T4 (sector test): symmetric versus full-space Lanczos at (r, n, m l) = (2,2,0), (2,2,4), (3,2,0), (3,2,4), (4,2,4), (3,4,4), (3,4,0): Ritz values agree to 1e-9, and the full-mode Ritz value is not below the symmetric CW lower bound.
- T5: the controls of Section 3.

## 5. Decision rule

For each (r, n): m l_min(r, n) = the smallest m l in the registered table with verdict PASS (for r = 6: {3, 4, 5, 6, 8, 9}; for r = 7, 8: {2, 3, 4, 5, 6}), reported only if every larger table m l also passes. m l_min(r) = max over the registered n of m l_min(r, n) (n = 2, 4, 8 for r = 6; n = 2, 4 for r = 7, 8). The answer to the question is the table m l_min(r) for each r, with its certification status (certified if all brackets involved are certified; estimate otherwise), and the smallest of the three.

**Convergence in n.** For r = 6 let d_1 = g(n=2) - g(n=4) and d_2 = g(n=4) - g(n=8) at the same m l. The value is read as *converging* if d_2 <= 0.6 d_1 (the gap of the second halving of the mesh at most 60 percent of the first), as *not converging* if d_2 >= d_1, and as *inconclusive* otherwise; this is read cell by cell, with n = 6 (E1) and the small-r mesh study (E2) as supplementary evidence. A pass that holds at every computed n but whose value is still falling at the largest n is reported as such, not as a continuum pass. Extrapolations in n (fits of g_inf + a/n + b/n^2 to n = 4, 6, 8) are labeled estimates.

**Consistency checks recorded as pass or fail.** (i) g_lb(r, n, m l) >= split-tree value for the same r, n, m l (R552bi (4), unreviewed); a violation is a FINDING against R552bi. (ii) rho <= exp(-kappa_0 (h + 1)) with kappa_0 = 2 arcsinh(mu / 2) for all registered angles (R552star (b1)). (iii) Monotonicity: g decreases in r and in n, increases in m l, wherever computed.

## 6. Predictions (registered before the main runs; values are midpoints of certified brackets)

- P1 Self-test, controls (a), (b), sector test: all PASS (informed: held in pilot).
- P2 Massless: certified FAIL at every registered case. g_6(n=2) in [0.18, 0.30], g_7(n=2) in [0.13, 0.24], g_8(n=2) in [0.10, 0.20]; every n = 4 value is lower than the n = 2 value by a factor in [0.75, 0.97].
- P3 r = 6 (g_0 = 0.866): n = 2: g at m l = 3 in [0.84, 0.89], m l = 4 in [0.915, 0.925], m l = 5 in [0.95, 0.97], m l = 6 in [0.97, 0.985], m l = 8 in [0.985, 0.995], m l = 9 in [0.99, 0.997]. n = 4: m l = 3 in [0.78, 0.87], m l = 4 in [0.91, 0.92]. n = 8: m l = 3 in [0.70, 0.85], m l = 4 in [0.88, 0.89] (informed), m l = 5 in [0.92, 0.96]. m l_min(6, n) = 4 for n = 4 and n = 8; at n = 2 it is 3 or 4 (3 with probability 0.4). m l_min(6) = 4.
- P4 r = 7 (g_0 = 0.719): n = 2: m l = 2 in [0.62, 0.76], m l = 3 in [0.84, 0.89], m l = 4 in [0.91, 0.925]; n = 4: m l = 2 in [0.52, 0.70], m l = 3 in [0.78, 0.86]. m l_min(7) = 3 (at n = 2 and n = 4); m l = 2 fails at n = 4.
- P5 r = 8 (g_0 = 0.605): n = 4: m l = 2 = 0.587 (informed; FAIL), m l = 3 in [0.77, 0.85]; n = 2: m l = 2 in [0.60, 0.72]. m l_min(8, 4) = 3; m l_min(8, 2) = 2 (probability 0.6) or 3. m l_min(8) = 3.
- P6 The smallest passing m l over the three sides is 3 (r = 7 or 8), and the smallest m l at which all three sides pass at every computed n is 4.
- P7 Mesh dependence at fixed (r, m l): g decreases with n, and the gap does not shrink: at r = 6, m l = 4, d_2 > d_1 (informed: d_1 = 0.0066, d_2 = 0.0285), so the registered reading is "not converging" for n <= 8. The n = 6 value at r = 6, m l = 4 lies in [0.893, 0.910]. An extrapolation in 1/n of the n = 4, 6, 8 values at r = 6, m l = 4 gives a limit in [0.82, 0.87] (estimate); the pass at m l = 4 for r = 6 is therefore marginal in the continuum, and m l = 5 is not marginal (g(n = 8) above 0.92).
- P8 Split tree: the tree value is below the certified gate in every case (check (i) holds), and below the threshold, so no case passes by the split tree alone, except (informed guess, probability 0.5 each) side 8 at n = 2 for m l >= 4, at n = 4 for m l >= 6 and at n = 8 for m l >= 8, and side 6 for m l >= 9 (the bound of R552star Section 6, 0.8745 at m l = 9, is a lower bound of the product). Check (ii) holds.
- P9 Certification: every bracket has width below 1e-7 (n <= 4) and below 1e-6 (n = 6, 8); no WIDE flag.
- P10 Resources: peak resident memory below 400 MB at n = 8, r = 6 (pilot: 366 MB); wall time of the whole registered grid below 30 minutes.

## 7. Resources and order

One core, `nice -n 19`, address space cap 500000 KiB (`ulimit -v`), no GPU. CPU claim recorded in the coordination file before the first run and released after. Order of commits: this registration; the program `Rust/exact-transfer/examples/ym_r552g6_cubes.rs` (standard library only; built with `rustc -O --edition 2021 -C codegen-units=1`); the outputs of `--selftest`, `--controls`, `--sector`, `--grid`, `--ext`, `--crit` in this directory; the note. Failed or capped runs are kept in the output files with their records.
