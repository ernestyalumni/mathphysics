# YM-R552opt D2 registration: mesh refinement of the corner-pair gates and of g_4 for the four-dimensional lattice Gaussian

Registered before any code for this packet was written or run. Implementer: `claude-sonnet55-d2` (Claude, Sonnet). Design: Section 8 of `notes/YM-R552opt-patch-criterion.md`, followed as written. Requested by Codex; the result is to be reviewed by Codex.

## 0. Disclosures on independence (made before any run)

- I read all of `notes/YM-R552opt-patch-criterion.md` and `notes/YM-R552ir-d1-gaussian-separation.md`, as the assignment requires. Those notes print the n = 2, 3, 4 point values of the pair gates (R552opt Section 5, A7) and D1's certified n = 2 brackets of g_4. I have therefore seen them. The predictions of Section 6 for n = 4 and for g_4 at n = 2 are informed by them and are not blind; the predictions for n = 6 and 8, for h/n = 3/4, and for the cube gate at n = 4 are blind.
- I have not opened `ym_r552ir_d1.rs`, `ym_r552ir_controls.rs`, `ym_r552opt_knabe_sdp.rs`, or any output file of D1 or R552opt other than what the two notes quote. The program is written from the definitions of Sections 4 and 7 of the R552opt note only. The n = 2 comparison with D1's brackets and with the A3/A7 point values is made only after this packet's own results are committed (Section 5, item V9).

## 1. Object

Dimension d = 4 (d = 1, 2 only for validation). Physical cell side one, n sites per cell side, integer overlap h. Block side s = n + h. Blocks V_a = n a + [0, s)^4, a in Z^4 (R552bi). For a finite index set I, the domain is D(I) = union of V_a over a in I, with Dirichlet zero pins on every site outside D(I). The comparison law on D(I) is the Gaussian with precision matrix

    Q = d0 * Id - Adj_D,   d0 = fl(8 + mu2),   mu2 = (m l / n)^2 in lattice units,

where Adj_D is the adjacency of the graph of nearest neighbors inside D. The model mass term is the double-precision number mu2_eff = d0 - 8 (exact subtraction), which differs from (m l / n)^2 by at most 1e-15. This is the continuum-normalized fixture of D1 (Q = L + (m l / n)^2, with L the graph Laplacian with diagonal 8 and Dirichlet zero outside), without D1's code.

For each block V_a (a in I) let Q_aa be the principal submatrix of Q on V_a and B = sum_a R_a^T Q_aa^{-1} R_a (R_a restricts to V_a). Then

    g(I) = lambda_min(B Q)

is the best constant for linear tests u(x) = c . x in g Var(u) <= sum_a ||Q_a u||^2 (P_a is the conditional expectation given everything outside V_a, Q_a = 1 - P_a). Indeed Var(u) = c^T Q^{-1} c and sum_a ||Q_a u||^2 = c^T B c (computed in Section 3). Inherited, unreviewed: for Gaussian laws the gate constant over all bounded invariant u equals this linear-test constant (R552ir Section 4.1). It is not re-proved here. The gate constant is at most g(I) in any case, so the inheritance matters only for the direction of the Lambda test (upper bounds on delta).

Quantities:

- g_4 = g([4]^4), cube domain of side 4 n + h.
- delta_s = 1 - g({0, e}) for e in {-1,0,1}^4 with s nonzero entries. The gate depends only on s (hyperoctahedral symmetry of the geometry), so e_3 = (1,1,1,0) and e_4 = (1,1,1,1) represent the classes. Domain: V_0 union V_e, N = 2 s^4 - (overlap) sites; for e_4 the overlap is h^4, for e_3 it is h^3 s.
- Lambda_lb = (32/21) g_4^lb - 2/3 - 16 delta_3^hi - 6 delta_4^hi, where ^lb is a certified lower bound of g_4 and ^hi a certified upper bound of delta (that is, 1 minus a certified lower bound of g).

## 2. Grid

The design's grid, with the following completions made now.

| Quantity | n | h (h/n = 1/2) | h (h/n = 3/4) | m l |
|---|---|---|---|---|
| delta_3, delta_4 | 4, 6, 8 | 2, 3, 4 | 3, 6 at n = 4, 8; at n = 6 both h = 4 and h = 5 (3n/4 = 4.5 is not an integer) | 0, 4, 8, 16 |
| g_4 | 2, 4 | 1, 2 | 3 at n = 4; none at n = 2 (3n/4 = 1.5) | 0, 4, 8, 16 |

- Extension E1 (outside the design; run only after the grid, only if the memory plan of Section 5 allows it): g_4 at n = 6 (h = 3) and n = 8 (h = 4), m l in {4, 8, 16}. Labeled extension in the note.
- For the pair gates at h/n = 3/4 and n = 6, the two bracketing overlaps h = 4 (h/n = 0.667) and h = 5 (0.833) are both run. Section 4 states how the decision rule treats them.
- Also run, as reproduction points and for the validation of Section 5: pair gates at n = 2 (h = 1) and n = 3 (h = 1), all four classes s = 1, 2, 3, 4, at m l in {0, 4, 8}. They are not part of the decision rule.

## 3. Matrix-free operators and certification

Everything below is exact mathematics for the exact real matrix Q with diagonal d0. Floating-point evaluation is controlled as stated in item 3.4.

**3.1 Operators.** Vectors live on the bounding box of D with a one-site zero halo; sites outside D hold zero.

- Q x: seven-point-per-axis stencil (d0 x_j minus the 2d neighbors), evaluated on D.
- Block solve y = Q_aa^{-1} z for a cube V_a: Q_aa is exactly the Dirichlet cube operator (sum over axes of tridiagonal(2, -1) on s sites) plus mu2_eff Id. It is diagonal in the sine basis, with eigenvalues lambda_k = mu2_eff + sum_mu (2 - 2 cos(pi k_mu / (s + 1))). The solve applies the orthonormal one-dimensional sine matrix along each axis, divides by lambda_k, and transforms back. Cost 2 d s^(d+1) per block. No matrix of size N is ever stored.
- B x = sum_a R_a^T (Q_aa^{-1} R_a x). For the Lanczos operator M_w = B Q (self-adjoint in the Q inner product) one step costs one B and two Q applications.

**3.2 The Z-matrix theorem (the certification device).** Put M = Q B (same spectrum as B Q; real, positive; lambda_min(M) = g).

- (a) M_jj = m_j, the number of blocks containing the site j.
- (b) M_jl <= 0 for j != l. Reason: for a block V containing l, the contribution to M_jl is sum_{a in V} Q_ja (Q_VV^{-1})_{al}. For j in V it is the Kronecker delta (Q_VV Q_VV^{-1} = Id), hence zero off the diagonal. For j not in V it is a sum of Q_ja <= 0 against the entries of Q_VV^{-1}, which are >= 0 because Q_VV is a nonsingular M-matrix. Blocks not containing l contribute nothing.
- (c) For a vector c > 0, (M c)_j = m_j c_j - S_j(c), with S_j(c) = sum over blocks V not containing j of the y_a, a the (at most one) neighbor of j inside V, y = Q_VV^{-1} c_V. All terms are nonnegative.
- (d) With k >= max m_j put A = k Id - M, a nonnegative matrix. Its spectral radius is k - lambda_min(M) = k - g (real spectrum; the Perron eigenvalue is real and equals the largest k - lambda). The rows of D^{-1} A D, with D = diag(c), c > 0, have sums k - (Mc)_j / c_j. Since the spectral radius is at most the maximum row sum and at least the minimum row sum of a nonnegative matrix (power argument: A c <= tau c implies ||A^n c|| <= tau^n ||c||; A c >= tau c on the support of a nonnegative c implies the reverse), for every c > 0

      min_j rho_j <= g <= max_j rho_j,   rho_j := (Mc)_j / c_j = m_j - S_j(c) / c_j.

  The upper bound g <= max over the support holds for every c >= 0, c != 0. The lower bound needs c > 0 on all of D.

So both certified bounds need only block solves and stencil sums: no inertia test and no matrix. The bounds are sharp exactly when c is the Perron vector and the ratio rho_j is flat. For a site j that is adjacent to no block not containing it, S_j = 0 and rho_j = m_j >= 1 > g; the exact eigenvector therefore vanishes there. Such sites receive a small positive floor only.

**3.3 Rayleigh upper bound.** For any real v and q = Q v, g <= (q^T B q) / (v^T Q v) = (sum_a q_a^T Q_aa^{-1} q_a) / (v . q). With y the computed solve and r = q_a - Q_aa y its residual, q^T Q_aa^{-1} q = 2 q.y - y^T Q_aa y + r^T Q_aa^{-1} r exactly, and the last term is at most ||r||^2 / lambda_min(Q_aa) with lambda_min(Q_aa) >= mu2_eff + 2d (1 - cos(pi/(s+1))). This is quadratically accurate in the eigenvector error, and is valid for any vector.

**3.4 Floating-point margins (the convention of D1).** "Certified" means certified modulo a double-precision evaluation of explicit margins, with no directed rounding and no interval library; it is not a machine-checked interval proof. In detail:

- Block solves: after each solve the residual r = z - Q_aa y is computed in floating point. The true solve error is bounded by ||Q_aa^{-1}||_inf (||r||_inf + 12 u (|Q_aa||y|)_max), where u = 2^-53 and ||Q_aa^{-1}||_inf <= (s+1)^2 / 8 (proof: w_j = sum_mu z_mu (s + 1 - z_mu) / 8 satisfies Q w >= 1 componentwise, and Q_aa^{-1} >= 0). This is an additive margin per block, added to every y_a in the sums S_j; S_j is then inflated by (1 + 16 u) for the summation and the division.
- The sine matrix is computed by `sin` with relative error of a few u; its inexactness is covered by the residual test above, since the residual is evaluated with the exact stencil.
- Rayleigh bound: dot products are accumulated with compensated summation and inflated by (1 + 4 N u); the residual term of Section 3.3 is added with a factor 2.
- Vectors c are floating-point numbers taken as exact. Positivity c_j > 0 is checked.
- The mass term: the model mass is mu2_eff (Section 1). The effect of the difference to (m l / n)^2 (below 1e-15 absolute) on g is estimated by recomputing the bracket with mu2 perturbed by 1e-9 relative (check V7): if g moves by less than 1e-8, the 1e-15 difference moves it by less than 1e-14, far below any bracket width. This is a sensitivity estimate, not a bound.

What is **certified** (modulo item 3.4): g^ub = min(Rayleigh bound, max over the support of rho) and g^lb = min over D of rho, for the exact matrix with diagonal d0, hence the bracket of lambda_min(B Q) and the bracket [1 - g^ub, 1 - g^lb] of delta. What is **estimated only**: the identification of lambda_min(B Q) with the gate over all bounded invariant tests (inherited, Section 1); every extrapolation in n; every Ritz value before its bracket; the iteration counts; the sensitivity to the mass-term rounding.

**3.5 Finding the vector c.** The bounds above are valid for any positive c and are tight only for a good one. Algorithm (a heuristic; it affects only tightness, never validity):

1. Lanczos on M_w = B Q in the Q inner product with full reorthogonalization, restarted from the current Ritz vector, to a residual of 1e-10 or a cap of 600 Lanczos steps in total (cube) or 300 (pair).
2. c = Q v (the c-space vector of the Ritz pair). Set the entries that are not positive to a floor 1e-14 * max(c).
3. Positivity-preserving polishing: the Jacobi step c_j <- S_j(c) / (m_j - theta) (theta = current lower estimate of g minus 1e-9), alternated with the Lanczos Ritz vector, until the width of the bracket stops decreasing or a cap of 4000 sweeps.
4. If max_j rho_j - min_j rho_j is dominated by sites with c_j below 1e-10 max(c), the lower bound is the CW lower bound as computed, and the bracket is reported as it is (possibly wide). The upper bound is then the Rayleigh bound, which does not depend on the tails.

If a case does not reach a bracket of width 2e-5 within its caps, it is reported with the achieved width and flagged WIDE. Nothing is rounded to look tighter.

## 4. Decision rule (verbatim from Section 8 of the R552opt note) and its operationalization

Verbatim:

> *Convergence.* If delta_3(n = 8) / delta_3(n = 6) and delta_3(n = 6) / delta_3(n = 4) both lie in [0.9, 1.15] for some h/n: record the extrapolated continuum gates. Then record the smallest m l with Lambda_lb > 0 as the calibration target.
>
> *Degeneration.* If delta_3 or delta_4 keeps growing by at least 1.3 per step at both h/n and every m l: record that corner pairs of overlapping cubes degenerate. Theorem B then needs a different input (for example a three-block gate around each corner, or a higher-order relation), and full-cube criteria remain closed at r <= 5 by Theorem A.

Operationalization (fixed now, applied by code and by hand identically):

1. **Intervals.** Every delta carries its certified interval [delta^lo, delta^hi]. A ratio of two values has the interval [a^lo / b^hi, a^hi / b^lo]. A ratio is "in the band" if its whole interval lies in [0.9, 1.15]; it is "growing" if the lower end of its interval is at least 1.3. Otherwise the ratio is "undetermined" (and only for the purpose of the rule; the interval is printed).
2. **Cells.** A cell is a pair (h/n, m l) with m l in {4, 8, 16} (the massless control, m l = 0, is reported but is not a cell of the rule: it is gapless and Lambda < 0 there by Section 6 of the R552opt note). A cell is **convergent** if both ratios of delta_3 are in the band (verbatim rule) and both ratios of delta_4 are in the band (needed to extrapolate the pair gates; if delta_4 fails, the cell is reported as "delta_3 only"). A cell is **growing** if for delta_3 or for delta_4 both consecutive ratios are growing. The ratios are the two steps 4 to 6 and 6 to 8.
3. **h/n = 3/4.** There is no integer h at n = 6. The middle value is taken for both h = 4 and h = 5. The cell is convergent (growing) at h/n = 3/4 only if it is convergent (growing) for both choices. If the two choices disagree, the cell is mixed.
4. **Global outcome.** CONVERGENCE if, for some h/n, the cells of all three m l in {4, 8, 16} are convergent; the smallest m l with Lambda_lb > 0 is then recorded as the calibration target. DEGENERATION if all six cells (two h/n values, three m l) are growing. Otherwise **UNRESOLVED**, reported as unresolved, with the table of cell verdicts. A partial result (for example convergent cells at some m l only) is reported as such; it is not promoted to CONVERGENCE.
5. **Extrapolation** (estimated, not certified; only for convergent cells): delta_inf by the models delta(n) = delta_inf - c/n and delta(n) = delta_inf - c/n^2 fitted to n = 6, 8. Both are printed, since they bracket the model uncertainty.
6. **Finite-regulator bounds.** Lambda_lb is certified at n = 4 for h/n = 1/2 and h/n = 3/4 (both g_4 and delta at n = 4). At n = 6 and 8, g_4 is not in the design, so two certified companions are given: the required g_4 = 7/16 + (21/2) delta_3^hi + (63/16) delta_4^hi, and the best possible Lambda_cap = (32/21) - 2/3 - 16 delta_3^lo - 6 delta_4^lo (using g_4 <= 1); a Lambda_cap <= 0 certifies that Theorem B fails at that n for every g_4 <= 1. If the extension E1 runs, Lambda_lb is certified at n = 6 (and 8) for h/n = 1/2.

## 5. Validation (before the grid) and resources

**Validation cases with known answers** (all must pass before the first grid line; the program prints PASS or FAIL for each and the grid refuses to start after a FAIL):

- V1. d = 1, three sites, blocks of two sites at offsets 0 and 1, mu2 = 0: g = 2/3 exactly. The bracket must contain 2/3 and have width below 1e-12.
- V2. Same with mu2 = 1: g = 7/8 exactly.
- V3. Single block (domain equals the block, any d): g = 1, bracket [1, 1] up to 1e-13.
- V4. Dense reference, small instances, independent construction: Q built as a dense matrix, Q_aa inverted by dense Cholesky, K = L^T B L (Q = L L^T) diagonalized by cyclic Jacobi, lowest eigenvalue. Instances: d = 1 (two overlapping blocks, three sizes), d = 2 (two diagonal blocks), d = 4 pair e_4 and e_3 at n = 2 (h = 1), massless and mu2 = 1, cube [2]^4 at n = 2 (h = 1, N = 625) at m l = 4. Condition: the dense value lies in the certified bracket, and the bracket width is below 1e-9 for N <= 700.
- V5. Block solve against dense Cholesky on a block of side 3 and 5 (d = 3), error below 1e-13.
- V6. Z-matrix property: on the dense instances of V4, M = Q B has nonpositive off-diagonal entries (up to 1e-14) and diagonal m_j.
- V7. Perturbation sanity: for a pair at n = 3, bracket recomputed at mu2 (1 + 1e-9): the value moves by less than 1e-8.
- V8. Certification of rejection: for the dense case of V4 with the true eigenvector replaced by a perturbed positive vector, the CW bracket still contains the dense value, and for a negative-component vector the program refuses a lower bound.
- V9 (after the commit of the results, not before): comparison of the n = 2 pair gates with the A3/A7 point values in the R552opt note (tolerance 1e-3 absolute, informational: same-family reference) and of the n = 2 cube values with D1's certified brackets (the check requested by the D1 note).

**Development set** (to tune Section 3.5 before the grid; disjoint from the grid): pair gates at n = 3 (h = 1) and n = 5 (h = 2), m l in {2, 6, 12}; the cube at n = 3 (h = 1) at m l = 6. No grid instance is used for tuning. Any change of the method after the development set and before the grid is made by an addendum committed before the grid starts.

**Resources.** One CPU core, `nice -n 19`, address-space cap 500000 KiB (`ulimit -v`), no GPU. Before each case the program computes its memory plan: the vectors held at once times the box size times 8, plus the Lanczos basis (2 vectors per step), plus the block buffers. The Lanczos restart length is chosen from the budget and printed. If even the minimum plan exceeds 420 MB, the case is **recorded** as MEMORY-LIMIT with the planned figure and is not run in a shrunk form. The first claim is recorded in the coordination file after this commit and before the first run, with ym-mon taken. Wall-clock cap per case: 25 minutes (a case that hits it is reported with the bracket reached).

## 6. Predictions (registered before any run)

For h/n = 1/2 unless stated. delta values are the certified midpoints.

- Q1 (reproduction of A7 at n = 4, informed): delta_3 and delta_4 at n = 4 for m l = 0, 4, 8 agree with the printed A7 values (0.1343, 0.1207; 0.0702, 0.0710; 0.0232, 0.0266) to within 2 percent relative. Disagreement beyond that is reported as a finding against A7 or against this program.
- Q2 (monotone). delta_3 and delta_4 increase with n (4 < 6 < 8) at every m l and both h/n (n = 6 at h/n = 3/4 taken for both h).
- Q3 (values, blind). delta_3: m l = 4: n = 6 in [0.080, 0.100], n = 8 in [0.088, 0.115]. m l = 8: n = 6 in [0.035, 0.055], n = 8 in [0.050, 0.080]. m l = 16: n = 4 in [0.003, 0.012], n = 6 in [0.008, 0.022], n = 8 in [0.014, 0.035]. m l = 0: n = 6 in [0.14, 0.17], n = 8 in [0.15, 0.19]. delta_4 within 20 percent of delta_3 at the same case.
- Q4 (ratios). Step ratios of delta_3 at h/n = 1/2: m l = 0: 4 to 6 in [1.05, 1.25], 6 to 8 in [1.0, 1.12]. m l = 4: [1.15, 1.5] and [1.05, 1.25]. m l = 8: [1.4, 2.2] and [1.2, 1.6]. m l = 16: [1.8, 3.5] and [1.4, 2.2]. The reason: delta behaves mainly as a function of the lattice mass mu = m l / n (from the printed data, delta_3(mu = 2) is 0.029 at n = 2 and 0.023 at n = 4), so at fixed m l refinement lowers mu and delta rises toward the continuum value, fastest where mu is largest.
- Q5 (outcome). The registered rule gives UNRESOLVED (my probability 0.6): convergent cells at m l = 4 are possible, while m l = 8 and 16 still grow at least 1.3 per step at 4 to 6. DEGENERATION: 0.15. CONVERGENCE (all three m l): 0.25 or less (it would need the 6 to 8 ratio at m l = 16 below 1.15, which I do not expect).
- Q6 (wider overlap). At fixed n, m l, delta_3 and delta_4 at h/n = 3/4 are smaller than at h/n = 1/2, by a factor between 0.4 and 0.85 at n = 4 and m l in {4, 8, 16}.
- Q7 (cube gate). g_4 at n = 4, h = 2: m l = 8 above 0.9 (the note's soft prediction) and m l = 4 in [0.80, 0.93]; g_4 at n = 4, h = 3 exceeds g_4 at n = 4, h = 2 at every m l; g_4 (n = 4) is below g_4 (n = 2) at every m l by at most 0.1. The n = 2 values lie inside D1's brackets after tolerance 2e-3 (this is the check; the n = 2 values are informed predictions).
- Q8 (Lambda). Lambda_lb at n = 4, h/n = 1/2: fails at m l = 4; passes at m l = 8 and 16. At n = 8, h/n = 1/2: Lambda_cap > 0 only at m l = 16; fails (cap <= 0) at m l = 4 and 8. The calibration target m l (if any) is therefore 16 or larger at h/n = 1/2; at h/n = 3/4 one value lower.
- Q9 (certification). Brackets of g have width below 2e-5 for every pair case at n <= 6 and for the cubes at n = 2, and below 1e-3 in every case, including the massless ones.
- Q10 (memory). Every grid case fits the plan of Section 5 (pairs at n = 8, h = 6: about 77,000 sites in a box of 3.2e5 entries; the cube at n = 4, h = 3: box 20^4 = 160,000 entries). The extension E1 at n = 8 (box 1.9e6 entries) probably exceeds the budget and would then be recorded as MEMORY-LIMIT.

## 7. Outputs, commands, order of work

1. This registration is committed first. Then the program `Rust/exact-transfer/examples/ym_r552opt_d2.rs` (standard library only, compiled with `rustc -O --edition 2021 -C codegen-units=1`, outside the crate build).
2. `--validate` (V1 to V8), output `validate-output.txt`; then the development set `--dev`, output `dev-output.txt`; an addendum if the method changes.
3. `--grid`, output `grid-output.txt`; `--ext` for E1 if memory allows, output `ext-output.txt`; `--decide grid-output.txt`, output `decide-output.txt`, which applies the rule of Section 4 by code.
4. V9 comparison against D1 and A3/A7, only after the commit of the output files.
5. Note `notes/YM-R552opt-d2-corner-refinement.md` with Result, Labels, Evidence, Not done.
