# YM-R552ir D1: registration (committed before any run)

Session `claude-sonnet55-d1` (implementer; the design is section 6 of `notes/YM-R552ir-root-variance.md` at f8eb35c88, written by another worker). Registered 2026-12-20, before the program was compiled or run. Any later change is an addendum below this line, committed before the run it concerns.

## 1. Quantity

For a pinned cubic patch in d dimensions with n sites per cell side, h = n/2, r blocks per side:

- sites x in {0, ..., S-1}^d with S = r n + h, N = S^d, lexicographic order with axis 0 slowest;
- Q = L + mu2 I on the N sites (Dirichlet pins at zero outside the patch). L is the graph Laplacian with diagonal 2d (the pinned neighbors count) and off-diagonal -1 between lattice neighbors inside the patch. mu2 = (m l / n)^2, where l is the cell side, so m l is the mass in units of the inverse cell side and the lattice mass squared is (m a)^2 with a = 1/n. The continuum normalization a^(d-2) L + a^d m^2 differs from Q by the overall factor a^(d-2). That factor cancels in g, which is invariant under Q -> cQ. For n = 2 and integer m l, every entry of Q is a binary floating-point number, so Q is exact. (The 1D controls use the same L + a^2 m^2 form.)
- blocks V_i = n i + [0, n+h)^d, i in {0, ..., r-1}^d, block side b = n + h (b = 3 for n = 2, so 81 sites in d = 4). Every site lies in at most 2^d blocks.
- Q_ii = principal submatrix of Q on V_i. Because every block is a full b^d sub-box and the diagonal of Q does not depend on the position, all Q_ii are the same matrix Q_b = (L_b + mu2 I), L_b the Dirichlet Laplacian of the b^d box with diagonal 2d. Put W = Q_b^(-1).
- B = sum_i R_i^T W R_i (R_i restricts to V_i).
- g(r, m l) = lambda_min(BQ) = lambda_min(Q B). By section 4.1 of the note it equals the best weak constant of (1.1) on linear tests (and, for the Gaussian law, on all L^2 tests).

Grid: d = 4, n = 2, r in {2, 3, 4}, m l in {0, 1, 2, 4, 8}. Sizes: N = 625, 2401, 6561. Additional grids for checks are in section 4.

## 2. Certification

**Upper bounds on g (Lanczos, all cases).** Lanczos on the operator BQ, which is self-adjoint in the Q inner product <x, y>_Q = x^T Q y, with full reorthogonalization (at most 600 steps, stopping when the lowest Ritz value changes by less than 1e-12 relative over 10 steps). It needs only sparse products with Q and the block products with W. The lowest Ritz vector w is then used in the Rayleigh quotient

    R(w) = (Qw)^T B (Qw) / (w^T Q w),

evaluated with the denominator as a sum of nonnegative terms (sum over edges of squared differences, pins, mu2 |w|^2) and the numerator as a sum of positive block forms. For every vector w, R(w) >= lambda_min(BQ) in exact arithmetic. The reported upper bound is ub = R(w) (1 + 1e-9) + 2^d eps_W (4d + mu2), where eps_W bounds the error of the stored W (below). The inflation 1e-9 exceeds the double-precision evaluation error of R (about 1e-12) by three orders. Lanczos is used only through this Rayleigh quotient, never as an eigenvalue estimate by itself.

**Lower bounds on g (massive cases; also for m l = 0 as an extra).** lambda_min(BQ) > t if and only if Q B Q - t Q is positive definite (congruence by Q of B - t Q^(-1)). Test by banded Cholesky in IEEE double precision (no fused multiply-add; Rust does not contract), with these rounding-error margins, with u = 2^-53 and gamma_k = k u / (1 - k u):

1. Stored W. W-hat is the Cholesky inverse of Q_b, symmetrized. Residual R' = Q_b W-hat - I is evaluated in double precision with a forward bound gamma_(b^d + 2) times the Frobenius norm of |Q_b||W-hat|. Then rho = ||R'||_F plus that bound, times 1.01. With lambda_b = mu2 + d (2 - 2 cos(pi/(b+1))) (the exact smallest eigenvalue of Q_b, times 0.999999), eps_W = rho / lambda_b bounds ||W-hat - W||_2, since W - W-hat = -W R'.
2. B-hat from W-hat. ||B-hat - B||_2 <= eps_B = 2^d eps_W (a site lies in at most 2^d blocks). With ||Q||_2 <= 4d + mu2 (Gershgorin), the test is run at t' = t + eps_B (4d + mu2) (1 + 1e-9): then Q B-hat Q - t' Q positive definite implies Q B Q - t Q positive definite.
3. Assembly. The lower triangle of A = Q B-hat Q - t' Q is assembled directly from the blocks as sum_i (R_i Q)^T W-hat (R_i Q), term by term in double precision (Q has at most 2d + 1 entries per row). The entrywise error is at most gamma_K times the corresponding entry of the absolute-value matrix, with K = 3 (2d+1)^2 3^d (a bound on the number of floating-point operations per entry); ||F||_2 <= eps_F := gamma_K max row sum of the absolute-value matrix, accumulated during assembly.
4. Cholesky margin (Demmel, Higham Thm 10.3/10.5, Rump 2006). If the floating-point Cholesky factorization of A - c' I runs to completion (all pivots positive), then A is positive definite when c' >= eps_F + gamma_(N+1) tr(A-hat) (computed trace inflated by 1e-9). The shift used is c' = 2 (eps_F + gamma_(N+1) tr(A-hat)).

The factorization is a standard row-oriented banded Cholesky (lower band stored by rows, bandwidth equal to the maximal lexicographic index difference between coupled sites, 3098 for d = 4, r = 4). A pass certifies lambda_min(BQ) > t. The level of rigor: all rounding bounds are the standard a priori bounds above; the bound quantities themselves (norms, traces, gamma factors) are evaluated in double precision and carry the safety factor 2 and the inflations 1e-9 and 1.01, which exceed their own evaluation errors (relative about 1e-12) by orders of magnitude. No directed rounding or interval library is used. The label of a certified bound is therefore "certified modulo double-precision evaluation of the margins", not "interval-verified".

**Search for the lower bound.** Given ub, test t = ub (1 - 1e-3). If it passes, the certified lower bound lb = t. Otherwise bisect on t in [0, ub (1 - 1e-3)] for at most 14 tests, keeping the largest passing t as lb (lb = 0 if nothing passes). Report lb, ub, and ub/lb - 1.

**Massless case.** Upper bound by Lanczos (decision quantity). A certified lower bound is also attempted, as an extra, so that the massless entry is a bracket; the decision uses only ub of g(r, 0).

**Resource limits.** One core, `nice -n 19`, `ulimit -v 524288` (512 MiB virtual). Banded storage N (bw+1) 8 bytes is 163 MB at r = 4. If a case would exceed the cap, the program stops that case, prints `SKIP` with the reason, and the case is recorded as not certified.

## 3. Decision quantity and rule

W(r, m l) = g(r, m l)_lower / g(r, 0)_upper, computed for every r in {2, 3, 4} and m l in {1, 2, 4, 8} from the certified lb of the massive case and the Lanczos ub of the massless case.

Decision rule, verbatim from section 6 of the design: "Let W(r, m l) = g(r, m l)_lower / g(r, 0)_upper. If W >= 1.5 for some r <= 4 and some m l <= 4, an optimized criterion at that r is not excluded by calibration; proceed to the paper task. If W < 1.5 for all r <= 4 and m l <= 4, record that small-patch gates cannot separate the controls robustly, and redirect (Q) to a multiscale argument."

The task assignment words the rule without the restriction m l <= 4; the grid also contains m l = 8. The registered rule is the design's (m l <= 4). The m l = 8 values are reported in the same table. If the verdict at m l <= 4 differs from the verdict including m l = 8, the report says so explicitly, and the registered rule governs.

## 4. Checks before the real grid (all run by the same program, all registered here)

- **C1 (known answer, d = 4).** r = 1, n = 2, m l in {0, 3}: BQ = I, so g = 1. Dense Jacobi eigenvalue must agree to 1e-9; the production ub must be in [1 - 1e-9, 1 + 1e-8]; a certification at t = 0.999 passes and at t = 1.001 fails.
- **C2 (known answer, d = 1).** Dense and production values at n = 4, 8, 16, 32 for (m l, r) = (0, 4), (5, 4), (0, 8), overlapping blocks, against the printed T3 values of `ledger/evidence/YM-R552ir/controls-output.txt` (the registered output of the earlier controls, six significant digits): agreement to relative 2e-6 for the dense value, and lb <= T3 value <= ub within the printed precision.
- **C3 (small d = 2 cases, dense).** d = 2, n in {2, 4, 8}, r = 3, m l in {0, 4}; also n = 2, r in {1, 2, 4}, m l = 1. The dense lambda_min must lie in [lb, ub], and ub / lb - 1 <= 5e-3.
- **C4 (dense check in d = 4).** r = 2, n = 2, all five masses (N = 625, dense Jacobi): lb <= dense <= ub (with 1e-9 slack for the Jacobi accuracy) and ub / lb - 1 <= 5e-3.
- **C5 (large-mass limit).** d = 4, r = 2, n = 2, m l = 1000 (mu2 = 250000): g in [1 - 1e-3, 1], because Q B tends to the diagonal matrix of block multiplicities, whose smallest entry is 1.
- **C6 (the certificate rejects).** d = 4, r = 2, n = 2, m l = 2: certification at t = 1.002 g_dense fails and at t = 0.998 g_dense passes.
- **C7 (mesh dependence, informational).** d = 2, n in {2, 4, 8}, r = 3, m l = 0 and 4 are the C3 cases; their values are printed and discussed in the note. No decision depends on them.

A failed check in C1, C2, C4, C5 or C6 stops the run of the grid. The cause is then diagnosed, an addendum is committed, and the check is repeated before any grid value is used.

## 5. Predictions

**From the design (section 6, "Expectations, not registered as predictions" there; registered here as the design's own bands):**

- D-a. g(r, 0) r^2 lies in [0.5, 5] for each r in {2, 3, 4}.
- D-b. W(4, 4) lies in [2, 10].

**Implementer's prior, written before any run and not from the design.** A one-mode estimate: take the lowest Dirichlet mode phi of Q (eigenvalue lambda_1 = 4 (2 - 2 cos(pi/(2r+2))), which is 0.39 at r = 4) and use g <= lambda_1 phi^T B phi / |phi|^2. The sum of a row of W (the exit time of the walk in the 3^4 box over 8, by direct solution) is 0.667 at the center and decreases to 0.31 at a corner. A site with j even coordinates (shared by 2^j blocks) then has B-mass 0.67, 1.08, 1.78, 2.95, 4.96 for j = 0, ..., 4, with average about 2.0. This predicts g(4, 0) of order 0.8 or lower.

- I-a. g(4, 0) in [0.25, 0.8]; hence g(4, 0) r^2 in [4, 13], so D-a is expected to fail at r = 4 (the one-dimensional r^2 g of 1.9 to 2.3 does not carry over to the coarse n = 2 lattice).
- I-b. g(r, m l) <= 1 for every case (Lemma 3.1 of the note, cores K_i = n i + {h = 1}^4 are nonempty for n = 2); g(r, m l) is nondecreasing in m l; g(r, 8) in [0.8, 1].
- I-c. g(r, 0) decreases with r; g(2, 0) > g(3, 0) > g(4, 0).
- I-d. W(4, 4) in [1.2, 3.5]; W(r, 4) increases with r; W(2, 4) < 1.5. No prediction on whether the decision rule is met at r = 3. The rule is expected to be met at r = 4 and ml in {2, 4, 8} if g(4, 0) < 0.6. This is a prior with wide error, not a registered conclusion.
- I-e. Checks C1 to C6 pass with the stated tolerances.

## 6. Program and commands

Source: `Rust/exact-transfer/examples/ym_r552ir_d1.rs`, standard library only. The routines `jacobi_min_eig`, `cholesky` and `spd_inverse` of `ym_r552ir_controls.rs` are copied (the controls file is a binary example without a library interface and must stay byte-identical for its recorded replay); all other routines are new.

    rustc -O --edition 2021 -C codegen-units=1 -C target-cpu=native \
      Rust/exact-transfer/examples/ym_r552ir_d1.rs -o ym_r552ir_d1
    (ulimit -v 524288; nice -n 19 ./ym_r552ir_d1 --checks)   # C1-C7
    (ulimit -v 524288; nice -n 19 ./ym_r552ir_d1 --grid)     # real grid

The output goes to `ledger/evidence/YM-R552ir-d1/`. Hardware: desktop CPU, one core, no GPU; a CLAIM line is entered in the coordination file before the first run and released after.

## 7. Addenda

**Addendum 1 (2026-12-20, committed before the run it concerns; written after the grid and checks C1-C6 had been run).**

State at the time of writing: the checks `--checks` (30 of 30 passed) and the grid `--grid` were run on the program of commit 583c0a154, with the registration above unchanged. The addendum adds one check and one rerun, and changes no decision rule, no grid and no tolerance.

- **C8 (dense reference at r = 3, d = 4).** The design asks for the d = 4, r = 3 values to be checked independently. Beyond the second reader's recomputation, run the dense Jacobi reference of the program (independent construction of Q, of every block inverse by Cholesky, and eigenvalue by Jacobi rotations, no Lanczos and no banded Cholesky) for d = 4, n = 2, r = 3, m l in {0, 2}, new option `--dense d n r ml` (N = 2401, about 250 MB). Tolerance: lb <= dense <= ub with relative slack 1e-9, and ub / lb - 1 <= 5e-3. The cases are chosen because r = 3, m l = 2 carries the smallest margin over 1.5 in the grid (W = 1.523). Time limit 1800 s per case; a case that does not finish is recorded as not run. A failure is recorded as a discrepancy and the decision of the grid is then reported as unreliable until it is understood.
- **Rerun.** The program differs from commit 583c0a154 only by the `--dense` branch of `main`. The grid is rerun with the new binary and its output compared byte for byte with `grid-output.txt` (the cmp result is recorded in the note). Any difference is reported.
- **Predictions.** C8 passes; the dense values equal the grid values `theta` to about 1e-9 (the Ritz value `theta` is the Lanczos estimate, at most 1e-8 above the dense minimum).
