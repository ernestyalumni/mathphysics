# YM-R552opt addendum 1 (registered after the first main run, before any of the runs below)

## What the first run showed

`main-run1-registered.txt` (registered program at 67fad9d47 plus the source of this branch's first code commit): CK1-CK4 passed (`checks-output.txt`). M1: for r = 2, 3 and 4 the single-cube program does not pass even at g = 1 (LP value at most 6e-10 after convergence, adversary violation at most 7e-10). At r = 3 the LP adversary is G_axis below. The run then stopped with a panic in a reporting sort (a NaN eigenvalue after an LP refactorization at r = 4, Y forced to 0), before M2. P3 (t*_2 = 15/16) is refuted; P4 is refuted in the direction t*_4 >= 1.

## The axis adversary (paper, before these runs)

G_axis = 1/4 on the 8 axis offsets, -1/16 on the 32 three-coordinate and 16 four-coordinate diagonal offsets, 0 elsewhere. Then

    G-hat_axis(k) = (1/4) sum_mu (1 - cos k_mu) prod_{nu != mu} (1 + cos k_nu) >= 0,   G-hat_axis(0) = 0,

no far offset is used, and T_r(G_axis) is diagonal in the tensor sine basis with eigenvalues G-hat_axis(pi j/(r+1)). Hand values of r^4 / (1^T T_r^{-1} 1): 27/16 at r = 2, about 1.508 at r = 3, about 1.2475 at r = 4. Since every law has g_r <= 1 (R552ir Lemma 3.1), G_axis is feasible for the joint gates {2, 3, 4} at every admissible value, so the program K never certifies at r <= 4.

## Added computations

- A1. G_axis: G-hat >= 0 on a grid and at the 16 corners (multilinear, so the corners decide), G-hat(0) = 0, and its gate value at r = 2, 3, 4 by dense Cholesky and by the sine formula (independent), and at r = 2..40 by the sine formula. Same for the diagonal adversary 1 - prod cos k_mu.
- A2. Multilinear floor f_r: the maximum of the gate value over all adversaries with adjacent offsets only, which are the mixtures of the four corner-orbit functions E_j / C(4, j), j = 1..4 (E_j = sum over |S| = j of prod_S (1 - cos k) prod_{S^c} (1 + cos k)); concave maximization over the 3-simplex (grid 1/40, then pattern refinement), r = 2..40.
- A3. Independent dense Gaussian code (not D1's): the pinned Gaussian of D1 (Q = L + (m l/2)^2, diagonal 8, Dirichlet), n = 2, g = lambda_min(L_Q^T B L_Q) by Cholesky Q = L_Q L_Q^T and cyclic Jacobi. (i) The r = 2 cube for m l in {0, 1, 2, 4, 8} (N = 625), to be compared with D1's [lb, ub]. (ii) Two-block gates g_s for the pair {V_0, V_e}, e = (1,0,0,0), (1,1,0,0), (1,1,1,0), (1,1,1,1), same masses; delta_s = 1 - g_s.
- A4. Pair-augmented program: K with cubes {2, 3, 4} at D1's lb values plus the valid bounds G_e >= -delta_s D for every adjacent offset of class s (from the two-block gate, summed over translates), with delta_s from A3 increased by 1e-9. Also the closed form lambda >= 1 - (8 delta_1 + 24 delta_2 + 32 delta_3 + 16 delta_4) (far terms dropped).
- A5. With rmax = 6 and the added valid cut T_6(G) >= 0 (positive semidefinite Toeplitz section, which involves no out-of-range offset): single-cube thresholds at r = 5 and r = 6 by bisection, bracketed below by f_r.
- Program changes: the refactorization guard (keep the previous inverse when a pivot is below 1e-14 and stop with a message on a NaN), the T_rmax >= 0 cuts, the pair bounds and the modes above. Nothing else changes.

## Predictions

- Q1. A1: 27/16 at r = 2 to 1e-12; r = 3 in [1.50, 1.52]; r = 4 in [1.24, 1.26]; the two methods agree to 1e-10; the first r with value below 1 is 5, 6 or 7.
- Q2. A2: f_r >= the G_axis value; f_r > 1 for r = 2, 3, 4; the first r with f_r < 1 lies in 5..9.
- Q3. A3 (i): each dense value lies in D1's [lb, ub] (this is an independent-code check of D1 at r = 2 only). A3 (ii): delta_s decreases with m l for each s; at m l = 4, delta_1 lies in [0.005, 0.05].
- Q4. A4: no firm prediction. Prior: the closed form fails at m l = 4 and the full pair-augmented program is closer.
- Q5. A5: t*_5 and t*_6 at least f_5, f_6; no firm prediction beyond that.

## Decision rule

The note reports the floor theorem for full-cube gates at r <= 4 (from G_axis, exact) in any case. If A4 passes at m l = 4 with a verified certificate, the note proposes the pair-augmented gate as the R552opt criterion (its local inputs: cube gates and two-block gates), with the caveat that A3 values are n = 2 computations by one author. Otherwise the note reports the smallest feasible cube size from A2/A5 and the pair results as negative evidence.
