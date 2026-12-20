# YM-R552opt addendum 2 (registered before its run): corner-pair gates under mesh refinement

Purpose: a same-author preliminary of the seam part of D2 (note Section 8). Theorem B needs the corner-pair gates delta_3, delta_4 to stay bounded away from one as the mesh is refined; a seam degeneration would make them grow toward one. This check does not touch g_4 and does not replace D2, which asks for another model family and fresh code.

## Computation (A7)

- Gaussian of D1 at general n: Q = L + (m l / n)^2 I in lattice units (diagonal 8 + (m l/n)^2, Dirichlet outside the pair), R552bi blocks V_i = n i + [0, n + h)^4 with h = floor(n/2).
- Pairs {V_0, V_e}, e = (1,1,1,0) (s = 3) and (1,1,1,1) (s = 4); also s = 1, 2 for completeness.
- n in {2, 3, 4}; m l in {0, 4, 8}.
- g = lambda_min(L_Q^T B L_Q) with Q = L_Q L_Q^T, B = sum over the two blocks of R^T Q_block^{-1} R. Dense cyclic Jacobi for N <= 600; Lanczos with full reorthogonalization (matrix-vector products only) for all sizes, so that n = 2, 3 cross-check the two methods; n = 4 (N up to 2592) by Lanczos only (600 steps, the last two checkpoints reported).
- One core, nice 19, address cap 524288 KiB, no GPU. Not certified: double-precision point values.

## Predictions

- R1. Where both methods run, they agree to 1e-8.
- R2. n = 2 values reproduce A3 to 1e-9.
- R3. No seam signature: for s = 3, 4 and m l in {4, 8}, delta_s(n = 4) / delta_s(n = 2) lies in [0.5, 1.5]. (n = 3 has the thinner relative overlap h/n = 1/3 and is reported without a band.)
- R4. Massless: delta_s stays below 0.2 at n = 4.

## Decision rule

If R3 holds, the note records that the corner-pair gates show no seam signature up to n = 4 (preliminary, same author), and that the mesh question of Theorem B reduces to g_4. If R3 fails by growth, the note records a seam signature for corner pairs and that Theorem B needs a different diagonal shape before any continuum use.
