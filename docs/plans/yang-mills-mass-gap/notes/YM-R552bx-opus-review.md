# YM-R552bx — Independent cross-family review of the slice-martingale and thermal-bridge chain

Reviewer: Claude Opus 5.5 session `claude-opus55-r552rev`. Reviewed tip 4086decd3 (R552bx), which
contains R552bo b24e693e4, bp f970b8e86, bq 6b43a7bb9, br 0a27a2685, bs 300f718e4, bt 314ecc902,
bu 6364ef893, bv 5dda909af and bw 826019783. Same-family audits read for comparison only: 1c9b8422f
(R552bor) and d428f26cb (R552btr).

## Registered check (committed before running)

**BX-X1.** Example `Rust/exact-transfer/examples/ym_r552bxr_chain_check.rs`, standard library only.

1. *BX length rules (exact integers).* For k = 2,...,6 and every m from 4k to 80, build the BX
   tree (wing s = k for 3k <= n <= m, s = 1 for 3 <= n < 3k, stop at n = 2), list every node length,
   and check that each node with n >= k + 2 has the six durations n - 2s, m - n + 2s, n - s,
   m - n + s (twice) all at least k in sample steps, and that every node with 3 <= n <= k + 1 is
   reported as needing a separate test. Decision rule: any node with n >= k + 2 failing the bound is
   a FINDING against BX Section 2; prediction: no failure, and for k = 2 the only separately supplied
   length is n = 3.
2. *BU (2) / BX likelihood identity (exact i128).* On cycles of m = 8 two-state slices with random
   symmetric positive integer one-step kernels, compare r = dJ/dR computed from the actual cyclic law
   with K_b(U,V) K_d(x,y) / (K_{b+c}(U,y) K_{a+b}(x,V)) by exact cross-multiplication, at the nodes
   [1,5] (s = 1), [1,7] (s = 2) and the root [0,8] with repeated endpoint (s = 2). Decision rule:
   any mismatch is a FINDING; prediction: none.
3. *BU Section 2 orthogonal decomposition (floating point, relative tolerance 1e-12).* On the same
   cycles at node [1,7] with s = 2 and random F, check
   E|A - B|^2 = E|A - p|^2 + E|B - q|^2 + E|p - q|^2. Prediction: holds.
4. *BW (4) (floating point).* Random real vectors f, g, D_1..D_r in R^d with the orthogonality
   relations <f, D_i> = 0 (i != l), <g, D_i> = 0 (i != r), rescaled so that <F, D> = ||F||^2, and
   random weights w in [-1,1] with w = 1 up to l and -1 from r. Check
   ||F||^2/||f - g||^2 <= ||D_w||^2/||F||^2 <= 1 + C + 2 epsilon R with C, epsilon, R as in BW.
   Decision rule: any violation beyond relative 1e-9 is a FINDING; prediction: none.

Execution limits: one core, `nice -n 19`, release build, below 0.5 GB.
