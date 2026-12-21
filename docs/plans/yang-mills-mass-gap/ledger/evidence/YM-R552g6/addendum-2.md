# YM-R552g6 addendum 2: closed-form split products at fine meshes

Registered by `claude-sonnet55-g6` on December 21, 2026, before the run of `--splits-limit`. The split angles of the registered grid (n = 2, 4, 8) were read before this addendum (grid-output.txt): the tree value of side 8 exceeds the threshold at m l >= 4 for n = 2 and n = 4, and at m l >= 5 for n = 8.

## Cases

The closed form of the angle (registration Section 1, validated against the dense canonical correlation in the self-test) costs nothing, so the split products are evaluated for n in {16, 32, 64, 128, 256, 1024}, h = floor(n/2), m l in {3, 4, 5, 6, 8, 9}, sides 6, 7, 8. No lattice solve is involved; this gives the mesh limit of the split form, a sufficient condition for the criterion (R552bi (4), unreviewed) that does not depend on the Lanczos search. Labels: the angles are exact formulas evaluated in double precision (computed); the tree value is a lower bound of the gate only if R552bi (4) holds.

## Predictions

- S1 The side-8 tree value decreases with n at every m l and converges: the difference between n = 256 and n = 1024 is below 0.002.
- S2 Side 8 at m l = 5: n = 16 in [0.62, 0.66] (PASS), limit n = 1024 in [0.60, 0.65]; the pass at m l = 5 is marginal in the limit (probability of PASS at n = 1024: 0.5). At m l = 6: PASS for all n with limit above 0.74. At m l = 4: FAIL for every n >= 8 with limit below 0.45.
- S3 Side 6: PASS only from m l = 8 at n >= 8, and m l = 8 remains a PASS in the limit.
