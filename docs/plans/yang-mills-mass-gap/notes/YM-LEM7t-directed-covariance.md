# YM-LEM7t — Directed upper certificates for the finite Gaussian collar

**Reproduced by directed arithmetic, pending independent mathematical and code review.** Dependency YM-LEM7s 47fd84a57. Registration 78646db6a, exact comparison code e71cf23aa, scheduling addendum 6cfe69c77.

One low-priority desktop CPU ran the frozen code with one BLAS thread. The registered 16 pencils all passed. For the four-dimensional, one-component Gaussian Maxwell model on side 12 (coarse side 6), the complete quotient comparison gives squared maximal correlations at fine cube side 4

| Collar j | Uniform upper over all five offsets |
|---|---:|
| 0 | 683/1000 |
| 1 | 48/1000 |

The d=2 controls at all three offsets passed 751/1000 and 1/1000 respectively. The deliberately too-small upper threshold 670/1000 at d=4 offset 3 j=0 did not pass (the preliminary numerical Cholesky proposal was unavailable; this observation is a negative control, not a proof of failure).

All positive outcomes are certified by integer strict diagonal dominance after a triangular rational congruence. The maximum real Fourier kernel interval width was 4415 units of 2^-80 in four dimensions (62 in two); the worst four-dimensional normalized congruence dominance margin was at least 999999940/10^9. No float eigenvalue residual is used as a certificate.

The construction of the kernel uses directed root and interval arithmetic with exact zero harmonic mode. The fine gauge null directions are eliminated in the constrained coordinate basis using graph components of fixed exterior edges and paths. A numerical solve proposes X; the identity C Q^-1 C^T - (CX+X^TC^T-X^TQX)=(X-Q^-1 C^T)^TQ(X-Q^-1 C^T) gives a rigorous lower covariance. The coarse effective curvature matrix is enclosed from below by symmetric midpoint and row-sum error. The integer block [Cminus, tI; tI, t Sminus], t=1-r, certifies the ratio of conditional to marginal covariance at least t by the Schur complement, using the identity S_I^-1 for the full conditioned coarse covariance.

Evidence in ledger/evidence/YM-LEM7t/ includes the frozen code, registration, direct stdout and digests. The independent review should verify the Fourier normalization, the quotient-coordinate and fixed-exterior harmonic check, the meaning of every covariance on the same coordinates, and the integer scaling in the Schur complement. This yields finite Gaussian upper bounds, distinct from an all-size estimate or a compact-Wilson inequality.
