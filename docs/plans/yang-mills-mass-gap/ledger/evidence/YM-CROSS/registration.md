# YM-CROSS registration: block-boundary crossings in two dimensions

Registered by the acting Claude PI (Claude Opus 5.5) on December 21, 2026, before the program exists or runs. It checks the paper claim of `notes/YM-CROSS-pair-gate-crossing.md`.

## Claim under test

In the continuum limit, for a field that is Gaussian at short distances, two overlapping blocks whose boundaries cross transversally along a codimension-2 set inside their union have a pair gate g <= 1/2, that is, deviation sigma = 1 - g >= 1/2, whatever the mass and the overlap width.
- *Local model.* Near a crossing the pinned union covers three quadrants and each block is a half-plane. In the Mellin variable, at frequency xi, the canonical correlation of the two interface rays is sinh(pi xi/2)/sinh(pi xi) = 1/(2 cosh(pi xi/2)), with supremum 1/2 at xi = 0.
- *Rate.* At mesh n the lowest available frequency is of order pi/(ln n + b), so sigma(n) is about 1/2 - (pi^4/16)/(ln n + b)^2 with a constant b, where pi^4/16 = 6.0881.

The two-dimensional pair has two isolated crossing points, so it shows the mechanism without transverse directions.

## Model

- Sites in Z^2. Blocks V_0 = [0, n+h)^2 and V_e = e n + [0, n+h)^2 with h = n/2. Union U = V_0 ∪ V_e, pinned (Dirichlet zero) outside U.
- Gaussian field with precision Q = 4 + m_lat^2 on the diagonal and -1 on nearest neighbors in U, where m_lat = (m l)/n.
- **Pair deviation** sigma = maximal canonical correlation between the fields on V_e \ V_0 and on V_0 \ V_e. By the Markov property it equals the canonical correlation between their boundary layers LA (sites of V_e \ V_0 adjacent to V_0) and LB (sites of V_0 \ V_e adjacent to V_e). This is 1 minus the two-block gate.
- **Offsets:** e = (1,1), the crossing case, and e = (1,0), the control: two parallel interfaces, no crossing.

## Method

Banded Cholesky factorization of Q on U (double precision); columns of Q^{-1} at LA ∪ LB by solves; Cholesky of the two layer covariances; singular values of L_A^{-1} C_AB L_B^{-T} from a Jacobi eigensolver of M^T M.

## Checks and cases

- **V1.** e = (1,1), n = 4: the layer reduction agrees with a dense canonical correlation of the full complements, to 1e-9.
- **V2.** e = (1,0), n = 4, 8, 16, 32, 64, m l = 0: sigma equals the exact discrete strip value max_k sinh(theta_k n)/sinh(theta_k (n+h+1)), cosh(theta_k) = 2 - cos(pi k/(n+h+1)), to 1e-9. Its continuum limit is sinh(2 pi/3)/sinh(pi) = 0.34624.
- **Main.** e = (1,1), m l = 0 and m l = 4, n = 4, 8, 16, 32, 64, 128.

## Predictions

1. V1 and V2 pass.
2. m l = 0: sigma(n) increases with n and stays below 1/2 up to n = 128, with sigma(128) in [0.36, 0.44].
3. Define b(n) = sqrt((pi^4/16)/(1/2 - sigma(n))) - ln n. At m l = 0 it varies by less than 0.25 over n = 32, 64, 128.
4. m l = 4: sigma(n) is below the massless value at each n, increases with n, and the difference shrinks as n grows.

## Decision rule

- If prediction 3 holds, the note states that the 2D calculation supports the limit 1/2 and its logarithmic rate.
- If b(n) instead rises by more than 0.5 per doubling over n = 32 to 128, sigma is saturating below 1/2 and the claim is reported as not supported.
- Any other outcome is reported as inconclusive.
- V1 or V2 failing stops the main run until fixed, and the failure is recorded.

Resources: one CPU core at nice 19, under 0.5 GB (n = 128 needs about 180 MB of band storage).
