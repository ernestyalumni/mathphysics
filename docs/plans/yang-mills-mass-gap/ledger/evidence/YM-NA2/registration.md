# YM-NA2. Registration: sign of the first non-abelian correction to the corner-pair gate

Author: Claude Opus 5.5 (`claude-opus55-na2`), December 21, 2026. Written before any code of this packet exists. Deterministic perturbative calculation; no Monte Carlo of any gauge law, no GPU.

## 1. The quantity

Lattice, blocks and pins as in YM-R552bi and YM-R552opt: V_0 = [0, n+h)^4, V_e = n e + [0, n+h)^4, e = (1,1,1,0) or (1,1,1,1); a site carries its four positive bonds; D = V_0 u V_e; all other links are pinned at y. Write A = V_0 \ V_e, B = V_e \ V_0, O = V_0 n V_e.

*Reduction.* The exact two-block gate for the pins y, with zero defect, is g(y) = 1 - rho(y), where rho(y) is the maximal correlation of X_A and X_B under the pinned law, over square-integrable functions invariant under gauges that are trivial at vertices incident to pinned links. So delta(y) = rho(y).

*Gauge.* No vertex is touched by both an A-link and a B-link. Hence there is a spanning forest whose A-part joins every vertex touched by an A-link to a pinned vertex through A-links, and likewise for B. In that gauge the invariant functions of X_A are exactly all functions of the remaining A-links, and the same holds for B. The value of rho does not depend on the forest.

*Expansion.* SU(2): U = exp(x), x a pure quaternion divided by sqrt(beta), action beta(1 - Re U_p) with Re = (1/2) tr, so beta = 4/g^2. U(1): action beta(1 - cos theta_p), theta = x/sqrt(beta). In both cases the quadratic form is Q = sum_p s_p s_p^T, D = Q^{-1}, and the expansion parameter is 1/beta.

*Coefficients.* Let (u, v) be a pair of top canonical variates of the Gaussian law, with correlation rho_0, and rho_i, u_i, v_i the full canonical system. Tilde denotes multiplication by D.

- Flat pins: rho = rho_0 + c_flat/beta + O(beta^-2) on the branch that starts at (u, v), with

      c_flat = (1/2) { 2 C(u,v) - rho_0 [C(u,u) + C(v,v)] + sum_ij [rho_0 (a_ij^2 + b_ij^2) + 2 rho_i rho_j a_ij b_ij] / (rho_0^2 - rho_i^2 rho_j^2) },

  where C(p,q) is the one-loop coefficient of Cov(p, q) (quartic vertices, Haar measure, and the bubble of two cubic vertices), and a_ij, b_ij are the cubic vertex between v - rho_0 u (respectively u - rho_0 v) and the quadratic functions of A (respectively B). The last sum is nonnegative.
- Pins drawn from the law's own exterior: y = b/sqrt(beta) with b Gaussian with the massless lattice covariance, and B the total classical background. Then rho(y) = rho_0 + lambda_1(b)/sqrt(beta) + lambda_2(b)/beta + ..., where lambda_1 is an antisymmetric color matrix tensored with an antisymmetric matrix on the top spatial eigenspace. Define c_pins = average over b, over color and over the top eigenspace, of the second-order coefficient. The mean over pins of the top eigenvalue is at least rho_0 + c_pins/beta.
- U(1): c_U1 from the quartic term of the cosine only.
- Regulator split: with L_p the logarithm of the plaquette holonomy, 1 - cos|L| = |L|^2/2 - |L|^4/24 + ... . c_Manton drops the last term. By color algebra c_Wilson = c_Manton + (5/3) c_U1.

## 2. Program

`Rust/exact-transfer/examples/ym_na2_correction_sign.rs`, standard library only, dense symmetric linear algebra written there.

## 3. Checks before production

- **T1 (known answer, SU(2)).** Five links a (A), o (O), b1, b2 (B) and the plaquettes a, a o^-1, o b1 b2, b1, b2, flat pins. The law of (a, b1 b2) is a product of Bessel functions, so rho(beta) in the vector channel is the top singular value of a one-dimensional radial kernel. Richardson extrapolation of beta (rho(beta) - rho_0) must agree with c_flat to 1e-4 relative. This model has cubic vertices, a level-two term, quartic vertices and Haar terms.
- **T2 (known answer, U(1)).** The same five links with angles.
- **T3 (known answer, SU(2) with pins).** The same model with non-flat pins exp(eps b): the three shifted singular values from a direct three-dimensional quadrature against the 3 x 3 color matrix lambda_2(b).
- **T4 (Gaussian limit).** A uniform reduction of all plaquette couplings leaves rho_0 unchanged: replacing <s_p^2> by a constant must give c_U1 = 0 to rounding.
- **T5 (gauge invariance).** Two different forests give the same rho_0, c_flat, c_U1 to 1e-8 relative on the real geometry.
- **T6 (Ward identity).** For pure-gauge pins b = d lambda with random lambda, the averaged second-order coefficient vanishes to rounding.

Production is run only if T1, T2, T4 and T5 pass. c_pins is reported only if T3 and T6 pass.

## 4. Production

SU(2) and U(1), e with three and four entries, (n, h) in {(2,1), (3,1), (3,2), (4,1), (4,2)}; c_pins for the sizes at which the collar covariance fits the memory cap (at least (2,1) and (3,1)). Also the size of the first-order term lambda_1 and the distribution of its top eigenvalue.

## 5. Decision rule

- The sign of a coefficient at a geometry is called if its modulus exceeds 1e-6 and ten times the difference between the two forests.
- **Positive (correlation increases):** c_flat > 0 and c_pins > 0 at every geometry run, for both the Wilson and the Manton action.
- **Negative:** both < 0 at every geometry run, for both actions.
- **Regulator dependent or undecided:** anything else. The dependence on n, h, e, action and pins is then the result.
- No continuum value is claimed from n <= 4. A trend statement needs three sizes at fixed h or two at fixed h/n, and is labeled conjectured.
- Whatever the sign, a positive leading coefficient gives a lower bound on the operator norm (a test function), a negative one does not give an upper bound.

## 6. Predictions

- P1. T1-T6 pass.
- P2. c_flat(SU(2), Wilson) > 0 for both e at every size. Reasons: the level-two term is nonnegative and carries 1/rho_0 with rho_0 about 0.1; and asymptotic freedom makes long wavelengths softer. Confidence about 70 percent.
- P3. c_pins > c_flat. Confidence about 65 percent.
- P4. |c_U1| is at most 0.1 of |c_flat| at (4,2), and |c_U1| decreases from n = 2 to n = 4 at h/n = 1/2.
- P5. The top spatial eigenspace is three-dimensional for e = (1,1,1,1) at n >= 3, so that lambda_1 does not vanish there.
- P6. The Maxwell values rho_0 lie in [0.03, 0.25] and increase from (2,1) to (4,2).

## 7. Resources

One core, nice 19, address space cap 500000 KiB, no random numbers except a fixed-seed generator for the test gauge function, the test pins and the top-eigenvalue statistics. Estimated below one hour in total.
