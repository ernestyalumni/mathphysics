# YM-GLUE10. What a massless field does to a core-screening criterion

Author: `claude-pi-20261216` (Claude Opus 5.6), December 23, 2026. Paper derivation with one registered lattice control (`ledger/evidence/YM-GLUE10/`, registration a1f6bfbbb before the program).

**Result.** For gradients of the massless scalar field in R^D the maximal correlation between a ball of radius a and the exterior of a ball of radius b is exactly (a/b)^(D/2). For the free Maxwell field in R^4 it is (a/b)^2.
A massless field therefore passes every test of the form "the exterior of a block influences its core by at most delta" once the block is large compared with the core. So a criterion that concludes exponential decay from such a test at one scale needs a threshold delta(K), K = b/a, with delta(K) below a constant times K^(-D/2) (scalar) and K^(-2) (Maxwell, D = 4).
This is a constraint on proposed criteria. It says nothing about the Wilson theory at any coupling.

## 1. Scalar field

Let phi have covariance (-Laplacian)^(-1) on R^D, D >= 2, and admit only functionals of the gradient (sources of total charge zero when D = 2; see Remark 1.2 for D >= 3). For jointly Gaussian families the maximal correlation is the largest canonical correlation of linear functionals.

**Proposition 1.1.** The canonical correlations of the field in |x| < a and in |x| > b are (a/b)^(l + D/2 - 1), with the multiplicity of the spherical harmonics of degree l. For gradient functionals l >= 1, and the maximal correlation is (a/b)^(D/2).

*Proof.* Let n = 2l + D - 2. A source f in |x| < a has the exterior potential sum c_lm r^(-(l+D-2)) Y_lm, a source g in |x| > b the interior potential sum d_lm r^l Y_lm.
Given the coefficients c, the source of least energy <f, G f> sits on the sphere r = a: its potential is c r^(-(l+D-2)) outside and c a^(-n) r^l inside, and the energy is the jump of the normal derivative against the potential,

    c^2 a^(-(l+D-2)) [ l + (l+D-2) ] a^(-(l+D-1)) a^(D-1) = n c^2 a^(-n).

In the same way the least energy for given d is n d^2 b^n, and the covariance is <f, G g> = sum n c_lm d_lm. So the normalized covariance in the mode (l, m) is at most n c d / ( n c d a^(-n/2) b^(n/2) ) = (a/b)^(n/2), with equality for the two sphere sources. The modes are orthogonal. QED

The least-energy sources are surface charges on the spheres, limits of sources inside the open sets; the supremum is not attained by them but is the stated number.

*Remark 1.2.* With all functionals and D >= 3 the mode l = 0 enters and the value is (a/b)^(D/2 - 1).

*Averaged influence.* For the mode of largest correlation rho, the exterior shifts the mean of a unit Gaussian by a Gaussian amount of variance rho^2 and lowers its variance to 1 - rho^2. The total variation distance between the conditional law of the core and its unconditional law, averaged over the exterior, is therefore at least (rho/pi)(1 + o(1)) as rho -> 0.
By Pinsker's inequality it is at most ( -(1/4) sum_k log(1 - rho_k^2) )^(1/2), the sum over all canonical correlations, which is O(K^(-D/2)). So the averaged influence itself is of order K^(-D/2), from both sides.

## 2. Maxwell field in four dimensions

**Proposition 2.1.** For gauge-invariant functionals of the free Maxwell field in R^4 the canonical correlations are (a/b)^(2+n), n = 0, 1, 2, ..., and the maximal correlation is (a/b)^2.

*Derivation.* In radial quantization the correlation between the two regions is the operator (a/b)^Delta on the one-particle space, Delta the dilation generator. The one-particle space of F is spanned by F and its derivatives modulo the field equations, with dilation weights 2 + n.
The value for n = 0 can be checked directly: a constant field strength in the ball is matched to the static fall-off r^(-4) F, so energies scale as a^(-4) and b^(4) and the normalized covariance is (a/b)^2.

## 3. Lattice control

Lattice Laplacian, cubic core and block, registered predictions (exponent within .03 and .06 of D/2; the massive control at least 3). One double-precision program (`Rust/exact-transfer/examples/ym_glue10_massless.rs`, 37 s on four threads), run once.

| Case | rho at successive blocks | Last fitted power | Expected |
|---|---|---|---|
| D = 2, core 5^2, blocks 13, 25, 49, 97 | .3223, .1738, .0899, .0448 | .9997 | 1 |
| D = 3, core 3^3, blocks 9, 17, 33 | .1362, .0560, .0209 | 1.5019 | 1.5 |
| D = 2, mass 1/4 | .1686, .0306, .00125, 2.6e-6 | 9.2 | exponential |

All four predictions hold. The last massive entry is a difference of size 7e-12 between numbers near one and is accurate to its order of magnitude only.

## 4. Consequences for the criteria under study

1. **A fixed small threshold is not enough.** A static criterion that asks for closeness of the core law at good pins, with a threshold that does not depend on the ratio K of block to core, would apply to the lattice Gaussian field, where decay is algebraic. In a proof the dependence on K must therefore be visible. A sum over the block surface, K^(D-1) terms, is a sufficient kind of dependence and is stronger than the necessary K^(-D/2).
2. **The full-block criteria are not affected.** YM-GLUE5d asks for closeness of the law of all variables of a block. The massless field fails that test at every scale, because the variables next to the boundary feel the pins at order one. The price is YM-GLUE5h: Wilson blocks fail it too.
3. **Global criteria are not affected.** The transport coefficient of YM-GLUE6 and the norm of YM-GLUE8 refer to all functions on the torus.
4. **Scope.** The Gaussian field has noncompact values. A compact massless example is the Coulomb phase of four-dimensional U(1) lattice theory at weak coupling, where the same K^(-2) is expected and is not derived here.

*Remark (heuristic).* In a scale-invariant theory with a reflection-positive radial quantization the same argument gives K^(-Delta), with Delta the smallest dimension of a local field other than the identity. If the theory has a stress tensor, Delta <= D. A core influence that decreases faster than K^(-D) over a range of scales would then exclude a scale-invariant long-distance limit of this kind. This suggests a threshold of the order K^(-D). It is a guide for the formulation of a criterion, not a statement used anywhere.

## Labels

- Proposition 1.1: **conjectured** (paper proof). Derived a second time by Kimi K3.1 Pro on December 24, 2026 (UTC) from the statement of the problem only, without the answer: the same canonical correlations (a/b)^(l+D/2-1), l >= 1, with the multiplicities of the spherical harmonics, by Green's identity and the Dirichlet principle. It adds that the supremum is attained for the closed spaces and only approached for smooth sources inside the open regions.
- Remark 1.2 and the averaged influence: **conjectured** (paper proofs, no second reader).
- Proposition 2.1: **conjectured** (derivation by radial quantization; the leading value checked by a direct argument). The same second derivation gives (a/b)^(n+1), n >= 1, with multiplicity 2n(n+2), so 6 for the leading value (a/b)^2.
- Section 3: **reproduced** in the narrow sense, one program, registered predictions.
- Section 4, items 1 to 3: consequences of the above. The remark is **heuristic**.
- No statement about the mass gap, the seed, or a Wilson measurement.
