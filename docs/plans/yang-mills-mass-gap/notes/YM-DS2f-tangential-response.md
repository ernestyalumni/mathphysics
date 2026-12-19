# YM-DS2f — Tangential marginal response

The DS2e equal-radius bound nearly crossed the W4F prescribed single-link class ceiling: at β=.3162, the independently rounded candidate weights give exact upper fraction 80172520747291987/80168000000000000, about 1.000056390921 (>1). Registration 651ec2804, frozen check 2b00f8a4a, output a5b07ea68. We improve its derivative estimate because the proof actually needs only the **tangential** derivative of the exponent remainder for the spherical Poincaré inequality.

Throughout retain the radial product derivative bounds (1) of DS2e at 248187d59. Let u∈S³ and Π=I−uuᵀ. For equal norm |c|=|c'|=ρ, δ=c'−c, take z=tβu, 0≤t≤1, x=c+z and x'=c'+z as in DS2e. The difference of scalar Hessian terms (f(|x'|²)−f(|x|²))I disappears after applying it to u and projecting Π. For the rank-one terms,
```
Π(x'x'ᵀ−xxᵀ)u = Π(c'c'ᵀ−ccᵀ)u+tβ Πδ.
```
Indeed the additional terms containing u as the left vector vanish under Π and the shift-shift term cancels. The equal-radius rank-one norm identity of DS2e gives ||c'c'ᵀ−ccᵀ||≤ρ|δ|. Hence the last display's norm is at most (ρ+tβ)|δ|. The scalar-coefficient difference obeys |h(|x'|²)−h(|x|²)|≤2tβ |δ|/384, while ||Π xxᵀu||≤|x|²/2 by the arithmetic-geometric mean inequality applied to the transverse and longitudinal lengths of x. Combining with |h|≤1/48,
```
||Π[H(c'+tβu)−H(c+tβu)]u||
 ≤ |δ| [(ρ+tβ)/48 + tβ(ρ+tβ)^2/384].
```
This improves DS2e's full ambient Hessian difference specifically in the needed directional contraction.

Use the integral expression of DS2e for ∇_u(R_{c'}−R_c). Integrate t from 0 to 1:
```
sup_{u∈S³} |∇_{S³}(R_{c'}−R_c)(u)| ≤ β² L_tan(ρ,β)|δ|,
L_tan(ρ,β)=ρ/48+β/96+βρ²/768+ρβ²/576+β³/1536.
```
With ρ≤5β the common bound is
```
L_t = 11β/96 + (25/768+5/576+1/1536)β³.                (1)
```
Quaternion conjugation is an isometry of the sphere, so the same spherical gradient bound holds for u=conjugate(x_var) as in DS2. The one-site remainder covariance argument uses Var_{ν}(N)≤(1/3)∫|∇_{S³} N|²dν, and Var under the tilted density at most exp(ω) times this Poincaré estimate. The other test variance is bounded by exp(ω)/3 as before. Therefore this tangential bound suffices in exactly the same Cauchy–Schwarz step in the source one-site estimate:
```
C_t = β s A + (5/3)β³ L_t exp(ω).
```
No Lipschitz estimate in the ambient ball is needed for N. The other response estimates, truncations, and independent periodic geometry are unchanged. The entire-function derivative and tangential estimate are separate source-paper dependencies to review before relying on the refined bound.


## Registered result

Registration d903fed15, frozen code 3428a0826. All targets completed with exact rounded-integer weights and rational outward block bounds, using the previous independent periodic stencil and checker. The candidate weight generation is only floating-point optimization, not itself part of the certificate. Complete weights and exact row comparisons are in ledger/evidence/YM-DS2/output-tangential.txt.

| β | Exact-check upper ratio | Sufficient condition |
|---:|---:|---|
| .3162 | 0.999485582126320 | passes |
| .3163 | 0.999855026453546 | passes |
| .3164 | 1.000225689174482 | no pass |
| .3165 | 1.000591699594097 | no pass |
| .317 | 1.002441500780401 | no pass |

In particular β=3163/10000 exceeds 49/155 by the exact inequality 3163·155=490265 >490000=49·10000. Its row upper bound is 51601518060241001/51609000000000000<1. At .3162 the bound is 41236776147367681/41258000000000000<1. These exact fractions provide a sufficient hereditary weighted SU(2) plaquette point beyond the designated single-link coefficient-matrix ceiling. The conclusion is about the W4F fixed-link specification, with arbitrary additional freezing. The near-miss and failed stretch targets are preserved. This result makes no optimality claim.

The monotonicity argument of DS2b Section 1 still applies with L_t increasing in β, or with all derivative constants held at the tested endpoint. Using the weights at .3163 and a conservative α=.9999, the paper deductions DS2b–d extend: (F),(D),(L), collar screening and averaged split at fixed 0≤β≤.3163 for all even straight-path factors and fitting sufficiently large cubes, and hence the adjusted fixed-coupling tower. This depends on a different-family audit of the coefficient derivation (including DS2e's entire-function argument), the exact finite arithmetic, and the forest gauge and conditional comparison proofs. It does not assert a continuum tuning result or a physical infrared estimate.
