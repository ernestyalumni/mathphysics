# YM-DS2f — Tangential marginal response

The DS2e equal-radius bound nearly crossed the W4F prescribed single-link class ceiling: at β=.3162, the independently rounded candidate weights give exact upper fraction 80172520747291987/80168000000000000, about 1.000056390921 (>1). Registration cfb2d463f, frozen check ba7660b6b, output a1c69dc02. We improve its derivative estimate because the proof actually needs only the **tangential** derivative of the exponent remainder for the spherical Poincaré inequality.

Throughout retain the radial product derivative bounds (1) of DS2e at 4ebda2d01. Let u∈S³ and Π=I−uuᵀ. For equal norm |c|=|c'|=ρ, δ=c'−c, take z=tβu, 0≤t≤1, x=c+z and x'=c'+z as in DS2e. The difference of scalar Hessian terms (f(|x'|²)−f(|x|²))I disappears after applying it to u and projecting Π. For the rank-one terms,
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

Registration c152b9309, frozen code 5dfb16119. All targets completed with exact rounded-integer weights and rational outward block bounds, using the previous independent periodic stencil and checker. The candidate weight generation is only floating-point optimization, not itself part of the certificate. Complete weights and exact row comparisons are in ledger/evidence/YM-DS2/output-tangential.txt.

| β | Exact-check upper ratio | Sufficient condition |
|---:|---:|---|
| .3162 | 0.999485582126320 | passes |
| .3163 | 0.999855026453546 | passes |
| .3164 | 1.000225689174482 | no pass |
| .3165 | 1.000591699594097 | no pass |
| .317 | 1.002441500780401 | no pass |

In particular β=3163/10000 exceeds 49/155 by the exact inequality 3163·155=490265 >490000=49·10000. Its row upper bound is 51601518060241001/51609000000000000<1. At .3162 the bound is 41236776147367681/41258000000000000<1. These exact fractions provide a sufficient hereditary weighted SU(2) plaquette point beyond the designated single-link coefficient-matrix ceiling. The conclusion is about the W4F fixed-link specification, with arbitrary additional freezing. The near-miss and failed stretch targets are preserved. This result makes no optimality claim.

The monotonicity argument of DS2b Section 1 still applies with L_t increasing in β, or with all derivative constants held at the tested endpoint. Using the weights at .3163 and conservative α=.9999, the one-level (F),(D),(L), collar screening and averaged split at fixed 0≤β≤.3163 follow from DS2b–c for b=2. The coefficient derivation and the exact arithmetic received a cross-family review (YM-DS2fr); the one-level dictionary relies on the separately reviewed DS2b–c. The extension to all even straight-path factors and the adjusted fixed-coupling tower is conditional also on DS2d's augmented-forest and descent argument, which received a separate cross-family review (YM-DS2dr, accept; review pin on the tracker). The resulting fixed-coupling even-factor tower therefore uses the reviewed geometric and analytic steps. The decay parameter must be smaller than (1/2)log(1/α), so for this endpoint take λ=10^(-5), rather than the λ=.001 example at .24. The ratio of largest to smallest weights is 100000/56404. With the conservative formulas of DS2b, D_0 is about 2.4×10^6, K_λ about 5.4×10^6, the layer constant S_λ about 1.1×10^17, and the coefficient of the cubic tail term of R about 2.6×10^29. These illustrative large scales are converted to sufficient thresholds by the exact expressions in DS2b. The statement concerns fixed strong coupling and does not give a continuum tuning or physical infrared estimate.
