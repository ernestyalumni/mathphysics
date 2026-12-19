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
