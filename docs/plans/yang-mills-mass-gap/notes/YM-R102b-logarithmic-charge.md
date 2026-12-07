# A finite-radius Ward readout and its optimal logarithmic vacuum cost

Use the selected centered stress and notation of YM-R102b. At a fixed compact native field product B, for every common-domain detector u there is a single smooth finite spatial cutoff obeying the November time-slice Ward rule with matrix-element error at most ‖B* u‖√(2K/(3 log L)). The outer radius is a constant times L times the inner radius. K is finite and can be bounded from separated native energy-density correlations. The order in log L cannot be improved uniformly for vacuum fluctuation under the covariant, charge-implementing two-point premises of R102b, because they allow a massless longitudinal stress contribution.

## Finite cutoff

Fix f and χ as in the preceding note, with χ=1 on the unit spatial ball. Put ℓ=log L>0. Average the spatial test functions χ(x/(R exp u)) over 0≤u≤ℓ with measure du/ℓ. Denote its single centered charge by Q̄. The test is smooth, equals one on the ball of radius R, and is supported in a ball of radius ARL if χ is supported in radius A. Choose R large enough to enclose the causal shadow of all the fixed supports for f. The native Ward commutator then holds exactly for this single cutoff.

For 0<R≤S use (1) of YM-R102b, substitute k=S p⃗ and bound E≥|p⃗|. The mixed vacuum norm satisfies

    |⟨Q_RΩ,Q_SΩ⟩| ≤ K(R/S)³,
    K = ½ ‖χ̂‖∞ ∫ |k|³|χ̂(k)| d³k · ∫ sup_{E≥√s}|f̂(E)|² dσ(s).               (1)

The latter integral is finite by the rapid decrease of f̂ and the polynomial growth of σ, including its possible atom at s=0. The Gaussian or exponential decay of a noncompact time test is not required. For a bound entirely in Euclidean readings put A_h=sup_{E≥0}(1+E)^h |f̂(E)|². The mass-shell lower bound in YM-R102 (6) applied to the full measure of YM-R102b gives

    ∫ sup_{E≥√s}|f̂(E)|² dσ(s)
        ≤ A_h/[240π Γ(h)] ∫₀∞ t^(h+5) exp(−t) Cᶜ₀₀(t)dt.                    (2)

Indeed (1+√s)^(−h) is the Laplace transform in √s of t^(h−1)exp(−t)/Γ(h). Choose h>0 sufficiently large for the polynomial positive-time growth at zero; the Wightman measure is tempered. All transforms have nonnegative integrands in this estimate.

Integrating (1) on the two log-radius variables yields

    ‖Q̄Ω‖² ≤ K[2/(3ℓ)−2(1−exp(−3ℓ))/(9ℓ²)] ≤ 2K/(3ℓ),
    |⟨u,Q̄BΩ⟩−⟨u,HBΩ⟩| ≤ ‖B* u‖ √(2K/(3ℓ)).                                (3)

The last equality of underlying vectors is (Q̄B−BQ̄)Ω=HBΩ. In particular the normalized band test in YM-R102b (5) is strictly positive already at a finite outer radius whenever its Ward lower bound exceeds the explicit error. The size of ‖B* u‖ and the native energy-density integral matter. Formula (3) also applies to finite linear combinations of compact local products. A discrete alternative averages M dyadic cutoffs and gives squared norm at most 9K/(7M) by summing the geometric series.

## A Euclidean test of the null coefficient

The same selected native energy-density reading satisfies for v>0

    v³ Cᶜ₀₀(√v) = 120π ∫ dσ(s) ∫₀∞ y² exp(−y−vs/(4y))dy.                    (4)

To see this in the conventions of the parent note, write exp(−rE)/E as π^(−1/2)∫₀∞ u^(−1/2) exp(−uE²−r²/(4u))du. The Gaussian integral of |p⃗|⁴ exp(−u|p⃗|²) in three dimensions is 15π^(3/2)/(4u^(7/2)). Combining these with the ½ in dλ_s and substituting y=r²/(4u) gives (4). The right side is a positive Laplace transform in v. Thus v³ Cᶜ₀₀(√v) is completely monotone, including the alternating finite-difference inequalities at every positive squared-time step. In particular r⁶Cᶜ₀₀(r) is nonincreasing, and

    lim_{r→∞} r⁶ Cᶜ₀₀(r) = 240π σ({0}).                                      (5)

Apply dominated convergence in (4) using any fixed positive v as majorant. The null coefficient is bounded by every finite-r reading r⁶Cᶜ₀₀(r)/(240π). Whether its limit vanishes on the actual selected phase is open. The null contribution from a linear massless improvement alone can be checked directly: applying two spatial Laplacians to 1/[4π²(r²+|x|²)] at x=0 gives 30/(π²r⁶), consistent with σ({0})=1/(2π)³ at unit improvement strength.

A strictly positive limit in (5) would imply a massless helicity-zero Wigner subrepresentation of the actual selected space, even if positive-mass spectrum accumulates at zero. Project the stress-generated one-field subspace onto the nonzero null orbit. There its matrix measure is σ({0})(p⊗p)(p⊗p)*dλ₀ by the little-group argument in YM-R102b. The smeared time-time component has wavefunction p₀² f̂(p). Such restrictions are dense in L²(dλ₀): smooth compact shell tests away from p=0 are dense, and can be divided by p₀² and smoothly extended to spacetime momentum before Fourier inversion. The Lorentz action on this scalar amplitude is pullback, with trivial little-group action, and translations act by their ordinary characters. This gives the massless scalar Wigner representation in the stress-generated space. Its presence precludes a positive mass gap. A zero limit excludes this particular null pole and still permits positive masses accumulating at zero.

## One cutoff on every character of a returned hierarchy

At fixed f,χ the constant K in (1) can be chosen uniformly over all characters i of the same returned hierarchy. Indeed the phase Wightman boundary readings on every joint Schwartz test are continuous in i by `lean/YangMills/VacuumReconstruction.lean:148–149`. The centered subtraction is also continuous, using the separated one-point identity in `CorrelationHierarchy.lean:131–132`. For the two-point Fourier measure this gives boundedness in i on every Schwartz momentum test: pull its inverse Fourier transform back to the difference coordinate and multiply by a fixed normalized Schwartz test on the remaining translation coordinate. By uniform boundedness on the Schwartz Fréchet space, the centered measures have a common bound by finitely many Schwartz seminorms. Test a fixed nonnegative bump enlarged to cover a ball of radius R≥1 to obtain supᵢ ν₀₀,₀₀,ᵢ(B_R)≤C(1+R)^h. The annulus proof following YM-R102b (1) then gives supᵢ σᵢ([0,S])≤C′(1+√S)^(h+1). This bounds (1) uniformly, since f̂ has arbitrary polynomial decay. For a fixed compact local source B and detector uᵢ=UΩᵢ specified by a common smeared field word, ‖B* uᵢ‖ is uniformly bounded by `lean/YM/EveryPhase/Light.lean:197–206`. Thus the same finite cutoff controls (3) in all these states. The common constant can depend on the voices and hierarchy.

For each fixed r the normalized reading Fᵢ(r)=r⁶Cᶜ₀₀,ᵢ(r) is continuous in i and decreases with r. Hence i↦σᵢ({0}) is upper semicontinuous and attains its maximum on the compact character space. Moreover lim_{r→∞}maxᵢ Fᵢ(r)=240π maxᵢ σᵢ({0}): for any value below the limiting maxima the nonempty closed superlevel sets at integer r are nested. Their intersection is nonempty. In combination with the small-energy bound (7) in the parent R102 trace note, at any fixed positive a this gives

    limsup_{ε↓0} supᵢ μᵢ,ₐ([0,ε])/ε⁶ ≤ (12π/5) maxᵢ σᵢ({0}).

Here μᵢ,ₐ is the trace singleton centered in each phase's own vacuum. First send ε down to zero at fixed r, and then increase r. Thus absence of the full stress null pole in every character suffices for the stronger phase-uniform little-o. Absence of the trace's own null pole was already proved in R102 and does not imply this added premise. When interpreting an unselected mixture, distinguish the phasewise centered correlations from subtracting a single mixed mean: the latter also carries the variance across phases of their one-point readings.

## Optimal leading cost allowed by the null orbit

For a fixed L>2 let c be any smooth real compact spatial profile equal to one on the unit ball and supported in the closed ball of radius L. Take the inner-radius limit R→∞ at fixed profile and fixed L, with the time test of integral one. Formula (3) of YM-R102b makes the limiting vacuum variance σ({0})D(c)/2, with

    D(c) = ∫ |k|³ |ĉ(k)|² d³k.

With the unsymmetrized Fourier transform convention of the parent note,

    lim_{L→∞} (log L) inf_c D(c) = (2π)⁶/(4π).                                (6)

For the lower bound pick fixed smooth probability bumps φ in the unit ball and ψ in 2<|x|<3, and set ψ_L(x)=L⁻³ψ(x/L). Then ∫c(φ−ψ_L)=1. Fourier Cauchy–Schwarz gives (2π)⁶≤D(c) I_L with

    I_L=∫ |k|⁻³ |φ̂(k)−ψ̂(Lk)|² d³k = 4π log L + O(1).

On |k|<1/L the difference is O(L|k|), because the means agree. Above |k|=1 rapid decay gives a uniform bound. On the intermediate annulus replace φ̂(k) by one, at integrated error O(1) by its O(|k|) variation. Replacing ψ̂(Lk) by zero also costs O(1), by its rapid decay after rescaling. This proves the asserted asymptotic and the uniform lower bound.

For the upper bound choose one radial real χ equal to one on the unit ball and supported in radius 2. Use the log-average from the first section with R=1 and averaging length T=log(L/2). Write g(y)=exp(3y) χ̂(exp(y)e₁). This is in L¹∩L², and Fourier inversion gives ∫g=(2π)³/(4π) since χ(0)=1. Changing to log radial momentum gives exactly

    T D(c) = 4π ∫_{−T}^T (1−|s|/T) ⟨g,g(·+s)⟩ ds → 4π |∫g|².

The correlation is integrable since g is integrable, so dominated convergence applies. This attains the same constant, proving (6). Equivalently the infimum of the limiting vacuum variance times log L tends to σ({0})(2π)⁶/(8π). By (5) this number equals (π⁴/30)lim_{r→∞}r⁶Cᶜ₀₀(r), a quantity of the actual selected theory. The order of the two limits is part of this claim. In the free conformal scalar with the linear improvement κ(η□−∂∂)φ, the one-particle null coefficient is κ²/(2π)³. Its two-particle stress has no null atom: two nonzero independent positive null momenta have lightlike sum only for collinear directions, a set of zero product shell measure. Thus the optimal coefficient in this charge-implementing control is exactly π²κ². In the selected Yang–Mills theory the corresponding σ({0}) has not been determined. No temporal band exclusion follows from a small vacuum charge fluctuation.

**Status.** **Conjectured** under program convention for the new unformalized estimates. **Reproduced** for their rational geometric-series and free-normalization coefficients in the R102b checker. The R102b source identifications and the standard Fourier convention specify the inputs to this finite-radius result.
