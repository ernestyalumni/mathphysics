# A sixth inverse-energy moment for the selected centered stress trace

## Result

In the November selected four-dimensional Wightman theory, let Θ be the centered stress trace and vₐ its OS singleton at positive time a. Its positive-energy diagonal measure μₐ satisfies

    ∫_{E>0} E⁻⁶ dμₐ(E) < ∞,        μₐ([0,ε]) = o(ε⁶).

For the signed one-stress shell F_w(u)=−C_w′(u) of YM-R101 with this actual word w, one obtains ∫₀∞ u⁶ F_w(u)du<∞, F_w(u)=o(u⁻⁷), and Σ_{n≥1} n⁶ F_w(h+nt)<∞ at every h,t>0. The complete inverse moment is at most r⁶Cᶜ₀₀(r)/100 for every 0<r≤2a, in terms of one separated Euclidean energy-density two-point function. The trace signal is nonzero by the source's ultraviolet amplitude. The argument uses positivity of the full stress tensor two-point matrix, including its energy-density component. A scalar positive Laplace transform by itself would not give this bound.

**Status.** Paper derivation from the selected source axioms and the classical positive-spectrum representation of the two-point distribution. The source supplies no strict lower endpoint for the positive energy spectrum here. The sixth moment is proved for this singleton, with a weaker mixed estimate against other words; it is not the common exponential rate required in R101.

## Source and two-point measures

The source pin is `OpenAI-YM-20261104@c1bb5a5566b2bad9d593980d470439f815895317`. `lean/YangMills/VacuumReconstruction.lean:32–36,48–65,90–106,114–146` gives the continued stress, its rank-two Lorentz transformation and distributional conservation, the phased Wightman field, and its Euclidean continuation on the selected hierarchy. `lean/YangMills/Wightman.lean:84–105,225–269` supplies positivity on a Hilbert space, temperedness, the joint momentum spectrum in the forward cone, the invariant vacuum and its uniqueness. We use the Minkowski metric η=(+,−,−,−) with time written first in this note. The source puts time last. Its Wick convention gives T₀₀ᴹ=Tₜₜᴱ and Tᵢᵢᴹ=−Tᵢᵢᴱ. The Minkowski metric trace therefore equals the Euclidean trace. The selected subtraction is a multiple of the unit, with zero vacuum mean for every Schwartz smearing by `lean/YangMills/CorrelationHierarchy.lean:145–158,177–197`. Center each stress component by its vacuum mean; this leaves its covariance law and conservation intact and makes Θ its metric trace.

In particular the four identifications needed for this argument follow on the same returned hierarchy. Both `toLabel` and the smeared-field map are complex linear in labels (`CorrelationHierarchy.lean:32`, `Wightman.lean:66`). Thus the definition of `stressTrace` at line 146 and the Wick coefficients at `VacuumReconstruction.lean:35–40` give literal operator equality of the metric contraction and the grade-four trace. Lines 150–152,189–193 of the hierarchy give the same identity subtraction and zero selected mean. The full proper orthochronous group, including the boosts and null rotations below, is explicitly the coordinate group at `Wightman.lean:166–173,193–201`; the coordinate map is onto. The tensor law at `VacuumReconstruction.lean:54–64` and W2 at `Wightman.lean:255–265` act on this full group and fix the vacuum. `PhaseSource.euclidean,boundary,tensor` at `VacuumReconstruction.lean:115–136` identify the two-point tube values and the Wightman boundary of the same fields. Lines 139–147 identify both the selected theory and the selected tube, and `Existence.lean:29` supplies these phase data for the construction (realized at `WilsonProof/NativeSupport/IssuedBridge/FullPhysicalReconstruction.lean:37–40`). This also applies to two time-time insertions: their Wick coefficient is exactly +1, and unit terms give the centered time-time correlation.

For the real components of this selected tensor and Θ, let ν_{AB} be the Fourier two-point measures with the convention in which Euclidean time translation by t multiplies by exp(−tp⁰). These are locally finite matrix-valued tempered measures. Indeed translation invariance makes the two-point boundary distribution a function of the difference in the distributional sense, and the vacuum norm square of Σ_A A(f_A)Ω is its positivity test. The Bochner–Schwartz theorem on positive-type tempered distributions gives positive tempered Radon measures for diagonal combinations. Polarization gives the matrix and each measurable set has a positive semidefinite matrix. Positive energy restricts it to the forward cone: the actual joint momentum measure of A(f)Ω has diagonal |f̂(p)|²dν_{AA}(p), by Fourier uniqueness applied to its translation matrix coefficients. Write ν=ν_{ΘΘ}.

There is no Minkowski point vector Θ(0)Ω in this argument. For t>0 the separated Euclidean two-point is ∫exp(−tp⁰)dν(p). This is the positive-tube Fourier–Laplace continuation of the distribution; the source identifies that boundary distribution and separated continuation with the same selected theory. Uniqueness here also follows by Fourier-transforming the Cauchy–Riemann equation on positive imaginary-time slices, first testing against compact momentum support: the slice Fourier distribution multiplied by exp(tp⁰) is constant in t and fixed by its real-time distributional boundary. The polynomial boundary-growth condition in the cited continuation permits this distributional argument. The identical formula holds for the centered 00 component. A Euclidean extension supported at coincident points does not change these positive-time readings. A Wightman position-space contact polynomial in momentum would have to respect the forward-cone support.

## The scalar part of the conserved mixed tensor

The scalar ν is Lorentz invariant. Its point mass at p=0 vanishes. The corresponding joint spectral projection has translation-invariant range; the source's uniqueness identifies that range with the vacuum line. Centering annihilates this line in every Θ(f)Ω. Taking f̂(0)≠0 rules out the atom. Uniqueness enters only here. The positive-energy inverse moment and the derivative shell ignore a point atom, whereas the raw C moment and the bound on the *closed* interval [0,ε] require its removal. At p=0 the trace-one tensor η/4 satisfies both algebraic constraints.

Write M_{μν}=ν_{T_{μν},Θ}. Positivity gives M≪ν componentwise and for a_{μν}=dM_{μν}/dν the local inequality

    ∫_K |a_{00}(p)|² dν(p) ≤ ν_{00,00}(K)                                 (1)

on Borel sets K. To see it use the reference measure ν+ν_{00,00} on compacts and apply the positive two-by-two determinant inequality to its Radon–Nikodym matrix almost everywhere. By conservation, p^μ a_{μν}=0; by the trace definition η^{μν}a_{μν}=1, ν-almost everywhere. The coefficients form a Lorentz-equivariant measurable symmetric tensor.

For clarity about singular mass spectra, use the forward timelike mass parameter s=p², and convention dλ_s(p)=d³p/(2√(s+|p|²)). Disintegrate the invariant Radon measure into dλ_s dρ(s), with a separate possible null-orbit multiple of λ₀. One justification is to use a positive rapidly decreasing momentum weight to obtain a finite disintegration (and conditional measures along s), then divide it back out. Uniqueness of disintegration and Lorentz invariance show invariance of each orbital measure up to its chosen scalar normalization, first for a countable dense subgroup and then by continuity on compact tests. The invariant measure on each orbit is unique up to scalar because the orbit is the homogeneous space of the proper orthochronous Lorentz group by the stabilizer, and dλ_s is its invariant measure. The same argument applies on the nonzero null cone. No density dρ/ds is required. For the tensor, pull its measurable equivariant coefficient on an orbit back to the Lorentz group as g⁻¹·a(gp_*). Left invariance almost everywhere makes this essentially constant (integrate over the group and use Fubini). Right translations by the stabilizer then fix the constant. This justifies the rest-frame/little-group argument without evaluating a Radon–Nikodym derivative at an exceptional point.

For s>0 the rest-frame rotation-invariant tensor has a spatial block proportional to the identity and no time-space entries. Conservation kills the time row and trace normalization fixes the spatial block. Transporting back gives

    a_{μν}(p) = (η_{μν}−p_μp_ν/s)/3,       a_{00}=−|p⃗|²/(3s).                 (2)

On the nonzero null orbit use a null tetrad k,l,e₁,e₂ with k·l=1. Transversality removes every l component. The little-group spatial rotation leaves only k⊗k and e₁⊗e₁+e₂⊗e₂; the little-group null translations e_i↦e_i+t_i k remove the latter. The surviving k⊗k has trace zero, contradicting trace one. Thus ν carries no mass on this orbit. This excludes a massless pole of the *trace*, including when other observables see massless states.

## A quantitative finite-momentum test

For Λ>0 take the compact K_Λ with Λ≤|p⃗|≤2Λ and 0≤p²≤Λ² on the forward cone. At fixed 0<s≤Λ², this annulus has λ_s measure at least 14πΛ²/(3√5) since p⁰≤√5Λ throughout. Combining (1) and (2) gives

    ∫_{0<s≤Λ²} s⁻² dρ(s) ≤ [27√5/(14π Λ⁶)] ν_{00,00}(K_Λ).                (3)

The right side is finite by local finiteness of the actual T₀₀ two-point measure. It can also be bounded from above by exp(√5Λr) Cᶜ_{00}(r) for the measure factor ν_{00,00}(K_Λ), using the separated centered energy-density correlation at any r>0. This converts a conservation consequence on boosted low-mass states into a Euclidean observable bound.

For the positive-time singleton vₐ, its OS energy law is the pushforward of exp(−2ap⁰)dν(p) under E=p⁰. Indeed both finite measures have Laplace transform C_Θ(2a+u) for all u>0, so uniqueness identifies them. The source's plant and semigroup identification and nonzero small-time C_Θ are detailed in mathphysics@82c2ecd63242711b740ec647d73113976b3b4542:docs/plans/yang-mills-mass-gap/notes/YM-R97-native-phase-testing.md. At s>0 a radial change of variables gives ∫dλ_s E⁻⁶=(4π/15)s⁻², since ∫₀∞ x²(1+x²)^(−7/2)dx=2/15. For 0<ε≤Λ it follows that

    μₐ([0,ε]) ≤ (18√5/35)(ε/Λ)⁶ exp(√5Λr) Cᶜ_{00}(r),                     (4)
    ∫ E⁻⁶ dμₐ ≤ Λ⁻⁶ [C_Θ(2a)+(18√5/35) exp(√5Λr) Cᶜ_{00}(r)].             (5)

For (5) use (3) on E≤Λ and the finite norm C_Θ(2a) on E>Λ. Finite inverse moment then strengthens (4) to little-o at fixed a, because the integral of E⁻⁶ over the shrinking positive-energy interval tends to zero.

A global bound improves (4)–(5) and uses just one separated observable. Put m=√s and dσ=dρ/s². From (1)–(2),

    Cᶜ₀₀(r) ≥ (1/9) ∫ Jᵣ(m) dσ(s),
    Jᵣ(m) = ∫ |p⃗|⁴ exp(−rE)dλ_s = 2π ∫ₘ∞ (E²−m²)^(5/2) exp(−rE)dE
          ≥ 240π r⁻⁶ exp(−rm).                                              (6)

The last step uses E²−m²≥(E−m)² and ∫₀∞x⁵exp(−rx)dx=5!r⁻⁶. On the other hand s²∫ E⁻⁶exp(−2aE)dλ_s≤(4π/15)exp(−2am). For any a>0 this gives

    ∫ E⁻⁶ dμₐ ≤ (r⁶/100) Cᶜ₀₀(r)                          for 0<r≤2a,
    μₐ([0,ε]) ≤ [(rε)⁶/100] exp(max(r−2a,0) ε) Cᶜ₀₀(r)    for all r,ε>0.     (7)

For the second line restrict the mass integral to m≤ε and absorb exp((r−2a)m). At fixed a,r in the first line, the constant 1/100 is sharp among the conserved scalar-tensor two-point measures used in this argument. For a generalized free one-mass scalar improvement as below one has Cᶜ₀₀=Jᵣ/9. With its potential measure σ a unit point mass at m², let m decrease to zero. Dominated convergence in the scaled numerator and the energy-variable denominator gives 4π/15 and 240πr⁻⁶ respectively. This tests a family of massive controls and imposes no massless atom on the trace.

The OS singleton therefore satisfies P_fixed vₐ=0 and C_w(u)=o(u⁻⁶). Its scalar Laplace readings alone suffice for this conclusion. In the actual returned construction the Wightman-to-OS isometry J is also onto. The common character is identified by `lean/YangMills/WilsonProof/Hierarchy.lean:22` (selected=F.α.atPoint), `lean/YM/Phase/Mixture.lean:126–130` (leaps is that character's chamber) and `lean/YM/EveryPhase/Pack.lean:117–132` (baseC,baseR). Onto is `lean/YM/EveryPhase/Projection.lean:20–25`, and `lean/YM/EveryPhase/Vacuum.lean:115–116,146–153` gives the actual heat-fixed projection onto the vacuum line in the whole chamber. The generic Attachment definition assumes less. A proper-isometry possibility at that generic interface does not describe the completed November spaces.

This also gives a quantitative bound uniform over all characters in one returned hierarchy. In each character i center the trace in its *own* vacuum, and denote the resulting positive-time singleton measure by μᵢ,ₐ. The full phase Wightman axioms, continued conserved tensor, phase Euclidean boundary and UniqueHeat hold for every i, including zero-weight points (`VacuumReconstruction.lean:92–118,139–148`, `lean/YM/EveryPhase/Extension.lean:44–59,68–73`). Thus (7) gives

    supᵢ ∫ E⁻⁶ dμᵢ,ₐ ≤ (r⁶/100) supᵢ Cᶜ₀₀,ᵢ(r) < ∞       (0<r≤2a).

The compact character-space continuity of each separated two-point and one-point reading is `CorrelationHierarchy.lean:131–134`; the centered energy-density reading uses only these entries. Keeping the original selected subtraction instead in a different phase changes only the vacuum atom. The positive-energy O(ε⁶) bound is uniform over i. The little-o conclusion above is for each character separately. For example the scalar improvement of a free field of variable mass m has trace mass law m⁴δ_{m²}; at ε=2m, the mass fraction divided by ε⁶ stays positive as m decreases to zero, even though every fixed-m trace satisfies little-o. All its separated tensor readings are continuous down to the null improvement at m=0. This tests the uniform inference from these bounds, without identifying that control with a family of native phases.

By Tonelli, ∫₀∞ u⁵ C_w(u)du=5!∫ E⁻⁶ dμₐ and ∫₀∞ u⁶ F_w(u)du=6!∫ E⁻⁶ dμₐ. Equivalently the corresponding undisplaced mass-shell kernel integrals at s>0 are 32π/s² and 192π/s² in the chosen convention. Positivity and monotonicity yield the discrete weighted summability, also for the positive forward differences in R101, and give F_w(u)=o(u⁻⁷) by integrating on [u/2,u]. For any other finite OS vector z, let C_{w,z}(u)=⟨vₐ,exp(−uH)z⟩. The polarized spectral measure obeys ∫ E⁻³ d|μ_{w,z}| ≤ (∫ E⁻⁶ dμₐ)^(1/2) ‖z‖ by spectral Cauchy–Schwarz. Thus ∫₀∞u³|C′_{w,z}(u)|du≤3!(∫ E⁻⁶ dμₐ)^(1/2)‖z‖. For a general word's *diagonal* measure this argument supplies no inverse-moment bound.

## Gapless check and scope

The canonical, unimproved stress tensor of the four-dimensional free massless real scalar is conserved and implements translations. Its trace at separated arguments is −□:φ²:/2. With Euclidean propagator 1/(4π²r²), Wick contraction gives ⟨:φ²:(r):φ²:(0)⟩=1/(8π⁴r⁴), hence C_Θ(r)=6/(π⁴r⁸) and −C′_Θ(r)=48/(π⁴r⁹). This is a nonzero trace with the weighted large-time integrability above and gapless two-particle spectral support. Its ultraviolet trace law differs from November's; it tests the inference from the conservation/moment estimate to a hard band. Threshold exclusion at every 0<E<m, and a common exponential shell rate on the dense native words, remain open.

The power six is sharp for this argument, even with the source's numerical ultraviolet trace asymptotic. Take a local generalized free scalar B with invariant mass measure

    dσ(s) = 1_{0<s<exp(−2)} ds/[s log²(1/s)] + A 1_{s>exp(2)} ds/log²(s).

This positive tempered measure defines a generalized free field by superposing free two-point functions. Each free commutator vanishes at spacelike separation, so the superposition is local. The symmetric improvement T_{μν}=(η_{μν}□−∂_μ∂_ν)B/3 is conserved and has trace Θ=□B. Its trace mass law dρ=s²dσ satisfies (3). For every δ>0, the (6+δ)th inverse energy moment of every positive-time trace singleton diverges. Indeed on |p⃗|≤√s and 0<s<exp(−2), the radial mass-shell integral of exp(−2aE)E^(−6−δ) is bounded below by a positive constant times s^(−2−δ/2). Its integral against s ds/log²(1/s) diverges. The sixth moment is finite by (5).

More explicitly the undamped trace energy density is g(E)=2π∫₀^{E²}√(E²−s)dρ(s). Substitution x=s/E² gives g(E)∼(2π/15)E⁵/log²(1/E) at zero and g(E)∼(8πA/105)E⁷/log² E at infinity. The beta integrals are ∫₀¹ x(1−x)^(1/2)dx=4/15 and ∫₀¹ x²(1−x)^(1/2)dx=16/105. At zero dominated convergence follows directly since log(1/s)≥2log(1/E). At infinity discard the s≤E portion, of size O(E⁴), then the squared log ratio is bounded by four on E≤s≤E². Integrating near zero gives μₐ([0,ε])∼(π/45)ε⁶/log²(1/ε). Laplace transformation at short time gives C_Θ(r)∼384πA r⁻⁸/log²(1/r), by scaling E=v/r and the Gamma integral 7!. Domination follows by splitting at E=1/√r, whose lower piece is O(r⁻⁴), and bounding the squared log ratio by four above that point. Thus A=dim(g)/(128π⁵) matches the source amplitude exactly. This control realizes the two-point positivity, locality, tensor conservation, centering and trace ultraviolet coefficient used here. Its improvement alone has no claim to implement translations. The original free scalar supplies the separate charge-implementing example. Sharpness of the sixth exponent under an additional requirement that this same stress implement translations remains open.

Run `python3 -B ledger/evidence/YM-R102/trace_moment.py` for exact tensor, null-rotation, mass-shell-integral and free-scalar checks. The transcript is `ledger/evidence/YM-R102/trace-moment.txt`. **Source-claims** for the selected Wightman and Ward declarations, **Reproduced** for these finite checks, and **Conjectured** under program convention for the unformalized deductions. The finite checker covers algebra and scalar coefficients. The orbit disintegration, source identifications and Fourier–Laplace argument are paper deductions.
