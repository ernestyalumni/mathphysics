# Invariant-mass windows from undecorated Wilson stress readings

Let Y(r) be the **uncentered** infinite-volume Euclidean Tₜₜ two-point value at equal spatial positions and time separation r>0, with no character selector. For one November returned hierarchy let σ be the phase average of its positive energy-density invariant-mass measures in YM-R102b (1). In the convention dλ_s=d³p/(2√(|p⃗|²+s)), define

    D(r) = (64/63)r⁶[Y(r)−Y(2r)],
    S(r) = D(r)−D(2r) = (64/63)r⁶[Y(r)−65Y(2r)+64Y(4r)].

Both are positive-kernel readings. The unknown one-point means cancel in D, and the entire massless shell cancels in S. For every r>0,

    κ σ([1/r²,4/r²]) ≤ S(r),       κ = (7680π/63)e⁻³(1−e⁻³)(1−e^(−3/8)) > 5.66.   (1)

The selected fields and their raw coefficient maps depend on the returned hierarchy. For the fundamental SU(2) theory these readings have the following exact endpoints under the source premises:

    lim_{r↓0} r⁸Y(r) = 9/π⁴,                   lim_{r↓0} r²S(r) = (85/112)9/π⁴,
    lim_{u→∞} σ([0,u])/u = 1/(320π⁵),          lim_{r→∞} D(r) = 240πσ({0}),
    lim_{r→∞} −log S(r)/r = inf supp(√s under σ restricted to s>0).                    (2)

The last infimum can be zero. It measures the bottom of the positive-invariant-mass stress channel even if a massless pole is also present. Its value on the selected Wilson family is unknown. The stencil controls the average across phases and one stress channel.

## Microscopic measurement

Use `OpenAI-YM-20261104@c1bb5a5566b2bad9d593980d470439f815895317`. The public stress is the energy field in `lean/YangMills/WilsonProof/Hierarchy.lean:19–29`. With time last, the Wick factor of Tₜₜ is +1 (`lean/YangMills/VacuumReconstruction.lean:35–40`). Choose a single grade-four microscopic coefficient projecting to this component: the projection is onto by `lean/YangMills/CorrelationHierarchy.lean:123`, the raw presentation is onto, and each grade is projected within its own grade by `lean/YangMills/LatticeFields.lean:31–47,75–83`. This is a choice for the **one common returned hierarchy**. The numeric coefficient or an identification with an elementary plaquette has not been provided.

At each sufficiently large physical period use the same token in both slots, the actual row coupling and translated insertions. For each fixed r use positions approaching (0,r), (0,2r), (0,4r) on the time axis. Use the cutoff limit first at each fitting period. Then use the returned refinement of the requested increasing period-index sequence, common to the three readings. These are the `fixedPeriod` and undecorated `pointwise` contracts in `lean/YangMills/FiniteVolume.lean:33–43` and `lean/YangMills/Existence.lean:20–29,39–46`; the actual identification with the raw word is `WilsonProof/NativeSupport/IssuedBridge/OriginalPointReturns.lean:42–59` under that directory. A deterministic common absolute error ε in the three real readings contributes at most (64/63)130r⁶ε to the stencil error. No convergence rate or arbitrary simultaneous cutoff and volume limit follows. The continuum large-r limit is taken after the fixed-r construction. Centering the insertion by any constant produces the same finite combination by finite-row translation invariance and the eventual exact unit.

## Positive invariant-mass kernel

In each character i use its own centered energy-density measure νᵢ=|p⃗|⁴ dλ_s dσᵢ(s) from YM-R102b (1). The zero four-momentum atom of the centered component vanishes by unique vacuum. A possible massless orbit with nonzero momentum remains. The separated mixture and phasewise Wightman identification give Y(r)=∫[mᵢ²+Cᶜᵢ(r)]dπ(i), where mᵢ is the real one-point value. See `lean/YangMills/CorrelationHierarchy.lean:118–138` and `lean/YangMills/VacuumReconstruction.lean:92–119,139–149`. To justify averaging spectral measures, the two-point distributions are weakly measurable in i on Schwartz tests by boundary continuity. Positivity gives measurable Radon measures on Borel sets by test approximation. Restrict νᵢ to 1≤|p⃗|≤2 and push to s=p². Its density relative to σᵢ is the strictly positive continuous function g(s)=∫_{1≤|p⃗|≤2}|p⃗|⁴dλ_s. Division recovers σᵢ, including its null atom. Their local masses and polynomial growth are uniformly bounded as in the logarithmic-charge note (1)–(2), so σ=∫σᵢdπ is locally finite. Every positive-kernel identity can equally be read as an iterated integral in i.

For b>1 and v=r² put D_b(v)=v³[Y(√v)−Y(b√v)]/(1−b⁻⁶). The Schwinger integral in the logarithmic-charge note (4) and the substitution y↦b²y in its second reading give

    D_b(v) = ∫ W_b(vs)dσ(s),
    W_b(z) = [120π/(1−b⁻⁶)] ∫₀∞ y²(e^(−y)−e^(−b²y))exp(−z/(4y))dy.              (3)

Thus D_b is completely monotone in squared time, and tends to 240πσ({0}) as v→∞ by dominated convergence from any positive v. At b=2, D_b(r²)=D(r). For c>1, D_b(v)−D_b(c²v) multiplies the integrand in (3) by 1−exp(−(c²−1)z/(4y)). Its kernel vanishes at zero and is positive at every z>0. In general this gives four physical times r,br,cr,bcr; b=c=2 shares the middle time. At z∈[1,4], 1≤y≤2, the respective lower bounds on y², e^(−y)−e^(−4y), exp(−z/(4y)) and the last multiplier are 1, e⁻²(1−e⁻³), e⁻¹, and 1−e^(−3/8). Integrating this unit interval proves (1). The same reasoning bounds any compact positive invariant-mass window with an explicit minimum on that window. At a fixed compact spatial momentum window B, multiply the right side of (1) by sup_{s∈[1/r²,4/r²]}∫_B|p⃗|⁴dλ_s to bound κ times the corresponding physical stress spectral weight.

For the last line of (2), let M be the indicated lower threshold and C⁺(r) the centered energy-density heat reading restricted to s>0. Since the kernel difference removes s=0, 0<S(r)≤(64/63)r⁶C⁺(r)≤(64/63)r⁶exp(−(r−r₀)M)C⁺(r₀) for r≥r₀>0, provided there is positive-mass weight. For the converse choose any compact interval [a,A]⊂(0,∞) of mass values √s with positive weight. On y∈[r√s/2,r√s/2+1], y+sr²/(4y)≤r√s+1. Both positive factors 1−exp(−3y) and 1−exp(−3sr²/(4y)) exceed 1/2 for all sufficiently large r, uniformly in the interval. Its contribution to S(r) is at least a positive constant times r² exp(−rA). There are such intervals with A arbitrarily near M, also when M=0. Thus the stated exponential rate exists. The ultraviolet calculation below ensures some positive mass on the actual source premises.

## Absolute short-distance normalization

The two always-marked Tₜₜ slots in `lean/YangMills/ShortDistance.lean:80–108` give r⁸Y(r)→A where A is the free Maxwell two-stress reading at unit time separation. This source limit also holds uniformly over characters. Evaluate the reference using `lean/YangMills/FreeFields.lean:56–82,91–110`. For the scalar propagator (4π²|x|²)⁻¹ the spatial Hessian entries at a temporal unit vector are −1/(2π²), and the temporal entry is 3/(2π²). The double curl on independent curvature components (a<b) is diagonal and equals minus the sum of the corresponding two diagonal Hessian entries. Thus its magnitude is 1/π² for all six components, with independent colors. The reference Tₜₜ is half the sum of the three squared spatial curvature components minus half the sum of the three squared mixed components, with cross-insertion Wick ordering. The two pairings per square give A=6·2·(1/2)² dim(g)/π⁴=3 dim(g)/π⁴. The trace-orthonormal color frame has dimension dim(g) by injectivity of its trace form and its range declaration. Inserting Y(r)∼Ar⁻⁸ in the exact stencil gives (64/63)(1−65/256+64/65536)A=(85/112)A.

Here is a direct positive-measure derivation of the ultraviolet mass law. Write N(E) for the energy marginal of the averaged centered ν below energy E. Its Laplace transform is Y(t)−∫mᵢ²dπ∼At⁻⁸. For a positive measure with transform L(t)∼C t⁻ʰ, h>0, one has N(x)∼C xʰ/Γ(h+1). Indeed the scaled measures tʰdN(y/t), multiplied by exp(−y), have all their moments in z=exp(−y) tending to C(k+1)⁻ʰ. These are the moments of the image of C exp(−y)y^(h−1)dy/Γ(h). Polynomial approximation on [0,1] gives weak convergence, including at y=1 where this limit has no atom, then removing the weight there yields the counting formula. In particular N(E)∼AE⁸/8!.

Angular integration on each shell gives the nondecreasing energy density

    n(E) = 2π∫₀^{E²} (E²−s)^(5/2) dσ(s).

Squeezing n(E) by the difference quotients of N between (1−δ)E,E,(1+δ)E, and then δ↓0, gives n(E)∼AE⁷/7!. Set h(u)=n(√u)/(2π). By positive Fubini,

    ∫₀∞ exp(−tu)h(u)du = Γ(7/2)t^(−7/2) ∫ exp(−ts)dσ(s).

On the other hand h(u)∼A u^(7/2)/(2π7!), so scaling u and using dominated convergence gives the left side asymptotic AΓ(9/2)t^(−9/2)/(2π7!). The ratio Γ(9/2)/Γ(7/2)=7/2 leaves ∫exp(−ts)dσ(s)∼A/(2880πt). The same positive-measure argument now gives σ([0,u])∼A u/(2880π). For SU(2) this means that the band [1/r²,4/r²] carries asymptotic mass 3/(320π⁵r²) at short distances. Endpoint atoms do not affect this asymptotic by squeezing the lower endpoint. The proof also yields the counting asymptotic in each phase separately with the same constant. None of these ultraviolet limits places positive mass near zero.

**Scope.** **Source-claims** for the stated native UV matching, positive Wightman phase data and ordered returns. **Conjectured** under program convention for the unformalized deductions. **Reproduced** for the double-curl Wick contraction, the linear stencil, and shell constants in `ledger/evidence/YM-R102b/stress_window.py`. The coefficient choice, finite-row data and the infrared value of the positive-mass threshold have not been computed. A finite upper bound on (1) by itself allows mass outside the target window to contribute to the same stencil. These formulas concern the stress-generated subspace and give no hard spectral bound on all local words.
