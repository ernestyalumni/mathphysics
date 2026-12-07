# Calibrating the actual two-level block from one untagged draw

Fix a retained level j of the fundamental SU(2) November row, and put k=j+1. Record one coarse independent link V and the finer configuration U at k. For this step let Q(t,U) be its predicted link and let Q̄(U) be its average over the actual normalized tags, in the fundamental matrix representation. Write τ for half the real trace, β=β(N,p,k), γ=λβ, and ρ₂=I₂/I₁. The cross-level statistic has the exact identity

    E τ(V Q̄*) / E τ(Q̄ Q̄*) = ρ₂(γ),          E τ(Q̄ Q̄*) ≥ cⱼ > 0.         (9)

The lower bound is uniform in the period p and every cutoff N≥k. It can be extremely small and depends on the retained calendar level. The underlying raw data include U and V from the same history. This statistic measures the selected intermediate coefficient. Its value alone gives no physical matching of the bare root, a renormalized insertion, or its time correlations.

## Uniform denominator from the actual predictions

Use source pin `OpenAI-YM-20261104@c1bb5a5566b2bad9d593980d470439f815895317`. The operation in `lean/YM/RG/History.lean:70–81,90–101,111–125,204–235` has fixed patch and common kernel at j, with the coefficient band β(N,p,m)≤2 hatBeta(m). The finite tag weights, two neighboring frames, straight connectors and prediction appear in `lean/YM/RG/Block.lean:27–73,109–145`. Conditional on U, E[V|U]=ρ₂(γ)Q̄(U) by the scalar first moment of the translated independent noise. This proves the numerator identity. Kernel gauge covariance at `History.lean:117–119` implies covariance of E[V|U] by a Haar change of variables, hence of Q̄ since ρ₂>0. Both traced readings are gauge invariant.

Let L be the block factor, R=(J+3)L the patch radius in fine lattice units, P=(2R+1)⁴ its number of points and O=24 its number of axis orders. Write d(g)=chord(g); d²=2 price, d is subadditive on products and inversion invariant (`lean/YM/Gauge/MatrixGroup.lean:115–121,150,170`). Collect the independent fine links in both endpoint patches and every length-L joining connector in a set A. It has cardinality at most M=4(2R+2L+3)⁴. The periodic identifications can only decrease this count. Define

    K = 2(4R+8RP√O)+L,
    η = min(1, frame_cut/(32R), √predictor_cut/K).

Suppose every link in A has d<η. A coordinate route between patch points has length at most 8R, or 4R from the center (`lean/YM/Lattice/Box.lean:32–45`). Each axial test for the centered branch has length at most 4R+8R+4R and chord <frame_cut. Thus both endpoint frames use the selected anchored minimum, independent of the tags. The identity competitor has score ≤(8Rη)²/2. Each of the P²O nonnegative terms of the minimizing frame score is at most P²O times that bound. Choose its first point to be the center and its second to be x. Since the anchor is identity, the triangle inequality gives d(h(x))≤4Rη+8RηP√O. All connectors then have chord ≤Kη. The identity trial in the weighted bond cost gives minimum ≤(Kη)²/2<predictor_cut. The bond branch also ignores its tag. These are precisely the inequalities in `lean/YM/RG/Patch.lean:94–122,145–179`. Every prediction on this event is the same unitary matrix, so τ(Q̄Q̄*)=1 there. Elsewhere this squared matrix norm is nonnegative.

Write h=Haar{d<η}>0. If N>k, the preceding blocking step gives the marginal on A density at least exp(−2ΓₖM) against product Haar, where Γₖ=2λ hatBeta(k+1). For N=k the fine law is bare Wilson at b≤2 hatBeta(k). Conditional on all outside links, at most 6M plaquettes meet A in four dimensions. Their unnormalized local weight lies between exp(−12bM) and one, and their conditional normalizer is at most one. These two cases prove (9) with

    cⱼ = hᴹ exp(−M max{2Γₖ,24 hatBeta(k)}).

A directly measured tag-independent event is τ(Q̄Q̄*)=1. It is gauge invariant, its probability is at least cⱼ, and on this event every positive-weight prediction equals Q̄ by the identity E_t‖Q−Q̄‖²=E_t‖Q‖²−‖Q̄‖². No positivity claim for the tag weights on arbitrary prescribed branches is needed. The derivative of ρ₂(λβ) is at least λ exp(−2Γⱼ)/4 on the coefficient band, by the variance proof in the original note.

## What the posterior comparison controls

In the original coarse-collar note, X means other links **at the same level**. Let H include finer history and the sampled tags. For every exterior w the posterior is proportional to ℓ_w(H)P(dH), ℓ_w=∏ₑ∈X kγ(wₑQₑ⁻¹). Its normalizer is strictly positive. Dominated convergence gives a continuous conditional density for all (v,w), including conditioning on a zero-probability individual w. For s observed independent links the conditional density on them lies between exp(−2Γs) and exp(Γs), by Jensen's ∫exp(γτ)≥1. Two such densities have ratio ≤exp(2γs) at equal strength and ≤exp(3Γs) on a common band. The mixture argument extends to conditioning on a sub-σ-field of (H,V_X). Downstream outputs or their tags require a fresh likelihood calculation. Full exteriors on different periods require a specified map of the geometries.

For an integrable finer mark F, the conditional centered Fourier tail in (2) costs 2E[|F| | w]E_D. Its mean over w costs 2E|F|E_D. The finite-row pointwise bound E[|F| | w]≤exp(2γ|X|)E|F| follows by the likelihood ratio between any two histories. It loses uniformity for a growing exterior. For a future native word the reflected estimate in the marked-cycle note (7) gives the volume-independent *mean* tail ≤2B_F E_D when all observed links, including X and the necessary predictor and tag dependencies, lie in the buffered past. Indeed center F first at its unconditional mean and test the residual kernel at a maximizing v(w), multiplying by its complex sign as needed. The resulting past test has sup norm ≤E_D. Replacing the unconditional mean by E[F|w] costs at most another B_F E_D by the variation bound of the push to w. Compactness and continuity in v permit a countable dense maximizing sequence. A full torus exterior crossing the reflection seam does not meet this hypothesis. Per-link Fourier entries have exact attenuation ∏ρ_d(γ). The number of matrix entries before gauge reduction is (Σ_{d≤D}d²)ˢ. At fixed positive Γ the sufficient tail bound (2) permits D of order s/log s for fixed accuracy as s grows.

For p,q write μᵢ for the observed law and νᵢ for the predicted law; define φᵢ(Q)=Eᵢ[Fᵢ|Q] and gᵢ(V)=Eᵢ[φᵢ(Q)|V]. If a common version of φ_q is integrable for both ν_p and ν_q (choose a bounded Borel extension for a bounded mark), the decomposition Δ=T₁+T₂ from (3) gives

    T₁ = ∫(φ_p−φ_q)dν_p + B,      B = ∫φ_q dν_p − ∫g_q dμ_p,
    B+T₂ = ∫φ_q(dν_p−dν_q).

Singular predicted laws can make the individual pieces depend on the extension. The original observed split is unambiguous since both coarse laws have strictly positive densities. T₂ can carry a nonzero part of the contrast. A bound on T₂ alone gives no estimate of T₁.

A bounded, gauge-invariant witness uses a four-link plaquette with holonomy Q, b_n(Q)=cos(nθ)=(χ_{n+1}−χ_{n−1})/2, n≥3. Haar gives mean zero and second moment 1/2 by character orthogonality. Compare the two prediction densities 1+c b_n and 1, 0<c<1, relative to independent link Haar. Use the finer mark F=b_n and equal strength γ on both rows. The true contrast is c/2. At the Haar row the conditional reading is u_n=(ρ_{n+1}⁴χ_{n+1}−ρ_{n−1}⁴χ_{n−1})/2. The observed densities are 1+c u_n and 1. Consequently

    T₂ = c‖u_n‖₂² = c(ρ_{n+1}⁸+ρ_{n−1}⁸)/4,      T₁ = c/2−T₂.              (10)

At fixed γ, T₂ is factorially small in n. This exact kernel example concerns allowed prediction priors. The actual selected November prior enters (9), and its signed fine conditional contrast remains open. The full-law nonidentifiability example in the marked-cycle note also works for a finite sum of real zero-mean spin-network functions Φᵢ with one multiplier rᵢ(γ)=∏ρ_{dₑ}(γ) each. For fixed cᵢ satisfying Σ|cᵢ|‖Φᵢ‖∞/inf_band rᵢ<1 the positive prior 1+Σ(cᵢ/rᵢ)Φᵢ has the same complete observed density 1+ΣcᵢΦᵢ at all strengths in the band.

For the planar comparison, conditioning either surrounding torus on the boundary of the same embedded disk at the same coupling bounds the two expectations' difference by 4ε E_free|F|/(1−ε). The two-dimensional annular proof uses only the number of faces and leaves the annulus unobserved. The four-dimensional kernel does not supply that reduction.

**Source-claims** for the declarations above. **Reproduced** for the finite character checks in `ledger/evidence/YM-R94b/posterior_cycle.py`. **Conjectured** under program convention for the source-based deductions pending an independent check of (9).
