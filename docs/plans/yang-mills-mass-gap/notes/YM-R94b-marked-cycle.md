# One renormalized insertion observed on a retained SU(2) cycle

A single actual native insertion has a signed pushforward to a fixed retained box whose total variation is bounded uniformly in the finer cutoff. This removes the growing bare absolute moment in YM-R94b for this observation. The explicit bound costs an exponential in the retained four-volume. On a simple retained cycle there is one scalar coefficient per SU(2) representation, and the high-dimension tail receives a factorial for every link on the cycle. For a native future word and a buffered past cycle, reflection positivity removes even this volume cost, including for products of unbounded fine insertions. Equation (8) gives a uniform high-character truncation and a squared perimeter bound on one term of the actual tuned-row comparison. Its other term remains open.

## Exact source normalization and volume cost

Use the selected fundamental SU(2) family at the source pin `OpenAI-YM-20261104@c1bb5a5566b2bad9d593980d470439f815895317`. Fix a raw coefficient v of grade d, its native reference r, a retained k≥r, a physical period p, and any finer cutoff N>k. Write V for the number of sites on level k, aₖ for its mesh, and Z for the original fine Wilson partition function, with probability Haar. Let νₖ be the complex measure obtained by multiplying the finest probability law by the native cylinder O(v) at the origin, then running the actual kernels down to k. The norm below is the variation mass |νₖ|(all). Put w=T.terminal⁻¹v and P=T.entries(k,w). Then its density relative to product Haar is

    aₖ^(−d) P.density / Z.                                                   (1)

This is an identity of measures, including when a bounded, arbitrary function of the retained configuration is inserted. The finest identity is `Based.encode`. At each descent `Based.unnormalized` multiplies by the block factor to power d, exactly canceled by the change in aₖ^(−d). The vacuum obeys the same push without that factor. See `lean/YM/Source/Insertion.lean:73–121`, `lean/YM/Source/Preservation.lean:92–119` and `lean/YM/RG/History.lean:204–239`. Signed-measure push uses the complex kernel integral and Fubini, justified at each finite step by the source envelopes. The source's translated identity yields the same bound at translated anchors that are embedded sites of level k.

At r the coefficient is exactly v. Thus `Based.back` gives ‖P.x‖₁≤‖v‖₁∏_{r<m≤k}columns_m, independent of p,N. For the regular part of P.density write Hₖ for a bound on |P.exponentialEntry|. This bound is independent of p,N. Indeed its first term is a coordinate of P.x, its placement polynomial at fixed threshold is uniformly bounded on compact group variables for each member of a fixed finite basis, and its masked regular remainder has absolute sum bounded by Bₖ=columnsₖ‖v‖₁∏_{r<m≤k}columns_m. The core operation simply drops the zeroth coordinate. The last assertion uses the derivative-order-zero case of `supBounds`, `loMass` and `Based.cap`. The same cap gives a sum of pointwise majorants for the marked forced activities at most Jₖ=√(forcedAllowanceₖ) Bₖ. All three constants can depend on the source's chosen fixed calendar and field. See `lean/YM/Labels/Reference.lean:123–128`, `lean/YM/Source/Insertion.lean:34–69,94–120` and `lean/YM/RG/Masks.lean:145–168`.

Let wₖ=forcedAllowanceₖ for the vacuum. If bᵢ bound the unmarked forced activities then ∑ᵢ bᵢ≤wₖV by summing the per-site certificate: each forced support is nonempty. Dropping admissibility after taking absolute values in the marked gas gives

    Σ_b |P.marked(b,U)| ≤ Σᵢ zᵢ ∏_{h≠i}(1+b_h) ≤ Jₖ exp(wₖV),             (2)

where ∑ zᵢ≤Jₖ. This step permits signed vacuum activities, zero individual labels and infinitely many labels. Finite truncation followed by monotone convergence proves the product estimate. See `lean/YM/RG/Activities.lean:44–53,100–136`.

Write the vacuum exponent as v₀V−S(U). The allowance, path budgets and bare band in `lean/YM/RG/History.lean:156–213` bound |S(U)|≤PₖV with constants independent of N,p. For example let D,L be the clip's direct and linear coefficients, C=pathsₖ, Λ=loopCapₖ, b=2 hatBetaₖ, δ=allowanceₖ. One may use

    Pₖ = b[6(2D+2L+2C²)+24C]+4Λ+δ.

There are six plaquettes per site. The norm of each slot is ≤2 and ‖ell‖≤2C. Cubic and quartic budgets give 8C+16C per site; two-slot loops give 4Λ. The retained threshold is ≤1. The regular additive vacuum remainder contributes ≤δ per site. Channel averaging preserves the bound. See `lean/YM/RG/PathActions.lean:45,96–123,160–187,204–231` and `lean/YM/RG/Activities.lean:98–111`.

At the identity every face is flat, all path terms and regular activities vanish, and the empty flag set has gas one by `Activities.gas_one`. Thus R.eval(1)=exp(v₀V). The preceding actual kernel expresses the normalized density R.eval(U)/Z pointwise as a mixture of products of 4V densities bounded above by exp(2Γₖ), with Γₖ=2λ hatBeta(k+1). In particular exp(v₀V)/Z≤exp(8ΓₖV). This removes the unrestricted vacuum-energy entry. The regular part in (1) integrates against the normalized *positive* vacuum law; the forced part uses (2) and this estimate. Hence

    ‖νₖ‖ ≤ aₖ^(−d) [Hₖ+Jₖ exp((8Γₖ+Pₖ+wₖ)V)].                               (3)

All constants exterior to V are independent of N,p at fixed k. In particular (3) holds after limsup over N for each fixed physical period. The source supplies exact transport for a single insertion. This derivation gives no corresponding bound for an arbitrary product of fine insertions. It also does not bound E|O(v)| on the finest lattice. The absolute value in (3) is taken after the signed push.

## What a retained loop can resolve

Let j=k−1, and let the coarse observation consist of a simple cycle of ℓ distinct independent links, with optional finite trees attached. Use no conditioning on additional exterior links. Write F for the fine mark above and W for the observed holonomy. Its centered signed coarse marginal is gauge invariant. Indeed `lean/YM/Source/Construction.lean:103–106` asserts gauge invariance of the native insertion, and `lean/YM/RG/History.lean:117–119` gives joint kernel covariance. A coarse gauge extends to the finer vertices. Averaging independent vertex gauges from the leaves inward removes all attached tree coordinates. The remaining density relative to product Haar depends only on the conjugacy class of W, by tree gauge fixing. A forest alone has exactly product Haar marginal, and its centered marked marginal vanishes. These assertions concern full *unconditional* marginals. An observed exterior can fix additional gauge-invariant loops through a forest.

Let γ=λβ(N,p,k), Q be the cycle's predicted holonomy after the shared block tags, and χₙ the character of the n-dimensional SU(2) representation. In the orthonormal character basis the centered cycle density is Σ_{n≥2} cₙχₙ(W). Its exact coefficients are

    cₙ = ρₙ(γ)^ℓ ∫ E_tags[χₙ(Q)|Uₖ] (dνₖ−νₖ(1)dμₖ),                         (4)

where μₖ is the normalized vacuum row and νₖ(1) its marked counterpart's total mass. Each oriented link occurrence contributes one scalar multiplier, including inverses, by independence and centrality of the translated noise. The identity uses only the integrated tag law. Since |χₙ|≤n, the uniform error after dimension D is at most

    2‖νₖ‖ Σ_{n>D} n² [x^(n−1)/n!]^ℓ,       x=Γⱼ/2.                         (5)

The n=1 coefficient is zero by centering. In particular the entire marginal term of original YM-R94b (3) on this cycle uses exactly D−1 retained centered scalar correlations before this sup error. For any fixed p and desired accuracy one D works for all finer cutoffs. With a fixed ℓ and growing V the logarithm of the tail in (5) is at most −ℓD log D+O(D) for fixed j,ℓ. If log(1/ε) is at most a constant times V, a dimension D=O(V/log V) therefore suffices for error ε, with the implicit constant depending on that error budget, the field and level. This still leaves the low modes as V grows. Changing the period can change the predicted-holonomy law, the coefficient β and the insertion transport.

There is also an explicit two-row estimate with no low-mode measurements on long cycles. Put t=ρ₂(Γⱼ)^ℓ<1 and ε(t)=(1+t)/(1−t)³−1. The original R94b SU(2) log-concavity argument gives ρₙ(γ)^ℓ≤t^(n−1). The vacuum cycle density f has |f−1|≤ε(t) by (4)'s uncentered version; the centered density h has |h|≤2M ε(t), where M can be either ‖νₖ‖ or E|F|. Thus whenever ε(t)<1, the conditional reading g=E[F|cycle] satisfies |g−EF|≤2M ε(t)/(1−ε(t)). For any two actual rows at this level and same cycle length, this controls the *marginal term* by

    |∫ g_q d(μ_p−μ_q)| ≤ 4 M_q ε(t)²/(1−ε(t)).                              (6)

Indeed |f_p−f_q|≤2ε(t) relative to probability Haar, and one may subtract the constant E_q F. For |F|≤1 the bound is uniform in both cutoffs and volumes, and is O(ρ₂(Γⱼ)^(2ℓ)). It concerns information in the single *closed cycle* and its attached trees, without a conditioned exterior. A shell carrying many distinct cycles has additional invariants. Neither (6) nor (3) bounds the entire two-row difference for the original native word.

## Uniform cost for a future word and a buffered past observation

Let F be any fixed finite complex combination of native future words, with distinct physical insertion sites within each word and strictly positive times. At finite N use the actual placed cylinders, with their finest stencils in the positive open half of the fine torus. For all sufficiently fine meshes and sufficiently large physical periods this holds for approximations to a fixed physical word. Observe coarse links or their predictor/tag readouts in the negative open half. Require all their endpoint times to be more than Rⱼ from both torus seams, where

    Rⱼ = aⱼ[(3/2)(Jⱼ₊₁+3)+3/4].

The all-step support proof is mathphysics@55d498428f0783cd691a9fd8dfafe77f25d958cc:docs/plans/yang-mills-mass-gap/notes/YM-R99-temporal-gluing.md, (1)–(2). Its proof includes the predictors' tag reads. The actual native calendar and integral likelihood are `lean/YM/RG/History.lean:79–101,111–125` and `lean/YM/RG/Block.lean:27–74,109–145`. For a predicted cycle Q only its inside tags are sampled with the finer links, all outside likelihoods being normalized.

At the fine Wilson site seams 0 and P/2 let Σ contain both sets of spatial links. The positive and negative fine halves are conditionally independent with mirrored conditional laws, by the nearest-time split in `lean/YM/Slice/Hamilton.lean:97–130`. The integrated past probe is measurable in the negative half because its entire backwards dependency fits there. Thus for every bounded measurable past observation G and every such future F, put H_F=E[F|Σ] and B_F²=E[(θF)F]−|EF|². Reflection θ includes complex conjugation. Conditional factorization gives B_F²=E|H_F−EF|² and

    |E[(F−EF)G]| ≤ B_F ‖G‖∞.                                                  (7)

In fact the right side may use the L² norm of E[G|Σ]. In particular the centered signed push to the past data has variation mass ≤B_F, even for a complex unbounded fine mark. At each finite mesh these cylinders are bounded individually. No bound on their fine absolute moments uniform in N is assumed. The same proof without centering uses √E[(θF)F].

The reflected norm in (7) involves only separated native fine correlators. Signed lattice covariance and reality of the actual placements are `lean/YM/Source/Construction.lean:70–103`. At each fixed fitting period, `FixedPointReturns.fixedPeriod` in `lean/YangMills/FiniteVolume.lean:33–43` gives convergence as N→∞ for finite site lists approaching their physical positions in a compact separated patch. Each reflected Gram entry is in such a patch: its two halves are strictly separated and each word has distinct sites. The one-point subtraction and its finite sums converge by the same statement. The *same* public family supplies a refinement of every requested increasing period-index sequence, whose period values converge on fixed separated compacts to finite unselected hierarchy readings. See `lean/YangMills/Existence.lean:20–29,39–46` and `lean/YangMills/WilsonProof/NativeSupport/IssuedBridge/OriginalPointReturns.lean:19–26,43–53`. In particular for each fixed raw future voice there is a finite constant

    B_* = sup_{p sufficiently large} lim_{N→∞} B_{F,N,p} < ∞.

Otherwise an increasing sequence of indices could be chosen on which these finite period norms diverge. Its returned refinement has finite limits for every Gram and mean entry, a contradiction. The argument also allows placement tuples ranging over a fixed compact whose relevant reflected and unreflected words stay separated inside the period patches, by local uniform convergence. The common bound need not be evaluated. It holds with the cutoff limit first; a uniform cutoff threshold in p or an assertion on arbitrary diagonal N(p) does not follow. The finite- and infinite-period raw limits concern unselected phase averages. For a particular null-weight phase, fixed selector-decorated future words from YM-R97 may each be used, with their own norms and selector normalization.

For a general fixed collection S of buffered past links, the original product-kernel estimate in YM-R94b (2) now pays B_F E_D for the centered density's uniform Fourier tail. Indeed at fixed observed v the difference of its full and truncated conditional kernels, integrated over the needed fine history and tags, is a *past test* of sup norm ≤E_D. Equation (7) bounds this error directly. Consequently the fixed-resolution matrices in original YM-R94b (3) suffice uniformly in the ordered sense just proved for unbounded future words. Their low-mode values are still to be estimated. A one-cycle observation admits the stronger perimeter estimate below.

In (4) take G=χₙ(Q) in the buffered past, integrate only the predictor tags, and use ‖χₙ‖∞=n in (7). For the centered cycle density h and its truncation h_D this proves

    ‖h−h_D‖∞ ≤ B_F Σ_{n>D} n² [x^(n−1)/n!]^ℓ,
    |∫ g_q d(μ_p−μ_q)| ≤ 2 B_{F,q} ε(t)²/(1−ε(t))   if ε(t)<1.             (8)

The second line uses the true ρₙ≤ρ₂^(n−1) over all dimensions as in (6). It costs no factor depending on the retained four-volume and works for an arbitrary fixed future native word. For any requested accuracy a single cutoff D covers the iterated continuum/outer limits even at fixed ℓ; for p and q choose admissible opposite-half versions of the same identified cycle. For ℓ→∞ the second line vanishes exponentially in the number of links. A fixed small loop translated far in time has unchanged ℓ. Thus (8) controls the effect of changing the marginal on a single loop, while the difference of the two fine conditional means and the physical temporal rate of a fixed probe still require independent estimates.

For a buffered past polygon of fixed nonzero physical perimeter with ℓⱼ≥c₀/aⱼ, this control survives increasing the retained resolution j after the cutoff and volume limits. The actual Γⱼ is O(1+log(1/aⱼ)): `lean/YM/Lattice/Scale.lean:108,117,122–123` gives the scale and gentle increase, and `lean/YM/RG/History.lean:70–72,90–96` gives the center of the retained coupling band. Moreover 1−ρ₂(γ)≥c/γ for γ≥1. Indeed under the tilted Haar measure y=1−τ has unnormalized density √(y(2−y)) exp(−γy) on [0,2]. Its mass is ≤√2 Γ(3/2)γ^(−3/2), while its first-moment integral over [1/(2γ),1/γ] is ≥exp(−1)2^(−5/2)γ^(−5/2). Thus ρ₂(Γⱼ)^ℓⱼ≤exp(−c′/[aⱼ(1+log(1/aⱼ))]) eventually. Equations (7)–(8) make the centered response of a renormalized future word to *every class function of sup norm at most one* of this past loop tend to zero with that explicit retained-scale attenuation. The coarse loop marginal itself approaches normalized Haar class law. This is an ordered-limit statement about the unrenormalized thin loop. Its own native physical-field matching has not been established.

For a conditioned collar the reflection argument requires the entire observed exterior and all its predictor dependencies to be buffered in the past. See `YM-R94b-tag-free-calibration.md` for the averaged bound and the cost of an unrestricted exterior.

## One-copy identifiability

One-copy coarse data do not generally identify the intermediate noise strength. On a finite compact gauge graph with an elementary four-link plaquette take two predictor laws relative to independent Haar with densities 1+aᵢτ(Q_plaquette). Choose two positive strengths γᵢ with ρ₂(γ₁)≠ρ₂(γ₂), choose 0<c<minᵢρ₂(γᵢ)⁴, and put aᵢ=c/ρ₂(γᵢ)⁴. These are strictly positive, normalized and gauge invariant. Applying the independent native-form noise to every link yields the same complete nonconstant one-copy density 1+cτ(W_plaquette) for both models. This follows by integrating each predictor coordinate, using centrality, Haar invariance and its single matrix occurrence. It implies equality also of almost-everywhere one-copy conditional laws. By contrast the shared-predictor paired readout in YM-R94b has mean ρ₂(γᵢ)². With an actual tagged finer history logged, the one-draw observable τ(VₑQₑ⁻¹) has mean ρ₂(γ), and these innovations are independent across e. The example uses positive predictor priors of the stated observation channel. It does not assert that November selected either such prior.

`ledger/evidence/YM-R94b/retained_cycle.py` checks the full four-coordinate example by exact quaternion cubature. **Source-claims** for the identified native declarations, **Reproduced** for the finite computations, **Conjectured** under program convention for the new unformalized deductions. The true four-dimensional low-mode response and the second conditional term of the tuned-row comparison remain unestimated.
