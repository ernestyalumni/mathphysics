# YM-R94b — Coarse collar laws on the selected rows

## Result

At a fixed retained resolution, the actual November SU(2) blocking kernel gives cutoff- and period-independent upper and lower density bounds on any fixed finite set of coarse links. Its Fourier tail is explicitly summable, including for a marked finer-scale observable. This reduces one term of a two-period comparison to finitely many connected correlations in a single selected row. A paired redraw of the same native block has a uniformly invertible mean for the intermediate selected coefficient. A second term compares conditional expectations across rows and remains open.

An exactly calibrated two-dimensional Wilson model has a nonconstant separated word whose normalized-energy profile changes by order one on two energy cells separated by order inverse volume. Both cells retain positive probability at fixed boundary. Conversely, an exact compact SU(2) disk calculation gives an exterior-boundary estimate uniform in refinement when the buffer has sufficient physical area.

## Labels

**Source-claims** for the pinned blocking and insertion declarations below. **Conjectured** under the program convention for the mathematical deductions in this note, pending independent review. **Reproduced** for the finite checks and the listed rational bounds.

## Evidence

### The retained SU(2) kernel

Use the fundamental SU(2) action with normalized trace τ and probability Haar. Fix a retained level j, cutoff N ≥ j+1, and a set S of s ≥ 1 oriented coarse links identifiable in each compared box. Keep one orientation of each independent link. The following declarations belong to `OpenAI-YM-20261104@c1bb5a5566b2bad9d593980d470439f815895317`.

- `lean/YM/RG/History.lean:70,79,149,204,214,225,233` defines the common clock and kernel, the selected coefficient band, the exact one-step push, the starting bare weight and the equality of partition functions.
- `lean/YM/RG/Patch.lean:30` fixes the positive penalty λ. `lean/YM/RG/Block.lean:39,44,48,63,66,72,109,118,141` defines the predicted links, normalized tag weights, independent-link noise and push. `lean/YM/Gauge/MatrixGroup.lean:115` gives the trace price.
- `lean/YM/Source/Insertion.lean:73,77,87` uses a row's inverse terminal map and mesh scaling for a physical fine insertion. `lean/YangMills/FiniteVolume.lean:33` specifies unconditioned fixed-period separated returns. Neither statement gives equality of boundary-conditioned fine words at two periods.

Start with the normalized finest Wilson measure and push through the recorded steps. Positivity and mass preservation give a joint probability law on finer configurations, the sampled tags and the coarse configuration. At the final step let H denote the finer history and final tags. The row's intermediate noise strength is γ = λ β(N,p,j+1), with 0 ≤ γ ≤ Γ = 2λ hatBeta(j+1). Given H, the prediction Q is known. The coarse independent-link densities are translates of

    kγ(V) = exp(γ τ(V)) / ∫ exp(γ τ(U)) dU.

Even after all links outside S at level j are observed, the conditional density on S is a mixture of products of s such translated kernels. Conditioning changes the mixing distribution. It leaves the product law at fixed H intact. Since the Wilson price is in [0,2], each such density f on S obeys

    a ≤ f ≤ C,       a = exp(−2Γs),       C = exp(Γs).                     (1)

Jensen gives ∫exp(γτ)≥1. This holds for the marginal and for the everywhere-defined posterior conditional on other same-level links. The companion note `YM-R94b-tag-free-calibration.md` gives the conditional constants, fine-term identity and an actual source-based, tag-free calibration. Any two such laws have total variation at most 1−a and density ratio at most C/a. These constants depend on the retained resolution and number of observed links. They need not survive j→∞ or growth of S. The fine-link distinguishability of YM-R94 concerns a growing number of coordinates at a finer resolution.

### Measuring a retained coefficient separately from the exterior

Include two independent redraws V,V′ from the same native final-step noise, sharing the finer configuration **and the sampled tags**. Write V_e=E_e Q_e, V′_e=E′_e Q_e. Then V_e(V′_e)⁻¹=E_e(E′_e)⁻¹. These relative links are independent across e and independent of all finer data and tags. Their normalized traces have common mean

    T(β) = ρ₂(λβ)²,          β = β(N,p,j+1).                                (1a)

Indeed the expected noise matrix is ρ₂(γ) times identity. Let γ_min=λ hatBeta(j+1)/2>0. On the band's whole interval the derivative in γ of ρ₂=E_γ τ is Var_γ τ ≥ exp(−2Γ) Var_Haar τ = exp(−2Γ)/4: take an infimum over constants in the mean squared error and use the lower Haar density. It follows that

    T′(β) ≥ λ ρ₂(γ_min) exp(−2Γ)/2 > 0.

Differences of mean paired readouts therefore control absolute differences of these intermediate coefficients, with an inverse constant uniform in cutoff and period at fixed j. On s independent links the empirical mean has squared error at most 1/s. Two draws that resample their tags separately need not cancel the prediction. This calibration is an auxiliary measurement of the blocking parameter from a doubled output. Its value can already be computed when β is available. It does not identify a physical one-copy scale observable, relate the intermediate coefficient to the selected finest root, or determine a word's response to that root.

### Finite tests for the marginal term

In the d-dimensional irreducible representation, the central translation kernel has multiplier ρ_d(γ) = I_d(γ)/I_1(γ), with ρ_1=1. At γ=0 use the limit. Indeed, in the class angle θ, Haar has density (2/π)sin²θ and χ_d=sin(dθ)/sin θ. Integration by parts gives ∫exp(γ cos θ)χ_d = 2d I_d(γ)/γ, where I_d has the positive series Σ_{k≥0}(γ/2)^(2k+d)/(k!(k+d)!). Termwise division against the I_1 series gives ρ_d ≤ m_d = x^(d−1)/d!, x=Γ/2, since (k+d)!/(k+1)! ≥ d!. Thus kγ=Σ dρ_dχ_d converges absolutely and uniformly, also after translation. For the product retain only representation dimensions d_e≤D in every coordinate. The uniform truncation error for any mixture density in (1) is at most

    E_D = s [Σ_{d>D} d²m_d] [(1+x)exp(x)]^(s−1).                          (2)

Here Σ d²m_d=(1+x)exp(x), and the next-term ratio in its tail is x(d+1)/d². This gives a geometric remainder once that ratio is below one at D+1. In particular, if all finite matrix-coefficient differences of two sequences of such marginals go to zero at fixed j,S, their density differences go to zero uniformly. The decay of those low-mode differences still requires proof.

Let F be an integrable, possibly complex, finer-history observable, for example a product of the actual bare representatives. Write μ for the row marginal on S, f for its Haar density, M=E|F|, and g=E[F|V_S]. The signed or complex density for the centered mark is

    h(v) = f(v)(g(v)−EF) = E[(F−EF) ∏_{e∈S} kγ(v_e Q_e⁻¹)].

Let h_D be its Peter–Weyl projection onto dimensions d_e≤D. Uniformly, |h−h_D|≤2M E_D. By Plancherel, L_D=‖h_D‖₂ is obtained from a finite list of centered correlations: square the Hilbert–Schmidt norm of each matrix E[(F−EF)(⊗_e D_e(V_e))*], multiply by the product of representation dimensions and sum, then take a square root. The asterisk denotes the matrix adjoint. Consequently, for selected rows p,q on the common coarse coordinates,

    Var_q(g_q) = ∫ |h_q|²/f_q ≤ a⁻¹ (L_D + 2 M_q E_D)²,
    |∫ g_q d(μ_p−μ_q)| ≤ sqrt(C/a−1) a^(−1/2) (L_D + 2 M_q E_D).          (3)

For the second inequality apply Cauchy–Schwarz to the centered g_q and dμ_p/dμ_q−1. Its squared likelihood factor is at most C/a−1 since ∫(dμ_p/dμ_q)²dμ_q ≤ C/a. An immediate test for the actual family uses the bounded mark exp(iθY) for a real native smeared word Y, so M=1. To recover an unbounded word uniformly one needs its own moment or uniform-integrability estimate.

The finite test admits a direct finer-level implementation. Given the tags and finer links, the conditional mean of (⊗_e D_e(V_e))* is (∏_e ρ_{d_e}(γ))(⊗_e D_e(Q_e))*. Thus the matrices entering L_D can equivalently be computed from the finer-word/prediction correlations with explicit multipliers, summing the tag weights. At fixed D each multiplier has a positive band lower bound from I_d(γ)≥(γ_min/2)^d/d! and I_1(γ)≤I_1(Γ). This separates the explicit noise attenuation and any true cancellation involving the finer law.

For a simple coarse Wilson loop of length ℓ using distinct independent links, the conditional mean given H equals ρ₂(γ)^ℓ times the predicted loop. Inverses give the same scalar because the noise is central and inversion symmetric. Hence its covariance with a finer mark is at most 2Mρ₂(Γ)^ℓ in magnitude. Monotonicity follows by differentiating the tilted mean of τ, whose derivative is a variance. This length factor gives no decay with the distance to a short fixed loop.

Precisely, E_p F_p−E_q F_q = ∫(g_p−g_q)dμ_p + ∫g_q d(μ_p−μ_q). The bound (3) addresses the second term. It offers a finite target for each summable error budget along growing physical periods, providing the corresponding M_q is controlled. Specifying S on a coarse shell does not establish that it separates a fine inside from the fine exterior. The first term and the effects of the terminal maps persist. Even simple admissible SU(2) noise mixtures distinguish priors: put latent predicted loop holonomy at ±identity with plus probability π and randomize its gauge orbit. The four-link fundamental loop after the kernel has mean (2π−1)ρ₂(γ)^4. This tests what follows from the kernel alone, without claiming that either prior is the selected prediction.

### Exchangeable normalized energy at fixed boundary

For the two-dimensional periodic Z₂ Wilson model the plaquette signs are independent signs of mean u=tanh b conditioned on total product +1. Indeed the plaquette map on link signs has kernel of constant size and image the even-parity configurations, by successively solving along a dual spanning tree. In a simply connected window of M faces with fixed boundary links, the analogous constraint is product h, its boundary holonomy. Conditional on k negative faces with (−1)^k=h, the defect set is uniform. Use two contractible Wilson loops surrounding disjoint regions separated by a positive physical distance. Their product records parity on the union of A enclosed faces. Its conditional mean is

    g(k) = Σ_j (−1)^j binom(A,j) binom(M−A,k−j) / binom(M,k).
    g(0)−g(2) = 4A(M−A)/(M(M−1)).                                          (4)

The normalized energy 2k/M differs by 4/M between these two cells at the same plus boundary. If A/M→α in (0,1), the word difference tends to 4α(1−α). Any Hölder constant of order t>0 for this profile grows at least as fast as M^t. A coupling of k independent with-replacement draws and k without-replacement draws, equal until a collision, also gives |g(k)−(1−2A/M)^k|≤k(k−1)/M.

For a refinement factor n, use the exact area calibration u_n^(n²)=z in (0,1) and M=m n². The binomial defect count has mean tending to η=−m log(z)/2 and converges to a Poisson variable. At a plus boundary the probabilities of k=0,2 tend respectively to 1/cosh η and η²/(2 cosh η). Thus the profile obstruction is present on positive-probability cells. A concrete choice uses a physical 4-by-4 window and two disjoint unit squares in its interior with a positive separation; take even refinements to allow half-unit offsets.

There is nevertheless an exact boundary comparison. For an outer torus with T faces, independent signs conditioned on parity give

    G_h = E[word | h] = (u^A+h u^(M−A))/(1+h u^M),
    π_T(h) = Pr(h) = (1+h u^M)(1+h u^(T−M))/(2(1+u^T)),
    G_+−G_− = 2u^(M−A)(1−u^(2A))/(1−u^(2M)).                               (5)

At common coupling the two-box word difference is exactly [π_T(+)-π_T′(+)](G_+−G_−). The oscillation in (5) decays exponentially in physical buffer area under the exact calibration. At M=16n², A=2n², T=25n², T′=36n², z=9/10 the conditional gap is about .16294 and the two-volume difference about .01908 at every even refinement. Energy concentration and full conditional exchangeability alone do not supply the microcanonical regularity proposed as a sufficient input in YM-R94.

### A compact SU(2) buffer estimate in two dimensions

Consider nested simply connected rectangular disks in a planar SU(2) Wilson lattice, b>0. Fix outer boundary links and let F be any integrable gauge-invariant observable of the inner disk. Use k_b as the plaquette density. If r faces lie between the disks, relative to its free-boundary law the inner disk receives a factor B_g(X) coming from those faces, up to normalization. Here g is the fixed outer boundary holonomy and X the inner boundary holonomy. Cutting the annulus along a radial connector gives the disk identity: integrate each shared free link in succession using ∫k^{*i}(Au)k^{*j}(u⁻¹B)du=k^{*(i+j)}(AB). This identity uses centrality and Haar invariance. Equivalently gauge-fix a primal spanning tree on the cut disk and merge faces along its complementary dual tree. The surviving boundary is X⁻¹hgh⁻¹ up to orientation and cyclic permutation. Restoring the connector averages over its conjugation, so B_g is an average of k_b^{*r}(X⁻¹hgh⁻¹). This immediately bounds it for every g.

The Bessel ratios give ρ_d(b)≤ρ₂(b)^(d−1). To see this without an asymptotic expansion, e^(−b)I_d(b) is the law at d of the difference of two independent Poisson variables of mean b/2, by the positive power series. A Poisson sequence has decreasing successive ratios on its interval support, so all order-two minors of its Toeplitz kernel are nonnegative; the same holds for its reflection. Convolution preserves this property by summing products of minors over ordered pairs of intermediate indices (truncate the intermediate sum, then pass to the limit). The consecutive minors give I_d²≥I_{d−1}I_{d+1}; iterating the ordered ratios from I₂/I₁ proves the claim. Hence, with t=ρ₂(b)^r,

    |B_g(X)−1| ≤ Σ_{d≥2} d²ρ_d(b)^r ≤ ε(t)=(1+t)/(1−t)^3−1.

When ε(t)<1, normalization yields |E_g F−E_free F|≤2ε(t) E_free|F|/(1−ε(t)). For example t≤1/10 gives ε≤371/729. Choose b_n by ρ₂(b_n)^(n²)=z in (0,1); the unique choice follows from continuous strict increase from zero to one of the τ mean (concentration at identity as b→∞). Then t=z^(r/n²). The bound survives every refinement at fixed physical buffer area, even conditioned on an arbitrary outer boundary. It is a statement about this planar calibrated Wilson law. In four dimensions the plaquette coordinates obey local cube constraints and the reduction to a single annular convolution kernel is unavailable.

### Executable checks

From the plan directory run `python3 -B ledger/evidence/YM-R94b/coarse_collar.py`. The transcript is `ledger/evidence/YM-R94b/coarse-collar.txt`. Rational Haar-moment and positive Bessel-series enclosures check the first two nontrivial multipliers. On a two-face compact SU(2) disk at b=1, the inner expectation at outer holonomy ±identity is respectively ρ₂(2) and zero by direct link integration. A separate finite character-fusion sum checks the direct moment calculation. Independent pairs of discrete noise redraws check the cancellation in (1a) at both prior weights. A four-link Z₂ noisy gauge orbit checks (3)'s first, chi-square Cauchy–Schwarz step with equality and a nonzero marginal term. All 4,096 sign configurations of a twelve-face test check (4) at every k; independent parity sums check (5) on both outer areas. The public predecessor is `mathphysics@7e646e05df9bae5d6c8901532bba1665b3868e56:docs/plans/yang-mills-mass-gap/notes/YM-R94-native-matching.md`.

## Not done / not checked

No summable estimate of the low-mode correlations in (3) or the two-row conditional term has been established for a nontrivial November continuum word. The two-dimensional Gibbs calculations do not identify the four-dimensional selected roots, prove screening at their tuning, or establish uniqueness. The deductions have not been formalized in Lean.
