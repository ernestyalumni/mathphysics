# A positive spatial-coupling window from electric Wilson bridges

## Result

On a periodic spatial three-torus of side 2t≥4, activate all temporal SU(2) Wilson plaquettes at β and all spatial plaquettes at γ. Write F=3(2t)³. Conditional on the temporal seam gauge, the electric measure at γ=0 consists of independent one-link paths. A single spatial plaquette follows four paths and has time-integrated variance O(t(1+β)) uniformly in the seam when β=O(log t).
This gives a sufficient window γ=o(1/√(Ft(1+β))) for the complete time-direction purity cost κ to approach zero. At β proportional to log t the window has order t⁻²/√log t. Small fixed multiples also give a seed.
At t=128, β=5 and γ=2⁻²¹, the finite upper bound is below 1/80. Every spatial and temporal plaquette in this example has positive coupling.
The estimate controls a time direction in an anisotropic action. It leaves the isotropic Wilson scaling and the mass gap open.

## Labels

**Conjectured** under the program's review standard. The conditional path decomposition, variance and exponential-square bounds, and magnetic interpolation are paper results pending independent review.

**Reproduced.** An integer calculation on a quaternion-group plaquette with three explicit temporal seams checks the twisted normalizer, equality of two marked-trace sums, the seam relocation, the zero mean, and the variance bound. The finite SU(2) example has independent integer checks of the elementary inequalities below.

## Evidence

### The conditional product of electric bridges

Use unit-mass Haar measure and the shifted Wilson weight with τ(U)=Re tr(U)/2. Fix the spatial torus while comparing time period n=t and n=2t. In the pure-electric integral gauge the temporal links to identity on the first n−1 seams. On the last seam a site variable g_v remains, coming from the ordered product of temporal links at v. Haar invariance gives an equivalent derivation directly from the transfer: the gauge projection P commutes with the normalized one-link convolution product B and with the gauge-invariant magnetic multiplier. All n copies of P therefore reduce to a single Haar integral of a gauge transformation at the closing seam. The underlying representation actions may use g or g⁻¹ consistently. Write R_e x=g_v x g_w⁻¹ on an oriented spatial edge e=(v,w).

Let k_j(x,y) be the j-step transition density of the normalized SU(2) link convolution. It integrates to one and is invariant under simultaneous left and right translations. At fixed g the one-link electric path has density, against n Haar factors, proportional to

    k₁(x₀,x₁)⋯k₁(x_{n−2},x_{n−1}) k₁(x_{n−1},R_e x₀).

Its normalizer is d_e(g)=∫k_n(x,R_e x)dx, which is strictly positive. Conditional on g these normalized paths are independent over spatial edges. The law of g is itself weighted by ∏_e d_e(g) and normalized by its Haar integral. This dependence on the seam weights matters when averaging. All bounds below hold for each g. The temporal plaquette constant per link also cancels in the ratio to the electric partition. For the projection, cyclic gluing and transfer normalization see mathphysics@63b204f:docs/plans/yang-mills-mass-gap/notes/YM-G02-C23-codex-2026-11-30.md:11.

Extend paths by x_{i+n}=R_e x_i. A simultaneous cyclic shift of all paths now preserves the fixed-g measure. Shifting past the seam transforms both endpoints of each moved transition by R_e, preserving its kernel and Haar measure. For a plaquette observable the four R_e transformations multiply into conjugation at its basepoint, so its trace is unchanged when it crosses the seam. This justifies moving the seam into either complementary time arc while keeping g fixed.

### Two-time variance for one spatial plaquette

Put ρ_a=I_{a+1}(β)/I₁(β), where a is twice the spin, and h=ρ₁⁴. For an open stationary product of the four link chains and f(x)=τ(U_p), independent Haar links give Ef=0 and Ef²=1/4 by fundamental character orthogonality. The product transition sends f to hf, since each of its four link factors is a fundamental matrix coefficient or its conjugate. Thus the open correlation at separation k equals h^k/4. These normalizations agree with mathphysics@63b204f:Rust/lattice-gauge/src/character.rs:53 and the spin calculation in mathphysics@f6e66a8:docs/plans/yang-mills-mass-gap/notes/YM-R67b-linked-tubes.md:43.

Uniformly in x,y, the character expansion gives

    |k_m(x,y)−1| ≤ ε_m = Σ_{a≥1}(a+1)² ρ_a^m ≤ (1+y_m)/(1−y_m)³−1,
    y_m = exp[−m asinh(3/(2β))].

The series bound uses |χ_a|≤a+1 and the elementary Bessel-ratio estimate in mathphysics@63b204f:docs/plans/yang-mills-mass-gap/notes/YM-R16-sheet-seed.md:13. The weaker α=asinh(1/β) also suffices in every upper bound with y_m=exp(−mα). In particular 1−ε_n≤d_e(g)≤1+ε_n.

For a fixed plaquette p define Y_p=Σ_{i=0}^{n−1}τ(U_p(i)). Changing one of its four complete link paths by its central negative preserves the closing twist and reverses the sign of Y_p. Hence E_gY_p=0 for every seam. To estimate the correlation at separation k≤n/2, put the seam in the complementary arc. For each of the four edges, the two-time marginal is its open stationary marginal dx k_k(x,y)dy, multiplied by k_{n−k}(y,R_e x)/d_e(g). For k=0 use the diagonal x=y. The product of the four numerator kernels differs from 1 by at most (1+ε_{n−k})⁴−1. The four denominators enter only after bounding the unnormalized numerator. Since |f|≤1,

    |E_g[f(0) f(k)]| ≤ [h^k/4 + (1+ε_{n−k})⁴−1]/(1−ε_n)⁴      (ε_n<1).

Stationarity by seam relocation and symmetry of a two-point product give the same bound with k replaced by min(k,n−k). Sum over the n choices of the first mark, overcounting the antipodal mark once when convenient. The result is

    Var_g(Y_p) ≤ B_n
        = n [(1+h)/(4(1−h)) + n((1+ε_{ceil(n/2)})⁴−1)]/(1−ε_n)⁴.

This bound holds uniformly over all four endpoint holonomies and all other spatial links. If β=O(log t) and n=t or 2t, then 1/(1−h)=O(1+β), while nε_{ceil(n/2)} tends to zero faster than any inverse power of t. Thus B_n=O(n(1+β)).

### The finite magnetic interpolation

Write Z_n(γ) for the full Wilson partition at fixed temporal β and M_n(γ)=Z_n(γ)/Z_n(0). The exact electric expectation equals M_n=E_g E_paths exp(γΣ_p Y_p), with g distributed as above. For any fixed g every spatial plaquette observable involves four independent edge paths. Each spatial edge occurs in exactly four spatial plaquettes.

For independent variables and nonnegative factors f_p with at most four factors using each variable,

    E ∏_p f_p ≤ ∏_p (E f_p⁴)^{1/4}.

To see this, integrate one variable and apply ordinary Hölder with exponent four to the factors using it, padding with constant 1 if necessary. Each affected f_p becomes (E_e f_p⁴)^{1/4}. The same step on later variables carries the fourth power through previous partial integrations, giving the product above. The factorization applies conditional on the full set of seam gauges.

For a centered variable |Y_p|≤n, the Taylor remainder bound e^x≤1+x+x²e^{|x|}/2 gives E_g exp(4γY_p)≤1+8γ²e^{4|γ|n}B_n. Therefore

    0 ≤ log M_n(γ) ≤ 2F γ² exp(4|γ|n) B_n.

The lower bound is Jensen's inequality at fixed g. The periodic cost satisfies exactly

    κ(γ)−κ(0) = 2 log M_t(γ) − log M_{2t}(γ).

Thus 0≤κ(γ)≤κ(0)+4Fγ² exp(4|γ|t)B_t. For the opposite bound on the correction use κ(γ)−κ(0)≥−2Fγ² exp(8|γ|t)B_{2t}. These bounds imply no sign for the correction itself. Positivity of κ(γ) follows from the positive Wilson transfer and its cyclic trace. If β=O(log t), the electric all-sector estimate in the accompanying note gives κ(0)→0. At γ=o(1/√(Ft(1+β))), both t|γ|→0 and Fγ²B_t→0. This proves the asserted interpolation on that anisotropic row.

### Explicit finite target

Take t=128, β=5 and γ=2⁻²¹. Then F=3·2²⁴ and Ft=3·2³¹. Since exp[−asinh(1/5)]=(√26−1)/5<41/50, (41/50)⁷<1/4 and (41/50)⁴<1/2, one has h<1/2, y₆₄<2⁻¹⁸ and y₁₂₈<2⁻³⁶. The series bound for ε is at most 5y for y≤1/32. It follows that ε₆₄<2⁻¹⁵ and ε₁₂₈<2⁻³³. For 0≤ε≤1/32, (1+ε)⁴−1≤5ε by expanding the polynomial. Thus t((1+ε₆₄)⁴−1)<1/32, (1−ε₁₂₈)⁻⁴<(256/255)⁴<33/32, and

    B_t /t < (3/4+1/32) (33/32) < 1.

The electric support sum in mathphysics@f6e66a8:docs/plans/yang-mills-mass-gap/notes/YM-R67b-linked-tubes.md:77 gives κ(0)<2⁻⁸⁵ using A<2⁻⁸⁷ and s_t(0)≤exp(A)−1<2A. Since 4γt=2⁻¹² and exp(2⁻¹²)<2, the finite result is

    κ(γ) < 2⁻⁸⁵ + 8Ft γ² = 2⁻⁸⁵ + 3/256 < 1/80.

The estimate applies to all electric and neutral sectors in the full periodic lattice. This magnetic coupling is 96 times the positive coupling of the earlier finite example.

### An exponential-square bound for the integrated plaquette

The variance comparison suffices for the preceding window. A stronger tail control also follows for arbitrary fixed g. Let ℓ=max(1,ceil(log(64)/asinh(3/(2β)))). Then ε_ℓ≤1/8. The ℓ-step open kernel on the four links dominates (7/8)⁴ times their product Haar law, hence at least half of that law. Thus the ℓ-step transition is a mixture of one half Haar resampling and one half another Markov kernel. Its total-variation contraction coefficient is at most 1/2.

On an open stationary arc with m evaluations consider its ℓ residue classes in time. In one class successive states are ℓ steps apart. For r observations of f∈[−1,1], the conditional-expectation martingale for their sum has conditional range width at most Σ_{j≥0}2·2⁻ʲ=4 for every increment, by the contraction of the future conditional expectations. A centered variable of range width four has log moment-generating function at most 2s², because the tilted variance is bounded by width squared divided by four. Iterating over r observations gives exp(2rs²). Hölder with exponent ℓ over the possibly dependent residue classes now gives E_open exp(sΣf)≤exp(2ℓm s²), using zero stationary mean in every class.

For n≥2ℓ divide the time circle into two arcs of evaluations of lengths floor(n/2) and ceil(n/2). The complement has at least ℓ unused transitions after retaining either arc. Its four closing kernels, divided by the d_e(g), bound that arc's marginal density relative to the stationary open chain by C₀=((1+1/8)/(1−1/8))⁴<3. By Cauchy–Schwarz between the two arcs,

    E_g exp(sY_p) ≤ C₀ exp(4ℓn s²),    P_g(|Y_p|≥x) ≤ 2C₀ exp(−x²/(16ℓn)).
    E_g exp(Y_p²/(32ℓn)) ≤ 1+2C₀ < 7.

The last inequality is the integral of the tail of exp(Y_p²/(32ℓn)) above one. The constants are uniform in the seam and in the number of spatial links.

### Independent finite transfer check

The executable in ledger/evidence/YM-R67b/bridge_check.rs uses Q₈⊂SU(2), β=log 2 and n=5. The single-link transition has integer weights 4, 1 and 2 on +1, −1 and each of the six remaining elements, with row sum 17. A trace over the twisted one-link n-step transition agrees exactly with its character formula. Its normalized eigenvalues on the trivial, three sign and fundamental representations are 1, 1/17 and 3/17. For the marked plaquette correlation the first method sums all four link states at both marks. The second contracts ordered pairs of group elements around the plaquette and inserts the traces only after these contractions. Both use integer arithmetic and agree at all five separations. Replacing k by n−k gives the identical numerator. The mean is exactly zero. Normalized decimal variances are 1.252485915449 for the identity seam, 1.252426782353 for vertex holonomies (+i,+j,+k,−1), and 1.252370323340 for (−1,+1,−1,+1). Retaining the twist changes the correlations. The computed correlations also satisfy the finite-group analogue of the uniform bound above. This is a finite-group check of the mechanism, separate from the continuous SU(2) argument.

From the repository root, with an existing scratch directory in BUILD, reproduce the receipt with

    P=docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R67b
    rustc --edition 2021 -D warnings -C overflow-checks=yes -O "$P/bridge_check.rs" -o "$BUILD/bridge_check"
    "$BUILD/bridge_check" > "$BUILD/bridge_control.txt"
    cmp "$BUILD/bridge_control.txt" "$P/bridge_control.txt"

## Not done / not checked

The comparison discards the common short- and double-cover bulk free energy when it uses log M_{2t}≥0. At γ=β proportional to log t this loses the seed bound. Uniform time-mixing and the four-link product apply to the electric reference measure. A comparable estimate under finite isotropic magnetic reweighting is open. No continuum construction, common seed in all four directions, or independent review of the paper argument is supplied.
