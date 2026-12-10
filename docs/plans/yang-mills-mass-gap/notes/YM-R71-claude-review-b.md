# YM-R71 second independent review (critic b): temporal slabs for the anisotropic SU(2) cover

Reviewer: Claude Opus 5.5, session `claude-opus55-r71-critic-b`, request R-15 (second critic on a separate branch). Reviewed revision: the proof commit `196e1ab` (note `notes/YM-R71-temporal-slabs.md` and `ledger/evidence/YM-R71/`), read together with the author's later one-line clarification that both copies of a slab on the double carry the same mark parameter. Pickup 2026-12-06 10:07:56 UTC. This review was written without reading the first critic's branch or any tracker comment on R71; the comparison in the last section was added after the verdict below was committed.

## Result

1. **Verdict: `accept`, with five minor changes** (listed under "Requested changes"; none affects the theorem). No error was found in the representation, the dependency graph, the zero-free disk, the all-orders cancellation or the estimate at z = 1. (re-derived by one reviewer; the R71 statement stays **conjectured** under the program convention)
2. Checked inequality, in the paper's constants: if m = ⌊t/ℓ⌋ ≥ 4 and |λ| ≤ log(1+δ)/(2ℓ), then 0 ≤ κ ≤ 8M·2^(−m) with M = 6(2t)³m. The same proof gives the sharper 0 ≤ κ ≤ 8ηM·2^(−m), η < 5.2·10⁻⁷, because each deletion ratio is within 5.2·10⁻⁷ of one, not merely within a/2. An explicit admissible absolute constant is c = 1/270800900. (re-derived; constants **reproduced** in exact rational arithmetic)
3. Every quantity in the final bound except M is uniform in the spatial side 2t, the number of slabs m and λ: D, δ, the radius 2 and the per-mark bound δ do not depend on them, and ℓ depends only on β. The bound is extensive in the spatial volume through M, as the cost itself should be. (re-derived)
4. New adversarial test (Rust, exact): with the quaternion group Q₈ and the binary tetrahedral group 2T ⊂ SU(2) on two spatial complexes, slab kernels built from independent non-abelian vertex gauges and conditional bridges reproduce the fine projected Wilson trace; the defect 2 log Z_short − log Z_double vanishes exactly below degree m = 5 and is nonzero at degree 5, where it equals an independent formula. A seam-straddling merged slab, a permuted second copy, or unshared copy parameters break the low-order cancellation or the cut factorization, although Z_double(1) is unchanged. (**reproduced**, exact)
5. Novelty: the window is new relative to R67b (a volume-independent spatial coupling instead of γ = o(t⁻²(log t)^(−1/2))) and lies in a different anisotropic family from R16–R20. On the isotropic line it gives only 0 < β ≤ 3.8·10⁻⁸, inside the R19 strong-coupling interval. (re-derived from the cited notes)
6. Sharp boundary against isotropy: throughout the window βλ < 6·10⁻⁹, that is, bare g₀² = 4/√(βλ) > 5·10⁴ at every anisotropy ξ = √(β/λ). Smallness of the marks forces βλ ≲ δ/log(1/δ) for any choice of δ, so the method cannot approach λ = β at weak coupling. The paper states the obstruction correctly but not in this invariant form. (re-derived; the bare-coupling dictionary is derived in §11)

## Labels

Items 1–3, 5 and 6 are paper re-derivations by one reviewer and leave R71 **conjectured**. The constant checks, the dependency-graph enumeration, the replays and the finite-group test are **reproduced** (exact rational arithmetic, except the floating-point Bessel sanity check, which is labeled **inconclusive** as a proof and is not used).

## Evidence

All paths are relative to the plan directory of the worktree. Build output went to a private directory outside the repository.

### 1. Reconstruction from the normalized Haar transfer (reviewer's notation)

Write E for the spatial edges, V for the vertices, H = L²(G^E) with normalized Haar measure, k(g) = e^{βτ(g)}/a₀, K = ⊗_e (convolution by k), V the multiplier by e^{λΣ_pτ(U_p)}, and P the average over the gauge action (h·x)_e = h_v x_e h_w⁻¹. Integrating the temporal link of each vertex in each time step turns the temporal plaquette weight into the kernel ∫dh K(h·x, y), so Z_n/a₀^{n|E|} = Tr[(VKP)ⁿ]. Since k is a class function, K commutes with the gauge action; V is gauge invariant; so Tr[(VKP)ⁿ] = Tr[(VK)ⁿP]. Splitting n = Σ_b w_b and using P² = P gives Tr Π_b[(VK)^{w_b}P], whose kernel chain is

  Z = ∫ Π_b dx_b dg_b Π_b (VK)^{w_b}(x_b, g_b·x_{b+1}).

For fixed endpoints the free path measure Π_s Π_e k(u_{s,e}⁻¹u_{s+1,e}) factorizes over edges with total mass Π_e p_w(x_e⁻¹y_e), p_w = k^{*w} > 0. Dividing by it gives independent per-edge bridges, and (VK)^w(x, y) = Π_e p_w(x_e⁻¹y_e) · E_bridge[Π_{s=0}^{w−1}V(u_s)]. Hence Z = E Π_i(1 + f_i) with f_{b,e} = p_{w_b}(x_{b,e}⁻¹ g_{b,v}x_{b+1,e}g_{b,w}⁻¹) − 1 and f_{b,p} = exp(λΣ_{s<w_b}τ(U_p(s))) − 1, where U_p(s) is the product of the four bridge values of the edges of p. Each square mark reads exactly the four bridges of its edges, the eight cut links at both ends of those edges and the four vertex gauges of p; the right endpoint of each bridge is the gauge-transformed cut link. This matches the paper's items 1–3 exactly. The realization of bridges as measurable functions of their endpoints and an independent auxiliary variable is the standard randomization of a probability kernel into a Borel space (from memory, unverified as a citation; the paper's successive-sampling construction suffices).

*Inserting P at every slab end recovers the fine trace*, and more: the unprojected slab kernel F_b(x, y) is gauge covariant, F_b(h·x, h·y) = F_b(x, y), so it commutes with P as an operator. Therefore Tr[Π_b F_bP] = Tr[(Π_b F_b)P] identically in all mark parameters: one projection per period gives the **same multivariate polynomial** as one per cut. The per-cut projection is a convenience, not a necessity. Omitting every projection does change the trace. (Checked in §10 by the single-seam reduction on Q₈.)

### 2. Pointwise bounds on the marks

The character coefficients of p_w are dρ_{d−1}^w with ρ_{d−1} = I_d(β)/I₁(β) = Π_{k=1}^{d−1} r_k, r_k = I_{k+1}/I_k. I opened YM-R16 (`notes/YM-R16-sheet-seed.md`, the paragraph "For k≥1 write r_k…"): the integration-by-parts identity βE(1−x²) = (2k+1)r_k under the density ∝ e^{βx}(1−x²)^{k−1/2} and the positive variance give r_k < exp[−asinh((k+1/2)/β)] ≤ e^{−α}. I re-derived it (the boundary terms vanish for k ≥ 0, and r_k is the mean of x by the Poisson integral). Thus sup|p_w − 1| = Σ_{j≥1}(j+1)²ρ_j^w ≤ (1+q)/(1−q)³ − 1, q = e^{−wα}; the supremum is attained at the identity. With ℓ = ⌈log(32/δ)/α⌉, q ≤ δ/32 and the electric mark is at most 10q < δ. For slab widths below 2ℓ, |f_{b,p}| ≤ e^{2ℓ|λ|} − 1 ≤ δ under (2). Both bounds are pointwise, hence uniform in the cut links, gauges and bridges. Floating-point sanity check (not a proof): r_k/bound ≤ 0.99969 for k ≤ 12 and eight values of β; at β = 5, sup|p₈₀ − 1| = 1.43·10⁻¹¹ against the series bound 2.13·10⁻¹⁰.

### 3. Dependency degree

Incidences per variable: a cut link is read by 2 electric and 8 square marks, a vertex gauge by 6 electric and 12 square marks, a bridge by 4 square marks; a square mark reads 8 + 4 + 4 variables, an electric mark 2 + 2. The paper's degree bound 8·9 + 4·17 + 4·3 = 152 ≤ 256 = D is correct. The exact enumeration (`graph` below) of the dependency graph on cubic tori of sides 2 to 5 with 1 to 5 slabs gives maximal degree **86** for square marks and **40** for electric marks, at most 18 marks per variable, in every case, independent of side and slab number. I verified 86 by hand: 32 squares and 20 electric marks in the same slab, 13 squares and 4 electric marks in each neighboring slab.

### 4. Zero-free disk, re-derived with every constant

Notation: θ = a/2 = 1/514, ε = δ = 1/6604900, radius R = 2, N_k = number of connected k-sets through a vertex ≤ D^{2(k−1)} (a depth-first traversal of a spanning tree is a walk of length 2(k−1) that determines the set). The recursion (3) is the exact split of Σ_{S⊂B} Π_{components} w(C) by the component of x; it requires only that marks in distinct components read disjoint sets of independent variables. Induction hypothesis: |Z(S)/Z(S∖y) − 1| ≤ θ for |S| < |B|. Passing from B∖{x} to B∖N[C] removes at most (D+1)|C| − 1 elements, each costing at most (1−θ)⁻¹, so the quotient in (3) is at most E₁^{|C|} with E₁ = (514/513)²⁵⁷ = 1.6495 (the paper uses the weaker e). The departure is therefore at most

  Σ_k D^{2(k−1)}(RεE₁)^k = RεE₁/(1 − RεE₁D²) = 5.164·10⁻⁷ < θ = 1.946·10⁻³,

and with e in place of E₁ (paper's form) 8.700·10⁻⁷ < θ; both are exact rational comparisons with e < 27183/10000 certified by the Taylor remainder. The same counting closes the induction up to radius 60.6. Each deletion ratio then lies within θ_eff = 5.164·10⁻⁷ of one, so its principal logarithm is at most η = θ_eff/(1−θ_eff) in modulus, and |log Z(B; z)| ≤ η|B| on |z| ≤ 2 (the paper's |B| is correct but loose by a factor 2·10⁶).

### 5. All-orders cancellation

With a parameter z_b on every mark of slab b, shared by both copies on the double, the slab kernel T_b(x, y; z_b) = E_{g_b, bridges}[Π_{i∈b}(1 + z_b f_i)] equals one at z_b = 0, which on the Haar boundary space is the rank-one projection onto constants. Then Tr(T²) = (Tr T)² for T = T₀⋯T_{m−1}, so the formal series F = 2 log Z_short − log Z_double vanishes on each hyperplane z_b = 0, every nonzero monomial contains every z_b, and after z_b = z all coefficients of degree below m vanish. The argument needs three things, each of which the test in §10 shows to be necessary: slab-local marks, Haar law on the cut variables, and the identical list with shared parameters on the double. It does not need the dependency graph, P at every cut, positivity, or equal widths.

### 6. The estimate at z = 1

For z ∈ [0, 1], 1 + zf_i = (1−z) + z(1+f_i) > 0, so Z(B; z) > 0 and the analytic logarithm of §4 is the real logarithm there. Its Taylor series has radius above 2 and equals the formal logarithm of the polynomial. Cauchy on |z| = 2: |[z^k] log Z(B)| ≤ η|B|2^{−k}. Summing the tails of 2 log Z_short (2M) and log Z_double (2M) from degree m: κ ≤ Σ_{k≥m} 4ηM 2^{−k} = 8ηM 2^{−m}, which implies the paper's (5). The lower bound κ ≥ 0 holds because Tr[(VK)ⁿP] = Tr[(P V^{1/2}KV^{1/2}P)ⁿ] with a positive trace-class operator (K has eigenvalues I_d/I₁ > 0), and (Σλ_i^t)² ≥ Σλ_i^{2t} for λ_i ≥ 0.

### 7. Attempts to invalidate divisibility

- *Seam crossing.* Rotating the doubled list so that the copy seam falls inside (identical cyclic list) gives an identical series (checked). Moving a cut is harmless; merging the last slab of copy one with the first slab of copy two (a slab straddling the copy seam) changes the polynomial and breaks the cancellation already at degree 1, since the degree-one coefficient is a sum of one-slab mark expectations that depend on the width.
- *Repeated marks.* Repetitions occur only in the logarithm; the multivariate argument is formal and covers them.
- *Global gauge variable.* By §1 a single gauge projection per period gives the same multivariate polynomial; the Q₈ single-seam reduction reproduces the trace exactly. What would break the cancellation is a period-dependent law for a shared seam gauge, which R71 does not use.
- *Unequal slab widths.* Irregular widths are harmless as long as both copies repeat the identical list. Swapping two slabs in the second copy leaves Z_double(1) unchanged but breaks the cancellation at degree 2 (adjacent-pair terms differ).
- *Normalized omitted factors.* Any slab-local normalization constant c_b cancels exactly in 2 log Z_short − log Z_double at every order (a rank-one constant kernel stays rank one).
- *Unshared copy parameters.* If the two copies of slab b carried independent parameters, cutting one copy would not factor the double; the clarification of the author is therefore necessary for the multivariate argument, although the final specialization z_b = z is the same.

### 8. Finite SU(2) parameters and the explicit constant

Exact rational checks (`constants` below): e^{−α} = √1.09 − 0.3 < 3/4 at β = 5 because (21/20)² > 109/100; with q = (3/4)⁸⁰ the electric bound is 4.0·10⁻¹⁰ < δ; with x = 160/2³¹ the magnetic bound x/(1−x) is 7.5·10⁻⁸ < δ = 1.51·10⁻⁷; m = 819, last slab 96 ∈ [80, 160); 8M < 2⁶⁹, so κ < 2^{−752.7} < 2^{−750}, and κ < 2^{−773.6} with η. Recipe (1) at β = 5 would give ℓ = 65; the example's 80 is admissible because the disk only uses |f_i| ≤ δ. For the absolute constant: L = log(32/δ) = log 211356800 < 96/5 because e^{1/5} > 18321/15000; asinh x ≥ x/√(1+x²) gives 1/α ≤ 1 + 2β/3, so ℓ ≤ L(1+2β/3) + 1 < (101/5)(1+β); with log(1+δ) ≥ δ − δ²/2 the choice c = 1/(41·100·257²) = 1/270800900 satisfies (2) for every β > 0 (exact check).

### 9. Replays

From `ledger/evidence/YM-R71/`: `python3 -B slabs.py` and `python3 -B replica_check.py` both reproduce their control files byte for byte (empty diff). Each runs in under one second. Both reduce the gauge integral to gauge orbits (flux classes for Z₂; simultaneous conjugacy classes of two loops at one vertex for S₃) and compute the magnetic factor of a single mark as a ratio of dressed and bare transfer powers.

### 10. New test: Q₈ and 2T on two complexes (Rust, exact)

`Rust/exact-transfer/examples/ym_r71_review_b.rs`; output in `ledger/evidence/YM-R71-review-b/controls.txt`. From the repository root, with a scratch target directory:

    cd Rust/exact-transfer
    cargo build --release --offline --example ym_r71_review_b
    for a in constants graph "group q8 square" "group q8 theta" "group 2t square" "group 2t theta" bessel \
             "group q8 square 1,3,2,4,1"; do
        target/release/examples/ym_r71_review_b $a; done

Run times: under 5 s each except `group 2t square` (23 s) and `group 2t theta` (60 s), one core.

*Model.* G = Q₈ (order 8) or the binary tetrahedral group 2T (order 24), as unit quaternions in SU(2), τ = Re q. Temporal one-link density k = 1 + τ/2 (a positive class function of Haar mean one); magnetic factor per plaquette and slice v = (6 + 2τ + 4τ²)/8 (positive, gauge invariant, with nonfundamental content). Complexes: *theta* (two vertices, three parallel links, two bigon plaquettes sharing the middle link: two non-abelian vertex gauges per cut and two magnetic marks reading a common bridge) and *square* (four vertices, four links, one plaquette). Slab list (2, 3, 2, 4, 2), t = 13; the double is the list twice. Slab kernels are assembled mark by mark: electric marks from the w-step convolution power, joint magnetic expectations over the bridges by inclusion–exclusion over subsets of plaquettes from the transfer rows (V_S K)^w, and an explicit average over all |G|^{|V|} independent vertex gauges at the right cut (checked equal to the orbit sum). The fine reference is the one-step transfer with the gauge projection at every step, built by a separate code path.

*Outcomes (all exact; identical in all four cases unless stated).*

| check | Q₈ square | Q₈ theta | 2T square | 2T theta |
|---|---|---|---|---|
| link states / gauge orbits | 4096 / 5 | 512 / 28 | 331776 / 7 | 13824 / 76 |
| slab product at z=1 = fine trace at t, 2t | yes | yes | yes | yes |
| Z_t²/Z_2t − 1 | 1.87e−45 | 1.45e−21 | 9.83e−47 | 9.61e−23 |
| single seam projection = fine; no projection ≠ fine | yes | yes | not run | not run |
| short log coefficients 1..4 nonzero | yes | yes | yes | yes |
| defect coefficients 0..4 | 0 | 0 | 0 | 0 |
| defect at degree 5 (= 2 Tr Π_b D_bQ exactly) | 9.28e−28 | 7.88e−18 | 9.12e−28 | 3.32e−18 |
| seam-merged double: first nonzero defect | degree 1 | degree 1 | degree 1 | degree 1 |
| second copy with two slabs swapped: first nonzero defect | degree 2 | degree 2 | degree 2 | degree 2 |
| any one z_b = 0, others Gaussian rationals: Z_double = Z_short² | 5/5 | 5/5 | 5/5 | 5/5 |
| one copy cut only (unshared parameters): factorization fails | 5/5 | 5/5 | 5/5 | 5/5 |

Here D_b is the degree-one slab kernel and Q = 1 − (constant kernel); the identity of the degree-m defect with 2 Tr Π_b(D_bQ) is the second, independent method. A remark found while building the test: a slab of width one has a rank-one first-order kernel (its magnetic mark reads only the left cut), so with a width-one slab the degree-m coefficient vanishes identically. On the square a width-one slab acts on the nonconstant gauge-invariant sector only through all four of its electric marks, so the first possible degree with the list (1, 3, 2, 4, 1) is 4 + 1 + 1 + 1 + 4 = 11; the run `group q8 square 1,3,2,4,1` finds the defect zero through degree 10, as predicted, with all other checks passing. This affects only the finite controls' statement "first surviving coefficient at degree m", not the theorem, which needs vanishing below m only.

### 11. Novelty and the boundary against isotropic physics

*R67b* (opened: `notes/YM-R67b-electric-bridge-window.md` on its branch, sections "The finite magnetic interpolation" and "Explicit finite target"): same action family as R71 (all three temporal orientations at β, all three spatial at γ); window γ = o(1/√(F t (1+β))), F = 3(2t)³, i.e. of order t⁻²/√log t at β ∝ log t; example t = 128, β = 5, γ = 2⁻²¹. R71 replaces this by |λ| ≤ c/(1+β), independent of the volume: **new**. The gain comes from the exact cancellation below degree m of the interpolating log series, which R67b's Hölder-variance interpolation does not have. At moderate t R67b is stronger: at t = 128 recipe (1) gives ℓ = 65 and m = 1 < 4, so R71 gives nothing, while by my estimate from R67b's displayed bound (κ(0) neglected, h = ρ₁⁴ ≈ 0.268 at β = 5) R67b reaches only γ ≈ 5·10⁻¹² at t = 2¹⁶, about 200 times below R71's window 1.2·10⁻⁹ there.

*R16–R20* (opened: `notes/YM-R16-sheet-seed.md`, `YM-R18-anisotropic-window.md`, `YM-R19-conditioned-window.md`, `YM-R20-fisher-zero-criterion.md`): the sheet family has one strong orientation (time with one spatial axis) and five weak ones, two of them temporal. Its windows are λ ≲ n^{−3/2} (R18) and λ ≲ n^{−3/8} (R19); R20 is conditional on a zero-free hypothesis. R71 concerns another family, so it neither supersedes nor is covered by them; R19's "next unresolved estimate" (an n-independent window *for the sheet family*) stays open. On the isotropic line R71's window is 0 < β ≤ 3.8·10⁻⁸ (ℓ = 2 there), strictly inside R19's isotropic strong-coupling control |β| ≤ log(301/300)/2 ≈ 1.66·10⁻³: **nothing new on the isotropic line**. The paper claims nothing there.

*Invariant boundary.* For the anisotropic Wilson action the classical continuum limit of β Σ(1 − τ) on temporal and λ Σ(1 − τ) on spatial plaquettes, with spacings a_t, a_s, matches (a_s³a_t/g₀²)·Σ tr F²-terms when β = 4ξ/g₀² and λ = 4/(ξg₀²), ξ = a_s/a_t (derived from the second-order expansion of 1 − τ(e^{iaF}); normalization β = 4/g₀² at ξ = 1). Hence βλ = 16/g₀⁴. In the window, βλ ≤ β log(1+δ)/(2ℓ) ≤ αβ log(1+δ)/(2L) ≤ 3 log(1+δ)/(4L) < 5.93·10⁻⁹ (using αβ ≤ 3/2), so g₀² > 5.2·10⁴ at every ξ; with the explicit c, g₀² > 6.5·10⁴. The window is a strong-bare-coupling statement at arbitrary anisotropy; its large-β part is the Hamiltonian limit ξ → ∞ at fixed huge g₀², not weak coupling. The limitation is structural: small electric marks need ℓα ≳ log(1/δ), small magnetic marks need ℓ|λ| ≲ δ, so the method needs |λ|β ≲ δ/log(1/δ) for any δ < 1, whereas the isotropic running sequence has λβ = β² → ∞. Relative to the general literature this is a cluster-expansion statement at strong bare coupling, of a kind classical expansions give (from memory, unverified; no literature check was made).

## Findings

1. The slab representation is exact, including the electric bridges, the endpoint assignment y = g_v x g_w⁻¹ and the left-included/right-excluded magnetic slices. (§1, §10)
2. The gauge projection at every slab end is sufficient but not necessary: slab kernels are gauge covariant, so one projection per period yields the identical multivariate polynomial. (§1, §7, Q₈ single-seam check)
3. The dependency-degree count 152 is a correct upper bound; the true maximal degree is 86, uniformly in the side (≥ 2) and slab number. (§3)
4. The deletion induction and the zero-free disk |z| ≤ 2 hold with large margin (departure 5.2·10⁻⁷ against 1.9·10⁻³; the induction closes up to radius 60.6), and the log bound improves to |log Z(B; z)| ≤ 5.2·10⁻⁷|B|. (§4)
5. The cancellation below degree m is correct and uses exactly: slab-local marks, Haar cut variables, the identical list with shared parameters. Each hypothesis is necessary in the finite test; none of the other suspected mechanisms (seam position, repeated marks, global gauge, irregular widths, slab-local normalizations) breaks it. (§5, §7, §10)
6. (5) holds at z = 1, with positivity on [0, 1] justifying the real logarithm; the lower bound follows from positivity of the transfer. (§6)
7. All quantities in the final bound except M = 6(2t)³m are uniform in 2t, m and λ; the bound is extensive in volume and superpolynomially small along L = 2t, β = O(log t). (§4, §6)
8. The finite SU(2) example checks exactly; the explicit absolute constant c = 1/270800900 is admissible. (§8)
9. Novelty and boundary as in Result items 5–6. The paper makes no comparison with R16–R20 or R67b and so does not overstate one; it should add one. (§11)
10. With a width-one slab the degree-m defect vanishes identically; the finite controls' "first surviving coefficient at degree m" presumes widths at least two. (§10)

## Requested changes (minor; each checkable)

1. State the explicit constant: e.g. "c = 1/270800900 suffices, since ℓ < (101/5)(1+β)", and give the finite-t form κ ≤ 48(2t)³m·2^{−m} for m ≥ 4 in the Result.
2. Add a short comparison: R67b's window γ = o(t⁻²(log t)^(−1/2)) in the same family versus the volume-independent |λ| ≤ c/(1+β) here (with the remark that R67b is stronger at small t, e.g. t = 128); R18/R19 concern a different anisotropic family; on the isotropic line R71 covers only β ≲ 3.8·10⁻⁸, inside R19's strong-coupling interval.
3. State the boundary in invariant form: βλ < 6·10⁻⁹ in the window, i.e. g₀² > 5·10⁴ at every anisotropy, and note that small marks force βλ ≲ δ/log(1/δ) for any δ, so the method is a strong-bare-coupling expansion.
4. In "Exact cancellation", add one sentence: Z(B; z) > 0 for z ∈ [0, 1] because 1 + zf_i > 0, so the analytic logarithm evaluated at z = 1 is the real one; and replace "log polynomials" by "log series" in the sentence after (5).
5. Optional: remark that one gauge projection per period gives the same polynomial (covariance), so the per-cut projection is a convenience; and that the finite controls' first surviving coefficient at degree m requires widths at least two.

## Not done / not checked

- No kernel check; this is a paper review by one reviewer of the Claude family. The randomization lemma for bridges is cited from memory.
- The finite-group test uses gauge-orbit reduction for the cut variables and integer weights, not the Wilson weights e^{βτ}, and spatial complexes much smaller than a cubic torus; the dependency-graph statement is checked only by enumeration for sides 2–5.
- The R67b comparison number at t = 2¹⁶ is my estimate from its displayed bound, not a rerun of its programs. No literature search was made for anisotropic strong-coupling cluster expansions.
- The single-seam and no-projection traces were run only for Q₈ (the 2T rows are too large for big-integer vectors in the time available).

## Questions for the strategist

- Should the next target be an n-independent window for the R18/R19 sheet family (one strong orientation), where R71's slab grouping does not apply directly because two temporal orientations are weak?

## Comparison with the first review

Added after the verdict above was committed. Read: the first critic's note `notes/YM-R71-claude-review.md` at the tip of its review branch (Claude Opus 5.5, verdict *accept with minor changes*, changes C1–C5). Disclosure: at 10:12 UTC, before my preliminary verdict, a `git log --all | grep R67` search for the R67b branch printed the one-line subject of the first review's final commit, which names its verdict category; I read nothing else of that branch or of the tracker thread until now.

*Independent agreement.* The two reviews reached the same verdict and, by different routes, the same numbers: exact maximal degrees 40 (electric) and 86 (square) by enumeration; the disk inequality (their ratio 4.475·10⁻⁴ to a/2 with e < 2.72 agrees with my 4.472·10⁻⁴ with e < 2.7183); |λ|β < 5.92·10⁻⁹ in the window and g₀² > 5.2·10⁴ through β_tβ_s = 16/g₀⁴; the isotropic slice 0 < β ≤ log(1+δ)/4 ≈ 3.785·10⁻⁸; R71 new against R67b in the same family and asymptotically only, with R67b stronger at accessible sizes; R16–R19 a different family; R71's isotropic slice inside R19's strong-coupling interval; one gauge projection per circle sufficient; the tie of the two copies and the identical list both necessary, each shown by an exact counterexample in which Z_double(1) is unchanged; the finite SU(2) example and positivity of Z on [0, 1].

*Complementary coverage.* The first review's Rust check is an abelian Z₂ model coded independently of the author's, with explicit enumeration of every bridge path and of all sixteen vertex gauges, and it reproduces the author's exact Z₂ numbers. Mine uses two non-abelian subgroups of SU(2) (Q₈, 2T) with the SU(2) half trace, two non-abelian vertex gauges per cut, two magnetic marks sharing a bridge, complex (Gaussian rational) slab parameters, an R67b-style single-seam reduction, a seam-straddling merged slab, a rotated identical double, and a second formula for the first surviving coefficient. The first review alone gives the crossover t = 3640 at β = 5 where R71 first certifies κ < 1/45, the relaxation of β = O(log t) to (1+β)log t = o(t), the observation that R71's disk is in the mark activity and does not supply R20's hypothesis, and a Shearer-type remark on the limit of any pointwise criterion (from memory there). Mine alone gives the covariance argument that one projection per period yields the identical multivariate polynomial (not only equal traces), the sharper log constant η < 5.2·10⁻⁷ with closure up to radius 60.6, a rational admissible constant c = 1/270800900 (slightly smaller than their log(1+δ)/(2(L+1)) ≈ 3.7533·10⁻⁹; both valid), the estimate of R67b's window at t = 2¹⁶, and the width-one-slab remark on the finite controls.

*Differences.* There is no mathematical disagreement. Their second copy *reversed* and my second copy with *two slabs swapped* both break the cancellation at degree 2. Their further check that a second copy rotated by two loses the cancellation only at degree 5 (all windows of length at most four agree) is a useful refinement: the low-order cancellation depends on local windows of the list, and the identical list is the simplest sufficient condition. Their C4 (bring the shared-parameter clarification into the revision) is already satisfied by the author's clarification commit, which should be gathered with the proof revision. Their C5 relaxation of the growth condition is correct and I endorse it. Combined, the two reviews request: an explicit constant (C3, my 1); a comparison paragraph (C1, my 2); the invariant boundary (C2, my 3); the shared-parameter and identical-list hypotheses stated as necessary (C4, my §7); the positivity sentence and wording (my 4); and the optional remarks (C5, my 5).
