# YM-R79s review. The physical SU(2) transfer on one open spatial square

This is a review of `notes/YM-R79-square-endpoint.md` and `ledger/evidence/YM-R79/square_spectrum.py` at revision `d31a23f`, for request R-32 of the PI. Reviewer: claude-r79s (Claude Opus 5.5), a model family distinct from the author's. The companion note `notes/YM-R79-magnetic-reference.md` enters only through its coefficient formula (1) and its degree bound (lines 19–29 and 73–77 at `d31a23f`), which are checked here on the square. Its cubic-graph content is reviewed separately and was not consulted further.

Notation. β ≥ 0 is the common electric and magnetic coupling; ρ_d = I_d(β)/I₁(β); V_de = I_{|d−e|}(β) − I_{d+e}(β); A = e^{−β}K^{1/2}VK^{1/2} with K = diag(ρ_d⁴), the note's transfer; a₁ = A₁₁ = 2e^{−β}I₁(β)/β; T = A/a₁, so T₁₁ = 1; η₁ ≥ η₂ ≥ … the eigenvalues of A; B² = Σ_{j≥2}(η_j/η₁)²; G the electric-mark Gram of the companion note on this square; q = 3 − 2√2, r = q²; H_m = 2 log Z_m − log Z_{2m} at the physical endpoint; R the radius of the germ of H₂ at z = 0 in the electric-mark interpolation.

## Result

1. **Verdict: `changes` (minor). No mathematical error was found.** The character transfer and all its scalars, the discrete-to-continuum embedding, the pointwise and dominated Hilbert–Schmidt convergence, the odd Hermite spectrum q^{3/2+2j}, the tail bound 0 ≤ H_m ≤ 2B^m for every m ≥ 2, and the compactness argument on [0, ∞) including β = 0 were rederived; they hold as written. No rounding in `square_spectrum.py` points the wrong way.
2. **The β = 128 inequalities are verified** by an independent Rust enclosure that shares no formula with the author's script: H₂ ∈ [0.001756670685, 0.001756670689] ⊂ [0.001756668, 0.001756672]; the Rayleigh quotient of G on the flat vector over dimensions 5–11 is at least 3.7241114 > 3.72411, and 3.72411²·(4/5)⁸ > 2, so R < 4/5. All five lines of `square-spectrum.txt` are reproduced.
3. **Sharper bounds certified at β = 128:** B ≤ 0.029650, so H_m ≤ 2·0.029650^m for every m ≥ 2; ‖G‖ ≥ 9.2792359 and Tr G² ≥ 86.1438219975, so R ≤ 0.6248. Moreover Z₂(z) = 1 + 2αz⁴ + τz⁸ with α² < τ, so all eight zeros of Z₂ lie exactly on |z| = τ^{−1/8} ∈ [0.295942, 0.295943].
4. **Onset of the large-β bound.** H_m ≤ 2(0.03)^m fails at β = 4, 8, 32 (certified, e.g. H₂(32) ≥ 0.0018321736 > 2·0.03²) and holds at β = 64, 128, 256 (certified B < 0.03). In floating point, B(β) ≈ 0.0294500 + 0.025/β at large β, and sup_β B ≈ 0.0392 near β = 4 (certified B(4) ∈ [0.039148, 0.039164]).
5. **Schur complement versus physical transfer.** The note keeps them apart correctly: a₁G is a compression of A whose spectrum interlaces that of A, but G is normalized by a₁ rather than η₁, and η₁/a₁ grows as q^{3/2}√(π/2)β^{3/2}. In the Gaussian limit a₁G tends to the limiting kernel minus an explicit rank-one operator; its top eigenvalue gives ‖G‖ ~ 0.0063570 β^{3/2}.
6. **Strongest surviving bound:** for all β ≥ 0 and m ≥ 2, 0 ≤ H_m ≤ 2B(β)^m ≤ 2M s^{m−2}, with s = sup η₂/η₁ < 1 and M = sup B² < ∞ (qualitative), H_m → log[(1+r^m)/(1−r^m)] as β → ∞, and the certified values in item 3 and in E2. Only explicit constants (the onset and the global s, M) need additional uniformity, namely a rate in the Gaussian limit and a modulus of continuity in β.

## Labels

- Item 1 and the rederivations in E3, E4 and E6: **conjectured**. They are paper proofs followed by one reviewer; there is no kernel check.
- The author's five finite enclosures (item 2; the first five rows of the E2 table): **verified**. They were replayed byte-identically and recomputed by a different method by a reviewer of another model family; evidence paths are below.
- The new enclosures of items 3 and 4 and of E2 (the B enclosures, ‖G‖, Tr G², the bounds on R, the circle of zeros of Z₂): **reproduced**, in the program's usage for outward-rounded enclosures from a named check. They come from one implementation.
- Floating-point lines (the zeros of Z₄, the scan in β, the rates, the location of sup B) locate and do not certify. The Gaussian limit of a₁G in item 5 and E4: **conjectured**.

## Evidence

### E1. Replay

    cd ledger/evidence/YM-R79 && python3 -B square_spectrum.py | diff - square-spectrum.txt    # identical, 2.4 s

All assertions of the script pass, including `cost[1] < 1/45` at the five couplings and the two radius assertions.

### E2. Independent enclosure

The program is `Rust/exact-transfer/examples/ym_r79s_square_review.rs`. It was built offline on one core with its output in a private folder; `$B` below denotes the built example. Each exact run takes under one second, the floating scan 21 seconds.

    cargo build --release --offline -j 1 --example ym_r79s_square_review
    for b in 1 4 8 32 64 128 256; do $B exact $b; echo; done; $B exact 128 100   > ledger/evidence/YM-R79s/exact.txt
    $B limit; for b in 1 2 3 4 5 6 7 8 10 12 14 16 20 24 32 48 64 128 256 512 1024 2048; do $B float $b; done   > ledger/evidence/YM-R79s/float.txt

The two implementations share no formula:

| step | author | reviewer |
|---|---|---|
| Bessel values | power series with a geometric remainder | backward continued fraction r_{n−1} = 1/(2n/β + r_n) for r_n = I_{n+1}/I_n, started from 0 ≤ r_N ≤ β/(2(N+1)); x ↦ 1/(c+x) is decreasing, so enclosures propagate; ρ_d = r₁⋯r_{d−1} |
| magnetic matrix | (I_{\|d−e\|} − I_{d+e})/I₀, lower end clamped at 0 | V_de/V₁₁ = Σ nρ_n over n = \|d−e\|+1, \|d−e\|+3, …, d+e−1, a sum of positive terms |
| arithmetic | rationals on the grid 10^{−36} | binary fixed point 2^{−400}; traces as exact integers; scalars as exact rationals |
| truncation | D = β/2 + 12; telescope with e^β/I₀ ≤ πe^{1/2}√β | D = ⌈6√β⌉ + 12; closed-path bound Tr Tⁿ − Tr T_Dⁿ ≤ n‖T‖^{n−1}Σ_{i>D}T_ii, Schur test ‖T‖ ≤ S₁Σ_eρ_e², S₁ = Σ_n nρ_n |
| logarithm | u + u²/(2(1−u)) | u + u²/2 + u³/3 + u⁴/(4(1−u)) |

The positive sum follows from χ_dχ_e = Σ_n χ_n over the same n and ∫e^{β cos θ}χ_n dU = 2nI_n(β)/β (E3a). Since T₁₁ = 1 exactly, the program asserts it. B is bounded above by Tr T²/η₁² − 1 with an exact Rayleigh lower bound for η₁ (a rounded floating eigenvector), and below by (Z₄/Z₂²)^{−1/2} − 1, since η₁⁴ ≤ Tr T⁴.

| β | H₂, author | H₂, reviewer | flat Rayleigh, author / reviewer | B² | R ≤ (from Tr G²) | zeros of Z₂ at modulus |
|---|---|---|---|---|---|---|
| 1 | [0.000017381, 0.000017382] | [0.000017381558, 0.000017381559] | 0.00295 / 0.0029520 | [0.000008690, 0.000008691] | 4.6782 | [4.048964, 4.048965] |
| 8 | [0.002233183, 0.002233190] | [0.002233187574, 0.002233187582] | 0.03894 / 0.0389418 | [0.001117217, 0.001117841] | 1.7104 | [0.868206, 0.868207] |
| 32 | [0.001832171, 0.001832175] | [0.001832173664, 0.001832173668] | 0.35265 / 0.3526585 | [0.000916506, 0.000916927] | 1.0445 | [0.497243, 0.497244] |
| 64 | [0.001781008, 0.001781012] | [0.001781010124, 0.001781010127] | 1.54710 / 1.5471058 | [0.000890901, 0.000891299] | 0.8087 | [0.383357, 0.383358] |
| 128 | [0.001756668, 0.001756672] | [0.001756670685, 0.001756670689] | 3.72411 / 3.7241114 | [0.000878721, 0.000879108] | 0.6248 | [0.295942, 0.295943] |
| 4 | — | [0.003062818846, 0.003062818869] | — / 0.0550821 | [0.001532582, 0.001533756] | 2.1191 | [1.253512, 1.253513] |
| 256 | — | [0.001744793183, 0.001744793186] | — / 11.3492923 | [0.000872777, 0.000873159] | 0.4823 | [0.228434, 0.228435] |

At β = 128 the run with D = 100 prints the same enclosures as D = 80. At β = 1 the enclosure of H₂ equals the one recorded in `notes/YM-R78a-leading-cycle.md` at `355df23` (section "A compact endpoint check including the whole Taylor remainder", lines 94–97).

**Exact tests at β = 128**, in the normalization T = A/a₁:

    Tr T² ∈ [17246.503447216005, 17246.503447216006],   Tr T⁴ ∈ [296919832.388900, 296919832.388901]
    Z₄/Z₂² ∈ [0.998244871354679, 0.998244871354680],     H₂ ∈ [0.001756670685, 0.001756670689]
    η₁(T) ≥ 131.268256779,  B² ≤ Tr T²/η₁² − 1 ≤ 0.000879108 < 9/10⁴
    λ_flat ≥ 3.7241114:  λ_flat > 372411/100000  and  λ_flat²·(4/5)⁸ > 2   (3.72411²·(4/5)⁸ = 2.3268)
    Tr G² ∈ [86.143821997596, 86.143821997597]:  0.6248⁸·86.1438219975 ≥ 2,  so R ≤ 0.6248
    α ∈ [124.795155672758, 124.795155672759],  τ ∈ [16995.913135870488, 16995.913135870489],  α² < τ

The author's flat test alone gives R ≤ (2/3.72411²)^{1/8} = 0.7851.

### E3. Rederivation of the analytic steps

**(a) Character transfer and scalars.** With χ_d = sin dθ/sin θ and the class density (2/π)sin²θ on [0, π], ∫e^{β cos θ}χ_n dU = (1/π)∫₀^π e^{β cos θ}[cos(n−1)θ − cos(n+1)θ]dθ = I_{n−1}(β) − I_{n+1}(β) = 2nI_n(β)/β, the last step by integration by parts in I_n = π^{−1}∫₀^π e^{β cos θ}cos nθ dθ. The electric kernel on one link is convolution with the normalized density exp(β cos θ)/(2I₁/β); its eigenvalue on the d-dimensional representation is d^{−1}(2dI_d/β)/(2I₁/β) = I_d/I₁. So ρ_d = I_d/I₁, normalized by I₁ and not by I₀, as in the note. Gauge-invariant states of the open square are class functions of the holonomy, and χ_d(U_C) lies in the d-isotypic component of each of the four links, so the electric eigenvalue is ρ_d⁴. The magnetic matrix is V_de = ∫e^{β cos θ}χ_dχ_e dU = I_{|d−e|} − I_{d+e} = (2/β)Σ_n nI_n. The physical cyclic traces are those of KV times scalars c^m, which cancel in H_m. A = e^{−β}K^{1/2}VK^{1/2} is positive because V is multiplication by a positive function. For β > 0 every entry is positive (positive sum), so the Perron argument of the note gives a simple top eigenvalue. At β = 0, A = e₁e₁ᵀ. Trace class follows from ρ_d ≤ (β/2)^{d−1}/d!.

**(b) Embedding.** ιe_d = h^{−1/2}1_{[(d−1)h, dh)} is an isometry from ℓ² into L²(0, ∞). The operator ιAι* has the nonzero spectrum of A and kernel A_de/h on the cell (d, e). Hence the eigenvalues of A itself, with the factor e^{−β}, converge to those of K₊; no further scalar is needed.

**(c) Pointwise and dominated convergence.** With θ = hs, e^{−β}I_n(β)/h = (2π)^{−1}∫_{|s|≤π/h}e^{β(cos hs − 1)}e^{−inhs}ds. Since 1 − cos u ≥ 2u²/π² on |u| ≤ π, the integrand is bounded by e^{−2s²/π²}, which gives the limit (2π)^{−1/2}e^{−x²/2} for nh → x and the uniform bound √(π/2)/2 < 0.627. The contour shift θ → θ − ih gives I_d ≤ e^{−dh}I₀(β cosh h) ≤ e^{−dh}e^{β(cosh h−1)}I₀(β), using that e^{−x}I₀(x) decreases (I₀′ = I₁ < I₀). For β ≥ 1, β(cosh h − 1) = (cosh h − 1)/h² ≤ cosh 1 − 1 < 0.5431 and I₀/I₁ ≤ I₀(1)/I₁(1) < 2.2403, so ρ_d ≤ e^{0.5431}·2.2403·e^{−dh} < 3.86e^{−dh}. On the cell (d, e), x < dh and y < eh, so the embedded kernel is at most 3.86⁴·0.627·e^{−2(x+y)} < 140e^{−2(x+y)}, square integrable. The pointwise limit is K₊(x, y) = e^{−x²−y²}[g(x−y) − g(x+y)]. Dominated convergence gives Hilbert–Schmidt convergence. The note's statement holds, with the constant made explicit here.

**(d) Gaussian spectrum and the odd index.** Completing the square in ∫K(x, y)f_t(y)dy gives three conditions: q = 3 − a for the x² coefficient, q = 1/(3+a) for the prefactor, hence a² = 8, and q² + 2aq − 1 = 0 for the t² term, which holds for q = 3 − 2√2. So Kf_t = √q f_{qt} and K has eigenvalues q^{1/2+n} on L²(ℝ), with Hermite eigenfunctions in √a x. The half-line kernel K₊ is K on odd functions, so n = 2j+1 and the eigenvalues are q^{3/2+2j}; the ratio of the first two is r = q². Two checks: ∫₀^∞K₊(x, x)dx = (2 − √2)/8 = q^{3/2}/(1 − q²) (the `limit` mode prints 0.073223304703363 for both), and ∫∫_{ℝ²}K² = 1/(4√2) = q/(1 − q²). On the whole line the ratio would be q = 0.1716, not 0.0294, so the odd index is essential. In floating point at β = 2048 the eigenvalues of A are 0.0711324, 0.0020948, 0.0000617, against q^{3/2} = 0.0710678, q^{7/2} = 0.0020920, q^{11/2} = 0.0000616. The differences halve when β doubles: η₁(A) − q^{3/2} ≈ 0.132/β and B − B_∞ ≈ 0.0253/β, with B_∞ = (r²/(1 − r²))^{1/2} = 0.0294500. The limits H_m → log[(1+r^m)/(1−r^m)] and H₂ → log(17/(12√2)) = 0.0017331 agree.

**(e) Tail for every m.** With x_j = η_j/η₁ ∈ [0, 1], which uses A ≥ 0, Σ_{j≥2}x_j^m ≤ (Σ_{j≥2}x_j²)^{m/2} for m ≥ 2, Σ_{j≥2}x_j^m ≤ x₂^{m−2}Σ_{j≥2}x_j², and (1 + U_m)² ≥ 1 + U_{2m}. Hence 0 ≤ H_m ≤ 2U_m ≤ 2 min(B^m, s^{m−2}B²). Correct.

**(f) Compact intervals and β = 0.** ρ_d ≤ (β/2)^{d−1}/d! and 0 ≤ e^{−β}V_de ≤ 1 give an ℓ²(ℕ²) majorant that is uniform on [0, β₁]. The entries are continuous on [0, β₁], including at β = 0. Weyl's inequality gives continuity of η₁ and η₂, and η₁ ≥ A₁₁ > 0. With the limit r < 1 at infinity this gives s < 1 and M < ∞. Correct.

**(g) The radius argument on the square.** Put w = z⁴ and Ω = diag(1, w, w, …). The marked transfer is similar to ΩT, so Z_n(w) = Tr(ΩT)ⁿ. Write m_d = T_{1d} = dρ_d³ and Y for the nonvacuum block of T. Then

    Z₂ = 1 + 2αw + τw²,   α = Σ_{d≥2} m_d²,   τ = Σ_{d,e≥2} T_de² = Tr Y²,
    Z₄ = 1 + 4αw + (4mᵀYm + 2α²)w² + 4mᵀY²m w³ + Tr Y⁴ w⁴.

Hence [w]H₂ = 0 and [w²]H₂ = 2τ + 4α² − (4mᵀYm + 2α²) = 2Tr(Y − mmᵀ)² = 2Tr G², with G = Y − mmᵀ. This is formula (1) of the companion note at m = 2 on the square. The total degree in z is 8 + 8 + 16 = 32, and |[z^k]H₂| ≤ (32/k)R^{−k} (companion, lines 73–75); at k = 8 this gives R⁸ ≤ 2/Tr G². Floating check: the coefficient of w² in Z₄, computed from five values on a circle, is 9.611486·10⁴, and 2τ + 4α² minus it is approximately 172.29, against the certified 2Tr G² ≥ 172.2876.

Since τ = ‖X‖²_HS ≥ ⟨h, Xh⟩² = α² (Cauchy–Schwarz, with X the marked operator and h the normalized square root of the magnetic weight), the two roots of Z₂ in w are complex conjugate with |w|² = 1/τ, and the eight zeros in z lie exactly on |z| = τ^{−1/8}. They are singularities of H₂ unless Z₄ vanishes there to second order. In floating point |Z₄| = 3.9·10^{−3} at that root, against terms of size 1 to 6. The four zeros of Z₄ in w form two conjugate pairs, whose zeros in z lie on |z| = 0.294488 and |z| = 0.297468. So at β = 128 the germ radius is about 0.2945 (floating), against the certified R ≤ 0.6248 and the note's R < 4/5. The zeros of Z₂ are already inside the unit disk at β = 8 (modulus 0.868206).

### E4. Schur complement versus physical transfer

The note's identity holds: the nonvacuum block of G = [A − A|1⟩⟨1|A/a₁]/a₁ has entries ρ_d²ρ_e²[V_de/V₁₁ − V_{1d}V_{1e}/V₁₁²], the covariance of the weighted characters under the normalized magnetic weight; in the normalization of E3(g) it is Y − mmᵀ. Let u = A^{1/2}e₁/√a₁, a unit vector. Then a₁G = A^{1/2}(1 − |u⟩⟨u|)A^{1/2}, whose nonzero spectrum is that of the compression of A to u^⊥. Cauchy interlacing gives η_{j+1}(A) ≤ μ_j(a₁G) ≤ η_j(A) for all j, which contains the note's η₂ ≤ ‖a₁G‖ ≤ η₁. The physical H_m depends only on the ratios η_j/η₁. The germ coefficient is 2Tr G^m = 2Σ_j(μ_j/a₁)^m. The two normalizations differ by η₁/a₁ = η₁(T), which equals 131.27 at β = 128 and grows as q^{3/2}√(π/2)β^{3/2}. Thus [z⁸]H₂ = 2Tr G² ≥ 172.28 while H₂(1) = 0.0017567 at β = 128. The excited block of the physical transfer is not the Schur complement, and the note does not use one for the other.

*The Gaussian limit of the Schur complement (new).* As β → ∞, Ae₁ ≈ (h^{3/2}/2)k and a₁ ≈ (h³/4)κ, with k(x) = ∂_yK₊(x, 0) = 2(2π)^{−1/2}x e^{−3x²/2} and κ = ∂_x∂_yK₊(0, 0) = 2(2π)^{−1/2}. So a₁G → K₊ − |k⟩⟨k|/κ, the Schur complement of K₊ with respect to the derivative at zero. In the odd Hermite basis ψ_j with eigenvalues λ_j = q^{3/2+2j}, its eigenvalues μ solve Σ_jλ_jψ_j′(0)²/(λ_j − μ) = 0, where ψ_j′(0)² = (4a^{3/2}/√π)(2j+1)·C(2j, j)·4^{−j} on the half line. As a check, Σ_jλ_jψ_j′(0)² = κ: in closed form this follows from Σ_j(2j+1)C(2j, j)y^j = (1 − 4y)^{−3/2} and 1 − q² = 2aq, and numerically the `limit` mode prints 0.797884560802864 against 2/√(2π). The top root is μ₁ = 0.0713706·q^{3/2} = 2.42450·q^{7/2}, so ‖G‖β^{−3/2} → μ₁√(π/2) = 0.0063570. In floating point, ‖G‖/η₁(T) = 0.070689, 0.071029, 0.071200, 0.071285, 0.071328 at β = 128, 256, 512, 1024, 2048, and ‖G‖β^{−3/2} = 0.0063601 at β = 2048. The author's flat vector gives 3.724 at β = 128, a valid bound 2.5 times below ‖G‖ = 9.279.

### E5. Rounding audit of `square_spectrum.py` (revision `d31a23f`)

- `bessel`, lines 16–25: the lower end is a partial sum of positive terms. The remainder bound term·ratio/(1 − ratio) uses the ratio of consecutive terms at k = steps, which bounds every later ratio. Correct.
- `rho`, lines 47–49: floor(lo_n/hi₁) and ceil(hi_n/lo₁). Correct.
- `magnetic`, lines 50–53: the lower end (lo − hi)/hi₀ is floored and clamped at 0, which is valid because V_de > 0. The upper end (hi − lo)/lo₀ is ceiled. Correct.
- Matrices, lines 57–62: entries are floored or ceiled after multiplying the matching ends. All entries are nonnegative, so traces of powers are monotone in the entries, and VK has the traces of K^{1/2}VK^{1/2}. Correct.
- Tail, lines 65–70: Σ_{d>D}ρ_d⁴ ≤ ρ_{D+1}⁴/(1 − (β/(2(D+2)))⁴) uses the upper end of ρ_{D+1}. The bound ‖V/I₀‖ = e^β/I₀ ≤ πe^{1/2}√β ≤ 6(⌊√β⌋ + 1) follows from I₀(β) ≥ π^{−1}∫₀^{β^{−1/2}}e^{β cos θ}dθ ≥ e^{β−1/2}/(π√β). The correction n·cap^n·tail is added to the upper ends only. Correct and conservative; cap^{n−1} would suffice, since V_dd/I₀ ≤ 1.
- Purity and cost, lines 72–78: the directions are correct.
- Rayleigh test, lines 80–86: the block sum uses lower ends divided by the upper end of a₁; the squared mean uses upper ends divided by the lower end of a₁. Correct.
- Printing, lines 37–39 and 87–88: floor for lower ends, ceiling for upper ends. The printed 3.72411 is the floor of 3.7241114.

No incorrect rounding was found.

### E6. Uniformity

- The fixed-m limit, B → B_∞ and the Hilbert–Schmidt convergence need only dominated convergence. No rate enters the qualitative statements.
- Uniformity in m is automatic from U_m ≤ B^m and U_m ≤ s^{m−2}B².
- On compact β-intervals the majorant of E3(f) is uniform, and β = 0 is included.
- Additional uniformity is needed only for explicit constants. First, an explicit onset of H_m ≤ 2(0.03)^m requires a quantitative rate for B(β) → B_∞. By certificates the onset lies in (32, 64]; by the floating scan it lies in (32, 48]. Second, explicit s and M require a modulus of continuity in β on a compact interval in addition. In floating point sup B ≈ 0.0392, near β = 4. Certified values at single couplings do not interpolate.

### Requested changes

- **C1.** In the Result, replace "At sufficiently large β" by an explicit statement: the bound fails at β = 4, 8, 32 (for example H₂(32) > 0.0018) and holds at β = 64, 128, 256, where B < 0.03 is certified; no onset is proved for every larger β.
- **C2.** Labels: the finite rational checks are new computations, so "reproduced" does not match README §"Truth standard". After this review they qualify as **verified**: the reviewer belongs to another model family, the method is independent, and the evidence paths are in this note.
- **C3.** Notation: K denotes both the diagonal electric matrix (§"Exact character transfer") and the Gaussian kernel (§"Spectrum of the limiting kernel"); V denotes both the multiplier and its matrix; and λ in "β = λ = 128" is not defined in this note. Rename one K and define or drop λ.
- **C4.** In §"Comparison", add that a₁G is the compression of A to the complement of A^{1/2}e₁, so its spectrum interlaces that of A, and that the germ coefficient and the endpoint differ by the normalization η₁/a₁ ~ q^{3/2}√(π/2)β^{3/2}. Optionally cite ‖G‖ ≥ 9.2792, R ≤ 0.6248 and the exact circle |z| = τ^{−1/8} ≈ 0.29594 of zeros of Z₂ at β = 128.
- **C5.** In §"Evidence", replace "estimates the complete current-coupling trace tail" by "bounds …". Say that the Rayleigh test certifies R < 4/5, while the radius is in fact about 0.29 (floating).

## Not done / not checked

- No kernel check. The analytic steps were followed on paper only.
- B is certified only at β ∈ {1, 4, 8, 32, 64, 128, 256}. Its supremum over β is located in floating point on an integer grid, near β = 4, and is not certified. Non-integer β were not run.
- The Gaussian limit of a₁G (E4) is derived on paper. The convergence of the rank-one term in Hilbert–Schmidt norm is asserted, not proved; the support is floating.
- That Z₄ does not cancel the zeros of Z₂ is floating evidence only. The certified radius bound uses only the coefficient inequality.
- No enclosures for m ≥ 3 were computed. The statements for m ≥ 3 rest on H_m ≤ 2B^m.
- The cubic-graph content of the companion note was not reviewed (request R-31).

## Questions for the strategist

1. An explicit onset (C1) and explicit global constants need a rate in the Gaussian limit. The floating data are consistent with errors c/β (c ≈ 0.025 for B and c ≈ 0.13 for η₁(A)). A second-order Laplace expansion of e^{−β}I_n(β), with an explicit remainder, would yield a certified onset. Combined with a Lipschitz bound in β on [0, 64], it would also make s and M explicit (s ≈ 0.039 in floating point). Is this worth a packet?
2. On this single square the electric-mark germ radius is about 0.87 at β = 8 and 0.29 at β = 128 (floating), while the physical endpoint is controlled for all β. Should endpoint estimates on larger graphs be organized around the Gaussian transfer at z = 1 rather than around the strong-coupling germ at z = 0?
