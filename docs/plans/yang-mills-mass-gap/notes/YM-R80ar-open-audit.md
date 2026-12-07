# Cross-family review of the R80a two-square strip and open-cube bounds

Request R-35 of the PI. Reviewed: `notes/YM-R80a-physical-two-square-strip.md` (pinned at commit 1453832) and `notes/YM-R80a-open-cube.md` (pinned at commit 1969dd7), both on this branch. Reviewer: Claude Opus 5.5 (the authors are of a different model family). The paper re-derivation below was completed before the independent R-33 note was read.

## Result

1. **Strip: accept.** Every step was re-derived independently: the maximal-tree gauge with final temporal holonomy g, the unique nondegenerate zero of the shifted action at each g, the integration of the temporal variables, the face form with eigenvalues 3 and 5, the Mehler spectrum, the single color projection with its mixed singlet, and the conversion of fixed-period moment limits into 0 ≤ H_m ≤ 2B_β^m for all m ≥ 2, with B_β → (W₂−1)^(1/2) = 0.0573202 < 0.06. No step of the stated claim is missing. The onset β₀ is qualitative, as the note says; this is the first missing step for any quantitative use.
2. **Open cube: accept.** For the ordered limit β → ∞ at fixed L = 2m and fixed m, lim H_m ≥ log(1+6e^(−√2π)) = 0.0681930 > 1/45. The free-boundary cochain complex, the tensor-mode spectrum, the threefold lowest mode μ = 8 sin²(π/[2(L+1)]) and the six two-quantum singlets were checked independently. The bound also holds when a side carries 2m−1 edges. The limiting Gaussian value is far larger: H_m = 20.12 at m = 2 and 2.79 at m = 8. No step of the stated claim is missing; for the program the first missing step is the periodic box (flat holonomies), followed by a joint limit in β and L.
3. **The differing threshold conclusions are consistent.** Both are limits β → ∞ at fixed geometry. The strip graph is fixed while the period grows; the cube grows with the period, and its gap closes like L⁻¹. For the fixed cube L = 4 the Gaussian H_m falls to 2.1·10⁻¹¹ at m = 16. Conversely a strip whose length grows with the period exceeds 1/45 at m = 2 (1-by-4 strip: 0.0248). The four falsification attempts (missing shared link, residual symmetry, boundary mode, normalization) leave both conclusions unchanged.
4. **R-33.** The independent R-33 checkpoint obtains the same Gaussian spectrum, the ratios a², ab, b², H₂ = 0.0065558 and B² = 0.0032856 by a different route (exact spin-network transfer, then the Gaussian limit of each link density). Its all-period bound is still in progress.

## Labels

- Items 1 and 2, the mathematical statements of the two notes: **conjectured** (natural-language proofs; this cross-family review found no error).
- The authors' checks `ledger/evidence/YM-R80a/strip_control.py` and `open_cube.py`: **verified** (rerun by a reviewer of a different model family; output identical to the committed files).
- The 180 modular determinant identities, the Jacobi spectra, the singlet counts and the strip values W₂, W₃, W₄, H₂, B²: **reproduced** (independent recomputation of the authors' formulas, `ledger/evidence/YM-R80ar/open-audit.txt`).
- The Gaussian H_m tables for cubes, plates and long strips, which are new numbers: **conjectured** (uncertified double-precision quadrature; the change under halving the nodes is below 6·10⁻¹⁵).
- Item 3: **conjectured** (consequence of items 1 and 2 and the tables). Item 4: the agreeing values are **reproduced** in the present control to the printed digits.

## Evidence

### E1. Strip: compact Laplace reduction with final temporal holonomy

*Gauge fixing.* On the spacetime graph (six vertices per slice, n slices) the spatial trees of all slices together with the root temporal links on bonds 0,…,n−2 form a maximal tree: 5n+(n−1) = 6n−1 edges. Fixing a maximal tree by Haar translations is exact with unit Jacobian for normalized Haar measure. The remaining variables are 2n chords, 5n nonroot temporal links and the final root link g. The residual root gauge acts by one simultaneous conjugation on all of them, including g; the integrand is invariant and nothing is divided. This agrees with lines 17–19 of the strip note.

*Zero set at fixed g.* The shifted action vanishes only if every plaquette is the identity. The open rectangle is simply connected, so the two chords are the identity in tree gauge; the temporal plaquette on each tree edge then forces every temporal link on bond t to equal the root link (identity, or g on the final bond). A second zero at the same g, for example with one nonroot final link −g, is excluded: each temporal plaquette on an incident tree edge then equals −1 and costs 2β. The zero is unique for every g, including g = ±1.

*Hessian.* With chords exp(i x·σ/√β) and nonroot temporal links exp(i y·σ/√β) g_t, the temporal plaquette on edge (u,v) of the final bond is exp(iX_e(n−1)) exp(iY_v) g exp(−iX_e(0)) g⁻¹ exp(−iY_u), whose logarithm is X_e(n−1) + Y_v − Ad_g X_e(0) − Y_u plus commutators that vanish after rescaling. Since β(1−τ(e^{iW/√β})) = |W|²/2 + O(β⁻¹|W|⁴), the limiting form is Σ_t[|BCx_t|² + |CΔ_g x_t + Dy_t|²], as in line 21 of the note. It is positive definite at every g: BC is invertible (|det BC| = 1) and D is injective. Continuity in g and compactness of SU(2) give a uniform lower eigenvalue bound at each fixed n, and the Laplace argument of lines 23–29 is then standard.

*Exact determinant.* Integrating y by a Schur complement and passing to cycle coordinates gives, for any spanning tree and any period n,

    det H_n(g) = det[D|C]^(6n) ∏_μ (p_n(μ)−2)(p_n(μ)−2cos θ)²,      p_n(μ) = r^n + r^(−n),  r + 1/r = 2+μ,

where θ is the rotation angle of Ad_g and μ runs over the positive eigenvalues of BᵀB. Indeed det(DᵀD)·det(CᵀPC) = det([D|C]ᵀ[D|C]) with P the projection onto ker Dᵀ, and [D|C] is block triangular (tree edges first) with a unimodular pinned tree incidence and an identity block, so det[D|C] = ±1. For the strip this is the identity det(DᵀD) = 15 = det(BBᵀ) (15 spanning trees). Hence the Gaussian normalization is exactly an nth power and contributes nothing to H_m. The twisted trace is (p_n−2)^(−1/2)(p_n−2cos θ)^(−1) = r^(3n/2)/[(1−r^n)(1−2r^n cos θ+r^(2n))], the trace of the rotation times the nth power of a three-component oscillator. The Weyl density (2/π)sin²φ, θ = 2φ, of normalized Haar measure on SU(2) then projects onto SO(3) singlets.

*Singlets.* For two vectors in R³ the invariants are freely generated by the three dot products (a determinant needs three vectors), so the singlet generating function is W_n = [(1−a^(2n))(1−(ab)^n)(1−b^(2n))]⁻¹ with a = (5−√21)/2 and b = (7−3√5)/2. This agrees with line 41.

*Moment conversion.* T_β ≥ 0 is trace class with Tr T_β^n = Z_n/s_β^n. For n ≥ 2 the inequalities (Tr T^(n+2)/Tr T²)^(1/n) ≤ λ₁ ≤ (Tr T^n)^(1/n) hold (positivity is used in the left one). Taking lim sup and lim inf in β at fixed n and only then n → ∞ gives λ₁ → 1. The same on the excited moments gives λ₂ → a² and Σ_{i≥2}(λ_i/λ₁)² → W₂−1. For m ≥ 2, Σ_{i≥2}(λ_i/λ₁)^m ≤ B^m (ℓ² ⊂ ℓ^m), and 0 ≤ H_m = 2log(1+U_m) − log(1+U_{2m}) ≤ 2B^m. No growing period is interchanged with β. This confirms lines 47–55.

*Which variables tend to infinity (strip).* β tends to infinity at fixed graph and fixed n ≥ 2. The period n tends to infinity only afterwards, inside the eigenvalue inequalities. The final estimate holds for every m ≥ 2 at every β ≥ β₀, with β₀ independent of m but not explicit. In the 1-by-d section, β tends to infinity first at fixed d and m, and d afterwards.

### E2. Open cube

*Conventions.* A side has L edges, so there are (L+1)³ vertices and all 3L(L+1)² edges are integrated. All 3L²(L+1) faces carry the same coupling, every edge carries a temporal plaquette, and there are no 3-cell variables. The present control builds this complex independently (its own orientation and a breadth-first tree, unlike the author's script). It confirms BD = 0 and H₁ = 0 over Z/1000000007 for sides (1,1,1), (2,2,2), (4,4,4), (2,3,4). Hence ker B = im D, BC is injective and D has full column rank, as in line 17 of the cube note. Nonabelian flatness implies trivial holonomy because the 2-skeleton of the solid cube complex is simply connected.

*Cochain differential and spectrum.* On one interval, d dᵀ is the Dirichlet matrix on edges with eigenvalues s_k² = 4 sin²(πk/[2(L+1)]), and dᵀd is the Neumann matrix on vertices with the additional zero mode. At multiindex k the edge components exist only in the p directions with k_i > 0, and the squared curl is |s|²|v|² − (s·v)². This reproduces lines 23–25. Jacobi diagonalization of the explicit BᵀB agrees with the tensor formula (V−1 zeros and the transverse list) to within 1.2·10⁻¹² for sides (1,1,1) through (4,4,4) and (2,3,4), and the lowest positive eigenvalue has multiplicity three on every cube.

*Six soft singlets.* The lowest modes come from k ∈ {(1,1,0), (1,0,1), (0,1,1)}. Each has p = 2, polarization (1,−1) in its active coordinate plane, and is uniform in the third direction. Each is a color vector w_i ∈ R³. The states (a_i†·a_j†)|0⟩, i ≤ j, are six independent singlets at energy 2ω_min with cosh ω_min = 1 + 4 sin²(π/[2(L+1)]). Weyl integration of the character confirms exactly six singlets in Sym²(V⊗R³), none in degree one and one in degree three (the triple product det(w₁,w₂,w₃), unused in the bound). The physical trace Z_n = Tr(P_G T^n) carries no projection onto spatial symmetry types, so all six count.

*Bound.* The vacuum has weight one and the purity is at most 1/Z_m, so the limiting H_m ≥ log Z_m ≥ log(1+6e^(−2mω_min)). Since asinh x < x and sin x < x, 2mω_min = 4m asinh(√2 sin(π/[2(L+1)])) < 2√2πm/(L+1) ≤ √2π for L ≥ 2m−1. The elementary chain e^(√2π) < e⁵ < 243 and log(1+x) ≥ x/(1+x) gives > 6/249 > 1/45, as in line 31.

*Which variables tend to infinity (cube).* Only β, at fixed L = 2m and fixed m (applied at n = m and n = 2m). The constant log(1+6e^(−√2π)) is uniform in m. The threshold β₀(m) beyond which the compact H_m exceeds 1/45 is not given, and nothing is asserted for L and β tending to infinity together. The remainder bounds depend on L and n, as the note says in line 37.

### E3. Falsification attempts

1. **Missing shared link.** The full Hessian control uses all seven links of the strip and both plaquettes and reproduces the spectrum {3, 5}. Changing the shared link changes the numbers but not the conclusion, in the Gaussian limit at m = 2. With the shared rung, H₂ = 0.0065558. If the squares share only a corner (one color projection, μ = 4, 4), H₂ = 0.0051993. For disjoint squares with separate projections, H₂ = 2 × 0.0017331 = 0.0034662. All three lie below 1/45. On the cube, the soft modes exist because faces are coupled through shared edges; the incidence was built independently and its spectrum checked.
2. **Residual symmetry.** The final holonomy is integrated once with normalized Haar measure. Its Weyl integration reproduces the closed form W₂, W₃, W₄ to 10⁻¹⁵, so the singlet counting, including the mixed singlet, is correct. The center maps g to −g, which has the same adjoint action, and the zero at each g is unique, so no factor 2 arises. The spatial symmetry group is not projected, correctly. A projection onto cube-invariant states would keep only the combination Σ_i a_i†·a_i† among the six singlets, and that single term would give only log(1+e^(−√2π)) = 0.0117. Such a projection is not part of Z_n, so this does not affect the conclusion.
3. **Boundary mode.** There are no zero modes: H₁ = 0, and every full Hessian determinant is nonzero, including the untwisted case cos θ = 1. The threefold lowest mode belongs to the free boundary and is confirmed by direct diagonalization. Changing the convention from L = 2m to L = 2m−1 edges per side keeps 2mω_min < √2π, and the Gaussian H_m stays between 6.04 and 1.80 for m = 2,…,8.
4. **Normalization.** H_m is invariant under Z_n → c^n Z_n but not under Z_n → K c^n Z_n: a spurious constant K shifts H_m by log K. A division by the conjugation orbit or by the center would give log 2 = 0.693, enough to reverse both conclusions (for the strip, H_m would even become negative). The determinant identity with det[D|C] = ±1, the unique zero at each g and the normalized final Haar measure give K = 1, and the vacuum-normalized W_n tends to 1.

### E4. Computational record

From the plan directory, one core, under the shared lock:

    python3 -B ledger/evidence/YM-R80a/strip_control.py    # identical to ledger/evidence/YM-R80a/strip-control.txt
    python3 -B ledger/evidence/YM-R80a/open_cube.py        # identical to ledger/evidence/YM-R80a/open-cube.txt
    cargo run --offline --locked -j 1 --release --manifest-path ledger/evidence/YM-R80ar/Cargo.toml --target-dir <private directory>

The Rust control (standard library and the repository crate `Rust/algebraic-topology`) runs in about 20 seconds; its output is `ledger/evidence/YM-R80ar/open-audit.txt`. Decisive lines:

- `180 modular determinant identities hold; every determinant is nonzero`. The boxes are (1,2), (2,2), (1,1,1), (1,2,2), (2,2,2). The periods are 1 to 4 (strip) and 1 to 3 or 2 to 3 (others). The twists are the identity, a rotation with cosine 3/5, a rotation by π, and the rotation of the quaternion (1,2,2,4)/5 (cosine −23/25, a generic axis). Each identity is checked modulo 2⁶¹−1, 10¹⁸+3 and 10¹⁸−11, whose primality is confirmed by deterministic Miller–Rabin.
- `singlets in Sym^N of three degenerate color-vector modes, N=0..3: 1, 0, 6, 1`; for two modes, N = 0..4: `1, 0, 3, 0, 6`.
- `strip 1x2: limiting H_2 = 0.0065557823; W_2 - 1 = 0.0032856098; sqrt(W_2 - 1) = 0.05732024; a^2 = 0.0435607626`.
- Gaussian H_m along the seed aspect ratio (cube L = 2m; cube L = 2m−1; plate 2m by 2m; strip 1 by 2m):

| m | cube 2m | cube 2m−1 | plate 2m | strip 1×2m |
|---|---|---|---|---|
| 2 | 20.1236 | 6.0450 | 0.63250 | 0.0247753 |
| 3 | 12.3687 | 5.2278 | 0.32607 | 0.0022701 |
| 4 | 7.2859 | 3.5150 | 0.19437 | 0.0001891 |
| 6 | 3.7429 | 2.1395 | 0.11664 | 0.0000012 |
| 8 | 2.7921 | 1.7968 | 0.09461 | 7.6·10⁻⁹ |

- Fixed cube L = 4: H_m = 20.12, 9.18·10⁻², 2.36·10⁻⁵, 2.08·10⁻¹¹ at m = 2, 4, 8, 16.

### E5. Comparison with R-33

The R-33 checkpoint note `notes/YM-R80-coupled-squares.md` (on its own branch; its commit is recorded on the tracker) was read after the derivation above. It reduces the seven-link transfer exactly to L²(SU(2)²) invariant under simultaneous conjugation, with the shared link acting as the Casimir of the simultaneous translation. It then passes to the Gaussian limit link by link. Its electric matrix [[4,1],[1,4]] differs from BBᵀ = [[4,−1],[−1,4]] only by orientation, and it reports stiffnesses 3 (outer-boundary flux) and 5 (shared-edge flux). Its spectrum t₃^(2i+k)t₅^(k+2j), its H_m^∞ formula and its values H₂ = 6.5557823·10⁻³ and B² = 0.0032856098 coincide with the R80a note and with the present control. Its finite-group control (quaternion group and binary dihedral group of order 12) reproduces Z₁,…,Z₄ of the seven-link transfer from the reduced kernel. It also shows that replacing the shared-link kernel or omitting the color average changes the purities. This is independent evidence on the shared link and the projection at the compact level. The all-period bound of R-33 is in progress, so the moment conversion of E1 has not yet been compared. R-33 does not treat the open cube. Its open planar grid gap 2√2π/(L+1) agrees with the plate spectrum here (lowest μ = 0.7639320 at L = 4).

One difference of wording is worth recording. R80a writes that the shared spatial edge contributes a mixed color singlet. R-33 writes that the softest excitation does not involve the shared link, and that the shared link enters through t₅. In the Gaussian limit the mixed singlet exists because both face vectors share one color projection; the corner-only variant of E3.1 has it too. The shared edge changes the stiffnesses from (4,4) to (3,5). In the exact spin-network basis the shared-edge spin labels the coupled channel, so both sentences are correct in their own reading. This is not a mathematical disagreement.

### Optional changes (not required for acceptance)

1. Strip note, line 9: say that the mixed singlet comes from the common color projection, with the shared-edge spin labeling its channel, as in E5.
2. Cube note, line 9: "adding two extensive spatial directions". In the Gaussian limit one additional extensive direction (open 2m-by-2m plate) already gives H_m ≥ 0.0946 for m ≤ 8. This is computed, not proved for every m.

## Not done / not checked

- No compact computation at finite β. The Laplace remainder is not quantified and β₀ is not estimated for either note.
- The qualitative global statement H_m ≤ C s^(m−2) for every β ≥ 0 on the strip (line 55) was read and found plausible (Hilbert–Schmidt continuity, simple top at β = 0), but not checked in detail.
- The floating-point values of E4 are not certified by interval arithmetic. The modular identities use three primes, not a Hadamard–CRT proof.
- Periodic spatial boundary, where flat holonomies make the zero set degenerate, was not examined.
- The R-33 all-period bound and its finite-β levels were not yet available for comparison.

## Questions for the strategist

1. Both notes concern β → ∞ at fixed lattice geometry, where H_m is a free-field quantity. On the open cube at the seed aspect ratio it is of order one or larger (2.79 at m = 8), in line with the short-distance value of κ in `notes/YM-Q01-topological-field-theory-and-the-seed.md` (line 61). Is any remaining route expected to pass through fixed-L weak coupling, or should these limits serve only as controls?
2. The strip's subthreshold value depends on the strip not growing with the period: the 1-by-4 strip at m = 2 already gives 0.0248 > 1/45. Should any future use of strip bounds as seeds state the geometry–period relation explicitly?
