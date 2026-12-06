# Review of YM-R67b: linked tubes, the anisotropic all-sector bound, and the electric-bridge window

Cross-family review (request R-11). Part A is the note `YM-R67b-linked-tubes.md` with its evidence at commit f6e66a88b345bf907272f0f132a7efa51224fc7f (the base of this review branch). Part B is the addendum `YM-R67b-electric-bridge-window.md` with `bridge_check.rs`, pinned at the author's commit 7f9dd1c289bfd846cc20dafe5df6964ef699794b. That commit is not an ancestor of this branch; it was read with `git show 7f9dd1c:<path>` and `git diff f6e66a8 7f9dd1c`, and its hash changes when the author's branch is gathered (protocol §4–5). The only change to the part A note in 7f9dd1c is one added sentence pointing to part B. Pickup 2026-12-06 10:07:56 UTC.

## Result

1. **Part A: accept.** Every analytic step was re-derived independently below. There is no loss of multiplicity, no cycle shorter than four in the support counting, and no reversed operator inequality. The evidence replays byte-identically, and an independent Rust program (different Bessel method, different summation, exact enumeration, small transfer spectra to rounding accuracy) agrees with every printed number it recomputes: the SU(2) traces and costs to 4.8×10⁻¹³, the Z₂ numerators and the four-edge counts at sides 4 and 6 exactly. *Conjectured* (paper argument, now followed by a second model family); numerical controls *verified*.
2. **Part B: accept.** The conditional one-link bridges, the seam relocation, the uniform temporal holonomy factor 1±ε_n, the two-time covariance bound B_n, the four-function Hölder step (Finner's inequality with exponents 1/4 summing to one at each link) and the interpolation 0≤log M_n≤2Fγ²e^{4|γ|n}B_n are correct. The t=128, β=5, γ=2⁻²¹ example is correct; the actual magnetic term is 0.0025 against the stated 3/256. *Conjectured*; numerical controls *verified*.
3. **Scope.** Both are finite-volume bounds for a time-direction cost in anisotropic actions. Along the asymptotic rows the ratio of spatial to temporal coupling tends to zero, like t⁻³(log t)⁻² in part A and t⁻²(log t)⁻³ᐟ² in part B, while the isotropic target is γ/β=1. At the two finite examples γ/β is 9.9×10⁻¹⁰ and 9.5×10⁻⁸. Neither note claims, and neither supplies, an isotropic, continuum or mass-gap statement. *Conjectured* (scope reading of correct estimates).
4. Five editorial items (E1–E5) are listed; none is a condition of acceptance.

## Labels

- Result 1, 2, 3: **conjectured** under README §"Truth standard": natural-language proofs that a reviewer of a different model family followed line by line. No Lean statement exists.
- The author's executables `linked_tubes.rs` (f6e66a8) and `bridge_check.rs` (7f9dd1c): **verified** — rerun here with identical output and reviewed.
- The reviewer's computations in `ledger/evidence/YM-R67b-claude-review/`: **reproduced** (independent recomputation that matches the author's values; new inequality tests pass).

## Evidence

### Replay

From the repository root of this worktree, with a scratch directory in BUILD (private output, not committed):

    P=docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R67b
    rustc --edition 2021 -D warnings -C overflow-checks=yes -O "$P/linked_tubes.rs" -o "$BUILD/linked_tubes"
    "$BUILD/linked_tubes" > "$BUILD/control.txt"
    cmp "$BUILD/control.txt" "$P/control.txt"          # identical, 0.15 s

    git show 7f9dd1c:$P/bridge_check.rs > "$BUILD/bridge_check.rs"
    git show 7f9dd1c:$P/bridge_control.txt > "$BUILD/bridge_control_committed.txt"
    rustc --edition 2021 -D warnings -C overflow-checks=yes -O "$BUILD/bridge_check.rs" -o "$BUILD/bridge_check"
    "$BUILD/bridge_check" | cmp - "$BUILD/bridge_control_committed.txt"   # identical

rustc 1.97.1 on the desktop CPU. Both comparisons print nothing (byte-identical).

Reviewer's checks (single file, no crates, no shared code with the author):

    R=docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R67b-claude-review
    rustc --edition 2021 -D warnings -C overflow-checks=yes -O "$R/review_checks.rs" -o "$BUILD/review_checks"
    "$BUILD/review_checks" | cmp - "$R/review_control.txt"   # identical; 15 s, 235 MB peak

### Sources opened in this session

- mathphysics@63b204f:docs/plans/yang-mills-mass-gap/notes/YM-G02-C23-codex-2026-11-30.md:11 — T=MPF*FPM, gauge projection commuting with the link convolution, cyclic gluing. Matches the use in both parts.
- mathphysics@63b204f:docs/plans/yang-mills-mass-gap/notes/YM-R16-sheet-seed.md:13 — mean identity rₖ=E x, βE(1−x²)=(2k+1)rₖ, rₖ<exp[−asinh((k+1/2)/β)]≤exp[−asinh(3/(2β))] for k≥1. Re-derived below.
- mathphysics@63b204f:docs/plans/yang-mills-mass-gap/notes/YM-R23-continuous-cube.md:11 — XX*/X*X factorization and min–max comparison. Part A adapts it with the inequality in the same direction.
- mathphysics@63b204f:docs/plans/yang-mills-mass-gap/notes/YM-R18-anisotropic-window.md:5 — only the time–first-spatial plane at β. Part A's description is accurate.
- mathphysics@63b204f:Rust/lattice-gauge/src/character.rs:12 and :53 — positive Bessel series; normalized coefficient I_{2j+1}/I_1. Matches ρ_a=I_{a+1}/I_1 with a=2j.
- mathphysics@f6e66a8:docs/plans/yang-mills-mass-gap/notes/YM-R67b-linked-tubes.md:43 and :77 (cited by part B) — the spin normalization and the t=128 example, as cited.

### Part A: independent derivation

**A1. Cost identity.** With Z_m=Tr T^m=λ₀^m(1+s_m), κ=2log(1+s_t)−log(1+s_{2t}). Since s_t²≥s_{2t} (square of a sum of nonnegative terms), (1+s_t)²≥1+s_{2t}, so 0≤κ≤2log(1+s_t). Correct.

**A2. Z₂ two squares.** Vertices 0,1,4,3 (square A) and 1,2,5,4 (square B), shared edge 1–4. The code's cycle masks are correct (A={0,1,2,3}, B={1,4,5,6}, A⊕B={0,2,3,4,5,6}). Even incidence at temporal links makes each wall layer f_j a mod-2 cycle of the theta graph, whose cycle space has dimension 7−6+1=2. Even incidence at a spatial link gives f_{j−1}⊕f_j=∂(caps_j), and ∂ is injective on the two faces, so the caps are unique. This gives Ẑ_m=Tr(DC)^m with C=[[1,v],[v,1]]^{⊗2}. At v=0, Ẑ_m=1+2u^{4m}+u^{6m}. The connected correction relative to two independent tubes is 2(u^{6t}−u^{8t})−(u^{12t}−u^{16t})+…, i.e. 2u^{6t}+O(u^{8t}). C≥0 with C≤(1+v)²I, so D^{1/2}CD^{1/2}≤(1+v)²D and λ₀≥C₀₀D₀₀=1; min–max gives s_m≤(1+v)^{2m}(2u^{4m}+u^{6m}). Correct.
*Reviewer check [A2]:* a third route, Tr[(64D)(9C)]^m·2^m in u128, equals all ten distinct surface numerators of the author's control. The min–max bound holds for u,v∈{0.1,…,0.9}×{0,…,0.9}, m=1..8 with exact 4×4 spectra; it is an equality at v=0.

**A3. SU(2) theta graph, temporal walls only.** Tr(P(K^{⊗7})^m)=∫∏_v dg_v ∏_e Σ_a ρ_a^m χ_a(g_v)χ_a(g_w). Orthogonality at the four bivalent vertices makes each outer path carry one label. At the two trivalent vertices ∫χ_aχ_bχ_c=1 exactly under the triangle and parity conditions. Each admissible ordered triple contributes once, with eigenvalue ρ_a³ρ_bρ_c³; (1,0,1) and (1,2,1) are both present. Equivalently the multiplicity of a coloring is the product of vertex intertwiner dimensions, all ≤1 here. No multiplicity is lost.
*Reviewer check [A1]:* intertwiner dimensions computed by exact Haar quadrature of characters for labels ≤12 (δ_ab at bivalent vertices; triangle+parity at trivalent vertices). ρ_a computed by Miller's backward recurrence r_{k−1}=1/(2k/β+r_k) for the successive ratios (not the power series used by the author, not quadrature). The triple sum written in the (i,j,k) parametrization up to label 80 reproduces all nine printed Ẑ_t and κ values to 4.8×10⁻¹³ (β=4, t=2: Ẑ=1.078180487450, κ=0.148036255346).

**A4. Bessel-ratio bound and closed form.** Differentiating e^{βx}(1−x²)^{k+1/2} and integrating over [−1,1] gives βE(1−x²)=(2k+1)Ex under the density ∝e^{βx}(1−x²)^{k−1/2}. With r=Ex and E x²≥r², one gets r²+(2k+1)r/β≤1, hence r≤exp[−asinh((k+1/2)/β)] (R16 line 13). For k≥1 this is ≤h=exp[−asinh(3/(2β))], so ρ_a=∏_{k=1}^{a} r_k≤h^a. The substitution a=i+j, b=i+k, c=j+k is a bijection onto admissible triples, and 3a+b+3c=4i+6j+4k. This gives Ẑ_m≤[(1−h^{4m})²(1−h^{6m})]⁻¹. Correct; [A1] also checks ρ_a≤h^a with the strong h for a≤80.

**A5. Truncation tail.** Termwise comparison of the I_{a+1} and I₁ series gives ρ_a≤(β/2)^a/(a+1)!, and the ratio of successive bounds is ≤6/35 for a≥33 at β≤12. The omitted weight is ≤3·34²·q²/(1−(6/35)²). [A1] evaluates this as 9.35×10⁻²³<10⁻²². The factor 34 for each of the two remaining path sums holds because Σ_b ρ_b^m≤Σ_b ρ_b²≤33+tail; at β=12, Σ_b ρ_b² equals 2.75. Correct; see E4.

**A6. Support counting.** For a labeling (a_e) of the spatial links of the 3-torus, the multiplicity of the eigenvalue ∏ρ_{a_e} on the physical space is ∏_v dim Inv(⊗_{e∋v}V_{a_e}). This is ≤∏_e(a_e+1)², and it is zero if any vertex has exactly one nontrivially labeled incident link. Hence every component of a contributing support Q has minimum degree ≥2, contains a cycle, and has ≥4 edges, because the periodic cubic graph of even side ≥4 is simple and bipartite (girth 4, including the straight winding cycles at side 4). With ρ_a^t≤y^a, the colorings of a fixed Q contribute ≤z^{|Q|}, z=Σ_{a≥1}(a+1)²y^a. A connected k-edge set containing a root yields, after doubling, an Euler tour of length 2k from the root, so there are ≤36^k such sets per root. Decomposing Q into its components and adding nonnegative overlapping terms gives Tr(B^t)−1≤∏_{S}(1+z^{|S|})−1≤exp[N(36z)⁴/(1−36z)]−1. Correct.
*Reviewer check [A4]:* exact enumeration of connected edge sets containing a fixed vertex. At side 4 the counts for k=1..7 are 6, 45, 380, 3390, 31296, 294617 and 2807460, all far below 36^k. Sets with every vertex of degree ≥2 first occur at k=4 (15 per vertex: 12 squares and 3 winding cycles, consistent with 240 total), with none at k≤3 or k=5. At side 6 the minimal admissible sets are the 12 squares through a vertex.

**A7. Magnetic comparison.** The physical transfer is X X* with X=V^{1/2}PB^{1/2} (V gauge invariant, P commuting with B), so its nonzero spectrum is that of T=PB^{1/2}VB^{1/2}P. V≤e^{γF} as a multiplication operator (τ≤1, γ≥0), so T≤e^{γF}PB in form sense, and min–max gives λ_j(T)≤e^{γF}λ_j(PB) index by index. ⟨1,T1⟩=∫V≥exp(γΣ∫τ)=1 by Jensen, since each spatial plaquette uses four distinct independent Haar links at side ≥2. Therefore s_t(T)≤Σ_{j≥1}λ_j(T)^t≤e^{tγF}[Tr(PB)^t−1]. All inequalities point the right way.
*Reviewer check [A3]:* continuous SU(2) on one spatial square (four temporal walls at β, one spatial plaquette at γ), with the exact transfer in the character basis of the holonomy (labels ≤60) and its full spectrum by Jacobi rotation. For β∈{1,2,5} and γ∈{0.1,1,3,10}: λ₀(T)≥∫V=2I₁(γ)/γ, λ_j(T)≤e^{γ}λ_j(B) for every j, and s_t(T)≤e^{tγ}(Tr B^t−1) for t=2,4,8. The bound is loose by up to 10²³ at γ=10, as expected, but it is never violated.

**A8. Asymptotic condition.** If D=4tα−tγF−log N→∞ then y→0, z/y→4 and e^{tγF}A≲144⁴exp(−D)→0. Correct. On the wording "for a sufficiently small constant": with γ=c/(βt³), F=24t³ and 4α≈6/β, D≈(6−24c)t/β−3log(2t). The constant that must be small is c=γβt³<1/4 asymptotically, and any β=o(t/log t) is then allowed. [A6] shows D growing for c=0.2 (12.6 at t=2⁷, 6.2×10⁷ at t=2³⁰) and diverging to −∞ for c=0.3. See E3.

**A9. The t=128 example.** h₀=(√26−1)/5<41/50 (2600<2601); (41/50)⁷<1/4; y≤h₀^{126}<2⁻³⁶; z/y=(4−3y+y²)/(1−y)³<4·32³/31³<5; 36z<2⁻²⁸; A<2²⁴·2⁻¹¹²(1+2⁻²⁷)<2⁻⁸⁷; e³²<3³²<2⁵¹; s_t<2⁵¹·2A<2⁻³⁵; κ≤2s_t<2⁻³⁴. Every step holds, and [A5] rechecks the integer inequalities. With the strong exponent the actual numbers are y=3.66×10⁻¹⁷, A=1.3×10⁻⁵⁰ and s_t≤1.0×10⁻³⁶. Here γ=1/(4F)=4.97×10⁻⁹, so the total magnetic action per slice is 1/4.

### Part B: independent derivation

**B1. Conditional one-link bridges.** P commutes with B and V, so Tr((VPB)^n)=Tr(P(VB)^n)=∫dg Tr(R(g)(VB)^n). At γ=0, Tr(R(g)B^n)=∏_e∫k_n(x,R_e x)dx=∏_e d_e(g). Expanding the kernels gives, for fixed g, independent edge paths with density ∏k₁(x_i,x_{i+1})·k₁(x_{n−1},R_e x₀)/d_e(g), and g has law ∝∏_e d_e(g). Hence M_n(γ)=Z_n(γ)/Z_n(0)=E_g E_{paths|g} exp(γΣ_pY_p), with E_g taken under the γ=0 seam law. Correct.

**B2. Seam relocation and zero mean.** k₁ is a class kernel, so k₁(R x,R y)=k₁(x,y), and Haar is R-invariant. The substitution (x₀,…,x_{n−1})↦(x₁,…,x_{n−1},R x₀) maps the fixed-g law to itself; I checked this by rewriting the first factor k₁(R⁻¹y_{n−1},y₀)=k₁(y_{n−1},R y₀). Plaquette traces are invariant because the four twists compose to conjugation at the base point. The central flip x↦−x on one whole path preserves the kernel and the twisted closure and reverses τ(U_p), so E_gY_p=0. Correct.

**B3. Uniform temporal holonomy factors.** k_m(x,y)=Σ_a(a+1)ρ_a^mχ_a(xy⁻¹) and |χ_a|≤a+1 give |k_m−1|≤ε_m uniformly, hence d_e(g)∈[1−ε_n,1+ε_n] for every g. The series bound by (1+y_m)/(1−y_m)³−1 follows from A4. Correct.

**B4. Two-time covariance.** With the seam in the complementary arc, the per-edge joint density of (x₀,x_k) is k_k(x,y)k_{n−k}(y,R x)/d_e. Write ∏_e k_{n−k}=1+δ with |δ|≤(1+ε_{n−k})⁴−1. The main term is the open stationary correlation h^k/4 with h=ρ₁⁴, because K^k maps each fundamental matrix coefficient to ρ₁^k times itself and E τ²=1/4. The error is at most ((1+ε)⁴−1)·∫∏k_k=(1+ε)⁴−1, and the denominator is ≥(1−ε_n)⁴. By stationarity C(k)=C(n−k). Summing h^{min(k,n−k)} gives (1+h)/(4(1−h)), and max(k,n−k)≥⌈n/2⌉ bounds the error terms. So Var_g(Y_p)=nΣ_kC(k)≤B_n. Correct. (Bounding |f(x)f(y)| by Cauchy–Schwarz against the open chain would reduce the error term by a factor four; this is immaterial.)

**B5. Four functions per link.** Given g, the edge paths are independent, each f_p=exp(γY_p) depends on four of them, and each spatial link lies in exactly four spatial plaquettes of the 3-torus. This is Finner's inequality with all exponents 1/4 and Σ_{p∋e}1/4=1. The iterated-Hölder proof in the note is complete (pad to four factors; the partial integrals carry the fourth powers). Correct.

**B6. Interpolation and window.** e^x≤1+x+x²e^{|x|}/2 with x=4γY_p, |Y_p|≤n, E_gY_p=0 and Var_g≤B_n gives (E_g e^{4γY_p})^{1/4}≤exp(2γ²e^{4|γ|n}B_n). The product over the F plaquettes gives log M_n≤2Fγ²e^{4|γ|n}B_n uniformly in g, and Jensen at fixed g gives log M_n≥0. κ(γ)−κ(0)=2log M_t−log M_{2t} is an identity, so κ(γ)≤κ(0)+4Fγ²e^{4|γ|t}B_t. For β=O(log t), 1−ρ₁⁴≥1−exp[−asinh(3/(2β))] gives 1/(1−h)=O(1+β), and nε_{⌈n/2⌉} is superpolynomially small, so B_t=O(t(1+β)). At γ=o((Ft(1+β))^{−1/2}) both t|γ| and Fγ²B_t tend to zero. Correct.
*Reviewer check [B1]:* exact continuous SU(2) on one spatial square (labels ≤60). The g-averaged variance E[Y²]=E_g Var_g(Y), computed from the character basis, is below B_n in all nine rows; it nearly saturates B_n at β=1, n=16 (4.027 against 4.072) and at β=5, n=64 (27.70 against 29.43). The exact log M_n(γ) satisfies 0≤log M_n≤2γ²e^{4γn}B_n for γ∈{0.01,0.1,0.5}.
*Reviewer check [B2]:* Z₂ two squares, where the shared link lies in two plaquettes. The Z₂ version of B_n has E f²=1, ε_m=u^m and h=u⁴. The exact log M_n=2n log cosh γ+log[Ẑ_n(u,tanh γ)/Ẑ_n(u,0)] stays below 2Fγ²e^{4γn}B_n for u∈{0.3,0.5,0.7}, n∈{4,8,16} and γ∈{0.01,0.05,0.2,1}. The largest ratio is 0.144.

**B7. The t=128 target.** (41/50)⁴<1/2 gives h<1/2. y₆₄<2⁻¹⁸ and y₁₂₈<2⁻³⁶ give ε₆₄<5·2⁻¹⁸<2⁻¹⁵ and ε₁₂₈<2⁻³³. Then t((1+ε₆₄)⁴−1)<640·2⁻¹⁵<1/32 and (1−ε₁₂₈)⁻⁴<(256/255)⁴<33/32, so B_t/t<(25/32)(33/32)<1. With 4γt=2⁻¹², 8Ftγ²=24·2³¹·2⁻⁴²=3/256, and κ<2⁻⁸⁵+3/256<1/80. Every step holds, and the coupling ratio 2⁻²¹/(2⁻²⁶/3)=96 is right. With the true ρ₁(5)=0.71934 the actual values are h=0.2678, B_t/t=0.433 and magnetic term 4Fγ²e^{4γt}B_t=0.00254 [A5/B3]. The total magnetic action per slice is Fγ=24.

**B8. Exponential-square bound.** ℓ=⌈log 64/α⌉ gives y_ℓ≤1/64 and ε_ℓ≤0.065≤1/8. The ℓ-step four-link kernel is ≥(7/8)⁴≥1/2 times Haar, so its Dobrushin coefficient is ≤1/2. The Doob increments within one residue class have conditional range ≤Σ2·2⁻ʲ=4, Hoeffding's lemma gives 2s², and Hölder over the ℓ classes gives exp(2ℓms²). The arc marginal has density ≤((9/8)/(7/8))⁴<3 relative to the open chain because at least ℓ closing transitions remain, and Cauchy–Schwarz over the two arcs gives C₀exp(4ℓns²), the Gaussian tail and E exp(Y²/(32ℓn))≤1+2C₀. Correct. It is not used for the window.

**B9. Q₈ control.** The replay is identical. The irreducible eigenvalues 1, 1/17 (three sign characters) and 3/17 (fundamental) follow from the weights 4, 1, 2 (row sum 17). The seam labels match the note: [1,2,3,4]=(+i,+j,+k,−1) and [4,0,4,0]=(−1,+1,−1,+1). The code asserts the twisted normalizer formula against the direct joint sum, and the two marked-trace evaluations against each other, so the integer agreement is meaningful.

### Findings

1. No loss of multiplicity (A3, A6). The theta-graph sum counts each admissible ordered coloring once with intertwiner multiplicity one. The all-lattice bound uses an upper bound ∏(a+1)² that cannot lose multiplicity.
2. No wrapping cycle shorter than four (A6). Side 2t≥4 is simple and bipartite, the side-4 winding cycles are four-edge cycles already included, and exact enumeration finds no admissible support with fewer than four edges.
3. No reversed transfer inequality (A7, B6). V≤e^{γF} gives an upper comparison, ∫V≥1 gives a lower bound on λ₀, and Jensen at fixed seam gives log M_n≥0. The continuous SU(2) spectra in [A3] confirm each direction numerically.
4. The conditional bridges, the uniform holonomy factors, the four-function Hölder step and the window of part B are correct as stated (B1–B6). The window requires β=O(log t), which the result states.
5. Both finite examples are correct, with a large margin in part A (s_t≤10⁻³⁶ against 2⁻³⁵) and a factor 4.6 in part B (0.0025 against 3/256).
6. Finite versus isotropic: see Result 3. Part B gives a uniform bound when the per-plaquette coupling γ is of order (Ftβ)^{−1/2}, the scale at which F independent plaquette fluctuations of variance O(tβ) stay of order one. Reaching γ=β needs a further factor of order t²(log t)^{3/2} in coupling, and both notes say this is open. The comparison discards log M_{2t}≥0 and with it the cancellation between the short and double covers.

Editorial items (non-blocking):

- E1. Part A (three places) and part B (one place) name the control file with a word that the program's writing rule replaces by "evidence" or "record".
- E2. The symbol h means exp[−asinh(3/(2β))] in part A and ρ₁⁴ in part B. A different letter in part B would avoid confusion when the two notes are read together.
- E3. Part A Result, line 11: "at β proportional to log t for a sufficiently small constant" should say that the constant is γβt³ (below 1/4 for large t), and could add that β=o(t/log t) also suffices (A8).
- E4. Part A, tail paragraph: one sentence should say why the other two path sums are bounded by 34 (thirty-three terms ≤1 plus the tail).
- E5. Part B cites f6e66a8, which is an ancestor of 7f9dd1c (allowed). The part A note in 7f9dd1c names the companion note by file name only; a relative link would match the other notes.

## Not done / not checked

- No Lean formalization of either operator argument; the statements stay **conjectured**.
- The continuous SU(2) checks of part B are averaged over the seam (E_g Var_g, exact log M_n). A fixed-seam continuous SU(2) computation was not done; fixed seams are covered only by the author's Q₈ control and by the paper argument.
- The exponential-square bound (B8) was checked on paper only.
- The cited notes R18 and R23 were opened only at the cited lines; their own results were not re-reviewed.
- No external calls, no GPU, no Docker.

## Questions for the strategist

1. Both windows are perturbative around the electric measure: part A needs γF=O(1/β) per slice, and part B needs Fγ²tβ=O(1). Should the next packet target a bound that keeps log M_{2t}−2log M_t small without bounding log M_{2t} from below by zero (the author's question), or is a time-direction estimate at vanishing γ/β of limited use for a seed that must hold in all four directions at γ=β?
2. See the last paragraph of the comparison below: should a packet try the lifting identity of YM-R67 in the conditional-bridge representation of part B, where deck invariance holds only up to the explicit per-link error ε_t?

## Comparison with YM-R67 (read after the verdicts above were committed at a5abd40)

YM-R67 is the independent Claude derivation on the isotropic question. It was read here at commit 3dd1e61 (`notes/YM-R67-periodic-cover.md`), which is not an ancestor of this branch and changes hash when gathered. It is not reviewed here; its statements remain as that note labels them.

- **Same leading term.** YM-R67 item 5 gives κ(t)=6(2t)³Σ_{r≠0}u_r^{4t}+… with u_{1/2}=I₂/I₁=ρ₁ for SU(2), that is 48t³ρ₁^{4t}=2Fρ₁^{4t}. In part A at γ=0 the four-edge supports are the F plaquette boundaries with fundamental labels and multiplicity one, so s_t≥Fρ₁^{4t} and κ≈2s_t carries the same 2Fρ₁^{4t}. Both notes treat the side-4 straight winding cycles the same way: they are excluded for 2t≥6 and present at side 4.
- **Same sign of the cap correction.** YM-R67 finds the first correction −R_D from capped columns, which is negative. In part A's Z₂ two-square control, enabling the caps lowers κ at t=2 from 0.016018 to 0.012856 (u=1/2, v=1/3). The two mechanisms agree in sign: flux changes through spatial caps shift the excited level down relative to the vacuum.
- **Same obstruction, different escape.** YM-R67 item 6 says that any anchored absolute bound carries (2t)³, so the exponent of the cheapest winding excitation must beat 3log(2t). Part A's condition 4tα−tγF−log N→∞ is this requirement, with link energy α≈3/(2β). Part A meets it because the electric link gap stays at order 1/β≫log t/t when β∝log t and the spatial coupling vanishes. YM-R67 meets it only at strong isotropic coupling (β<0.0024). On the November trajectory, where the gap in lattice units is of order 1/t, both fail for the same reason.
- **Complementary mechanisms.** YM-R67's lifting identity κ=2R_B−R_D cancels every cluster of trivial monodromy, including all bulk magnetic clusters. That is exactly the "relative estimate after cancellation of the common bulk free energy" asked for in part A's question to the strategist. Part B's bound loses that cancellation at log M_{2t}≥0. The identity needs activities that are exactly deck-invariant and an absolutely convergent expansion. In part B's representation the magnetic activities are dressed by electric bridges of period t or 2t, so deck invariance holds only up to the explicit uniform error |k_m−1|≤ε_m per link. This is the kind of finite-volume correction that YM-R67 item 6 says would need its own bound, and here it is explicit and exponentially small in t. Whether a polymer expansion in γ around the bridge measure converges, uniformly in F, with this error, was not examined.
