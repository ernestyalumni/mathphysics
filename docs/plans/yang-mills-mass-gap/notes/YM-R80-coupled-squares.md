# The Wilson transfer on two adjacent SU(2) spatial squares

Request R-33 of the PI. Author: Claude Opus 5.5, tracker session `claude-r80`. Base: `8b890ac`, with the single-square calculation of `notes/YM-R79-square-endpoint.md`. Checkpoint version: geometry, gauge fixing, the exact transfer and its Gaussian limit. The parallel Codex calculation on the same geometry was not read before this checkpoint.

## Result

Geometry throughout: the open 1-by-2 spatial rectangle (six vertices, seven links, two plaquettes), SU(2), periodic Euclidean time of m steps, equal electric and magnetic Wilson couplings β, normalized Haar measure.

1. **Exact transfer.** In the tree gauge whose tree contains the shared link, the physical Hilbert space is L²(SU(2)², Haar) restricted to functions invariant under simultaneous conjugation of the two chord holonomies A, B. On it the Wilson transfer is, up to a constant that cancels in every ratio Z_{2m}/Z_m²,

       T_β = e^(−2β) V^(1/2) ρ(C_A)³ ρ(C_B)³ ρ(C_AB) V^(1/2),     V = exp[β(τ(A)+τ(B))],

   where τ is half the trace, ρ(C) acts on spin j by ρ_{2j+1} = I_{2j+1}(β)/I₁(β), C_A and C_B are the Casimirs of A and B, and C_AB is the Casimir of the simultaneous right translation (A,B) → (Ah,Bh). The six unshared links give the cubes; the shared link gives the single factor ρ(C_AB); the residual color projection is the average over simultaneous conjugation, built into the kernel (2) below.
2. **Gaussian limit.** At large β, in the variables y = √β log(A,B), the transfer tends to an SO(3)-projected Gaussian with electric matrix M = [[4,1],[1,4]] (orientation of the section below). Its modes are the outer-boundary flux (stiffness 3) and the shared-edge flux (stiffness 5). The normalized physical spectrum is {t₃^(2i+k) t₅^(k+2j)}, i,j,k ≥ 0, with t_μ + 1/t_μ = μ+2.
3. **Softer physical excitation.** Yes. The lowest physical (color-singlet) ratio is t₃² = (23−5√21)/2 = 0.0435608, gap 2 arccosh(5/2) = 3.13360, against q² = 17−12√2 = 0.0294373, gap 2 arccosh 3 = 3.52549, on the single square. The soft mode does not involve the shared link; the shared link fixes the second and third levels t₃t₅ = 0.0304507 and t₅² = 0.0212862.
4. **Gaussian trace defect.** H_m^∞ = Σ_x log[(1+x^m)/(1−x^m)] over x ∈ {t₃², t₃t₅, t₅²}; H₂^∞ = 0.0065558, against 0.0017331 on the square. B_∞² = Σ_{j≥2}(η_j/η₁)² → 0.0032856, B_∞ = 0.05732.
5. **Open strips 1-by-n (Gaussian).** The lowest physical ratio is t(μ₁)² with μ₁ = 4 − 2cos(π/(n+1)); it increases strictly with n to (2−√3)² = 0.0717968, and the gap decreases to 2 arccosh 2 = 2.63392. The limit is set by the width of one lattice spacing.

(Checkpoint: the Hilbert–Schmidt comparison, the all-period bound and the finite-group normalization check are in progress; see "Resume here".)

## Labels

- Item 1: **conjectured** (paper derivation in this note; finite-group normalization check in progress).
- Items 2 to 5: **conjectured** for the identification of the large-β limit with the Gaussian; the spectra of the Gaussian operators themselves are elementary (Mehler's formula and the invariant theory of two vectors in R³) and are also **conjectured** pending review.

## Geometry and spanning-tree gauge

Label the vertices v_{ij}, i ∈ {0,1,2}, j ∈ {0,1}, and orient the links

    b₁: v00→v10,  b₂: v10→v20,  t₁: v01→v11,  t₂: v11→v21,
    ℓ: v00→v01,   s: v10→v11 (shared),   r: v20→v21.

A link variable transforms as U_e → g_{s(e)} U_e g_{t(e)}^(−1). The two plaquettes, read counterclockwise, are P_L = U_{b1}U_sU_{t1}^(−1)U_ℓ^(−1) and P_R = U_{b2}U_rU_{t2}^(−1)U_s^(−1); the shared link enters P_L as U_s and P_R as U_s^(−1).

Root o = v10 and take the tree 𝒯 = {b₁, ℓ, b₂, r, s}; the chords are t₁ and t₂. With the triangular change of variables of `notes/YM-R13-boundary-information.md` (tree path products G_v from o, chord variables W_e = G_{s(e)}U_eG_{t(e)}^(−1)) the chord variables are

    A := W_{t1} = U_{b1}^(−1) U_ℓ U_{t1} U_s^(−1),      B := W_{t2}^(−1) = U_{b2} U_r U_{t2}^(−1) U_s^(−1).

A is the left square traversed clockwise from o, B the right square traversed counterclockwise from o; both are loops based at o whose last step is the shared link traversed downward. Thus τ(A) = τ(P_L), τ(B) = τ(P_R), and A B^(−1) = U_{b1}^(−1)U_ℓU_{t1}U_{t2}U_r^(−1)U_{b2}^(−1) is the outer boundary of the rectangle, in which the shared link cancels. The map from the seven links to (G_v, A, B) is bijective and carries product Haar measure to product Haar measure (R13). A gauge-invariant function of the links is F(A,B) with F invariant under the residual root transformation

    (A, B) → (g A g^(−1), g B g^(−1)),       g = g_o ∈ SU(2).                (1)

The physical Hilbert space is H = L²(SU(2)², Haar)^(Ad), the subspace of functions invariant under (1). Its residual color projection P is the average over g in (1).

## The exact transfer

Write τ = tr/2, a₀(β) = 2I₁(β)/β, and k(g) = e^(βτ(g))/a₀(β), the normalized single-link Wilson density; k is a positive class function with ∫k = 1 and convolution eigenvalue ρ_d = I_d(β)/I₁(β) on the d-dimensional representation (`notes/YM-R79-square-endpoint.md`). Denote by k^(*n) the n-fold convolution. With the temporal plaquette U_e g_{t(e)} U′_e^(−1) g_{s(e)}^(−1) between consecutive slices U, U′ and time links g_v, the electric kernel restricted to tree-gauge configurations is obtained by integrating the four degree-two vertices v00, v01, v20, v21 (each integration is a convolution of class functions) and keeping the time links at the two trivalent vertices, h = g_{v10} and h′ = g_{v11}:

    𝒦((A,B),(A′,B′)) = ∫∫ dh dh′ k(h′h^(−1)) k^(*3)(A h′ A′^(−1) h^(−1)) k^(*3)(B h′ B′^(−1) h^(−1)).     (2)

The factor k(h′h^(−1)) is the shared link; the two triple convolutions are the left and right paths of three links each. Substituting h′ = uh shows that 𝒦 is the composition of three commuting operations on L²(SU(2)²): the residual color average P over h, the convolutions k^(*3) in A and in B separately, and the convolution by k(u) of the simultaneous right translation (A,B) → (Au,Bu). Equivalently

    𝒦 = P ρ(C_A)³ ρ(C_B)³ ρ(C_AB),                                              (3)

where ρ(C) is the function of a Casimir with value ρ_{2j+1} on spin j. These operators commute: bi-invariant Casimirs of A and of B commute with every translation of A or B, and all three commute with the simultaneous conjugation. On invariant functions simultaneous right and left translations agree, since F(Ah^(−1), Bh^(−1)) = F(h^(−1)A, h^(−1)B) by (1). The kernel (2) is strictly positive and continuous for every β ≥ 0, and invariant under (1) in each argument separately, so 𝒦 = P𝒦P.

The spatial plaquettes give the multiplier V(A,B) = exp[β(τ(A)+τ(B))]. Collecting the constants of the Wilson action S = βΣ_p(1−τ(U_p)), the lattice partition function on the rectangle times a circle of m steps is

    Z_m = (e^(−β) a₀)^(7m) Tr_H (T_β^m),     T_β = e^(−2β) V^(1/2) 𝒦 V^(1/2),

and the prefactor cancels from H_m = 2 log Z_m − log Z_{2m}. Every power trace is finite: T_β is positive, its kernel is continuous on a compact space, and it is trace class. At β = 0, k ≡ 1 and T₀ is the projection onto constants. For β > 0 the kernel on the quotient by (1) is strictly positive, so by Jentzsch's theorem the top eigenvalue η₁ is simple and every other eigenvalue is strictly smaller.

**Spin-network form.** For doubled spins a, b and J in a⊗b put ψ_{aJb}(A,B) = Tr[P_J (D^a(A) ⊗ D^b(B))], P_J the projection onto spin J. These functions are invariant under (1), and they form a complete orthogonal basis of H with ‖ψ_{aJb}‖² = d_J/(d_a d_b), d_x = x+1. Indeed an invariant matrix coefficient Tr[X(D^a(A)⊗D^b(B))] needs X to commute with D^a(g)⊗D^b(g), so X is a combination of the P_J. Under (A,B) → (Ah,Bh), ψ_{aJb} transforms in the spin-J matrix coefficients of h. Hence

    ρ(C_A)³ ρ(C_B)³ ρ(C_AB) ψ_{aJb} = ρ_{a+1}³ ρ_{J+1} ρ_{b+1}³ ψ_{aJb}.

The shared link carries exactly the coupled spin J, once. For example ψ_{1,0,1} = τ(AB^(−1)) is the outer Wilson loop, eigenvalue ρ₂⁶ (six links; the shared link carries spin 0), while 4τ(A)τ(B) = ψ_{1,0,1} + ψ_{1,2,1} has the components J = 0 and J = 1 (doubled 2), with eigenvalues ρ₂⁶ and ρ₂⁶ρ₃.

## The Gaussian limit

Write A = exp(i α_A·σ), |α_A| < π, so τ(A) = cos|α_A|, and set y_A = √β α_A ∈ R³; likewise for B. In these variables, as β → ∞:

- **Magnetic.** e^(−β)e^(βτ(A)) → e^(−|y_A|²/2), so e^(−2β)V^(1/2) → e^(−(|y_A|²+|y_B|²)/4).
- **One link.** The probability density of k in the y-coordinates tends to the standard Gaussian density on R³ (covariance I₃). Indeed normalized Haar measure is (2π²)^(−1)(sin|α|/|α|)² d³α, and β^(−1/2)e^(β cos(|y|/√β))/(2I₁(β)) → (π/2)^(1/2) e^(−|y|²/2), while (π/2)^(1/2)/(2π²) = (2π)^(−3/2).
- **Translations.** A right or left translation of A by exp(iu·σ/√β) shifts y_A by u to leading order (Baker–Campbell–Hausdorff, with an error O(β^(−1/2)) at fixed y, u). The three unshared links of each square shift only y_A, or only y_B; the shared link shifts both by the same u, because A and B both end with the shared link in the same direction.
- **Residual color.** Conjugation by g rotates y_A and y_B by the same Ad(g) ∈ SO(3).

Hence the electric part tends to a Gaussian convolution on R⁶ with covariance M ⊗ I₃,

    M = 3 e_A e_Aᵀ + 3 e_B e_Bᵀ + (e_A+e_B)(e_A+e_B)ᵀ = [[4, 1], [1, 4]],

followed by the SO(3) average P. (With both plaquettes counterclockwise, y_A → −y_A, the off-diagonal entry is −1, as in the abelian incidence count; the spectrum is the same.) In the orthonormal mode variables

    s = (y_A − y_B)/√2  (outer-boundary flux, log of AB^(−1)),   stiffness 3,
    h = (y_A + y_B)/√2  (shared-edge flux),                     stiffness 5,

the six outer links contribute 3 to each mode and the shared link contributes 0 to s and 2 to h. The limiting operator is

    T_∞ = P G,      G = ⊗_{components} g₃ ⊗ g₅,

where g_μ has kernel (2πμ)^(−1/2) exp[−x²/4 − (x−x′)²/(2μ) − x′²/4] on L²(R). For a kernel c·exp[−a(x²+x′²)+bxx′] Mehler's formula gives eigenvalues c(2πt/b)^(1/2) tⁿ with t+1/t = 4a/b. Here 4a/b = μ+2, and the eigenvalues of g_μ are t_μ^(n+1/2), n ≥ 0:

    t_μ = [(μ+2) − √(μ(μ+4))]/2,      t₄ = 3−2√2 = q,   t₃ = (5−√21)/2,   t₅ = (7−3√5)/2.

The square of `YM-R79` is the case of one vector of stiffness 4, with physical eigenvalues q^(3/2+2j).

**Physical spectrum.** G commutes with the diagonal rotation, so the nonzero spectrum of PG is that of G on rotation-invariant vectors. In the Fock description of the six oscillators the invariant states are the invariant polynomials in the creation vectors a_s†, a_h† ∈ C³. For two vectors in three dimensions these are freely generated by the three dot products a_s†·a_s†, a_s†·a_h†, a_h†·a_h†; a determinant needs three vectors. With η₁^∞ = (t₃t₅)^(3/2), the normalized physical traces are therefore

    Z̃(k) := Tr(T_∞^k)/(η₁^∞)^k = 1/[(1 − t₃^(2k))(1 − t₃^k t₅^k)(1 − t₅^(2k))].

The normalized eigenvalues are t₃^(2i+k) t₅^(k+2j), each triple (i,j,k) once:

| level | state | ratio η/η₁ | energy −log(ratio) |
|---|---|---|---|
| 1 | vacuum | 1 | 0 |
| 2 | two soft quanta, a_s†·a_s† | t₃² = (23−5√21)/2 = 0.0435608 | 3.13360 |
| 3 | one soft, one hard, a_s†·a_h† | t₃t₅ = 0.0304507 | 3.49165 |
| 4 | two hard quanta, a_h†·a_h† | t₅² = (47−21√5)/2 = 0.0212862 | 3.84969 |
| square | two quanta of stiffness 4 | q² = 17−12√2 = 0.0294373 | 3.52549 |

The single-quantum states, ratios t₃ and t₅, are color triplets and are removed by the residual projection; so is the single quantum q on the square. The lowest physical excitation of the rectangle is therefore softer than that of the square by the factor t₃²/q² = 1.4798, a lowering of the gap by 0.3919 lattice units. It is carried by the outer-boundary flux and is independent of the weight of the shared link: with weight w on the shared link the matrix is (3+w)I ± w off the diagonal, with eigenvalues 3 and 3+2w. The shared link enters only through t₅, i.e. through the third and higher levels and through every power trace.

**Trace defect of the Gaussian.** With U_m = Z̃(m) − 1 and the factorized form of Z̃,

    H_m^∞ = 2 log Z̃(m) − log Z̃(2m) = Σ_{x ∈ {t₃², t₃t₅, t₅²}} log[(1+x^m)/(1−x^m)],

three copies of the single-square expression log[(1+r^m)/(1−r^m)] of `YM-R79`. At m = 2 this is 0.0065558 (square: 0.0017331). The Hilbert–Schmidt ratio is B_∞² = Z̃(2) − 1 = 0.0032856, B_∞ = 0.05732 (square: 0.02945).

## Longer open strips

For the 1-by-n strip take the comb tree (all bottom links and all vertical links). The chord of each top link has the face below it as fundamental cycle. Removing a bottom or top link of face i separates exactly the chord i; removing the interior vertical link between faces i and i+1 separates the top vertex where chords i and i+1 meet. The same computation as above gives

    T_β = e^(−nβ) V^(1/2) P [∏_i ρ(C_i)^(2+δ_{i1}+δ_{in})] [∏_{i<n} ρ(C_{i,i+1})] V^(1/2),

where C_{i,i+1} is the Casimir of the translation of the two chords at their common vertex (a right translation of chord i and a left translation of chord i+1, in the orientation of the chords). For n = 2 this is the transfer above. In the Gaussian limit the electric matrix in face fluxes, with all faces counterclockwise, is the Gram matrix of the face–link incidence: 4 on the diagonal, −1 for adjacent faces. Its eigenvalues are μ_k = 4 − 2cos(kπ/(n+1)), k = 1, …, n.

A physical state needs total color spin zero. Quadratic invariants y_k·y_l of the mode vectors have ratio t_{μ_k}t_{μ_l}; cubic invariants det(y_k,y_l,y_m) need three distinct modes and have ratio t_{μ_k}t_{μ_l}t_{μ_m} < t_{μ_1}² (all t < 1). Hence the lowest physical ratio is t(μ₁)²:

| n | μ₁ | ratio t(μ₁)² | gap |
|---|---|---|---|
| 1 | 4 | 0.0294373 | 3.52549 |
| 2 | 3 | 0.0435608 | 3.13360 |
| 3 | 4−√2 = 2.58579 | 0.0527 | 2.943 |
| ∞ | 2 | (2−√3)² = 0.0717968 | 2 arccosh 2 = 2.63392 |

The ratio increases strictly with n, since μ₁ decreases and t_μ decreases in μ. It stays bounded away from one: the transverse width of one lattice spacing acts as a mass at the lattice scale, μ₁ ≥ 2. On an open L-by-L planar grid of plaquettes the same Gram matrix is 4 − (adjacency) with smallest eigenvalue 4 − 4cos(π/(L+1)) → 0, and the Gaussian physical gap closes like 2√2 π/(L+1): the massless behavior of the cubic Gaussian controls in R13 and Q01.

## Resume here

Done: geometry, tree gauge, residual projection, the exact transfer (2)–(3) and its spin-network diagonal, the Gaussian limit and its physical spectrum, the strip extension. Next: (i) the Hilbert–Schmidt convergence of the embedded transfer to T_∞ (domination by sup k^(*3) ≤ sup k ≤ Cβ^(3/2) and the magnetic Gaussian), hence the uniform all-period bound 0 ≤ H_m ≤ C s^(m−2) and the precise missing quantitative inequality; (ii) the exact finite-group check of the shared-edge normalization (quaternion group, reduced kernel (2) against the original seven-link transfer with all vertex averages, plus negative controls); (iii) finite-β levels and B_β from the spin-network transfer.
