# The Wilson transfer on two adjacent SU(2) spatial squares

Request R-33 of the PI. Author: Claude Opus 5.5, tracker session `claude-r80`. Base: `d31a23f`, with the single-square calculation of `notes/YM-R79-square-endpoint.md`. The parallel Codex calculation on the same geometry was not read before or during this work. Evidence: `ledger/evidence/YM-R80/` and the example `ym_r80_coupled_squares` of `Rust/exact-transfer`.

## Result

Geometry, unless a statement says otherwise: the open 1-by-2 spatial rectangle (six vertices, seven links, two plaquettes), gauge group SU(2), periodic Euclidean time of m steps, equal electric and magnetic Wilson couplings λ = β, normalized Haar measure; H_m = 2 log Z_m − log Z_{2m}.

1. **Exact transfer.** In the tree gauge whose tree contains the shared link, the physical space is L²(SU(2)²) restricted to functions of the two chord holonomies A, B that are invariant under simultaneous conjugation, and the transfer is T_β = e^(−2β) V^(1/2) P ρ(C_A)³ ρ(C_B)³ ρ(C_AB) V^(1/2), with V = exp[β(τ(A)+τ(B))]. The shared link is the single factor ρ(C_AB), C_AB the Casimir of the simultaneous translation (A,B) → (Ah,Bh); P is the residual color average. In the spin-network basis the electric part is diagonal, ρ_{a+1}³ ρ_{J+1} ρ_{b+1}³.
2. **Shared-edge normalization.** The configuration-space kernel (2) reproduces exactly, over the quaternion group (two couplings) and the binary dihedral group of order 12, the power traces Z₁, …, Z₄ of the original seven-link transfer with all six vertex averages, and Z₁ of a brute-force lattice sum. Omitting the shared-link kernel, doubling it, or omitting the color average changes the purities.
3. **Softer physical excitation: yes.** The small-field Gaussian has electric matrix [[4,1],[1,4]]: the outer-boundary flux (stiffness 3) and the shared-edge flux (stiffness 5). Its color-singlet sector is a free system of three composite oscillators with ratios t₃² = (23−5√21)/2 = 0.0435608, t₃t₅ = 0.0304507, t₅² = (47−21√5)/2 = 0.0212862, where t_μ+1/t_μ = μ+2. The lowest physical gap is 2 arccosh(5/2) = 3.13360 against 2 arccosh 3 = 3.52549 on the square (ratio q² = 0.0294373). The soft mode avoids the shared link; the shared link fixes t₅.
4. **Gaussian trace defect.** H_m^∞ = Σ_{x∈{t₃², t₃t₅, t₅²}} log[(1+x^m)/(1−x^m)]; H₂^∞ = 0.0065558 (square: 0.0017331); B_∞² = Σ_{j≥2}(η_j/η₁)² = 0.0032856, B_∞ = 0.057320.
5. **All-period bound.** The rescaled transfer converges in Hilbert–Schmidt norm to the projected Gaussian. Hence η₂/η₁ → t₃², B_β → B_∞, H_m → H_m^∞, and there are C < ∞, s < 1 with 0 ≤ H_m ≤ C s^(m−2) for every β ≥ 0 and m ≥ 2. The constants are not explicit.
6. **Finite couplings.** For 0.5 ≤ β ≤ 24 the floating-point spectrum approaches every Gaussian level. Its largest values on this grid occur near β = 4: η₂/η₁ = 0.0459, B = 0.0627, H₂ = 0.0078. At every grid point with β ≥ 1 the rectangle ratio exceeds the square ratio.
7. **Missing inequality.** No pointwise sandwich of kernels can give an all-period bound, since mismatched top eigenvalues enter H_m with weight m. What is missing is an explicit relative Hilbert–Schmidt distance ‖T̃_β − T_∞‖_HS ≤ ε₀ η₁(T_∞) for β ≥ β₀, together with certified values on [0, β₀]. Already ε₀ = 0.01 would give B ≤ 0.2102 and H_m ≤ 2(0.2102)^m for all m ≥ 2.
8. **Open strips 1-by-n (Gaussian).** The lowest physical ratio is t(μ₁)², μ₁ = 4−2cos(π/(n+1)). It increases strictly with n to (2−√3)² = 0.0717968, gap 2 arccosh 2 = 2.63392: a lattice-scale gap of the width-one geometry. For each fixed n the compact transfer has the same large-β limit. Nothing is uniform in n.

## Labels

- Items 1, 3, 4, 5, 7, 8: **conjectured** (paper derivations in this note, pending review). The Gaussian spectra in 3, 4 and 8 rest on Mehler's formula and the invariant theory of vectors in R³; their numerical values are evaluations of closed forms (`gauss.txt`).
- Item 2: **reproduced**. It is an exact rational identity recomputed by three independent methods; evidence in `shared-edge-*.txt`.
- Item 6: **conjectured** (floating-point numerics with truncation and symmetry checks, not interval-certified). The rectangle values r₂, r₃ and the square ratios at β = 2, 4, 6, 8, 12, 16 agree in every printed digit with the unmerged two-square calculation of YM-R72. The rectangle code ports that calculation's matrix elements, so this is a reproduction of the computation, not an independent method. The square ratios come from the separate character-basis formula of YM-R79.

## Geometry and spanning-tree gauge

Label the vertices v_{ij}, i ∈ {0,1,2}, j ∈ {0,1}, and orient the links

    b₁: v00→v10,  b₂: v10→v20,  t₁: v01→v11,  t₂: v11→v21,
    ℓ: v00→v01,   s: v10→v11 (shared),   r: v20→v21.

A link variable transforms as U_e → g_{s(e)} U_e g_{t(e)}^(−1). The two plaquettes, read counterclockwise, are P_L = U_{b1}U_sU_{t1}^(−1)U_ℓ^(−1) and P_R = U_{b2}U_rU_{t2}^(−1)U_s^(−1); the shared link enters P_L as U_s and P_R as U_s^(−1).

Root o = v10 and take the tree 𝒯 = {b₁, ℓ, b₂, r, s}; the chords are t₁ and t₂. With the triangular change of variables of `notes/YM-R13-boundary-information.md` (tree path products G_v from o, chord variables W_e = G_{s(e)}U_eG_{t(e)}^(−1)) put

    A := W_{t1} = U_{b1}^(−1) U_ℓ U_{t1} U_s^(−1),      B := W_{t2}^(−1) = U_{b2} U_r U_{t2}^(−1) U_s^(−1).

A is the left square traversed clockwise from o, B the right square traversed counterclockwise from o; both are loops based at o whose last step is the shared link traversed downward. Thus τ(A) = τ(P_L), τ(B) = τ(P_R) for τ = tr/2, and A B^(−1) = U_{b1}^(−1)U_ℓU_{t1}U_{t2}U_r^(−1)U_{b2}^(−1) is the outer boundary of the rectangle, from which the shared link cancels. The map from the seven links to (G_v, A, B) is bijective and carries product Haar measure to product Haar measure (R13). A gauge-invariant function of the links is F(A,B) with F invariant under the residual root transformation

    (A, B) → (g A g^(−1), g B g^(−1)),       g = g_o ∈ SU(2).                (1)

The physical Hilbert space is H = L²(SU(2)², Haar)^(Ad), the subspace of functions invariant under (1). The residual color projection P is the average over g in (1).

## The exact transfer

Write a₀(β) = 2I₁(β)/β and k(g) = e^(βτ(g))/a₀(β), the normalized single-link Wilson density. It is a positive class function with ∫k = 1 and convolution eigenvalue ρ_d = I_d(β)/I₁(β) on the d-dimensional representation (`notes/YM-R79-square-endpoint.md`). Denote by k^(*n) the n-fold convolution. Between consecutive slices U, U′ with time links g_v the temporal plaquette of e is U_e g_{t(e)} U′_e^(−1) g_{s(e)}^(−1). Restrict both slices to tree-gauge configurations. Integrating the four degree-two vertices v00, v01, v20, v21 (each integration is a convolution of class functions) and keeping the time links h = g_{v10}, h′ = g_{v11} at the two trivalent vertices gives the electric kernel

    𝒦((A,B),(A′,B′)) = ∫∫ dh dh′ k(h′h^(−1)) k^(*3)(A h′ A′^(−1) h^(−1)) k^(*3)(B h′ B′^(−1) h^(−1)).     (2)

The factor k(h′h^(−1)) is the shared link; the two triple convolutions are the left and right paths of three links each. Substituting h′ = uh shows that 𝒦 is the composition of three commuting operations on L²(SU(2)²): the color average P over h, the convolutions by k^(*3) in A and in B separately, and the convolution by k(u) of the simultaneous right translation (A,B) → (Au,Bu). Equivalently

    𝒦 = P ρ(C_A)³ ρ(C_B)³ ρ(C_AB),                                              (3)

where ρ(C) is the function of a Casimir with value ρ_{2j+1} on spin j. The bi-invariant Casimirs of A and of B commute with every translation of A or B, and all three commute with simultaneous conjugation. On invariant functions simultaneous right and left translations agree, since F(Ah^(−1), Bh^(−1)) = F(h^(−1)A, h^(−1)B) by (1). The kernel (2) is continuous and strictly positive for every β ≥ 0. It is invariant under (1) in each argument separately, so 𝒦 = P𝒦P.

The spatial plaquettes give the multiplier V(A,B) = exp[β(τ(A)+τ(B))]. For the Wilson action S = βΣ_p(1−τ(U_p)) the partition function of the rectangle times a circle of m steps is

    Z_m = (e^(−β) a₀)^(7m) Tr_H (T_β^m),     T_β = e^(−2β) V^(1/2) 𝒦 V^(1/2),

and the prefactor cancels from H_m. The operator T_β is positive and trace class, with a continuous kernel on a compact space. At β = 0, k ≡ 1 and T₀ is the projection onto constants. For β > 0 the kernel on the quotient by (1) is strictly positive, so by Jentzsch's theorem the top eigenvalue η₁ is simple and every other eigenvalue is strictly smaller.

**Spin-network form.** For doubled spins a, b and J in a⊗b put ψ_{aJb}(A,B) = Tr[P_J (D^a(A) ⊗ D^b(B))], P_J the projection onto spin J. An invariant matrix coefficient Tr[X(D^a(A)⊗D^b(B))] needs X to commute with D^a(g)⊗D^b(g), so X is a combination of the P_J. Hence the ψ_{aJb} form a complete orthogonal basis of H, with ‖ψ_{aJb}‖² = d_J/(d_a d_b), d_x = x+1. Under (A,B) → (Ah,Bh), ψ_{aJb} transforms in the spin-J matrix coefficients of h, so

    ρ(C_A)³ ρ(C_B)³ ρ(C_AB) ψ_{aJb} = ρ_{a+1}³ ρ_{J+1} ρ_{b+1}³ ψ_{aJb}.

The shared link carries exactly the coupled spin J, once. For example ψ_{1,0,1} = τ(AB^(−1)) is the outer Wilson loop, with eigenvalue ρ₂⁶ (six links; the shared link carries spin 0). The product 4τ(A)τ(B) = ψ_{1,0,1} + ψ_{1,2,1} has the components J = 0 and J = 1 (doubled 2), with eigenvalues ρ₂⁶ and ρ₂⁶ρ₃. The multiplier V couples the basis through 6j symbols; the finite-coupling computation below uses the matrix elements of the unmerged YM-R72 calculation, which are nonnegative, and checks them again.

## The shared-edge normalization check

Kernel (2) is a statement about any compact group with a class-function plaquette weight. It is tested exactly over two finite subgroups of SU(2): the quaternion group Q₈ and the binary dihedral group of order 12. The weight is w(g) = (a/b)^(2(1−τ(g))), as in the Q₈ controls of R13, with a/b a rational stand-in for e^(−β). Three computations of Z_m use normalized counting measure.

1. *Original transfer.* On the seven-link space G⁷ apply V·⊗_e(convolution by w on link e) to the indicator functions of the gauge orbits. The orbits of the six vertex gauge groups are found by union-find under single-vertex moves by the two generators, with no tree gauge. The matrix of this operator on orbit indicators has Tr(N^m) = Tr over the gauge-invariant subspace.
2. *Reduced kernel.* Kernel (2) on G × G with V = w(A)w(B).
3. *Period one, no transfer.* The full lattice of the rectangle times one time step, all thirteen link variables, five spatial tree links fixed to the identity: a brute-force sum over |G|⁸ terms.

| group, a/b | orbits of G⁷ | Z₁, …, Z₄: methods 1 and 2 | Z₁: method 3 | Z₄/Z₂² correct | shared kernel → 1 | shared kernel → k*k | no color average |
|---|---|---|---|---|---|---|---|
| Q₈, 1/2 | 28 | equal (exact) | equal | 0.997964761530 | 0.999986487107 | 0.999715232381 | 0.995542283951 |
| Q₈, 2/3 | 28 | equal (exact) | equal | 0.999983902139 | 0.999999986829 | 0.999999290566 | 0.999948605302 |
| Dic₃, 1/2 | 44 | equal (exact) | equal | 0.999160537009 | 0.999994235506 | 0.999893301509 | 0.997376170698 |

The orbit counts agree with Burnside's count of pairs modulo conjugation, (1/|G|)Σ_g|C(g)|². For example the exact Q₈ value at a/b = 1/2 is Z₁ = 5525997390521/2097152 with the integer-scaled weights. The three erroneous normalizations a reduced calculation could plausibly make all change the purity at both periods. This settles the bookkeeping of the shared link and of the residual color projection in (2) for nonabelian groups. Formula (3) for SU(2) is the Peter–Weyl form of the same kernel. Its large-β consequences are checked separately by the finite-coupling spectra below, where the two levels that depend on the shared link converge to the Gaussian values for weight one and not for weights zero or two.

## The Gaussian limit

Write A = exp(i α_A·σ), |α_A| < π, so that τ(A) = cos|α_A|, and set y_A = √β α_A ∈ R³; likewise for B. As β → ∞:

- **Magnetic.** e^(−β)e^(βτ(A)) → e^(−|y_A|²/2), so e^(−2β)V^(1/2) → e^(−(|y_A|²+|y_B|²)/4).
- **One link.** The probability density of k in the y-coordinates tends to the standard Gaussian density on R³. Normalized Haar measure is (2π²)^(−1)(sin|α|/|α|)² d³α, and β^(−1/2)e^(β cos(|y|/√β))/(2I₁(β)) → (π/2)^(1/2) e^(−|y|²/2), while (π/2)^(1/2)/(2π²) = (2π)^(−3/2).
- **Translations.** A right or left translation of A by exp(iu·σ/√β) shifts y_A by u to leading order (Baker–Campbell–Hausdorff, error O(β^(−1/2)) at fixed y, u). The three unshared links of each square shift only y_A, or only y_B. The shared link shifts both by the same u, because A and B both end with the shared link in the same direction.
- **Residual color.** Conjugation by g rotates y_A and y_B by the same Ad(g) ∈ SO(3).

Hence the electric part tends to a Gaussian convolution on R⁶ with covariance M ⊗ I₃,

    M = 3 e_A e_Aᵀ + 3 e_B e_Bᵀ + (e_A+e_B)(e_A+e_B)ᵀ = [[4, 1], [1, 4]],

followed by the SO(3) average P. With both plaquettes counterclockwise, y_A → −y_A and the off-diagonal entry is −1, as in the abelian incidence count; the spectrum is the same. In the orthonormal mode variables

    s = (y_A − y_B)/√2  (outer-boundary flux, the logarithm of AB^(−1)),   stiffness 3,
    h = (y_A + y_B)/√2  (shared-edge flux),                                stiffness 5,

the six outer links contribute 3 to each mode and the shared link contributes 0 to s and 2 to h. The limiting operator on L²(R⁶) is

    T_∞ = P G,   G(y, y′) = e^(−|y|²/4) γ_M(y − y′) e^(−|y′|²/4),                 (4)

where γ_M is the centered Gaussian density with covariance M ⊗ I₃. In the mode variables G is the tensor product of three copies of g₃ ⊗ g₅, where g_μ has kernel (2πμ)^(−1/2) exp[−x²/4 − (x−x′)²/(2μ) − x′²/4] on L²(R). For a kernel c·exp[−a(x²+x′²)+bxx′] Mehler's formula gives the eigenvalues c(2πt/b)^(1/2) tⁿ, n ≥ 0, with t+1/t = 4a/b. Here 4a/b = μ+2 and c(2πt/b)^(1/2) = t^(1/2), so g_μ has eigenvalues t_μ^(n+1/2), with

    t_μ = [(μ+2) − √(μ(μ+4))]/2,      t₄ = 3−2√2 = q,   t₃ = (5−√21)/2,   t₅ = (7−3√5)/2.

The square of YM-R79 is the case of one vector of stiffness 4, with physical eigenvalues q^(3/2+2j).

**Physical spectrum.** G commutes with the diagonal rotation, so the nonzero spectrum of PG is that of G on rotation-invariant vectors. In the Fock description of the six oscillators, the invariant states are the invariant polynomials in the creation vectors a_s†, a_h† ∈ C³. For two vectors in three dimensions these are freely generated by the three dot products a_s†·a_s†, a_s†·a_h†, a_h†·a_h†; a determinant needs three vectors, and the Gram entries of two vectors are algebraically independent. The color-singlet sector is therefore itself a free system of three oscillators. With η₁^∞ = (t₃t₅)^(3/2) the normalized physical traces are

    Z̃(k) := Tr(T_∞^k)/(η₁^∞)^k = 1/[(1 − t₃^(2k))(1 − t₃^k t₅^k)(1 − t₅^(2k))].

The normalized eigenvalues are t₃^(2i+k) t₅^(k+2j), each triple (i, j, k) once:

| level | state | ratio η/η₁ | energy −log(ratio) |
|---|---|---|---|
| 1 | vacuum | 1 | 0 |
| 2 | two soft quanta, a_s†·a_s† | t₃² = (23−5√21)/2 = 0.0435608 | 3.13360 |
| 3 | one soft and one hard quantum, a_s†·a_h† | t₃t₅ = 0.0304507 | 3.49165 |
| 4 | two hard quanta, a_h†·a_h† | t₅² = (47−21√5)/2 = 0.0212862 | 3.84969 |
| square | two quanta of stiffness 4 | q² = 17−12√2 = 0.0294373 | 3.52549 |

The single-quantum states, with ratios t₃ and t₅, are color triplets and are removed by the residual projection; so is the single quantum q on the square. The lowest physical excitation of the rectangle is therefore softer than that of the square, by the factor t₃²/q² = 1.47978, a lowering of the gap by 0.39190 lattice units. It is carried by the outer-boundary flux and does not depend on the weight of the shared link: with weight w on the shared link the matrix is (3+w) on the diagonal and w off it, with eigenvalues 3 and 3+2w. The shared link enters through t₅, that is through levels 3 and 4 and every power trace. For w = 0 level 3 would be t₃² again, for w = 2 it would be t₃t₇ = 0.0235.

**Trace defect.** With U_m = Z̃(m) − 1 and the factorized Z̃,

    H_m^∞ = 2 log Z̃(m) − log Z̃(2m) = Σ_{x ∈ {t₃², t₃t₅, t₅²}} log[(1+x^m)/(1−x^m)],

three copies of the single-square expression of YM-R79. At m = 2, 3, 4 the values are 6.5558·10⁻³, 2.4108·10⁻⁴, 9.3315·10⁻⁶ (square: 1.7331·10⁻³, 5.1018·10⁻⁵, 1.5018·10⁻⁶). The Hilbert–Schmidt ratio is B_∞² = Z̃(2) − 1 = 0.0032856, B_∞ = 0.057320 (square: 0.029450).

## Hilbert–Schmidt convergence and the all-period bound

**Embedding.** For β ≥ 1 let j_β(y) = (2π²)^(−1) β^(−3/2) (sin(|y|/√β)/(|y|/√β))² on the ball |y| < π√β, the Haar density in the coordinate y. The map (E_βF)(y_A, y_B) = [j_β(y_A) j_β(y_B)]^(1/2) F(exp(iy_A·σ/√β), exp(iy_B·σ/√β)), extended by zero outside the product of balls, is an isometry of L²(SU(2)²) into L²(R⁶). It intertwines simultaneous conjugation with the diagonal SO(3) action. Put T̃_β = E_β T_β E_β^*; it has the nonzero spectrum of T_β and ‖T̃_β‖_HS = ‖T_β‖_HS.

**Proposition 1.** ‖T̃_β − T_∞‖_HS → 0 as β → ∞, with T_∞ as in (4).

*Domination.* Convolution with a probability density does not increase the supremum. By (2), therefore, 𝒦 ≤ ‖k^(*3)‖_∞² ≤ ‖k‖_∞² = (βe^β/(2I₁(β)))² ≤ C₁² β³ for β ≥ 1, since e^(−β)I₁(β)√(2πβ) is continuous, positive and tends to one. Next, j_β ≤ (2π²)^(−1)β^(−3/2), and 1 − cos r ≥ 2r²/π² for |r| ≤ π gives e^(−2β)V(A,B)^(1/2)V(A′,B′)^(1/2) ≤ exp[−(|y|²+|y′|²)/π²]. Hence

    |T̃_β(y, y′)| ≤ (2π²)^(−2) C₁² exp[−(|y|²+|y′|²)/π²],

which is square integrable on R⁶ × R⁶ uniformly in β ≥ 1.

*Pointwise limit.* Since k^(*n) = Σ_d d ρ_d^n χ_d with χ_d(θ) = sin(dθ)/sin θ, at class angle θ = |z|/√β

    β^(−3/2) k^(*n) = Σ_d h · (dh) ρ_d^n sin(dh|z|) · h/sin(h|z|),     h = β^(−1/2).

YM-R79 proves ρ_d → e^(−x²/2) for dh → x and ρ_d ≤ C e^(−dh). By dominated convergence the Riemann sum tends to |z|^(−1)∫₀^∞ x e^(−nx²/2) sin(x|z|) dx = (π/2)^(1/2) n^(−3/2) e^(−|z|²/(2n)) = 2π² γ_n(z), locally uniformly in z, where γ_n is the centered Gaussian density with covariance n I₃. For fixed y, y′, h ∈ SU(2) and u = exp(iw·σ/√β), the element A u h A′^(−1) h^(−1) has √β times its class angle tending to |y_A + w − R_h y′_A|, where R_h = Ad(h); similarly for B. The density of k(u)du in w tends pointwise to γ₁, hence in L¹ by Scheffé's lemma. Bounded convergence over the compact h-integral then gives

    T̃_β(y, y′) → e^(−|y|²/4) ∫_{SO(3)} dR ∫ dw γ₁(w) γ₃(y_A + w − Ry′_A) γ₃(y_B + w − Ry′_B) e^(−|y′|²/4).

The inner integral is γ_M(y − Ry′): it is the density of (X_A − W, X_B − W) with X_A, X_B ~ γ₃ and W ~ γ₁ independent, whose covariance is M ⊗ I₃. This is the kernel of PG. Dominated convergence in L²(R⁶×R⁶) proves the proposition.

**Theorem 2 (all periods, rectangle).** (a) As β → ∞: η₂/η₁ → t₃², B_β² → B_∞² = 0.0032856, and H_m(β) → H_m^∞ for every m ≥ 2. (b) There exist s < 1 and C < ∞, independent of β ≥ 0 and m ≥ 2, with 0 ≤ H_m ≤ C s^(m−2). (c) For every B > B_∞ there is β(B) with H_m(β) ≤ 2B^m for all m ≥ 2 and β ≥ β(B).

*Proof.* (a) Hilbert–Schmidt convergence gives operator-norm convergence. It therefore gives convergence of each eigenvalue with multiplicity, and of the Hilbert–Schmidt norm. Power traces for m ≥ 2 converge by telescoping, with Hilbert–Schmidt bounds on two factors and operator norms on the rest, as in YM-R79. (b) Let U_m = Σ_{j≥2}(η_j/η₁)^m. Then 0 ≤ H_m = 2 log(1+U_m) − log(1+U_{2m}) ≤ 2U_m ≤ 2(η₂/η₁)^(m−2) B_β². The kernel of T_β is jointly continuous in (β, x, x′) on [0, β₁] × (SU(2)²)², hence Hilbert–Schmidt continuous in β. By Jentzsch the ratio η₂/η₁ is below one for β > 0, and it is zero at β = 0; η₁ ≥ ⟨1, T_β1⟩ > 0. So sup η₂/η₁ < 1 and sup B² < ∞ on [0, β₁]. Part (a) controls [β₁, ∞) for β₁ large. (c) follows from U_m ≤ B_β^m (ℓ² dominates ℓ^m) and part (a). ∎

## Finite couplings

The spin-network transfer K^(1/2) V K^(1/2) (same nonzero spectrum as T_β) was diagonalized in floating point, truncated to the states with K ≥ 10⁻²² (`spectrum-eps22.txt`). The cutoff 10⁻¹⁶ reproduces every printed digit at β = 4, 8, 16 (`spectrum-eps16.txt`), and the computed V is symmetric to 4·10⁻¹³. Here r_j = η_j/η₁. The interval for H₂ uses r₂, …, r₇ and the tail bound r₇²(B² − Σ_{j≤7} r_j²); it closes to the printed digits.

| β | r₂ | r₃ | r₄ | r₅ | B² | B | H₂ | square r |
|---|---|---|---|---|---|---|---|---|
| 0.5 | 0.000227 | 0.000227 | 0.000003 | 0.000000 | 0.0000001 | 0.00032 | 0.0000002 | 0.000227 |
| 1 | 0.002967 | 0.002948 | 0.000169 | 0.000006 | 0.0000175 | 0.00419 | 0.0000350 | 0.002948 |
| 2 | 0.023143 | 0.021901 | 0.003977 | 0.000389 | 0.0010313 | 0.03211 | 0.0020610 | 0.021912 |
| 3 | 0.042246 | 0.037499 | 0.011735 | 0.001388 | 0.0033337 | 0.05774 | 0.0066512 | 0.037631 |
| 4 | 0.045897 | 0.038988 | 0.016952 | 0.002314 | 0.0039273 | 0.06267 | 0.0078324 | 0.039117 |
| 5 | 0.045116 | 0.037058 | 0.019265 | 0.002419 | 0.0037943 | 0.06160 | 0.0075681 | 0.036961 |
| 6 | 0.044446 | 0.035571 | 0.020263 | 0.002273 | 0.0036640 | 0.06053 | 0.0073089 | 0.035263 |
| 8 | 0.043914 | 0.033952 | 0.020999 | 0.002111 | 0.0035327 | 0.05944 | 0.0070478 | 0.033406 |
| 12 | 0.043664 | 0.032601 | 0.021330 | 0.002014 | 0.0034336 | 0.05860 | 0.0068505 | 0.031866 |
| 16 | 0.043604 | 0.032004 | 0.021388 | 0.001978 | 0.0033919 | 0.05824 | 0.0067674 | 0.031188 |
| 24 | 0.043573 | 0.031450 | 0.021393 | 0.001948 | 0.0033538 | 0.05791 | 0.0066915 | 0.030562 |
| ∞ (Gaussian) | 0.043561 | 0.030451 | 0.021286 | 0.001898 | 0.0032856 | 0.05732 | 0.0065558 | 0.029437 |

Reading of the table. (i) At strong coupling the two lowest excitations are the single-square excitations of either square, split by the shared link: at β = 2 and 3, r₂ lies above the square value and r₃ below it. (ii) From β ≈ 4 on they reorganize into the soft and hard modes. Level 2 converges fastest. Level 3, which measures the shared link, satisfies r₃ − t₃t₅ ≈ 0.024/β (0.0035, 0.0022, 0.0016, 0.0010 at β = 8, 12, 16, 24). For shared-link weight zero or two its limit would be 0.0436 or 0.0235. Level 4 is within 1.1·10⁻⁴ of t₅² from β = 12 on. (iii) On this grid the largest values occur near β = 4: r₂ = 0.0459, B = 0.0627, H₂ = 0.0078. If these grid values were certified and the maximum in β were attained near the grid, the all-period bound would read H_m ≤ 2(0.063)^m for every m ≥ 2. That is not proved. (iv) At every grid point with β ≥ 1 the rectangle's r₂ exceeds the square's ratio at the same coupling. At β = 0.5 they agree to six digits.

## The quantitative comparison and the missing inequality

**Why a pointwise comparison fails.** For nonnegative kernels on a common space, pointwise domination T ≤ T′ implies Tr T^m ≤ Tr T′^m for every m. One might therefore sandwich the embedded compact transfer between Gaussian kernels, c₋G₋ ≤ T̃_β ≤ c₊G₊, with G_± of the form (4) and modified stiffnesses. This gives

    H_m ≤ 2 log Tr(c₊G₊)^m − log Tr(c₋G₋)^(2m) = 2m log[c₊η₁(G₊)/(c₋η₁(G₋))] + 2 log Z̃₊(m) − log Z̃₋(2m).

The first term grows linearly in m unless c₊η₁(G₊) = c₋η₁(G₋), that is, unless the sandwich is an identity. Moreover T̃_β vanishes outside a ball while Gaussians do not, so c₋G₋ ≤ T̃_β fails on R⁶ for every c₋ > 0. An all-period bound must instead control the normalized operator T_β/η₁. Theorem 2 does so through the two quantities η₂/η₁ and B_β, but only qualitatively.

**The missing inequality.** For a quantitative uniform bound it suffices to have:

(MI) explicit β₀ and ε₀ < 1 with ‖T̃_β − T_∞‖_HS ≤ ε₀ η₁(T_∞) for all β ≥ β₀, together with certified upper bounds for B_β on [0, β₀].

Given (MI), Weyl's inequality gives η₁(T̃_β) ≥ η₁^∞(1 − ε₀), and the triangle inequality gives ‖T̃_β‖_HS ≤ η₁^∞(√(1+B_∞²) + ε₀). Hence

    B_β² ≤ [(√(1+B_∞²) + ε₀)/(1 − ε₀)]² − 1,      H_m ≤ 2 B_β^m   (m ≥ 2, β ≥ β₀).

With B_∞² = 0.0032856 this gives B_β ≤ 0.0855, 0.2102, 0.4748 for ε₀ = 0.001, 0.01, 0.05. Even the crude ε₀ = 0.05 yields geometric decay in m. The proof of Proposition 1 shows what an explicit ε(β) needs. It needs an L² rate for the Riemann-sum (local limit) approximation of k^(*n), not only a pointwise limit, and the Baker–Campbell–Hausdorff error for A u h A′^(−1)h^(−1) at scale β^(−1/2). It also needs the errors of the Jacobian (sin r/r)² and of the magnetic expansion of 1 − cos r, and the tails |y| ≳ β^(1/4), where the domination by exp[−(|y|²+|y′|²)/π²] must be traded for a decaying error. Each error is of order β^(−1/2) or β^(−1) with computable constants. None is carried out here. On [0, β₀] the certified bound needs interval enclosures of B_β on a grid and a Hilbert–Schmidt modulus of continuity of β ↦ T_β. The table above suggests that the actual relative distance is small already at β ≈ 10, since B² is within 4.5% of its limit at β = 12. It also shows that the uniform constant is fixed near β = 4 rather than at the Gaussian end. **GAP:** the explicit ε(β) and the certified interval values.

## Longer open strips

For the 1-by-n strip take the comb tree (all bottom links and all vertical links). The chord of each top link has the face below it as fundamental cycle. Removing a bottom or top link of face i separates exactly chord i. Removing the interior vertical link between faces i and i+1 separates the top vertex at which chords i and i+1 meet. The computation leading to (2) and (3) gives

    T_β = e^(−nβ) V^(1/2) P [∏_i ρ(C_i)^(2+δ_{i1}+δ_{in})] [∏_{i<n} ρ(C_{i,i+1})] V^(1/2),

where C_{i,i+1} is the Casimir of the translation of chords i and i+1 at their common vertex: a right translation of one and a left translation of the other, in the orientation of the chords. These factors commute, since left and right translations of a chord commute. For n = 2 this is the transfer above. In the Gaussian limit the electric matrix in face fluxes, with all faces counterclockwise, is the Gram matrix of the face–link incidence: 4 on the diagonal, −1 for adjacent faces. Its eigenvalues are μ_k = 4 − 2cos(kπ/(n+1)), k = 1, …, n.

A physical state needs total color spin zero. The quadratic invariants y_k·y_l of the mode vectors have ratio t_{μ_k}t_{μ_l}. The cubic invariants det(y_k, y_l, y_m) need three distinct modes and have ratio t_{μ_k}t_{μ_l}t_{μ_m} < t_{μ_1}², since all t < 1. Higher invariants are products of these up to relations. Hence the lowest physical ratio is t(μ₁)² (`gauss.txt`):

| n | μ₁ | ratio t(μ₁)² | gap |
|---|---|---|---|
| 1 | 4 | 0.0294373 | 3.52549 |
| 2 | 3 | 0.0435608 | 3.13360 |
| 3 | 4−√2 = 2.58579 | 0.0526961 | 2.94321 |
| 5 | 2.26795 | 0.0619062 | 2.78214 |
| 10 | 2.08101 | 0.0685583 | 2.68007 |
| 100 | 2.00097 | 0.0717567 | 2.63447 |
| ∞ | 2 | (2−√3)² = 0.0717968 | 2 arccosh 2 = 2.63392 |

The ratio increases strictly with n, since μ₁ decreases and t_μ decreases in μ. It stays bounded away from one because μ₁ ≥ 2: the transverse width of one lattice spacing acts as a mass at the lattice scale.

*Rigor.* The Gaussian statements are exact for the limiting operators. For each fixed n the proof of Proposition 1 applies to the comb tree with n chords. The chord kernels are bounded by ‖k‖_∞, the remaining tree kernels integrate to one, and on the open planar strip V confines every chord variable. So for fixed n, η₂/η₁ of the compact transfer tends to t(μ₁(n))² as β → ∞ (**conjectured**, same proof). Nothing here is uniform in n. The two limits β → ∞ and n → ∞ have not been interchanged. For n ≥ 3 the invariant ring is no longer free, and the singlet trace is not a product of geometric series. The number of two-quantum singlets is n(n+1)/2, so B_∞(n) grows with n and the bound H_m ≤ 2B^m deteriorates with the length.

## Comparison with the Gaussian cubic controls

The free massive lattice scalar of `notes/YM-R13-boundary-information.md` has κ = Σ_k log[(1+e^(−ε_k))/(1−e^(−ε_k))], one term per oscillator. The rectangle formula H_m^∞ has exactly this form, with three composite color-singlet oscillators of energies 2ω₃, ω₃+ω₅ and 2ω₅ (ω_μ = arccosh(1+μ/2)) and ε = m·(energy). The color projection does not remove the structure of a free system on two squares; it replaces gluon quanta by singlet pairs. In R13 the decay of κ comes from a mass supplied by hand. Here it comes from the stiffness of a geometry one or two lattice spacings wide. In both cases it is not a property of the four-dimensional interacting theory.

The width-one geometry is what keeps the strip gap above 2 arccosh 2. On an open planar L-by-L grid of plaquettes the same Gram matrix is 4 − (adjacency), with smallest eigenvalue 4 − 4cos(π/(L+1)). The Gaussian singlet gap then closes like 2√2π/(L+1): 0.9727, 0.5205, 0.2690 at L = 8, 16, 32 (`gauss.txt`). At the seed's aspect ratio, period m = L/2, the product m·gap tends to √2π. A single free oscillator with this energy would cost log[(1+e^(−√2π))/(1−e^(−√2π))] = 0.0235 > 1/45. This is the massless scale obstruction of R13 (one free Maxwell polarization costs log coth(π/2) = 0.0865) and of `notes/YM-Q01-topological-field-theory-and-the-seed.md` (κ ≥ 1.94 for the free photon on the seed box). It refers to the order "Gaussian limit at fixed volume first". In the seed the coupling must instead run with the volume, so these controls bound neither side of the interacting question.

For the unrestricted cubic seed the method of this note does not extend directly. On the periodic cubic spatial graph the plaquettes do not span the cycle space, so V does not confine the winding (flat) holonomies. The domination step of Proposition 1 then fails in those directions. The Gaussian limit at fixed volume is also massless there. The single and double squares are controlled because they are small and open, not because of a mechanism that survives the cubic limit.

## Evidence

Build, from `Rust/exact-transfer` (one core, nice 19, under the shared CPU lock; build output in a private target directory):

    cargo build --release --offline -j 1 --example ym_r80_coupled_squares

Runs (each with `flock <cpu-check.lock> nice -n 19`):

    ym_r80_coupled_squares gauss                          > ledger/evidence/YM-R80/gauss.txt
    ym_r80_coupled_squares shared-edge q8 1 2             > ledger/evidence/YM-R80/shared-edge-q8-1-2.txt     # 3 s
    ym_r80_coupled_squares shared-edge q8 2 3             > ledger/evidence/YM-R80/shared-edge-q8-2-3.txt     # 3 s
    ym_r80_coupled_squares shared-edge dic3 1 2           > ledger/evidence/YM-R80/shared-edge-dic3-1-2.txt   # 76 s, 280 MB
    ym_r80_coupled_squares spectrum 1e-22 0.5 1 2 3 4 5 6 8 12 16 24 > ledger/evidence/YM-R80/spectrum-eps22.txt  # 2.5 min
    ym_r80_coupled_squares spectrum 1e-16 4 8 16          > ledger/evidence/YM-R80/spectrum-eps16.txt

Decisive lines:

    Z_1: seven-link 2635000.891933917999268 | reduced 2635000.891933917999268 | equal: true        (Q8, 1/2; also Z_2, Z_3, Z_4 equal)
    method 3 (...): Z_1 = 2635000.891933917999268 | equals method 1: true | equals method 2: true
    control (shared-link kernel replaced by 1): ... (differs: true), ... (differs: true)        (all three controls, all three runs)
    method 1 (seven-link transfer, union-find orbits): 44 gauge orbits of G^7                     (Dic3; Z_1..Z_4 equal)
    check: chi_1/2 elements, 6j formula vs Clebsch-Gordan sums: 455 elements, max |diff| = 5.884e-15
    beta  24.0 | basis  3438 | r2 0.043573 r3 0.031450 r4 0.021393 ... | B^2 0.0033538 ... | square r 0.030562
    B_inf^2 rectangle = 0.0032856098 (B = 0.05732024); square = 0.0008673033 (B = 0.02945001)

Sources opened in this session: `notes/YM-R79-square-endpoint.md` (character transfer, the bounds ρ_d ≤ Ce^(−dh) and the Fourier limit of ρ_d, the Hilbert–Schmidt argument), `notes/YM-R13-boundary-information.md` (tree-gauge change of variables, the Gaussian and finite-group controls), `notes/YM-Q01-topological-field-theory-and-the-seed.md` (free-photon control), `notes/YM-R78a-leading-cycle.md` (compact-transfer conventions), and the two-square section and code of the unmerged YM-R72 calculation (spin-network matrix elements, ported and rechecked here; its printed spectra used for comparison).

## Not done / not checked

- The explicit rate ε(β) of (MI) and certified (interval) values of B_β; hence no explicit C, s in Theorem 2. The finite-coupling numbers are floating point.
- The inequality r₂(rectangle) > r(square) at every β > 0 is observed at the grid points only, not proved.
- Formula (3) for SU(2) was not checked by an independent exact computation. The finite-group check tests kernel (2), and the SU(2) spectra test its large-β consequences numerically. The 6j matrix elements come from YM-R72 and were rechecked here against Clebsch–Gordan sums.
- No uniformity in the strip length n. No computation for n ≥ 3 beyond the Gaussian lowest mode. No treatment of the L-by-L grid beyond its Gaussian gap: its tree gauge has fundamental cycles that are not faces, and the nonabelian corrections there are not analyzed.
- Nothing here bounds the periodic cubic seed. No Lean formalization.

## Questions for the strategist

1. Is an explicit ε(β) for the rectangle worth the effort? The table indicates that the uniform constant is set near β = 4, where interval-certified values on a grid would suffice. The Gaussian end needs (MI) only with ε₀ of a few percent.
2. For the cubic target, which geometry should come next: an open cube (open in all directions, planar-like confinement of all cycles), or the periodic cubic graph, where the flat holonomies require a different domination?
