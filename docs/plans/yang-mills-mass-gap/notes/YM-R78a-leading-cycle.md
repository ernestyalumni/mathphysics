# The leading cycle term for width-one compact Wilson slabs

## Result

Consider a finite spatial graph with normalized Haar SU(2) links and identical width-one temporal slabs. Let g be the length of a shortest unoriented cycle, and N_g the number of distinct edge sets of such cycles. Use the separate electric edge and magnetic plaquette marks of R71, all evaluated at z. With m≥2 time slices, set H_m(z)=2 log Z_m(z)−log Z_{2m}(z), taking the germs that vanish at zero. For fixed positive electric coupling β the finite-volume calculation gives

    H_m(z) = 2 N_g Σ_{d≥2} [I_d(β)/I₁(β)]^(gm) z^(gm) + O(z^(gm+1)).

This includes a four-dimensional periodic Wilson box with spatial graph (Z/LZ)³, L≥5. There g=4 and N_g=3L³. The result allows the magnetic coupling to equal β at the physical endpoint. The coefficient is independent of the magnetic coupling. It is strictly positive. The remainder here is a Taylor germ at fixed volume and time period. No estimate for that remainder at z=1 or along a continuum tuning follows from this calculation.

## Size of the leading coefficient on running boxes

R71 uses the one-link bound ρ_d ≤ exp[−(d−1)α], with α=asinh(3/(2β)). For the leading coefficient this gives the explicit upper bound 2N_g/(exp(gmα)−1). On a four-dimensional box with spatial side L=2m and β=O(log m), it therefore goes to zero at most as a polynomial prefactor times exp(−c m/log m) for some c>0. This estimates one Taylor coefficient, whose degree itself grows with m. Controlling the accumulated higher degrees at z=1 is a separate requirement. If a complex domain estimate of the R74 type becomes available for this marking, its power of the conformal factor is 4m on these cubic graphs.

## The marked transfer

Use an orientation for each edge of the spatial graph. The boundary Hilbert space is the vertex-gauge-invariant subspace of L² of the product link Haar measure. At each edge e, J_e denotes independent Haar averaging on that edge and K_e denotes convolution with the normalized Wilson class density exp(βτ)/a₀, with τ half the fundamental trace. Set

    E(z) = ⊗_e [J_e+z(K_e−J_e)] on the gauge-invariant subspace,
    M(z)(x) = ∏_p [1+z(exp(λτ(U_p(x)))−1)],
    T(z) = M(z) E(z),       Z_n(z) = Tr[T(z)^n].

In the second formula M acts by multiplication. This is the left-slice convention of R71. At width one all spatial factors depend only on the starting boundary. The gauge projection commutes with both factors and gives the stated invariant-space trace. At z=0 the transfer is the rank-one projection onto constants. At z=1 it is the normalized Wilson transfer, whose normalization cancels in the short/double ratio. Finite-volume E(z) is a trace-class polynomial in z. For example, on a single unprojected edge each dimension-d irrep contributes d² matrix coefficients and its eigenvalue decays factorially at fixed β. A finite tensor product and the gauge projection preserve trace class. M(z) is an operator-norm polynomial on the compact link space.

## Why the shortest spatial cycle determines the power

In the Peter–Weyl decomposition on each edge, the trivial representation contributes eigenvalue 1 to E(z). A representation of dimension d≥2 contributes z ρ_d, where ρ_d=I_d(β)/I₁(β). Gauge invariance couples incident representation indices with an invariant tensor at each vertex. A vertex with just one incident nontrivial representation has no such tensor. Therefore the support of a nonconstant state contains a cycle. A self-loop counts twice at its vertex, and a pair of parallel edges can form a cycle of length two. At exactly g supported edges, the support is one shortest cycle. Its degree-two intertwiners force the same representation around the cycle, allowing duals on reversed edges. For each d there is one state, the character of the loop holonomy. Its electric eigenvalue is z^g ρ_d^g. In particular the degeneracy per cycle is one for each representation. On the cubic torus with L≥5 a closed walk of length four cannot wind. Each simple cycle of length four is the boundary of one elementary spatial plaquette.

For any trace-class operator B,

    (Tr B)^2 − Tr(B²) = 2 Tr(∧²B).

This follows by the antisymmetric projection on the tensor square and does not require normality. On the exterior square, ∧²E(z) is diagonal. Its first term is z^g S, supported on the exterior products of the vacuum with shortest-cycle states. Those eigenvalues of S are ρ_d^g. All other terms have strictly higher degree, in trace norm. Since ∧²M(0)=I, functoriality gives ∧²T(z)=z^g S+O(z^(g+1)) in trace norm. Apply the identity to B=T(z)^m. The numerator Z_m²−Z_{2m} starts with 2 z^(gm) Tr(S^m). Dividing by Z_{2m}=1+O(z) and taking log(1+(Z_m²−Z_{2m})/Z_{2m}) preserves that coefficient. This proves the formula without a choice of eigenvector branch.

## When the magnetic action first appears on one square

On the isolated four-edge cycle with its single plaquette, the gauge-invariant coordinate is the holonomy. In its character basis let Dχ_d=ρ_d⁴χ_d for d≥2 and D1=0. Then E(z)=P_const+z⁴D exactly. Write M(z)=I+zF with F multiplication by exp(λτ)−1. At m=2 the leading coefficient is 2Σρ_d⁸. The following coefficient, at degree nine, is

    4 Σ_{d≥2} ρ_d⁸ [⟨χ_d,Fχ_d⟩−⟨1,F1⟩].

Indeed the first two powers in ∧²T are z⁴S and z⁵(F⊗I+I⊗F)S on the antisymmetric subspace. The linear term of Z₄ is 4⟨1,F1⟩. Taking the quotient gives the displayed difference. The SU(2) product rule χ_d²=Σ_{j=0}^{d−1}χ_{2j+1} expresses the bracket as Σ_{j=1}^{d−1}∫exp(λτ)χ_{2j+1} dU. Each term equals 2(2j+1)I_{2j+1}(λ)/λ, positive for real λ≠0. Thus the magnetic coupling contributes at the very next degree on this geometry. A direct computation on the full one-variable character space independently gives the degree-eight result. Neither computation estimates the sum of all higher terms.

## Finite checks and interpretation

With β=1 and m=2, exact rational enclosures from the positive Bessel series give the following rounded coefficients.

| Spatial graph | First degree | Coefficient |
| --- | ---: | ---: |
| One spatial site with two self-loops and a commutator plaquette | 2 | 0.23702128682448 |
| One isolated square with four distinct vertices | 8 | 0.00002215763775763 |
| Periodic 5³ spatial graph | 8 | 0.00830911415911 |

For the one-site control an independent identity gives 4Σρ_d² = 2[I₀(2β)−I₀(β)²]/I₁(β)²−4, where the sum starts at d=2. This follows by taking the constant Fourier coefficient of exp(2β cos θ). A separate normalization check uses the group commutator of two independent Haar elements. Schur averaging gives Eχ_d([U,V])=1/d. The average of exp(βτ([U,V])) is therefore (exp β−I₀(β))/β, while the average under single-link Haar is 2I₁(β)/β.

Run `python3 cycle_control.py` in `ledger/evidence/YM-R78a`. The control compares the two compact formulas by rational interval arithmetic, enumerates the shortest cycles on small periodic cubic graphs, and builds a finite two-state transfer from the raw vertex gauge sum of a four-edge Z₂ square at nonzero magnetic coupling. The finite-group control checks an independent implementation of the support and trace algebra. Its numerical value belongs to a different group.

Status: finite-volume paper derivation with reproducible controls. The bare trajectory, increasing L and m, and the real physical endpoint require a uniform estimate on the full marked defect. The first coefficient and finite examples leave that estimate open.

## A compact endpoint check including the whole Taylor remainder

On the isolated square the full magnetic and electric transfer can also be enclosed directly at z=1. Set β=λ=1 and m=2. In the character basis K has diagonal ρ_d⁴ including the vacuum. The positive multiplication operator V=exp(τ) has entries

    V_de = Σ_{k=|d−e|+1, step 2}^{d+e−1} 2k I_k(1).

The compact Wilson traces are Tr[(VK)^n]. To control truncation at representation dimension D, use S=V^(1/2) K V^(1/2) and replace K by K restricted to d≤D, extended by zero, giving S_D. Then S−S_D is positive and its trace norm is at most 3Σ_{d>D}ρ_d⁴, since ||V||≤e<3. Both operator norms are at most 3. A telescoping expansion of the n-th powers bounds the trace error by n·3ⁿΣ_{d>D}ρ_d⁴. Positivity and eigenvalue monotonicity give Tr S_Dⁿ≤Tr Sⁿ. Cyclicity identifies Tr S_Dⁿ with the power trace of the D-dimensional matrix of VK after truncation. For this sign of λ the entries of that matrix are nonnegative, so outward entrywise bounds can be propagated through its powers.

At D=8, exact rational bounds on the Bessel series and the discarded dimensions give

    0.9999826185930443 ≤ Z₄/Z₂² ≤ 0.9999826185930444,
    0.000017381558 ≤ H₂(1) ≤ 0.000017381559 < 1/45.

The cost enclosure uses the positive series of −log(1−x), with x=1−Z₄/Z₂². Run `python3 -B square_endpoint.py` alongside the cycle check. This is a nonperturbative endpoint bound for a single open spatial square with periodic time. The four-dimensional periodic cubic graph calculation above controls its leading coefficient only.
