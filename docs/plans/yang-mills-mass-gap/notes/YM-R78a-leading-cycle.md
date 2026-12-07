# The leading cycle term for width-one compact Wilson slabs

## Result

Consider a finite spatial graph with normalized Haar SU(2) links and identical width-one temporal slabs. Let g be the length of a shortest unoriented cycle, and N_g the number of distinct edge sets of such cycles. Use the separate electric edge and magnetic plaquette marks of R71, all evaluated at z. With m≥2 time slices, set H_m(z)=2 log Z_m(z)−log Z_{2m}(z), taking the germs that vanish at zero. For fixed positive electric coupling β the finite-volume calculation gives

    H_m(z) = 2 N_g Σ_{d≥2} [I_d(β)/I₁(β)]^(gm) z^(gm) + O(z^(gm+1)).

This includes a four-dimensional periodic Wilson box with spatial graph (Z/LZ)³, L≥5. There g=4 and N_g=3L³. The coefficient formula holds for every finite real λ, including λ=β, as a Taylor expansion about z=0. The coefficient is independent of the magnetic coupling. It is strictly positive. The remainder here is a Taylor germ at fixed volume and time period. No estimate for that remainder at z=1 or along a continuum tuning follows from this calculation.

## Labels

**Conjectured** under the program’s paper-proof convention for the general coefficient formulas and the running-coupling bounds. **Reproduced** for the finite numerical enclosures. The independent Opus review of revision 4b36123 reproduced the arithmetic and the finite square transfer and requested clarifications of the scope.

## Size of the leading coefficient on running boxes

R71 uses the one-link bound ρ_d ≤ exp[−(d−1)α], with α=asinh(3/(2β)). For the leading coefficient this gives the explicit upper bound 2N_g/(exp(gmα)−1). On a four-dimensional box with spatial side L=2m and β=O(log m), it therefore goes to zero at most as a polynomial prefactor times exp(−c m/log m) for some c>0. This estimates one Taylor coefficient, whose degree itself grows with m. Controlling the accumulated higher degrees at z=1 is a separate requirement. If a complex domain estimate of the R74 type becomes available for this marking, its power of the conformal factor is 4m on these cubic graphs.

## The marked transfer

Use an orientation for each edge of the spatial graph. The boundary Hilbert space is the vertex-gauge-invariant subspace of L² of the product link Haar measure. At each edge e, J_e denotes independent Haar averaging on that edge and K_e denotes convolution with the normalized Wilson class density exp(βτ)/a₀, with τ half the fundamental trace. Set

    E(z) = ⊗_e [J_e+z(K_e−J_e)] on the gauge-invariant subspace,
    M(z)(x) = ∏_p [1+z(exp(λτ(U_p(x)))−1)],
    T(z) = M(z) E(z),       Z_n(z) = Tr[T(z)^n].

In the second formula M acts by multiplication. This is the left-slice convention of R71. At width one all spatial factors depend only on the starting boundary. The gauge projection commutes with both factors and gives the stated invariant-space trace. At z=0 the transfer is the rank-one projection onto constants. At z=1 it is the normalized Wilson transfer, whose normalization cancels in the short/double ratio. Finite-volume E(z) is a trace-class polynomial in z. For example, on a single unprojected edge each dimension-d irrep contributes d² matrix coefficients and its eigenvalue decays factorially at fixed β. A finite tensor product and the gauge projection preserve trace class. M(z) is an operator-norm polynomial on the compact link space.

## Why the shortest spatial cycle determines the power

In the Peter–Weyl decomposition on each edge, the trivial representation contributes eigenvalue 1 to E(z). A representation of dimension d≥2 contributes z ρ_d, where ρ_d=I_d(β)/I₁(β). Gauge invariance couples incident representation indices with an invariant tensor at each vertex. A vertex with just one incident nontrivial representation has no such tensor. Therefore the support of a nonconstant state contains a cycle. A self-loop counts twice at its vertex, and a pair of parallel edges can form a cycle of length two. At exactly g supported edges, the support is one shortest cycle. Its degree-two intertwiners force the same representation around the cycle, allowing duals on reversed edges. For each d there is one state, the character of the loop holonomy. Its electric eigenvalue is z^g ρ_d^g. In particular the degeneracy per cycle is one for each representation. On the cubic torus with L≥5 a closed walk of length four cannot wind. Each simple cycle of length four is the boundary of one elementary spatial plaquette. At L=5 there are also 3L² unoriented straight winding cycles of length five. Lifting the walk to the infinite cube shows that every one of its five steps must lie along the same axis. At L>5 an odd closed walk of length five could neither close in the lift nor wind. The degree-five states on L=5 have electric support orthogonal to the degree-four states. The trace against S^(m−1) therefore removes them at degree 4m+1 for m≥2.

For any trace-class operator B,

    (Tr B)^2 − Tr(B²) = 2 Tr(∧²B).

This follows by the antisymmetric projection on the tensor square and does not require normality. On the exterior square, ∧²E(z) is diagonal. Its first term is z^g S, supported on the exterior products of the vacuum with shortest-cycle states. Those eigenvalues of S are ρ_d^g. All other terms have strictly higher degree, in trace norm. Since ∧²M(0)=I, functoriality gives ∧²T(z)=z^g S+O(z^(g+1)) in trace norm. Apply the identity to B=T(z)^m. The numerator Z_m²−Z_{2m} starts with 2 z^(gm) Tr(S^m). Dividing by Z_{2m}=1+O(z) and taking log(1+(Z_m²−Z_{2m})/Z_{2m}) preserves that coefficient. This proves the formula without a choice of eigenvector branch.

## When the magnetic action first appears on one square

On the isolated four-edge cycle with its single plaquette, the gauge-invariant coordinate is the holonomy. In its character basis let Dχ_d=ρ_d⁴χ_d for d≥2 and D1=0. Then E(z)=P_const+z⁴D exactly. Write M(z)=I+zF with F multiplication by exp(λτ)−1. At m=2 the leading coefficient is 2Σρ_d⁸. The following coefficient, at degree nine, is

    4 Σ_{d≥2} ρ_d⁸ [⟨χ_d,Fχ_d⟩−⟨1,F1⟩].

Indeed the first two powers in ∧²T are z⁴S and z⁵(F⊗I+I⊗F)S on the antisymmetric subspace. The linear term of Z₄ is 4⟨1,F1⟩. Taking the quotient gives the displayed difference. The SU(2) product rule χ_d²=Σ_{j=0}^{d−1}χ_{2j+1} expresses the bracket as Σ_{j=1}^{d−1}∫exp(λτ)χ_{2j+1} dU. Each term equals 2(2j+1)I_{2j+1}(λ)/λ, positive for real λ≠0. Thus the magnetic coupling contributes at the very next degree on this geometry. A direct computation on the full one-variable character space independently gives the degree-eight result. Neither computation estimates the sum of all higher terms.

## The first magnetic correction on the four-dimensional periodic box

For L≥5 and m≥2 the coefficient at degree 4m+1 also has an explicit expression. Write F=M′(0)=Σ_p F_p, with F_p=exp(λτ(U_p))−1. In the fixed electric basis every eigenvalue of ∧²E(z) is an exact monomial. Denote its coefficient at degree five by U. The range of U is orthogonal to that of the degree-four coefficient S. Consequently the coefficient at degree five in ∧²T is U+(F⊗I+I⊗F)S, and the term containing U has zero trace against S^(m−1). Expanding the m-th power under the trace gives m Tr[(F⊗I+I⊗F)S^m] at degree 4m+1. The linear term of Z_{2m} is 2m⟨1,F1⟩. In the log defect these terms combine to give

    [z^(4m+1)]H_m = 2m Σ_{C,d≥2} ρ_d^(4m)
                     (⟨χ_d(U_C),Fχ_d(U_C)⟩−⟨1,F1⟩).

Here C runs over elementary unoriented square cycles. For distinct C and p, each contains an edge absent from the other. Condition on all links except one such edge in each cycle. Those two edges are independent Haar variables and each appears just once in its own holonomy. The two conditional holonomies are independent Haar, so the contribution of F_p cancels for p≠C. The surviving term is exactly the one-square integral above. Thus for λ≠0 the coefficient equals

    2m (3L³) Σ_{d≥2} ρ_d^(4m) Σ_{j=1}^{d−1} 2(2j+1) I_{2j+1}(λ)/λ.

It is strictly positive at positive electric coupling. The same expression has value zero at λ=0. The absolute value of the per-cycle bracket is at most exp(|λ|)−exp(−|λ|), since both expectations of the single-face exponential use probability measures. Hence the magnitude of this next coefficient is at most m exp(|λ|) times the leading coefficient. Along L=2m, λ=β=O(log m), both coefficients decay with a polynomial prefactor times exp(−c m/log m). The cancellation of the remote plaquettes is essential for the stated local formula. No uniform summation in the Taylor degree is being used.

The ratio of this coefficient to the leading one is m times a positive weighted average of the single-plaquette character sums. For λ>0 every term in that average is at least 6 I₃(λ)/λ, coming from j=1. Thus even at fixed positive magnetic coupling, a bound of the next coefficient by a fixed multiple of its predecessor fails as m increases. Differentiating the m-th power of the per-slab transfer under the trace supplies the factor m. This explains why a bound on successive coefficients can fail even when the series converges at z=1. A bound on the complete per-slab transfer would address a different question.

Run `python3 -B cycle_magnetic.py` alongside the other checks for rational enclosures of the coefficient and a direct shared-edge check in the permutation group on three letters. At β=λ=1, m=2, L=5 the degree-nine coefficient is 0.002210399703907772 to the precision shown.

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

## Comparison with the independent compact transfer

On the isolated square at β=λ=1 and m=2, the sum of the degree-eight and degree-nine coefficients exceeds H₂(1) by 61.39%. The independent transfer gives c₁₀ between −0.000013431942 and −0.000013431940. The ordering is c₉ < |c₁₀| < c₈. On the one-site commutator torus the first two terms overshoot its own endpoint by 18.57% at m=2 and 10.98% at m=3. These percentages compare each sum with the endpoint on the same geometry.

For that torus the magnetic bracket for a character on a single loop is (2/λ)Σ_{n≥2}(min(d,n)−1)I_n(λ), by continuity at λ=0. Conditional Haar integration over the other loop gives E_Y χ_n([X,Y])=χ_n(X)²/n. The SU(2) character product rule gives ∫χ_d²χ_n²=min(d,n). Subtracting the vacuum term gives the bracket. Putting it into the two-loop coefficient yields [z³]H₂=0.1532243330 and [z⁴]H₃=0.0537985307 at unit couplings. The interval transfer inputs are in the review at 48dbdc8, in ledger/evidence/YM-R78a-claude-review and ledger/evidence/YM-R78.

## A compact endpoint check including the whole Taylor remainder

On the isolated square the full magnetic and electric transfer can also be enclosed directly at z=1. Set β=λ=1 and m=2. In the character basis K has diagonal ρ_d⁴ including the vacuum. The positive multiplication operator V=exp(τ) has entries

    V_de = Σ_{k=|d−e|+1, step 2}^{d+e−1} 2k I_k(1).

The compact Wilson traces are Tr[(VK)^n]. To control truncation at representation dimension D, use S=V^(1/2) K V^(1/2) and replace K by K restricted to d≤D, extended by zero, giving S_D. Then S−S_D is positive and its trace norm is at most 3Σ_{d>D}ρ_d⁴, since ||V||≤e<3. Both operator norms are at most 3. A telescoping expansion of the n-th powers bounds the trace error by n·3ⁿΣ_{d>D}ρ_d⁴. Positivity and eigenvalue monotonicity give Tr S_Dⁿ≤Tr Sⁿ. Cyclicity identifies Tr S_Dⁿ with the power trace of the D-dimensional matrix of VK after truncation. For this sign of λ the entries of that matrix are nonnegative, so outward entrywise bounds can be propagated through its powers.

At D=8, exact rational bounds on the Bessel series and the discarded dimensions give

    0.9999826185930443 ≤ Z₄/Z₂² ≤ 0.9999826185930444,
    0.000017381558 ≤ H₂(1) ≤ 0.000017381559 < 1/45.

The cost enclosure uses the positive series of −log(1−x), with x=1−Z₄/Z₂². Run `python3 -B square_endpoint.py` alongside the cycle check. This is a nonperturbative endpoint bound for a single open spatial square with periodic time. The four-dimensional periodic cubic graph calculation above controls its first two nonzero coefficients for positive couplings.

## Not done

The complete physical endpoint on the periodic cubic spatial graph remains open. This derivation gives no uniform estimate of its accumulated higher degrees and no proof of the continuum periodic seed.
