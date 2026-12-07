# The cost of closing spatial boundary directions at fixed lattice size

## Result

Use the full isotropic SU(2) Wilson integral on a rectangular spatial box and a periodic time circle. Integrate the open boundary links. Let k be the number of periodic spatial directions. At fixed side lengths and m≥2, the complete temporal cover cost satisfies

    H_m = (k/2) log β + 1_{k=3} log log β + O_box,m(1),     β→∞.

Thus identifying each further pair of opposite open faces increases the cost by (1/2)log β up to a bounded term for the first two closures. The last identification adds (1/2)log β+log log β up to a bounded term. The corresponding purity is of order β^(−k/2)(log β)^(−1_{k=3}). These estimates concern the physical compact action at each finite box. A separate calculation gives leading constants in a reduced integral of nearly commuting SU(2) holonomies.

## Labels

**Conjectured** under the program convention for paper proofs pending independent review, including the leading constants of the reduced integrals. **Reproduced** for the exact finite-grid incidence ranks, the weighted angular determinants and the certified numerical enclosure of the three-holonomy constant below. The all-periodic order agrees with YM-R81, independently reviewed in YM-R81r.

## Evidence

### The lattice reduction with partially open space

Each open interval has L links and L+1 sites. Identifying its endpoints and their common boundary subcomplex gives a circle with L distinct positive links and L sites. Take spatial lengths at least two and time period n≥2. A spatial link with two endpoints that are also joined by the opposite positive link retains its own variable. Write E for the spatial edge count, V for its vertex count, S for the sum over plaquettes of 1−tr₂(U_p)/2 and I_n=∫exp(−βS). The probability-normalized electric Wilson transfer, with the shifted positive spatial multiplier, satisfies Tr T^n=J_β^(−nE) I_n with J_β=∫exp[−β(1−tr₂(U)/2)]dU of order δ³, δ=β^(−1/2). Each geometry uses its own E; these normalizations cancel inside its H_m=2 log Tr T^m−log Tr T^{2m}.

Work on a spacetime spanning tree using only edges inside the box cut open at the periodic seams. Tree fixing with normalized Haar measures leaves M=nE+1 independent link holonomies and a simultaneous basepoint conjugation. Keep these full Haar variables. There are d=k+1 periodic directions, including time. Choose one positive seam chord W_i for each. For every remaining chord Y_e use the target F_e=I off seams and F_e=W_i on a seam in direction i. Define

    D = Σ_e dist(Y_e,F_e)² + Σ_{i<j} dist([W_i,W_j],I)².

On this fixed complex cD≤S≤CD with positive constants independent of the group elements. To get the lower bound, collapse the tree in the usual presentation of the fundamental group by edge generators and face relators. The spatial intervals contract, and the product with the d circles has fundamental group ℤ^d. The loop associated with Y_eF_e⁻¹ has zero winding in each circle, as does every displayed commutator. Each word is a finite product of conjugated face relators and inverses. Their bi-invariant angle distances obey the triangle inequality and square distances compare to 1−tr₂/2 globally. Summing the finite word bounds gives D≤C'S. For the reverse bound replace each chord in each face word by its target. The resulting face words evaluate to the identity or a seam commutator up to inverse or conjugation. This proves S≤CD, including at the centers where the stabilizer changes.

Independent integration of each Y_e in the resulting squared-distance Gaussians contributes order δ³ with constants independent of F_e. The remaining contribution is bounded between positive multiples of A_d(cδ) at two possibly different fixed scales c. Here

    A_d(δ)=∫ exp[−Σ_{i<j}|Im W_i × Im W_j|²/δ²] ∏_i dW_i.

Indeed 1−tr₂([g,h])/2=2|Im g × Im h|² in unit quaternion coordinates. Overall I_n has order δ^{3(M−d)} times the order of A_d. The two comparison constants do not determine a leading Wilson coefficient.

### One, two and three holonomies

For d=1 there are no commutators and A_1=1. For every holonomy the direction of its imaginary quaternion part is uniform on the sphere. Its radius r=sin θ has density (4/π)r²/√(1−r²) for 0<r<1, including both signs of its real part.

Fix all radii positive and the direction of the first vector. The minimum set of the angular action consists of parallel and antiparallel vectors. The action is invariant under each separate reversal. Fold each remaining sphere to the hemisphere about the first direction and use its two Cartesian tangent coordinates v_i near the minimum. The local measure per vector is d²v_i/[2π√(1−|v_i|²)]. Set v_1=0. The quadratic form in either tangent direction is Σ_{i<j}r_i²r_j²(v_i−v_j)², strictly positive on the pinned variables. Its determinant is

    C(r)=(Σ_i r_i²)^{d−2} ∏_i r_i².

The pinned weighted graph matrix is (Σw_i) diag(w_i)−w wᵀ on indices i>1 for w_i=r_i². The determinant lemma gives the formula. Finite-dimensional Gaussian integration at these fixed positive radii, with the compact complement of the aligned directions separated from the minimum, gives angular integral divided by δ^{2(d−1)} tending to 1/[2^{d−1} C(r)]. The local tangent coordinates integrate fluctuations about the entire regular stratum after the orientation and independent signs have been accounted for.

For domination take r=max r_i and retain only the pairs containing its vector. Conditional on a remaining radius u the angular factor is at most min(1,δ²/(ru)²) since 1−t²≥1−t for 0≤t≤1. After division by δ^{2(d−1)} and multiplication by all radial densities, an integrable majorant is obtained on each largest-radius sector for d≤3. In fact the other d−1 radial integrals up to r reduce to powers of arcsin r. The remaining small-r power is r^{3−d}, and the factor at r=1 is bounded by a constant times (1−r²)⁻¹ᐟ². All-central configurations, where all axes lose meaning and the stabilizer enlarges from U(1) to SU(2), are included in this domination. Thus

    A₂(δ)/δ² → 2,
    A₃(δ)/δ⁴ → C₃ = (16/π³) ∫_[0,π/2]³ d³θ / Σ_i sin²θ_i.

As an independent check for d=2 put x=1/(2δ²). Schur orthogonality twice gives ∫χ_j([g,h])dg dh=1/j for the j-dimensional SU(2) character. The Wilson character coefficient of exp(x tr₂/2) is 2j I_j(x)/x by Weyl integration. Summing the positive-coefficient character expansion with eˣ=I₀(x)+2Σ_{j≥1}I_j(x) yields the exact A₂=2δ²(1−e^(−x)I₀(x)). The integral representation e^(−x)I₀(x)=π⁻¹∫₀^π e^{−x(1−cos θ)}dθ tends to zero.

### Four holonomies and the critical logarithm

For d=4 the radial majorant has a logarithmic singularity. In the largest-radius sector put r_1=t, r_j=t u_j for j=2,3,4, 0≤u_j≤1. Let J(u,ε) be the conditional angular integral at radii 1,u_2,u_3,u_4 with scale ε. The preceding fixed-radii calculation gives

    J(u,ε)/ε⁶ → [8(1+Σ_{j>1}u_j²)² ∏_{j>1}u_j²]⁻¹

for u_j>0. The maximal-radius star gives J/ε⁶≤∏u_j⁻² uniformly. Consequently

    B(t,ε) = (1−t²)⁻¹ᐟ² ∫_[0,1]³ [∏ u_j²(1−t²u_j²)⁻¹ᐟ²] J(u,ε)/ε⁶ du

converges jointly as (t,ε)→(0,0) to B₀=⅛∫_[0,1]³(1+|u|²)⁻²du. This follows by dominated convergence along every sequence, using t≤1/2 near the limit. Radial projection of the face (1,u) onto the unit three-sphere has area element (1+|u|²)⁻²du. The positive orthant is one of sixteen, and each of its four largest-coordinate patches has equal area. Since the area of the unit three-sphere is 2π², B₀=π²/256.

The exact radial change of variables gives A₄/δ⁶=4(4/π)⁴∫₀¹ B(t,δ/t²)dt/t. For any fixed large K and small η, the lower tail t<K√δ before dividing by δ⁶ is O_K(δ⁶) by the Haar mass of four small vectors. For t≥η the star bound gives O_η(δ⁶), since arcsin t≤πt/2 and the equatorial radial factor is integrable. On K√δ≤t≤η, choose K and η so that B is within any prescribed positive tolerance of B₀. The length of this interval in dt/t is (1/2)log(1/δ)+O_{K,η}(1). Dividing by log(1/δ) and letting the tolerance decrease yields

    A₄(δ) / [δ⁶ log(1/δ)] → 2(4/π)⁴ B₀ = 2/π².

This confirms the earlier pencil calculation of YM-R81r at the level of a limit ratio. The argument does not bound the difference between A₄/δ⁶ and (2/π²)log(1/δ) by a constant.

### Closing the directions and checking the reduced constant

For d=1,2,3 one has A_d of order δ^{2(d−1)}. For d=4 the same power carries the additional logarithm. Combining the chord integral with J_β^(−nE), M=nE+1, gives the normalized temporal trace of order δ^{1−d}[log(1/δ)]^{1_{d=4}}. Apply the bounds separately at n=m and n=2m. Every coefficient of the divergent logarithms in H_m follows with both an upper and a lower bound. This also handles the case k=0 directly. At fixed β the exact transfer on each geometry can still have nontrivial finite contributions.

The evidence checks the mixed-boundary cellular cochain ranks over GF(2) on two different rectangular four-dimensional grids and computes the positive-radius angular Hessian determinants by exact integer expansion. For C₃, integrating one variable using the tangent substitution reduces the formula to the mean over [0,1]² of 2/√[A(A+1)], where A=sin²(πx/2)+sin²(πy/2). This is decreasing in either coordinate. On the cell [0,1/N]² use the upper bound 2/√(x²+y²), whose integral is at most π√2/N<5/N. All other cells use the two opposite corners. The native integer calculation encloses each grid sine by Machin's formula and alternating Taylor remainders; it bounds each reciprocal square root with integer comparisons. The N=32768 endpoints give 2.02142059<C₃<2.02235238. The exact rational bounds and all coarser grids are in the evidence.

From a scratch copy of `ledger/evidence/YM-R83b/` run

    python3 mixed_topology.py
    c++ -std=c++17 -O2 radial_integral.cpp -o radial_integral
    python3 radial_cases.py

## Not done / not checked

Constants in the lattice word fillings and in the action comparisons depend on the box and the time period. The three-holonomy interval and four-holonomy constant concern A_d itself. The trace prefactors of the full Wilson boxes and the limit along growing physical boxes require more information. This estimate covers identifications of opposite faces of one box. The common-interface correction for two separately integrated blocks is a different observable.
