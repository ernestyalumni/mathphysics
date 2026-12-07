# Frustrated one-cell SU(2) saddles and absolute magnetic pairing amplitudes

## Result

The electric-normalized Wilson partitions of the triangle-with-pendant and complete negative sign graphs on one periodic four-dimensional cell are asymptotic respectively to exp(−3β/2)/(18√7) and (81√3/4096)exp(−4β/3). Their discrete minimizing shapes give the leading constants of the electric-sector pairing distance for all nonzero prescribed magnetic fluxes.
A three-edge path instead has a crossing of minimizing families and a quartic normal integral. Its normalized partition is asymptotic to 0.03975904550… β^(3/4) exp(−2β), with exact coefficient below. Together with the disjoint-pair calculation of YM-R83e this gives the leading term in every frustrated one-cell class.

## Labels

**Conjectured** for the original fixed-cell saddle analyses and flux-pairing asymptotics, pending independent mathematical review. **Reproduced** for the two distinct rational Hessian calculations and the alternative Gaussian and angular reductions of the quartic integral. Decimal approximations of gamma functions in the controls are numerical cross-checks.

## Evidence

### The compact integral

Use the one-cell convention of YM-R83e and YM-R83f. The six plaquettes are the commutators of four independent SU(2) Haar matrices, S=Σ(1−στ), and Z=E exp(−βS)/J³ with J∼√(2/π)β^(−3/2). The true group is the unit three-sphere, with density h=1/(2π²) against its metric volume. Write Uᵢ=aᵢ+xᵢ with real aᵢ and xᵢ=√(1−aᵢ²)nᵢ. The real-coordinate marginal is (2/π)√(1−aᵢ²) daᵢ and the direction is independently uniform on the unit two-sphere.

At fixed directions, the action is separately affine in the squared imaginary radii. By YM-R83f all vertices with a central link in a rank-four class cost at least 2. The triangle-with-pendant and complete minima are strictly below 2. A minimizer in either graph must therefore have all radii one: any interior radius would give a product-interpolation average with positive weight on a vertex containing a central link.

### Smooth minimizing shapes and counting

For the triangle-with-pendant graph take positive pairs 12 and 13 only. Equality in the YM-R83f lower bound requires |n₂·n₃|=1/2, n₁ in the top eigenline of P₂+P₃ (Pᵢ=nᵢnᵢᵀ), and n₄ normal to their plane. Rotate the ordered independent pair n₂,n₃ to a reference plane with its actual signed dot. There are then two signs for the dot, two for n₁ and two for n₄. The rotation stabilizer is trivial. Consequently there are 8 distinct SO(3) orbits.

For the complete graph equality in the frame bound requires ΣPᵢ=(4/3)I. The 4×4 Gram matrix is (4/3)(I−zzᵀ) for a unit vector z. Its unit diagonal forces each zᵢ=±1/2, giving 8 distinct Gram matrices after z and −z are identified. Each Gram matrix describes two orientations under SO(3), because the frame spans three dimensions and a reflection reverses orientation. There are 16 orbits, each with trivial rotation stabilizer.

### Orbit-volume and Hessian evaluation

Equip all tangent spaces with the unit-sphere metric. Real directions aᵢ do not mix quadratically with the orientation directions wᵢ⊥nᵢ. Put αᵢⱼ=+1 for a negative sign and −1 for a positive sign, dᵢⱼ=nᵢ·nⱼ. The real Hessian has eigenvalues

    hᵢ=4 Σ_{j≠i} αᵢⱼ(1−dᵢⱼ²).

The contribution to the quadratic angular increment from pair i,j is

    2αᵢⱼ [(wᵢ·nⱼ+nᵢ·wⱼ)²+2dᵢⱼ wᵢ·wⱼ−dᵢⱼ²(|wᵢ|²+|wⱼ|²)].

Here the quadratic increment is one half the Hessian form. Assemble the symmetric Hessian on tangent planes, extend it by zero in the four radial directions of the ambient 12-dimensional orientation space, and denote its five positive eigenvalues' product by D. Three further null directions are rotations. The reference vectors in `frustrated_hessian.py` are rational rays. Conjugating the projected Hessian by the square roots of their squared lengths eliminates all radicals, so Newton identities compute D exactly. The measured rank five and the positive fixed-chart minors below establish normal nondegeneracy.

The SO(3) orbit metric for infinitesimal physical angular velocity ω is ωᵀGω with G=Σ(I−Pᵢ). The volume of SO(3) in the unit angular-velocity metric is 8π², as its unit-quaternion cover is scaled by two in each tangent direction and has degree two. If M is the orbit count, the leading coefficient of Z exp(β min S) is

    C = M h⁴ (8π²) √det G / [h³ √(D ∏hᵢ)] = 4M √[det G/(D∏hᵢ)].

This is ordinary finite-dimensional Laplace integration normal to a compact minimizing orbit. A fixed sufficiently small tube has a smooth positive transverse Hessian, the rescaled Gaussian dominates there, and the complement has a strictly positive extra action by compactness.

| Graph | M | (h₁,h₂,h₃,h₄) | det G | D | C² |
|---|---:|---|---:|---:|---:|
| Triangle with pendant | 8 | (2,6,6,12) | 63/4 | 42,336 | 1/2268 |
| Complete graph | 16 | (32/3,32/3,32/3,32/3) | 512/27 | 33554432/6561 | 19683/16777216 |

An independent gauge-fixed computation fixes n₁ vertical and the azimuth of n₂. The exact remaining angular measure is du/2 times two independent uniform directions, where u=n₁·n₂. Use raw rays vᵢ and vary v₂ in the meridional tangent direction, and v₃,v₄ along two independent integer tangents each. Every pair term is the rational function (vᵢ·vⱼ)²/(|vᵢ|²|vⱼ|²). Direct univariate Taylor coefficients and polarization give the five-dimensional Hessian without assembling the 12-dimensional projected form. Let L be the density Jacobian for du dΩ₃ dΩ₄ in these coordinates. The two ratios det H_fixed/L² are 2688 and 65536/243, agreeing exactly with D/det G. All five leading principal minors are strictly positive in each case. The scalar density (2/π)⁴/[2(4π)²] in this chart gives C=4ML/√(det H_fixed∏hᵢ), reproducing both coefficients.

### Absolute magnetic-pairing scales

For a magnetic bit vector m of Hamming weight k=1,2,3, the fixed magnetic normalized denominator Z(0,m) tends respectively to 1/64, 1/192, 1/256. The single and adjacent pair patterns are coordinate permutations of YM-R83e. With three spatial negatives the spatial index graph is a triangle. Its three nonzero row-space characters all have Hamming weight 2, giving the three adjoint squared lengths 8,8,8 in the discrete-orbit Gaussian calculation of YM-R83e, and 2/8³=1/256. More generally each rank-two one-cell class permits four sign-inequivalent projective frames modulo conjugation. To see this, choose any symplectic generating pair of anticommuting holonomies, perpendicular imaginary units. Each other link must be one of the four corresponding quaternion axis/center types with its prescribed two commutation bits, leaving two independent signs.

Let T be the total variation distance of the eight electric-character probabilities from their shift by m. Let d=p₀−p_m. The exact four-coefficient formula and odd-sheet counts in YM-R83f give the following leading terms. Both columns are multiplied by the indicated exponential.

| Magnetic weight | Exponential | T coefficient | d coefficient |
|---:|---|---:|---:|
| 1 | exp(−3β/2) | 32/(9√7) | 8/(9√7) |
| 2 | exp(−3β/2) | 32/(3√7) | 16/(3√7) |
| 3 | exp(−4β/3) | 81√3/16 | 81√3/64 |

At weights one and three the lightest rate occurs in a single temporal sign pattern. At weight two, the two lightest coefficients are equal by coordinate symmetry and the other two coefficients are also equal, so T is exactly the larger of the two values at any coupling. This comparison concerns a trace at fixed period on one cell.

### The singular three-edge path

Choose positives 12,23,34 and the complementary three negatives. Set u=|x₂|²=1−a², v=|x₃|²=1−b² and t=n₂·n₃. Let ρ₁,ρ₄ be the other squared radii. The matrix uP₂−vP₃ has eigenvalues λ₊≥0≥λ₋ and a zero, with λ₊+λ₋=u−v and λ₊−λ₋=D₀=√[(u−v)²+4uv(1−t²)]. In half the action F=S/2 the orientation-dependent part in n₁,n₄ is

    −ρ₁ n₁ᵀ(uP₂−vP₃)n₁+ρ₄ n₄ᵀ(uP₂−vP₃)n₄+ρ₁ρ₄(n₁·n₄)².

Its minimum is attained simultaneously on orthogonal top and bottom eigenvectors. The resulting half action is 3+ρ₁λ₋−ρ₄λ₊−ρ₁ρ₄+uv(1−t²). It is minimized at ρ₁=ρ₄=1; in the neighborhoods of its global minima both radii are forced to be one. Writing z=uv(1−t²), the excess of the minimized half action above 1 factors exactly as

    1+z−D₀ = [(1−u)(1+v)+uvt²][(1−v)(1+u)+uvt²]/(1+z+D₀).

Thus the two minimizing families have either u=1, v arbitrary or v=1, u arbitrary, with the two noncentral middle directions perpendicular. At a central endpoint the vanished imaginary link has no direction. For instance, on the second family, n₁ and n₂ are parallel when the latter exists, n₃ and n₄ are parallel, and the two axes are perpendicular. The first and last links have full imaginary radius. The crossing occurs only at u=v=1,t=0, with four sign choices for the extremal eigenvectors n₁,n₄ after n₂,n₃ are fixed.

Away from the crossing the minimum is a smooth family with eight positive normal directions after global rotation. For an explicit chart on v=1, classify by U₂=(a,r e₁), a²+r²=1, U₁ along e₁, U₃,U₄ along e₂ at the reference point; signs are absorbed in the choices of axes/link center flips. Fix the directions of U₁,U₄ up to their dot φ and a global rotation. Vary their real parts h,j. Write the transverse imaginary coordinates of U₂ as y,w, its remaining two components equal to (a,r)√(1−y²−w²) with their circle angle free. Write U₃'s real part B and its transverse imaginary components p,q along e₁,e₃. In these coordinates the quadratic term in F−1 is

    2h²+(1+r²)j²+[y+r(φ−p)]²+w²+q²+a²B²+2φ²+2a²p²−2a²pφ.

The (p,φ) block has determinant a²(4−a²), strictly positive for a≠0. This chart is nonsingular even at r=0. Exchanging the two ends of the path covers the other family. Compact portions separated from the crossing therefore contribute O(exp(−2β)β⁻⁴) to the Haar integral. Outside a neighborhood of all minima compactness gives exponential separation.

Near the crossing, fix n₂ vertical and the azimuth of n₃. The exact density in (a₁,a₄,a,b,t,n₁,n₄), relative to the four real Lebesgue measures, dt and two ordinary spherical areas, is ∏√(1−aᵢ²)/(2π⁶). The top and bottom eigenvalues of uP₂−vP₃ stay simple and bounded away from zero and each other. Their eigenvectors vary smoothly locally. For each of the four sign choices, use the real parts h,j and the four transverse angular displacements (p,q) near the top eigenvector and (r,s) near the bottom one. At the crossing the hard quadratic term in F−1 is

    2h²+2j²+3p²+3r²+2pr+q²+s².

Its determinant is 32. Conditional Laplace integration at fixed small (a,b,t) has six uniformly positive directions. The Hessian and density depend smoothly on these parameters and converge to their displayed values. Away from the four small angular tubes, the hard action has a uniform positive excess for parameters near zero. Thus the prefactor for the hard directions is (π/(2β))³/√32 at the crossing.

Under a,b,t scaled by β^(−1/4), the exact minimized excess in S tends after multiplication by β to the homogeneous quartic (2a²+t²)(2b²+t²)/2. On a fixed sufficiently small neighborhood the ratio of these functions is bounded above and below by positive constants wherever the quartic is nonzero. The rescaled integrand is dominated by a constant times the exponential of a negative multiple of the quartic. This dominating function is integrable. Indeed substitution a=|t|x/√2, b=|t|y/√2 gives the finite integral

    K = ∫exp[−(2a²+t²)(2b²+t²)/2] da db dt
      = 2^(−5/4) π Γ(1/4)²/Γ(3/4).

Alternatively integrate the a-Gaussian first, then use (√2 b,t) polar coordinates. The angular factor becomes ∫₀²π |cos θ|^(−1/2)dθ=2√π Γ(1/4)/Γ(3/4), giving the same value. The soft factor is K β^(−3/4). The other strata are lower order, as β⁻⁴ is smaller than β^(−15/4). Combining four sign choices, the local density, six-dimensional hard Gaussian, and J³ finally gives

    Z_path ∼ [Γ(1/4)²/(2^(29/4)√π Γ(3/4))] β^(3/4) exp(−2β).

This separates the path from the disjoint negative pair even though both have action minimum 2. The latter has Z_D∼exp(−2β)/32 by YM-R83e.

### Reproduction

From `docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R83h` run

    python3 frustrated_hessian.py
    python3 fixed_chart.py
    python3 path_saddle.py

The first two outputs in `saddle-checks.txt` and `chart-checks.txt` use exact fractions for both coefficient squares. The third program re-expands raw signed plaquettes along 64 hard directions and 1,024 regular-branch directions, including the central endpoints. It checks the factored quartic on a shrinking ray, then compares its separate nonsingular one-dimensional numerical integral with the analytic beta-function value. Its output is in `path-checks.txt`.

## Not done / not checked

Finite-β remainders for the two smooth frustrated configurations and the singular path are open. The numerical soft-integral comparison is a floating-point cross-check. These coefficients are fixed-one-cell asymptotics. The geometry-uniform lower action estimate of YM-R83f gives separate information and supplies no volume-uniform saddle prefactor or growing-seed estimate.
