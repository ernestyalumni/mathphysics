# Compact one-cell Wilson benchmark and the signs of center-sheet correlations

## Result

On the isotropic one-site four-torus with SU(2) link variables, two temporal center sheets sharing an axis have positive connected response at small positive β. Two sheets on disjoint coordinate planes have negative connected response, with their first nonzero term one order later. At β=1 their connected responses lie in [0.046865361,0.046867744] and [−0.015369936,−0.015367615], respectively.
The disjoint pair exchanges order with three temporal sheets somewhere in (1,2). The disjoint twisted action has exact minimum 2 and electric-normalized Z_D∼e^(−2β)/32 as β→∞ on this fixed cell. All temporal patterns have minimum zero. The shifted finite-volume partition functions and ratios below include six interacting Wilson plaquettes.
For one temporal flip, the electric-normalized partition function satisfies 0.95505 < 64 Z₁ < 1.04733 already at β=10⁶, with an explicit error tending to zero at higher β.

## Labels

**Conjectured** for the original paper deductions, deterministic endpoint enclosures, and their interpretation pending cross-family review. **Reproduced** for the Haar controls, independently contracted finite-coupling integrals, and normalized single-twist Gaussian coefficient.

## Evidence

### Measure, sign patterns and normalization

Take four independent unit quaternions Uᵢ under Haar probability. Write xᵢ=Im Uᵢ, ρᵢ=|xᵢ|² and nᵢ=xᵢ/√ρᵢ. The radii have beta law (3/2,1/2) and the directions are independent and uniform on the sphere. Each positive plaquette has normalized real trace τᵢⱼ=1−2|xᵢ×xⱼ|², including the six plaquettes based at the sole site. Put S=Σ(1−σᵢⱼτᵢⱼ), I=E exp(−βS), r=I/I₀. Set s=0,1,2,3 for the number of negative temporal signs, with plane (i,4) flipped for 1≤i≤s. Write D for negative planes (1,2) and (3,4). The full electric normalization is Z=I/J³, with J=e^(−β)2 I₁ᴮ(β)/β and I₁ᴮ the modified Bessel function. The three normalized electric link kernels explain the power three. This is the physical action on the degenerate periodic cell with four distinct positive links. It has no spatial or temporal replication.

### Finite endpoints

The table gives outward ratio bounds rounded further for readability. The supporting file `finite-results.txt` includes shifted integrals, electric-normalized partitions, ratios, connected responses and separate polynomial and arithmetic errors. The entry for s=0 is exactly one by definition.

| β | r₁ | r₂ | r₃ | r_D |
|---|---|---|---|---|
| 1/4 | [0.856238,0.856241] | [0.744972,0.744976] | [0.657586,0.657589] | [0.732074,0.732078] |
| 1 | [0.412825,0.412828] | [0.217291,0.217294] | [0.135788,0.135791] | [0.155056,0.155058] |
| 2 | [0.129910,0.129917] | [0.041819,0.041825] | [0.020287,0.020293] | [0.009280,0.009285] |
| 4 | [0.022088,0.022126] | [0.006633,0.006669] | [0.003187,0.003223] | [0.0000068,0.0000424] |

The ordering r₁>r₂>r₃ agrees with the separated rank-two saddles below at these individual couplings. The pair r_D and r₃ reverses order between β=1 and β=2. All integrals extend to entire functions of β because 0≤S≤12, and I₀ stays positive on the real line. Continuity proves existence of a crossing in that interval. Its multiplicity is open.

Fourier inversion of the eight temporal twist sums gives the probability of each electric-flux character of Hamming weight h. Its coefficients of (r₁,r₂,r₃), before dividing one plus the sum by eight, are (3,3,1), (1,−1,−1), (−1,−1,1), and (−3,3,−1) for h=0,1,2,3. For example at β=2 the four per-character intervals are [0.191934,0.191940], [0.133474,0.133477], [0.106068,0.106071], [0.089427,0.089432]. Their multiplicities are 1,3,3,1. These finite probabilities distinguish how far this cell is from the limiting 1/8 per character.

### Shared and disjoint conditional cumulants

For a pair of flipped plaquettes define C_ab=r_ab−r₁². Its sign equals that of log(I_ab I₀/I₁²). At β=0, Eτ=1/4 and Eτ²=1/3. The first identity follows by averaging a quaternion commutator conditionally, E(τᵢⱼ|Uᵢ)=1−ρᵢ. The second also follows from τ²=(1+χ₃)/4 and the character integral ∫χ_d([g,h])=1/d, by two applications of Haar orthogonality. Distinct plaquettes sharing a link have Eτ_aτ_b=E(1−ρ)²=1/8, and independent disjoint plaquettes have product expectation 1/16.

In the signed cumulant expansion of the logarithm, inclusion-exclusion annihilates a term unless both marked plaquettes occur with odd multiplicity, when the sign factor is four. The shared pair therefore gives C_ab=β²/4+O(β³). For disjoint a=(1,2), b=(3,4), the order-two term is zero. At order three the only surviving indexed terms use a third plaquette c with one endpoint on either pair. There are four choices, each with its six permutations. For c=(1,3), integrate links 2 and 4 conditionally on links 1 and 3. At fixed ρ₁,ρ₃, the mean of τ₁₃ is 1−4ρ₁ρ₃/3. Thus

    κ(τ₁₂,τ₃₄,τ₁₃) = −(4/3) Var(ρ)² = −1/192.

The logarithmic coefficient is four times the sum over four bridges, namely −1/12. Returning from the logarithm to C_ab preserves its first nonzero coefficient because all ratios tend to 1 at zero. Hence C_D=−β³/12+O(β⁴). These signs also follow from the independent rational tensor contractions in `sheet-coefficients.txt`.

### A positive rule with an explicit remainder

Each degree-N polynomial in S has degree at most N in each ρᵢ and at most 2N in each nᵢ. Substitute ρ=(1+cos t)/2. The radial probability becomes the uniform circle measure multiplied by 1+cos t, so the equispaced N+2 rule is exact and has positive folded weights (zero endpoint omitted). Set n₁ vertical and use zᵢ=cos θᵢ for i=2,3,4. Integrate the azimuths of n₃ and n₄ on 2N+1 equispaced nodes each after removing the common azimuth. Discrete Fourier exactness includes all frequencies of magnitude at most 2N. Restoring the common azimuth shows that the average has an even number of horizontal components at each vertex. Antipodal symmetry gives even total degree at each vertex; its remaining powers of zᵢ are even. Consequently the polar integrands are even polynomials of degree ≤2N. A folded Gauss-Legendre rule of even order ≥N+1 is exact. Reflection of both azimuths gives the further factor of two used in the implementation.

Expand e^(−βS) in Chebyshev polynomials on [0,12], centered at 6. With x=6β the coefficients past degree zero have absolute values 2e^(−x)Iⱼᴮ(x). Both the true measure and the exact quadrature have mass one. Their absolute integration difference is bounded by

    E_poly = 4 exp(−6β+9β²/(N+2)) (3β)^(N+1) / [(N+1)! (1−3β/(N+2))].

Indeed the positive Bessel series obeys Iⱼᴮ(6β) ≤ (3β)^j exp(9β²/(j+1))/j!, and the successive factorial powers after j=N+1 have ratio at most 3β/(N+2). All four endpoint degrees have positive denominator.

### Arithmetic of the native rule

Use Q=2⁴⁴ for fixed-point coordinates and weights, G=2¹⁵ for the exp lookup grid. The rational root isolation, derivative bound |P′_j|≤j(j+1)/2, and Gauss formula 2(1−z²)/(k²P_{k−1}(z)²) enclose each polar coordinate and weight. All coordinates differ by at most 2/Q and the weights lie below their exact values by at most 2/Q. The exp table has node error ≤2/Q, checked during its generation. Linear interpolation at mesh 1/G on [0,6β] adds at most 1/(8G²) for exp(−u), whose second derivative is bounded by 1 there.

Write Aᵢⱼ=1−(nᵢ·nⱼ)². Integrate ρ₄ first. Its contribution for s temporal flips is

    G_s(U)=Σ w₄ exp[−2βs(1−ρ₄)−Uρ₄],   U=2β(s+Σ_{i=1}³ σᵢ₄ Aᵢ₄ρᵢ).

Here U and all the exponents' arguments belong to [0,6β]; the spatial action is accumulated independently with its own signs. The actual implementation linearly interpolates a table of G_s. The first and second derivatives in U have absolute value at most one for the exact table expectation. Projection back to its domain is 1-Lipschitz. For D use s=1 with its negative temporal sign on i=3 and reverse the spatial (1,2) sign.

For a conservative arithmetic account, each dot changes by at most 20/Q (five approximate factors of magnitude ≤1, plus fixed-point products), each A by at most 42/Q and each product with two radii by at most 49/Q. With β≤4 both the temporal argument and the spatial argument therefore change by ≤1,300/Q each, including all multiplications. At table creation, rounding one radial fraction changes a scalar exponent by ≤49/Q; each marginal sum loses at most 34/Q from its weights. The multilinear averaging steps have norm at most one, with fewer than ten final integer divisions. The sums at each nesting level use exact 128-bit products before a single division. In particular the number of angular or radial sample configurations does not multiply the error. Summing these errors and the at most three scalar interpolation errors gives the outward allowance

    E_arith = 8/G² + 100,000/Q < 1.314×10⁻⁸.

Each reported I contains its final rational integer average plus or minus E_poly+E_arith. Positive division gives the ratio and normalization bounds. The independent sign comparison uses interval subtraction on r_ab−r₁².

### Independent full-graph and low-order checks

For degree n expand powers of Σ σᵢⱼ |xᵢ×xⱼ|² by multinomials. A factor with multiplicities kᵢⱼ gives a radial multiplier ∏ᵢ Eρᵢ^(Σⱼ kᵢⱼ), followed by a binomial expansion of (1−(nᵢ·nⱼ)²)^k. Integrate directions one vertex at a time. The normalized even moment of 2h coordinates on the unit two-sphere is the sum of Kronecker pairings divided by (2h+1)!!. With labeled external vectors of multiplicities eᵢ, a pairing with lᵢ internal loops and mᵢⱼ external contractions has coefficient ∏eᵢ! / [∏2^{lᵢ}lᵢ! ∏mᵢⱼ!]. This reduces the four-vertex graph to a triangle, then a single dot power. Every moment is computed in exact rational arithmetic. With Y=6−S and |Y|≤6, the degree-N Taylor polynomial for e^(−6β)e^(βY) gives an independent enclosure with remainder (6β)^(N+1)/(N+1)!. The degree-14 check at β=1/4 uses no polar or radial quadrature. All five exact-moment intervals in `moment-check.txt`, each narrower than 6.8×10⁻¹⁰, are contained in the independent native intervals.

Before the production evaluations the β=0 pilot returned all five unit integrals within 6.3×10⁻¹³. A β=1/64 run checked all five first and second Wilson moments against the Taylor bound. A separate single-face check uses the scalar Bessel formula I₊=(1−e^(−β)I₀ᴮ(β))/β, obtained from the two-holonomy radial integral in YM-R83b. Reversing the sign gives I₋=e^(−β)(I₀ᴮ(β)−e^(−β))/β. The two independently evaluated formulas differ from the folded numerical rule by less than 4×10⁻¹³ at the pilot coupling.

### Rank-four minimum and the rank-two saddles

For D, half the shifted action is 2−|x₁×x₂|²−|x₃×x₄|² plus the four positive cross-pair areas. At fixed directions this is affine in every ρᵢ separately, so a minimum occurs at a vertex ρᵢ∈{0,1}. With at most three nonzero radii, at most one negative area contributes, giving S/2≥1; two unit orthogonal vectors on the same negative pair and two zero vectors attain equality. If all four radii are one, write A=n₁n₁ᵀ+n₂n₂ᵀ and B=n₃n₃ᵀ+n₄n₄ᵀ. Their spectra are (1+u,1−u,0) and (1+v,1−v,0), with u,v the absolute within-pair dot products. Rearranging eigenvalues gives tr AB≤2+2uv, hence S/2=4+u²+v²−tr AB≥2. Thus min S_D=2 and I_D≤e^(−2β).

For s=1,2,3 a flat has the temporal link and the first anticommuting spatial link on perpendicular imaginary unit axes. A conjugation fixes these two axes. All remaining anticommuting spatial links must be on the first spatial axis with either sign. Every remaining commuting spatial link is central. There are four orbits with central stabilizer in each case. The adjoint matrices are simultaneous real sign matrices. On one color line let v have entries 0 or 2 according to its sign, with λ=|v|². Linearized curvature is v∧, so its transverse squared singular values are λ three times; the orbit Jacobian is √λ on that color line. The three λ are 4, 4s, 4(s+1). In the bi-invariant unit-quaternion metric the orbit cover has group volume 2π²/2 and local Haar density 1/(2π²) per link. Dividing the nine transverse Gaussian integrals by J³ leaves 4·π²/(2π²) divided by ∏λ. Hence Z_s→1/[32s(s+1)] as β→∞ on this single cell. This independently checks the degenerate geometry. For the untwisted sector the exact reduced integral is A₄((2β)^(-1/2)) in the notation of YM-R83b.

### Explicit finite-coupling envelope for one twist

Relabel the single anticommuting pair as 1,2. Put a=Re U₁, b=Re U₂, c=n₁·n₂, and x=Im U₃, y=Im U₄. Use n₁ vertical and choose n₂ with horizontal projection along the first coordinate. In these variables

    S=2[1−(1−a²)(1−b²)(1−c²)]+2xᵀKx+2yᵀKy+2|x×y|²,
    K=(1−a²)(I−n₁n₁ᵀ)+(1−b²)(I−n₂n₂ᵀ).

At zero let K₀ have eigenvalues (1,2,1). In the coordinates (a,b,c,x,y), the probability density equals 2/π⁶ times √[(1−a²)(1−b²)] / √[(1−|x|²)(1−|y|²)]. This counts both sheets of each remaining unit quaternion under projection to its imaginary part. Define Q₀=2(a²+b²+c²+xᵀK₀x+yᵀK₀y). On the region max(|a|,|b|,|c|,|x|,|y|)≤ε the density relative to its value at zero lies in [1−ε²,1/(1−ε²)], and

    κ Q₀ ≤ S ≤ λ Q₀,   κ=1−ε−2ε²,   λ=1+ε+(5/2)ε².

Indeed the difference of the n₂-projector from its value at c=0 has operator norm |c|, while radial corrections change K by at most 2ε². The three-variable product deficit is between (1−ε²)(a²+b²+c²) and their sum, by bounding its pair products. Also |x×y|²≤ε²(|x|²+|y|²)/2. Outside this region the first action term is ≥2ε² if a,b or c is large; otherwise K≥κI and a large x or y gives ≥2κε².

Set G₀=(π/(2β))^(9/2)/π⁶, the full Gaussian integral with the limiting constant density, and J₀=√(2/π)β^(−3/2). Then G₀/J₀³=1/64. Gaussian one-coordinate tails and the union bound, using threshold ε/√3 for nine coordinates, give for 0<κ<1

    (1−ε²) λ^(−9/2) [1−18e^(−2βλε²/3)]₊ ≤ I₁/G₀
    I₁/G₀ ≤ κ^(−9/2)/(1−ε²)+e^(−2βκε²)/G₀.

The electric integral in t=β(1−cos θ) is a gamma(3/2) weight times √(1−t/(2β)), truncated at 2β. Bounding this factor between 1−t/(2β) and 1 gives 1−3/(4β)≤J/J₀≤1. Hence the code divides the upper bound by (1−3/(4β))³ for β>3/4. For large β the choice ε=√(6 log β/β) yields 64Z₁=1+O(√(log β/β)). Independently evaluated concrete outward bounds are

| β | ε | 64 Z₁ |
|---|---|---|
| 1,000 | 1/5 | [0.29479909,4.57836131] |
| 10,000 | 3/40 | [0.67734913,1.50946925] |
| 1,000,000 | 1/100 | [0.95505130,1.04732360] |
| 100,000,000 | 1/800 | [0.99437527,1.00566015] |

### Absolute rank-four prefactor and finite error

There is a stronger action comparison. Write p=|x₁×x₂|², q=|x₃×x₄|² and M for the sum of the four cross-pair areas. Form A=x₁x₁ᵀ+x₂x₂ᵀ and B=x₃x₃ᵀ+x₄x₄ᵀ. The two leading eigenvalues of A have product p, and those of B have product q. The trace rearrangement inequality gives

    M=tr A tr B−tr(AB) ≥ a₁b₂+a₂b₁ ≥ 2√(pq).

Let S₁ designate a single flip on (1,2). On p≥q, M≥2q, while S₁/2=1−p+M+q. Hence on this whole half of configuration space

    S₁/3 ≤ S_D−2 = S₁−4q ≤ S₁.

Exchange of the pairs interchanges the two halves; the tie set has zero Haar probability (p,q are independent and atomless). This is also a second proof of the minimum and characterizes every minimizer. On p≥q it requires one unit orthogonal pair on (1,2) and the other links central; the reversed half gives the other family.

In the previous saddle coordinates S_D−2 changes the last term of S₁ from +2|x×y|² to −2|x×y|². When (1−ε²)³>ε⁴, the entire local region belongs to p>q. Its lower quadratic coefficient is κ′=κ−ε²/2, using the separate estimates on the product deficit, the K terms, and |x×y|²≤ε²(|x|²+|y|²)/2. The upper coefficient λ still works. On the complement in this half, S_D−2≥2κε²/3. Thus the lower bound for I₁/G₀ applies to e^(2β)I_D/(2G₀), and the upper bound replaces the local κ by κ′ and the complement exponential by e^(−2βκε²/3). Taking ε=√(12 log β/β) proves Z_D=e^(−2β)[1+O(√(log β/β))]/32. At β=10⁶ the interval for 32 e^(2β) Z_D is [0.93265778,1.07337639] with ε=3/200; at 10⁸ it is [0.99325041,1.00680575] with ε=3/2000. Both rank-two and rank-four constants here refer to the same physical one-cell Haar normalization.

### Reproduction

From `docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R83e`, the following commands rebuild all endpoint intervals from the small signed-integer receipt. Set `cases` to a disposable directory.

    python3 tiles.py unpack native-tiles.txt cases
    python3 finite_controls.py cases/pilot0 cases/pilot64
    python3 finite_results.py cases/b025 cases/b1 cases/b2 cases/b4
    python3 haar_moments.py 14
    python3 center_connected.py
    python3 finite_large.py

For an independent full regeneration, compile the reference kernel and generate each rule in a new disposable directory. For example, the β=1 endpoint used

    c++ -O3 -std=c++17 finite_center.cpp -o finite_center
    python3 haar_nodes.py 16 1 fresh
    ./finite_center fresh 0 1
    python3 finite_results.py fresh

Use (degree,β) equal to (4,0), (4,1/64), (8,1/4), (16,1), (22,2), or (30,4) for the other controls and endpoints. A stride of two with first tiles 0 and 1 splits the same integer calculation. Each saved tile is a complete conditional angular sum. The standard-library Python code uses the interval routines from the neighboring YM-R83c evidence directory. The native compiler must support signed 128-bit integers, arithmetic right shifts and little-endian input.

## Not done / not checked

These results concern one fixed periodic cell. The crossing's location and uniqueness, the signs between the sampled couplings away from the controlled limits, and quantitative remainder estimates uniform in lattice size remain open. The numerical and analytic estimates do not verify the growing-seed condition or a mass gap. The finite Gaussian envelope is deliberately conservative at couplings near one.
