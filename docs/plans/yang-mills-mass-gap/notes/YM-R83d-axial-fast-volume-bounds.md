# Finite-volume Wilson entropy bounds at fast simultaneous growth

## Results

Consider the isotropic SU(2) Wilson lattice on the actual short seed geometry L³×(L/2), L even, with W=L⁴/2 sites, and its time double. The coupling and both periods may vary simultaneously.

1. If log β≥16W, every nonzero temporal twist ratio on the short box tends to zero and the eight electric center probabilities become uniform as L→∞. Hence the first center-cost crossing of any fixed 0<c<log 8 obeys limsup (log β_*(L))/W≤(2/3)[48/9+3log12+9log3]<15.12. The upper bracket locates a very cold regime. The size dependence of the first crossing at ordinary running couplings remains open.
2. For any fixed set of coordinate-center twists B on bounded-aspect four-tori with W→∞ and β/W→∞, the actual free-energy slope obeys −β⁻¹log[Z_B/Z_0]=min S_B+o(1), uniformly over the finitely many flux patterns. The minimum may itself vary with the geometry. In particular the rank-four twisted short/double comparison of YM-R83f has slope −2 min S_short+o(1) jointly in this regime. For every even L≥4 and β≥512W on the seed aspect the logarithmic short/double ratio divided by β is below −1.

These are joint estimates for bare couplings much larger than those in the proposed logarithmic physical tuning. Neither estimate establishes a mass gap.

**Conjectured** for the new proof pending independent review. **Reproduced** for a triangular plaquette-coordinate inverse in a nonabelian finite group on the actual seed geometries.

## Independent plaquette coordinates

Write V for probability-Haar SU(2) links and τ for the fundamental trace divided by two. The raw shifted integral is I_B(β)=∫exp(−βS_B)dV with S_B=Σ(1−σ_pτ(V_p)). The signs have fixed closed flux and cancel from the electric normalization in I_B/I_0. Gauge-fix an anchored spanning tree, leaving M=3W+1 independent Haar chords. Four of them represent the straight coordinate holonomies at the root. There exists a set of M−4=3W−3 distinct elementary plaquettes such that **these plaquette matrices and those four straight holonomies are independent Haar coordinates**. We use the gauge transformation with the root held at identity.

Build the chart recursively in the number d of directions. A single circle leaves one seam link after fixing its open axial tree. Given the chart in d−1 dimensions, include in the tree every nonseam link of direction d and the previous tree on the bottom layer z=0. This is a tree on the full d-dimensional torus. On the bottom layer use the previous coordinates. Take the direction-d seam link at the base column as the new straight holonomy. For every lower-direction link in each layer z+1, with 0≤z<N_d−1, use the plaquette immediately below it, in the (i,d) orientation. If L_b and L_t are the bottom and top horizontal links of that plaquette, its matrix is L_b L_t⁻¹. These plaquettes reconstruct all higher horizontal links in increasing layer order.

On the top layer use the wrapping (i,d)-plaquette for each edge x→y of the previous bottom-layer tree. If V_x,V_y are the unknown vertical seam links and H_b,H_t are the already known horizontal links, that plaquette is H_t V_y H_b⁻¹ V_x⁻¹. Walking outward from the base column determines each child V_y. Interior horizontal links and nonroot vertical seams have each been recovered exactly once. Each change of variable is multiplication on the left and right, or inversion, of one Haar element with the others fixed in the triangular order. The recursive chart therefore has product Haar distribution. Multiplying any of its selected plaquette matrices by its prescribed central sign preserves this distribution. The other plaquettes retain their full original Wilson costs in the inequalities below.

Let J(t)=∫exp[−t(1−τ(U))]dU. In y=t(1−τ), its Haar density gives J(t)≤√(2/π)t⁻³ᐟ²≤t⁻³ᐟ² for t>0, by bounding the factor √(1−y/(2t)) above by one in the Gamma integral. In particular dropping all costs outside the independent set gives I_B(t)≤J(t)^{M−4}.

## A rank-two temporal quartet

For Σ one of the seven nonzero temporal fluxes, write F_Σ(V)=Σ_{i<j}[1−(−1)^Σij τ([V_i,V_j])] for the one-cell action on the four straight holonomies. At the fixed common basepoint, the rectangle inequality of YM-R83f uses one copy of each plaquette in its coordinate plane. Since the largest seed plane has area L², summing the six distinct orientations gives F_Σ≤L² S_Σ on the full lattice.

A direct four-holonomy integral bound with an explicit constant is

    ∫ exp[−t F_Σ(V)] dV ≤ 10⁴ t^(−9/2),     t≥1.

Choose one marked spatial holonomy A=(a₀,a) and the time holonomy B=(b₀,b), in unit-quaternion coordinates. Their signed cost is c₋=2[1−|a×b|²]. On c₋≤1/4 both squared imaginary radii are ≥7/8 and the absolute dot product v of the two unit axes is ≤2√2/7<1/2. Indeed c₋≥2a₀²,2b₀² and c₋≥2(a·b)². Moreover c₋≥a₀²+b₀²+v² in this region, since 1−|a|²|b|²≥(a₀²+b₀²)/2 and 2|a|²|b|²≥1. The signed axis dot product is uniform on [−1,1], independently of the real parts, whose densities are ≤1. Integrating exp(−tc₋) on this region costs at most π^(3/2)t^(−3/2).

For either remaining spatial link C=(c₀,c), its spatial interaction with A is unmarked. If its time pair is also unmarked, the two costs sum to 2(|c×a|²+|c×b|²)≥(7/8)|c|², by the two-axis bound 1−|v|≥1/2. If its time pair is marked, the costs sum to at least 2|a|²|c_perp|²+2c₀², with c_perp perpendicular to the axis of A. In either case they dominate [1−(C·e)²]/2 on S³ for a unit pole e (respectively the real axis or the pure axis of A). Against Haar, the integral of the exponential of this last cost is at most π^(5/2)/(2t)^(3/2)<7t^(−3/2): reflect the polar angle into [0,π/2], use sin θ≥2θ/π in the exponential and sin²θ≤θ² in the measure. The two remaining links integrate separately after dropping their mutual nonnegative cost. Finally the complement c₋>1/4 costs at most exp(−t/4), bounded by 6000 t^(−9/2) by maximizing t^(9/2)exp(−t/4) at t=18. Combining the pieces proves the displayed constant.

Allocate 1/W of the action to F_Σ and the rest to the independent plaquettes. The Haar chart yields, for β≥W L²,

    I_Σ(β) ≤ J((1−1/W)β)^{3W−3} C [β/(W L²)]^(−9/2)
           ≤ 10⁴ exp(9/2) (W L²)^(9/2) β^(−9W/2).

Here (1−1/W)^{−(9/2)(W−1)}≤exp(9/2). Thus the dimension-dependent part of this upper bound carries no additional exponential in W.

For a lower bound on I_0 use the ordinary chord coordinates. Let δ=1/(3√β)≤1, with β≥1. Restrict the first straight holonomy to angles [π/4,π/2], of mass ≥1/4, and retain its unit imaginary axis n. For each of the other three take the same angle interval and an axis within δ of n. Each such set has probability at least δ²/20 since (1−cos δ)/2≥δ²/5 for δ≤1. For each straight holonomy choose the exactly commuting target with its same angle and common axis n. Its angular group distance from the actual holonomy is at most δ, by rotating the axis. For all ordinary chords take a Haar ball of radius δ centered at the identity in the interior and at the target in that link's direction on a coordinate seam. The axial tree lies in the interior of these seams. The exact target connection has zero action. A Haar ball of this radius has mass at least δ³/12, using sin t≥2t/π up to δ. Each perturbed face is at distance at most 4δ, hence costs at most 8δ². Consequently

    I_0(β) ≥ (1/4)(δ²/20)³(δ³/12)^{3W−3} exp(−48βWδ²)
           ≥ exp(−C₀W) β^{−(9W−3)/2},
    C₀ = 48/9 + 3log 12 + 9log 3 < 22.68.

The omitted constant in the second lower bound is 3³·12³/(4·20³)>1. Combining, each nonzero temporal ratio satisfies

    r_q ≤ 10⁴ exp(9/2) (W L²)^(9/2) exp(C₀W) β^(−3/2).

For fixed ε>0 and log β≥[(2/3)C₀+ε]W the right side tends to zero. In fact β≥exp(16W) gives r_q≤exp(−0.9W) for every even L≥4. At L=4, W=128, the log of the prefactor 10⁴exp(9/2)(W L²)^(9/2) divided by W is below 0.38 and this quotient decreases thereafter. Since C₀<22.68 the exponent is at most (0.38+22.68−24)W. Since H_c=−log[(1+Σ_{q≠0} r_q²)/8], this proves the first result. It bounds every sufficiently large-box first crossing, regardless of whether the cost is monotone. At the other end the uniform area estimate of YM-R83j gives H_c→0 uniformly over 0≤β≤1/250: its bound is 6W[20e(1−exp(−2/250))]^{L²/2} for each temporal comparison. This gives a constant lower bracket for β_* at large L.

## Comparing any sector with its classical minimum

Let a_B=min S_B. Around a minimizing configuration in the anchored tree gauge move each of its M chords within distance δ=1/(3√β). Use its geodesic to that point as U_e(t)=U_e(0) exp(tX_e), |X_e|≤δ, 0≤t≤1. The first derivative of the total action vanishes at the minimizer. Each four-factor trace has second derivative of magnitude at most (4δ)² by the product rule and operator norm bounds; the same estimate holds for inverse links. All 6W faces together cost at most 48Wδ² above the minimum, by Taylor's formula. The product of the M ball masses gives

    −log I_B(β) ≤ β a_B + (3M/2)log β + C₀W + C₁

with C₁=3log 3+log 12<6. For any 0<t≤β the independent coordinates give the other direction,

    −log I_B(β) ≥ (β−t)a_B − (M−4)log J(t)
                ≥ (β−t)a_B + [3(M−4)/2]log t.

In the relative free energy F_B=−log(I_B/I_0), use t=W for the numerator lower bound and t=β for the denominator lower bound. As a_0=0, for β≥W≥2,

    F_B ≥ (β−W)a_B − (3M/2)log(β/W) − 6log W − C₀W − C₁,
    F_B ≤ β a_B + 6log β + C₀W + C₁.

The abelian diffuse trial of YM-R83f bounds a_B by a constant on each bounded-aspect family. Thus β/W→∞ suffices for F_B/β−a_B→0. Apply the two inequalities to the short rank-four twist and its pulled-back rank-two double separately. The latter has a_B′=0, while on the seed the former has a_B≥2/3. For an explicit finite statement put γ=β/W≥512, with W≥128 on the stated seed. Since (log γ)/γ, (log W)/W and (log β)/β decrease over their respective ranges, the lower short estimate and upper double estimate imply

    F_short/β ≥ (1−1/512)(2/3) − (3/2)(3+1/128)log(512)/512
                 − [6log(128)+6]/(512·128) − C₀/512,
    F_double/β ≤ 2C₀/512 + [6log(65536)+6]/(512·128).

Here the double has 2W sites and rank two, so a_double=0. Direct substitution gives [2log r_short−log r_double]/β=−2F_short/β+F_double/β<−1. This is control of the actual finite-volume partition ratios for these fast-growing couplings, including entropy. It does not treat β of the order of log L.

## What is left at seed aspect

The upper crossing bracket and the constant lower bracket permit a finite limiting crossing. To exhibit the information gap at the level of sector data, fix b₀>1, b_s=1/250 and K=L⁴. Define

    v_L(b)=b [1+(b/b_s)^K]^(−1/K),        t_L(b)=[1+(b/b₀)^K]⁻¹,
    f(b)=(1+b)^(−3/2)/log(e+b).

For the seven q≠0 let C_{L,q} be the fixed-box amplitudes of YM-R83d on this seed aspect and set

    r̂_{L,q}(b)=t_L(b) r^{Wilson}_{L,q}(v_L(b))
                +[1−t_L(b)] C_{L,q} f(b),                  r̂_{L,0}=1.

Use sufficiently large L. The seven amplitudes converge in the ordered limit to positive constants below 0.005. Both components have nonnegative normalized Fourier weights: this is physical for the first, and follows from Σ_{q≠0}C_{L,q}f(b)<1 for the second. Thus the interpolation has legitimate center probabilities. It matches the genuine small-b Taylor coefficients through every fixed-box order below K, and has the genuine fixed-box high-b leading amplitudes. At every fixed b<b₀ it tends to r̂=1 by the uniform strong-coupling comparison at v_L(b)≤b_s. For b>b₀ it tends to the small positive amplitudes times f(b). Consequently the first 1/45 crossing of this family tends to b₀: the preceding convergences hold uniformly away from b₀ on bounded intervals. For b,L→∞ its logarithms are o(b L²), and its fast-growth endpoint also has uniform center probabilities. This is a comparison family of sector probabilities, not a Wilson construction. It shows specifically how the established endpoint, transform and fast-coupling bounds can coexist with the absence of a growing first crossing. A proof at logarithmic running coupling needs additional uniform control of the actual sector data in the interval between the two brackets.

## Finite checks

Run `python3 axial_entropy.py` in `ledger/evidence/YM-R83d/` and compare with `axial-entropy-checks.txt`. The code builds and inverts the chart without commuting holonomies in the order-twelve dihedral group, where commutators need not be central. It includes center signs on the canonical sheets. It exhausts all 1,728 chord assignments on 2×1 and tests both inverse directions on 2⁴, 4³×2, and 6³×3. The selected plaquette counts on the two seed boxes are 381 and 1941. The evidence also verifies the displayed constants with rational logarithm enclosures. The SU(2) inequalities above use continuous Haar measure.
