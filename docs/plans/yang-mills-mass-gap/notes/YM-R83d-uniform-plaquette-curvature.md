# Uniform plaquette fluctuations and the zero-angle Wilson source

## Results

On a periodic rectangular SU(2) Wilson lattice in dimension d=3 or 4, let W be the number of sites, each extent at least two, and let S_B=Σ_p(1−x_p), with x_p the normalized signed fundamental plaquette trace. For any fixed 0<γ<1 in neutral or rank-two center flux,

    E_B exp(γβ S_B) ≤ exp(C_{d,γ} W),       β≥1,
    1/[2(d−1)β] ≤ E_B(1−x_p) ≤ C_d/β

for each individual face. All constants are independent of the extents and β. For rank-four flux in d=4 the upper bound C(1/β+1/W) holds at bounded aspect. In neutral flux, when every extent is a multiple of four, each *individual* face satisfies

    E_0 exp[γβ(1−x_p)] ≤ C_{d,γ},            0<γ<1.

Thus the rescaled one-face Wilson cost has bounded moments of every order in this family. This includes the dyadic seed boxes of large side length and arbitrarily growing coupling, including logarithmic tuning. In these neutral boxes the physical plaquette has a nonlinear readout from its original zero-angle Hessian with O_γ(exp(−γβ)) error in expectations of bounded one- or two-face products. The same Hessian's linear covariance recovers the raw plaquette covariance up to O(β⁻³). Neither error has exponential decay in the separation.

**Conjectured** for these original paper deductions pending review. **Reproduced** for exact finite gauge dissemination and the finite algebraic source checks. The three-dimensional reference and the physical four-dimensional Wilson lattice have different uses in the program.

## A comparison retaining the global holonomy integral

Use the triangular chart of YM-R83d's axial volume bounds. It leaves d straight based holonomies V_i and Q=(d−1)(W−1) independent Haar plaquette matrices. In the underlying tree chart the Q additional variables are ordinary Haar chords. Put A_max=max_{i<j}N_iN_j and B_max=max_{i<j}W/(N_iN_j). Denote the raw Wilson integral by I_B and the integral on d based group elements by

    K_B(t)=∫ exp[−t F_B(V)] dV,
    F_B(V)=Σ_{i<j} [1−(−1)^Bij τ([V_i,V_j])].

Use the canonical intersection sheets, which are equivalent by link signs to every closed representative with the same flux. The based rectangle bound F_B≤A_max S_B holds in either dimension. On unmarked links J(t)=∫e^{-t(1−τ)}dU≤t^{-3/2}. Use half of the weight at (1−γ)β on the independent plaquettes and half on the based rectangles to get

    I_B((1−γ)β) ≤ [2/((1−γ)β)]^{3Q/2} K_B((1−γ)β/(2A_max)).

For a lower bound hold V fixed and use its seam field as an ideal configuration. Interior links are identity and seam links equal the corresponding V_i. This field has action Σ_{ij}[W/(N_iN_j)]c_ij(V)≤B_max F_B(V), with c_ij the individual based cost. Restrict the Q ordinary chords to geodesic balls of radius δ=β⁻¹ᐟ²≤1 about those links. Each costs at least δ³/12 in Haar probability. Each perturbed signed plaquette is at chordal distance at most 4δ from its ideal signed value. Squaring the triangle inequality gives its cost at most twice its ideal cost plus 16δ². With P=binom(d,2)W this yields

    I_B(β) ≥ (β^{−3/2}/12)^Q exp(−16P) K_B(2β B_max).

For B=0 the reduced d-holonomy result of YM-R83b gives K_0(t) bounded above and below by positive absolute multiples of (1+t)^{−(d−1)} times ℓ_d(t), where ℓ_3(t)=1 and ℓ_4(t)=log(2+t). This follows by setting the reduced width to (2t)⁻¹ᐟ². Positivity and continuity extend the bounds to all t≥0. In rank two the same two-sided form holds with power 3(d−1)/2 and ℓ=1. In fact an anticommuting pair forces an orthogonal imaginary quaternion frame. Given that frame all remaining generators are fixed up to finitely many center signs. The minima are finitely many simultaneously conjugated three-dimensional orbits. In the three adjoint lines, the linearized plaquette map is exterior multiplication by a nonzero difference vector, of rank d−1 on each line. Gaussian upper and lower estimates around these compact orbits give the stated power. There are finitely many flux patterns in both dimensions.

In the ratio of the upper and lower Wilson estimates the residual factor K_B(t_-)/K_B(t_+) has t_+/t_-=4A_max B_max/(1−γ)≥1. Its upper bound is a constant times this ratio to the corresponding power, since ℓ is nondecreasing. This grows at most polynomially in W, using A_max B_max≤W². All remaining powers of β cancel exactly. The product of constants is at most exp(C_{d,γ}W), proving the first exponential moment through I_B((1−γ)β)/I_B(β). Jensen bounds E_B S_B≤C_d W/β. For a fixed orientation all signed face means agree by translation followed, if needed, by a compensating center link change. Nonnegativity gives the individual-face upper bound.

For arbitrary rank-four B in d=4 one can instead lower-bound I_B(β) around an actual minimizing chord array, as in the axial volume bounds, and upper-bound I_B(β/2) by J(β/2)^Q. Thus β E_B S_B≤2β min S_B+C W+12log β. The diffuse abelian trial has min S_B bounded at bounded aspect. Divide by W and use log β/β≤1 to obtain the stated C(1/β+1/W) bound. No flat rank-four saddle is assumed.

The one-face lower bound in every flux uses a single link conditional on its complement. Its law is a translated central probability proportional to exp(t τ(U)) with 0≤t≤2(d−1)β, from the 2(d−1) incident plaquettes. The conditional signed face expectation is at most ρ(t), with ρ(t)=I₂(t)/I₁(t). This is the norm of the quaternion mean of that law. Since ρ′(t) is the positive variance of the one-link trace, it suffices to use t=2(d−1)β≥4. The Gamma integral from the preceding center-entropy control gives 1−ρ(t)≥[3/2−15/(8t)]/t≥1/t.

## From total energy to one-face tails

Use the neutral site-reflection inequality of YM-R83k on closed blocks of side two. For each lattice axis there is an even number of these blocks if the extent is a multiple of four. Translate the block tiling so p has no transverse coordinate on a block boundary. Its relative interior then belongs to one block. Reflections of this template onto all blocks give distinct plaquettes, including at the longitudinal boundaries, because each full face interval on its two longitudinal axes belongs to one block. Let N=W/2^d be the number of blocks. Disseminate exp[γβ(1−x_p)] in that block, with the identity template elsewhere. The chessboard estimate and positivity bound

    [E_0 exp(γβ(1−x_p))]^N ≤ E_0 exp[γβ Σ_{copies}(1−x)] ≤ E_0 exp(γβ S_0).

This proves the single-face exponential moment independent of β and W. For general even extents a unit block can be used instead. Its reflected faces can coincide on the d−2 transverse boundaries with multiplicity at most 2^{d−2}, so this argument gives every 0<γ<2^{2−d}. We are using neutral reflection positivity for this local conclusion. We have not extended the one-face exponential bound to arbitrary twisted background or odd periods. Since 1−cos θ≥2θ²/π² for the SU(2) angle θ, the bounds also give a Gaussian upper tail for √β θ_p.

The mean estimate, which allows odd periods, improves the cubic reference packet of YM-R79 at exceptionally large β. In its proof one may now take R₀²=C/β uniformly in L by Markov. Its one-link staple density bound, character-packet derivative, and positive Gram argument therefore give a single-face Gram eigenvalue ≥cβ^{3/2} and electric-mark Taylor radius ≤Cβ^{−3/8} for every L≥5,m≥2,β≥β₀. The same exponent on logarithmic physical tuning was already in YM-R79; this removes the residual [1+log(eβ)/L³] from its arbitrary-coupling bound. The d=3 reference is the spatial Wilson measure at zero electric marking.

## Calibrating the zero-angle and small-angle sources

In the neutral boxes with the one-face tail, set s=β(1−x) and use the YM-G03e original independently framed zero-angle observable O=−βx+β²(1−x²)/3. Then

    O=−β+(2β/3+1)s−s²/3,
    β(x−E x)=−3(O−E O)/(2β+3)−(s²−E s²)/(2β+3).

The Lᵖ probability norm of the last term is at most C_p/β for each fixed p≥1, uniformly over boxes and faces. Consequently at any two faces,

    Cov(x_p,x_q) = [3/(β(2β+3))]² Cov(O_p,O_q) + O(β⁻³)
                 = J_β² Cov(O_p,O_q) + O(β⁻³),

where J_β=(log z₂−log z₁)′=3/(2β²)+O(β⁻³) is the positive angular slope of YM-G03e, distinct from the electric normalizer J(t). Cauchy–Schwarz uses uniform moments of s and ‖O‖₂=O(β). For the interpretation as two independent inserted source derivatives, the face bases must be distinct.

Completing the square gives the bounded nonlinear statistic

    x̂(O)=−3/(2β)+√[1+9/(4β²)−3O/β²].

This equals x whenever x≥−3/(2β). Otherwise it equals −3/β−x and still lies in [−1,1]. The exceptional event requires s≥β+3/2 and thus has probability ≤C_γ exp(−γβ). The mean of x and products of any two x variables differ from those of their respective x̂ readouts by at most a constant times that probability. Covariances have the same error scale, including between arbitrary separated faces. For more general bounded tests depending on k faces, the expectations of a test at x and at x̂ differ by at most 2‖f‖∞ k C_γ exp(−γβ). The constant here allows each fixed admissible γ. This readout uses a nonlinear function of the original observable, whose correlations are additional data beyond a single mixed Hessian.

For comparison, for an eigenangle θ of the inserted group element put w=1−cos θ, a=βw and y=β√(1−x²)sin θ. The orbital source of YM-G03e has S_{β,h}/β=[e^{−ax}sinhc(y)−1]/a. Here y²≤4as. On each cap a≤A the smooth expansion around zero, with exponential remainder, gives

    |S_{β,h}/β−O/β| ≤ C_A a(1+s+s²)e^{2√(As)}.

Indeed e^{−ax}=1−ax+O_A(a²), sinhc(y)=1+y²/6+O(y⁴e^{|y|}), and y²/a=β(1−x²)(2−w). This also covers a=0 by continuity, and w≤a for β≥1. The exponential one-face bound implies a uniform Lᵖ error ≤C_{A,p}a for any fixed p: absorb the square-root exponential and polynomial into exp(γs) after taking the pth power. Under the positive YM-G03e angle law ∫w dω_β=O(β⁻²); its cap-integrated normalized error is consequently O(β⁻¹). The full-angle identity there remains exact without a cap.

All covariance and readout errors here are absolute errors in bare variables. They do not decay as the two faces separate. Multiplication by the candidate continuum scalar normalization can amplify the O(β⁻³) covariance error to order Z_𝓔²/(β δ⁸) at spacing δ. The exponential nonlinear error also has no asserted physical rate after renormalization. The local estimates leave clustering and the infrared spectral threshold open.

Run `python3 curvature_entropy.py` in `ledger/evidence/YM-R83d/` and compare to `curvature-entropy-checks.txt`. It enumerates all 16,384 gauge curvatures on the periodic 2³ Z₂ lattice and checks the unit-block dissemination against the total exponential moment at two couplings in all three plane orientations. The separate rational test verifies the quadratic and the two branches of the nonlinear readout on 255 choices. The SU(2) curvature estimates are paper deductions.
