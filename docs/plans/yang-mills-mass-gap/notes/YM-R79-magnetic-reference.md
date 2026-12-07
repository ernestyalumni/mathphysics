# Electric marking at full spatial Wilson weight on a periodic cubic box

## Result

Consider the finite SU(2) Wilson lattice with spatial graph (Z/LZ)³, L≥5, m≥2 time steps, and equal positive temporal and spatial couplings β. Keep the full spatial action and interpolate each temporal edge from Haar averaging at z=0 to its Wilson kernel at z=1. Let R be the radius of the Taylor germ at zero of H_m=2 log Z_m−log Z_{2m}. There are absolute constants C and β₀ such that

    R ≤ C [1+log(eβ)/L³]^(9/8) β^(−3/8)         (β≥β₀).

The same constants work for every L≥5 and m≥2. In particular R=O(β^(−3/8)) on the physical aspect ratio L=2m with β tending to infinity at most logarithmically in m. In particular there is an uncanceled complex zero or pole of Z_m²/Z_{2m} approaching zero along any sequence with β tending to infinity. All real transfers along 0≤z≤1 have strictly positive partition functions. This result obstructs continuation to z=1 by the single Taylor series around zero for this particular marking. The physical ratio and the continuum mass gap remain open on the cubic boxes.

## Labels

**Conjectured** under the program convention for a paper proof pending independent cross-family review or formal verification. **Reproduced** below for an exact finite-group control of the covariance formula. The companion note `YM-R79-square-endpoint.md` treats the full physical endpoint on one isolated open square.

## The first coefficient

Give the link coordinates normalized product Haar measure, let W(x)=exp(β Σ_p τ(U_p(x))) with τ half the fundamental trace, c=∫W, h=√(W/c), and dν=h² dx. Every temporal edge has electric kernel J+z(K−J), with J Haar averaging and K convolution by the normalized SU(2) Wilson density. Work on the vertex-gauge-invariant Haar Hilbert space. The transfer A(z)=h E(z) h uses the product E of the edge kernels there. Dividing out c per time slice preserves H_m. At zero A(0)=|h⟩⟨h| and Z_n(0)=1. At one this transfer has the physical cyclic traces up to their canceled scalar. The positive continuous kernels before gauge projection give positive traces on the real interval.

In a gauge-invariant Peter–Weyl basis, E has eigenvalue z^k times the product of the edge eigenvalues ρ_d=I_d(β)/I₁(β) on every state supported on k nontrivial edges. The one-link coefficients are summable with their d² multiplicities at every fixed β. Hence E is a trace-class polynomial of degree at most the number E₀ of spatial edges. Gauge invariance forbids support with a degree-one vertex. Four edges of minimum nontrivial support form a square on these tori. A square C carries one normalized real character χ_d(U_C) for each d≥2. Consequently

    A(z) = |h⟩⟨h| + z⁴ Σ_i ρ_{d(i)}⁴ |h χ_i⟩⟨h χ_i| + O(z⁵),

where i=(C,d) and the expansion uses trace norm at fixed L,β. The leading exterior-square coefficient of ∧²A(z) is the positive sum of rank-one operators formed from h∧hχ_i with weights ρ_d⁴. We use normalized wedges, whose inner products are determinants of the two-by-two Gram matrices. Its nonzero spectrum equals that of the positive trace-class Gram matrix

    G_ij = ρ_{d(i)}² Cov_ν(χ_i,χ_j) ρ_{d(j)}².

In particular one must keep correlations between distinct character labels and between distinct plaquettes. Applying (Tr B)²−Tr B²=2 Tr(∧²B) to B=A(z)^m and using Z_{2m}(0)=1 gives

    [z^k]H_m=0 for 1≤k<4m,       [z^(4m)]H_m=2 Tr G^m.               (1)

For a spatial Haar law G is diagonal and this gives the R78a leading formula. At full magnetic coupling the law is a three-dimensional Wilson measure. The following estimate uses only elementary upper bounds on its marginal densities and energy.

## Two uniform bounds on one face

Let θ_p∈[0,π] be the conjugacy angle of U_p, so τ(U_p)=cos θ_p. There are E₀=P=3L³ spatial edges and plaquettes. Put S=Σ_p(1−cos θ_p) and f(β)=−log∫exp(−βS) dx. Then f(0)=0, f′=E_ν S and f″=−Var_ν S≤0. Thus E_ν S≤f(β)/β.

A finite spanning tree can be set to the identity by vertex gauges pinned at one root. Conditional on its original links, each of the remaining M=2L³+1 links is translated on the left and right by fixed group elements and stays independent Haar. Face traces are gauge invariant. For β≥1 restrict all M remaining links to the identity ball of radius ε=β^(−1/2). Its Haar volume is at least c₀ε³, by the radial density (2/π)sin²θ. On that event θ_p≤4ε and S≤8Pε². This gives

    f(β) ≤ (3/2)M log β + C P.

For a lower bound choose k=2L³−2 independent Haar face holonomies under the original product law. The construction below orients links arbitrarily and uses the unfixed link variables.

1. Choose all xy faces of layer z=0 except one. In the dual two-dimensional torus take a spanning tree rooted at the omitted face. Reveal base-layer links outside the primal edges crossed by that tree. Process the dual leaves toward the root. Each face uses one fresh parent-edge link; conditional on the past its holonomy is Haar. Then reveal that link. This supplies L²−1 faces.
2. Reveal all vertical links from z to z+1 for z=0,…,L−2. Use both types of vertical faces (xz and yz, each once) between these layers. Conditional on the earlier layers and on the nonwrapping vertical links, each face uses its own fresh top horizontal link, giving another 2L²(L−1) independent Haar holonomies.
3. Choose a rooted spanning tree in the horizontal graph of sites. On the vertical seam from z=L−1 to z=0, reveal the root's vertical seam link. For each tree edge moving away from the root, its seam face uses one known seam link and one new child seam link. All horizontal edges have been revealed. This supplies L²−1 more independent Haar holonomies.

Each conditional law in this construction is constant Haar, so the entire selected list has product law. The count leaves M−k=3. The construction uses only the selected faces. Dropping all other nonnegative terms in S gives exp(−f(t))≤[∫exp(−t(1−τ))dU]^k. The one-face integral is ≤C(1+t)^(−3/2), by sin²θ≤θ² and 1−cos θ≥2θ²/π². Thus f(β/2)≥(3/2)k log β−CP. Concavity gives f′(β)≤2[f(β)−f(β/2)]/β. Since θ²≤(π²/2)(1−cos θ) and all face means coincide,

    E_ν θ_p² ≤ (C₁/β) [1+log(eβ)/L³].

Set R₀²=A[1+log(eβ)/L³]/β with a sufficiently large absolute A. The probability of θ_p≤R₀ is at least 3/4. Uniformly in L one has R₀≤1/8 for all sufficiently large β. As a shorter check, using only step 2 gives the same bound with L replacing L³, already sufficient at logarithmic running.

There is also an upper bound on the probability density. Conditional on all but one edge of p, that edge has Haar density proportional to exp(t τ(Uq)) for some unit quaternion q, with 0≤t≤4β. This uses the four incident spatial plaquettes and the real linearity of the quaternion half-trace; t=0 gives uniform Haar. Restricting the normalizing integral to a ball of radius (1+t)^(−1/2) around its maximum bounds the density above by C₂(1+t)^(3/2). Conditional U_p is a left/right Haar translate, possibly inverted, of the same edge. Its unconditional density is bounded by C₃β^(3/2) relative to Haar. With s=θ_p², its density on [0,R₀²] is at most M=C₄β^(3/2)R₀, since sin²θ/(πθ)≤θ/π. All constants so far are independent of the grid size.

## A single-face variance that grows at weak bare coupling

Let D=⌊1/R₀⌋ and take integer dimensions d between ⌈D/2⌉ and D, omitting d=1. Call their number N. Give these labels on one plaquette equal coefficients 1/√N in the abstract Gram space, zero elsewhere. The associated real function under ν is

    F(s) = N^(−1/2) Σ_d ρ_d² χ_d(exp(i√s σ₃)).

Only the class angle matters. Uniformly for these labels ρ_d≥1/2 for all sufficiently large β. To see this, use the circle Fourier integral for I_d/I₀. The probability on [−π,π] proportional to exp(β cos u) has E u²≤C/β: the denominator after removing exp β is at least c/√β by integrating |u|≤1/√β, and the numerator is at most Cβ^(−3/2) by 1−cos u≥2u²/π². Thus I_d/I₀≥1−C d²/β. Since 0<I₁≤I₀ and d²/β≤1/A, choosing A large enough gives the lower bound.

The character is Σ_k cos(k√s) over k=1−d,3−d,…,d−1. For s≤R₀², |k|√s≤1. Its derivative with respect to s is −(1/2)Σ_k k² sinc(k√s), with the continuous value at zero. Since Σ k²=d(d²−1)/3 and sinc(u)≥sin(1)>0 for |u|≤1, F decreases there and |F′|≥c₅D^(7/2).

Condition on this interval of probability p₀≥3/4. The density of F under the conditional law is at most M/(p₀c₅D^(7/2)). A real random variable with density at most B has variance at least 1/(32B²): the interval of radius 1/(4B) about its mean has mass at most 1/2. The variance decomposition then gives

    Var_ν F ≥ c₆ D⁷/(β³ R₀²) ≥ c₇ β^(3/2)/[1+log(eβ)/L³]^(9/2) =: u_{β,L}.     (2)

This bounds the Rayleigh quotient of G on each unit packet from below. Conversely, the single-face marginal is at most C₃β^(3/2) times Haar, so the variance of Σ a_dρ_d²χ_d on that face is at most C₃β^(3/2)Σ|a_d|² by Haar orthogonality. The upper and lower estimates match in their power of β on each single-face block when log(eβ)=O(L³). Packets on different plaquettes are orthonormal in the character-label space; no independence of their Wilson observables is needed. By the spectral Jensen inequality ⟨v,G^m v⟩≥⟨v,Gv⟩^m and positivity of G^m, taking the trace gives Tr G^m≥P u_{β,L}^m.

## From one coefficient to a singularity

Each Z_n is a polynomial of degree at most nE₀. Reduce the rational function Z_m²/Z_{2m} and normalize its numerator and denominator at the origin. Their combined degree, including multiplicity, is at most 4mE₀. If the nearest remaining zero or pole is at distance R, factor these polynomials into terms (1−z/ζ). The logarithmic coefficients satisfy

    |[z^k]H_m| ≤ (4mE₀/k) R^(−k).

The positive coefficient in (1) ensures that the reduced function is nonconstant. At k=4m the two estimates imply 2P u_{β,L}^m ≤ E₀ R^(−4m). As P=E₀, this gives R≤2^(−1/(4m))u_{β,L}^(−1/4) and the asserted uniform bound. The finite polynomial degree is essential. A large coefficient by itself would not give this conclusion for a general analytic function.

## Evidence

The face-order check `ledger/evidence/YM-R79/face_order.py` verifies, by explicit edge incidence, the fresh-edge condition in all three steps on L=5,6,7. The small control in `ledger/evidence/YM-R79/cube_mark.py` uses a single open Z₂ cube with six correlated faces. It independently computes the degree-eight coefficient from the closed electric paths of the marked transfer and from the covariance matrix. The off-diagonal term is nonzero. Run `python3 -B cube_mark.py` and compare with `cube-mark.txt`. This control tests the coefficient identity and its factors; the weak-coupling radius bound uses the compact SU(2) estimates above.

## Not done

There is no numerical β threshold here. The singularity is certified by its distance bound, without a location or a limiting distribution. A series anchored differently or estimates directly at positive real coupling require separate analysis. This proof gives no upper or lower bound on the four-dimensional physical mass gap.
