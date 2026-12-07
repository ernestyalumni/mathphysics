# The physical SU(2) transfer on two adjacent open squares

## Result and labels

**Conjectured** under the program convention for a paper derivation pending independent cross-family review. Take a 1-by-2 spatial strip with free boundary, all seven links and both Wilson plaquettes, periodic Euclidean time, and equal couplings β. If Z_n is its physical partition function and H_m=log(Z_m²/Z_{2m}), then for some finite β₀

    0 ≤ H_m ≤ 2(0.06)^m < 1/45                 (β≥β₀, m≥2).

As β→∞ the first excited to vacuum transfer eigenvalue ratio tends to (5−√21)²/4, about 0.04356. The shared spatial edge contributes a mixed color singlet. The same limit on one isolated square is (3−2√2)², about 0.02944. A separate argument below gives the fixed-length strip spectrum at its bottom and a size obstruction at fixed time. **Reproduced** for the exact Hessian and singlet-multiplicity controls. The compact-to-Gaussian passage is analytic. The coupling threshold is qualitative.

## Space, gauge group and compact transfer

Write the seven-link graph as three paths between the endpoints of the common edge, of lengths 3,1,3. A degree-two vertex requires equal representation spins on its two incident path edges. The trivalent invariant at each common endpoint has multiplicity one for spins j,k,l satisfying |j−l|≤k≤j+l and j+k+l an integer, and is absent otherwise. Consequently the normalized physical electric convolution has one eigenstate per admissible triple and eigenvalue ρ_{2j+1}³ ρ_{2k+1} ρ_{2l+1}³, where ρ_d=I_d(β)/I_1(β) and k labels the shared edge. The magnetic multiplier is the product of the two face weights. On the gauge-invariant Hilbert space the symmetric physical transfer is positive, compact, and trace class. Indeed the one-link continuous Wilson density has summable positive Fourier eigenvalues with representation multiplicities at positive β, and the magnetic factor is positive and bounded on the compact space. At β=0 the transfer is a rank-one projection in the normalized convention. For β>0 the strictly positive electric kernel makes the largest eigenvalue simple. Its normalization by a positive scalar per slice has no effect on H_m or eigenvalue ratios.

## A compact integral at each fixed time period

Use normalized Haar integration, τ(U)=Tr(U)/2, and write all Wilson weights in shifted form exp[−β(1−τ)]. Fix a spatial spanning tree on each time slice by successive vertex gauges rooted at a common vertex. There are two remaining spatial chord links. The spatial tree and its gauge variables have unit Haar volume. Next use the root gauge at successive times to set its temporal links to the identity except on the final bond, with holonomy g. This leaves a normalized Haar integral over g and, on each time bond, five nonroot temporal links. These gauge choices use Haar translations with Jacobian one. At fixed g, the flat configuration has both face holonomies equal to identity. The open rectangle is simply connected, so this fixes both chords to identity in tree gauge. All temporal links on each time bond then equal its root value by the temporal plaquettes on the tree. There is a unique zero of the shifted action at each g. We integrate over g itself and do not divide a second time by its conjugation orbit.

Use Lie algebra coordinates exp(i x·σ/√β) for each chord around identity and exp(i y·σ/√β)g_t for each nonroot temporal link around its flat value g_t. Here σ are Pauli matrices, g_t is the identity except at the final bond, and the pinned y at the root is zero. Normalized Haar contributes (2π²)⁻¹ β^(−3/2) per group variable to leading order. For one component, let D be the 7-by-5 pinned vertex incidence, C insert the two chords into the edge array, and B be the two oriented face boundaries as rows. Write Δ_g x for the time difference with the final value rotated by Ad_g across the wrap. Up to the sign convention on D, the exponent of the limiting Gaussian measure is

    −(1/2) Σ_t [ |BC x_t|² + |C Δ_g x_t + D y_t|² ].

All three color components enter and the final rotation acts on color. In a tree with both rails and the left rung, the two face sums are successive oriented differences of the rung chords, so |det BC|=1. The quadratic form is positive definite at fixed g: its spatial terms first force every x_t to zero, then D has trivial kernel on pinned vertex variables. For each fixed n the smallest Hessian eigenvalue has a positive minimum over compact SU(2). Smoothness of the action gives a uniform quadratic lower bound on a neighborhood of these minima, and compactness gives a positive action gap outside that neighborhood. Taylor expansion after rescaling and Gaussian dominated convergence therefore give the Laplace limit uniformly in g at this n. The transverse dimension is 21n and the outside contributions remain negligible after multiplication by β^(21n/2). No bound uniform in n has been used here.

Integrating y_t gives the factor ((2π)^(15/2)/det(DᵀD)^(3/2))^n. The residual electric form on face variables q=BCx is

    (Δ_g q)ᵀ (BBᵀ)⁻¹ (Δ_g q),           BBᵀ = [[4,−1],[−1,4]].

Indeed, after projecting onto the orthogonal complement of im D, the edge vector with prescribed face curls u and least squared norm is Bᵀ(BBᵀ)⁻¹u. The shared edge has opposite orientations around the two faces. The eigenvalues of this matrix BBᵀ are 3 and 5. All coordinate and auxiliary-integration factors outside the resulting g-dependent oscillator integral are positive constants raised to the nth power, times β^(−21n/2).

## Gaussian trace with the remaining color projection

For each spatial eigenvalue μ the limiting action on its three-vector q is one half the sum of |Δ_g q|²/μ+|q|². With the electric Gaussian normalized, the one-component symmetric kernel is

    (2πμ)^(−1/2) exp[−(x−y)²/(2μ)−(x²+y²)/4].

Its Hermite eigenvalues are √r times r^j, j≥0, where r+r⁻¹=2+μ and 0<r<1. This follows by matching the cross coefficient to the sum of the two square coefficients in Mehler's formula, or by the time determinant computed in the evidence. For μ=3,5 let a=(5−√21)/2 and b=(7−3√5)/2. Time twisting inserts the same color rotation on both vector oscillators, so integrating g projects onto simultaneous rotation singlets. For mode occupations i,j the representation is Sym^i(V)⊗Sym^j(V) for the spin-one color representation V. Sym^i(V) has one copy of each spin i,i−2,…, by the decomposition into traceless symmetric tensors and their traces. The dimension of the joint singlet space counts shared spins k with i=2p+k and j=2q+k. Summing over p,q,k≥0 gives the generating factors for the two self-contractions and the mixed contraction.

Consequently there exists one positive per-slice scale s_β (a fixed positive constant times β^(−21/2) in the shifted unnormalized link convention) such that for every fixed n≥2,

    lim_{β→∞} Z_n/s_β^n = W_n = [(1−a^{2n})(1−(ab)^n)(1−b^{2n})]⁻¹.

The proportionality constant in s_β includes the Gaussian vacuum and is the same for every n. The physical limiting H_m is the sum of log[(1+u^m)/(1−u^m)] over u=a²,ab,b². In particular the limiting H₂ lies between 0.00655577 and 0.00655580.

## From fixed-period traces to a bound valid at every period

Let T_β have trace moments Z_n/s_β^n with eigenvalues λ₁≥λ₂≥…≥0. For any integer n≥2,

    (Tr T_β^{n+2}/Tr T_β²)^(1/n) ≤ λ₁ ≤ (Tr T_β^n)^(1/n).

First pass to lower and upper limits in β, then let n grow. The two bounds approach one since W_n→1. Subtract λ₁^k from the kth moment for each fixed k and repeat the inequalities on the excited space. Here (W_n−1)^(1/n)→a² and W₂−1>0, so λ₂→a². This use of fixed-n limits does not interchange an uncontrolled growing period with β. The excited squared norm relative to the vacuum tends to W₂−1<0.00328561. Thus for sufficiently large β,

    B_β = [Σ_{i≥2} (λ_i/λ₁)²]^(1/2) < 0.06.

For every m≥2 the sum of the mth powers of these ratios is at most B_β^m. Positivity gives 0≤H_m≤2 log(1+B_β^m)≤2 B_β^m simultaneously in m. This proves the stated bound. There also exist C<∞ and s<1 with H_m≤Cs^(m−2) for every β≥0 on this fixed graph. On any bounded closed β interval, the normalized symmetric Haar kernel is continuous in Hilbert–Schmidt norm, the positive top eigenvalue is simple (also at zero), and the second-to-first ratio has a maximum below one. The relative squared excited norm is bounded there. These facts give the required constants together with the large-β estimate.

## Finite longer strips and the size question

On an open 1-by-d strip of fixed length d the same tree uses both rails and the left rung. The d-by-d chord-to-face matrix is triangular with diagonal ±1, the d oriented rows of B span the cycle space, and the spatial and temporal quadratic forms have the same strict positivity argument. The matrix BBᵀ is tridiagonal with diagonal 4 and neighboring entries −1. Its eigenvalues are μ_j=4−2 cos(πj/(d+1)), 1≤j≤d. At each fixed d the compact weak-coupling limit is therefore d three-vector Gaussian oscillators with one common color projection. Its first excited ratio is r(μ₁)² by the absence of a one-vector singlet and the presence of the square of the lowest mode. The moment argument gives the same limit for the compact transfer ratio. As d increases this ratio approaches (2−√3)².

Other excitations accumulate. For each pair i≤j of normal modes there is an independent two-vector singlet. Because μ_j<6, each such excitation has eigenvalue relative to the vacuum at least (4−√15)². The thermal purity is at most the probability of the vacuum. Hence

    lim_{β→∞} H_m ≥ log[1+d(d+1)(4−√15)^{2m}/2]       (d,m fixed).

This gives a diverging lower bound on the fixed-time weak-coupling answer when the strip length subsequently increases. A finite-strip spectral gap alone cannot control the total excited trace uniformly in length at a fixed period. The cubic program scales the time period with the spatial size and uses periodic boundaries in three spatial directions.

## Evidence and remaining problem

Run `python3 -B ledger/evidence/YM-R80a/strip_control.py` from the plan directory. It checks the discrete Gaussian Hessian determinants for four time periods, two spatial modes and three twists (including a nondiagonal rational rotation). The determinant for cos θ=c is (p_n−2)(p_n−2c)², with p_0=2, p_1=2+μ and p_{n+1}=(2+μ)p_n−p_{n−1}. The script compares 100 singlet bidegrees, encloses the limiting H₂ and the first excited ratio, and bounds the squared excited norm using rational arithmetic. Output is in `ledger/evidence/YM-R80a/strip-control.txt`. This evidence checks the Gaussian evaluation, not the compact Laplace remainder. An explicit finite β₀ and estimates for growing periodic three-dimensional space at the physical coupling remain open.
