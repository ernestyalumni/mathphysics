# Time-column mixing and the continuous-time SU(2) lattice Hamiltonian

## Result

There is a spatial-volume-uniform estimate for compact SU(2) at **arbitrarily large temporal coupling** if the spatial plaquette coupling is small enough. Write ℓ=⌈6(1+βₜ)⌉. For 0≤βₛℓ≤1/64 the full physical Wilson transfer on a periodic spatial cube of side L≥4 has every nonleading eigenvalue at most 2^(−1/ℓ) times its leading eigenvalue. The sector projection is included.

Consequently the actual continuous-time Hamiltonian on that spatial lattice, with unit-sphere electric Laplacian coefficient 1/(2B) and spatial magnetic coefficient b, has E₁−E₀≥log(2)/(6B) whenever b≥0, B>0 and bB<1/384. This bound holds uniformly in L. A partition-function comparison also controls the sum over all states at large physical time. These statements keep the spatial lattice spacing fixed. On the isotropic line the column criterion reaches only β≤1/448, where ℓ=7 for positive β in that interval. YM-R96 covers a larger isotropic interval.

## Labels

**Conjectured** under the project standard for a new paper derivation, pending independent review. **Reproduced** for the rational constant bounds, the complete finite bridge checks and the compact-rotor numerical benchmark in `ledger/evidence/YM-R98`. **Inconclusive** for the isotropic tuned continuum theory. No claim of priority in the strong-coupling literature is made.

## Evidence

### 1. A positive-temporal-kernel comparison on an entire column

Use the auxiliary axial transfer A and gauge projection P derived in YM-R96 on this branch. On a periodic time cylinder, condition on two endpoint slices, then update the entire time history of one spatial link. The conditional is a one-dimensional SU(2) chain with positive vertical kernel k(u⁻¹v)=exp(βₜ τ(u⁻¹v))/Z and site potentials exp(hⱼ·uⱼ), |hⱼ|≤4βₛ. A change of just one spatial neighbor at time s alters only that one potential. This uses the four incident spatial plaquettes and their twelve distinct other links for L≥4.

The k-convolution eigenvalue on the irreducible dimension d≥1 is α_d=I_d(βₜ)/I₁(βₜ). Indeed the class Haar density on the angle is 2 sin²θ/π, the normalized character is sin(dθ)/(d sin θ), and the cosine integral plus the Bessel recurrence gives this ratio. For x>0, I_j(x)>0. Differentiating its series gives the standard neighboring-order recurrences. Differentiation also gives

    I_j(x)²−I_{j−1}(x)I_{j+1}(x) = (2/x²)∫₀ˣ t I_j(t)² dt > 0     (j≥1).

For example combine I_{j−1}=I'_j+jI_j/x and I_{j+1}=I'_j−jI_j/x with x²I''+xI'−(x²+j²)I=0 and differentiate x² times the difference. The lower integration endpoint is zero. Thus the neighboring ratios decrease with j. If r=I₂/I₁, the recurrence I₀/I₁=2/x+r and strict Turán inequality give r(2/x+r)<1. It follows that

    α_d ≤ exp[−(d−1) asinh(1/βₜ)] ≤ exp[−(d−1)/(1+βₜ)].

For y=1/βₜ, the decreasing integrand in asinh(y) gives asinh(y)≥y/√(1+y²)=1/√(1+βₜ²)≥1/(1+βₜ). On one block of ℓ bonds use the character expansion and |χ_d|≤d to obtain the density estimate

    ‖k^{*ℓ}−1‖∞ ≤ S(e^(−6)),       S(x)=(1+x)/(1−x)³−1.

Write ε=S(1/400)<0.010057, using e⁶>400. Multiplication by the interior site potentials changes the ℓ-step integral kernel pointwise by factors between exp(−4βₛℓ) and exp(4βₛℓ). Hence each endpoint-to-endpoint kernel lies between l=(1−ε)exp(−4βₛℓ) and u=(1+ε)exp(4βₛℓ), independently of the other columns.

For any positive one-site reference law, reweighting by a function whose maximum-to-minimum ratio is R changes its total variation by at most (√R−1)/(√R+1). To verify this, bound |f−Ef| by the secant line of the convex absolute-value function on [min f,max f], take the expectation, and maximize over the mean. For two possible starting spins of the block the kernel ratio has oscillation ratio at most (u/l)². Multiplication by the same future and endpoint weight cancels when comparing rows. Thus the conditional distributions of the next full block endpoint can be coupled with disagreement probability at most δ=(u−l)/(u+l)<0.072430. This bound holds moving forward or backward through a bridge. If the last endpoint itself is pinned, its disagreement is zero when that pin agrees on the two chains.

A perturbation of one neighboring spin at time s changes the log site potential by a linear function of oscillation at most 4βₛ. Conditional on all other columns and on both endpoint pins, couple the two s-site *marginals* with disagreement probability at most a=tanh(βₛ). Given their values, the two halves are independent. Along each half couple block endpoints successively by maximal coupling, then fill the interiors with the corresponding conditional bridge laws. From the first equal endpoint on, use the same path. At distance n the mismatch probability is at most aD(n), D(n)=δ^⌊n/ℓ⌋. In a partial last block, the start of that block supplies the indicated bound. If only one endpoint pin changes, the same argument starts with probability one there and yields D(distance). For several interventions glue the single-change couplings over the successive conditional laws. The mismatch probability in the end-to-end coupling is at most the sum of these individual bounds, simultaneously at each time.

### 2. Volume-independent spectral ratio and partition estimate

Put θ=2^(1/ℓ). Then D(n)≤2θ⁻ⁿ and Σ_{n∈ℤ}D(|n|)θ^|n|≤4ℓ/(1−2δ). For the twelve spatial neighbor columns the weighted influence sum is bounded by

    R = 12a Σ D(|n|) θ^|n| ≤ 48 βₛℓ/(1−2δ) < 0.877049.

Compare two strip laws on [0,M] with arbitrary fixed end slices. For a full conditional update of one column the direct contribution from its two boundary differences is at most 2Φ(j), where Φ(j)=θ⁻ʲ+θ⁻⁽ᴹ⁻ʲ⁾. The neighbors running through the strip contribute the above convolution of their time-indexed mismatch probabilities. Hence B(j)=2Φ(j)/(1−R)≤17Φ(j) is a supersolution. To avoid assuming existence of a jointly stationary coupling, initialize the two Gibbs marginals at stationarity and repeatedly update a uniformly chosen column using the couplings above. At every step both marginals remain correct. The maximal positive excess of a coordinate mismatch probability over B decreases by a factor ≤1−(1−R)/N per update, where N=3L³. This proves the claimed expectation comparison after arbitrarily many updates.

For Tr Aᴹ pin its time-zero slice and use the two periodic copies as boundary values. For each bounded slice observable, its expectation at time n varies with the pin by at most 2N‖f‖∞ B(n). The connected time correlation has the same exponential rate after M→∞. Testing f=ψ/ψ₀ for each nonleading eigenfunction as in YM-R96 gives its ratio ≤θ⁻¹. The positive top eigenfunction of A is gauge invariant, and P commutes with A, so the ratio estimate holds on the full physical Hilbert space. No constant from the sup norm of the selected test survives the nth-root limit.

For a separate trace estimate keep βₜ **fixed** and interpolate the magnetic coupling from 0 to βₛ. This avoids multiplying the variation bound by the diverging temporal coupling. Compare the physical Hᴾₘ=log[(Tr(AP)ᵐ)²/Tr(AP)²ᵐ] via the auxiliary periodic traces as in YM-R96. With Dₘ=⌊(m−1)/2⌋, the physical and auxiliary defects satisfy

    Hᴾₘ ≤ 2 H̄ₘ ≤ 4N S(exp[−m/(1+βₜ)]) + 3264 m βₛ L³ θ^(−Dₘ),       m≥4.

At zero magnetic coupling the normalized unprojected trace is (1+Σ_{d≥2}d²α_d^m)^N. Therefore H̄ₘ(0)≤2N S(exp[−m/(1+βₜ)]). At positive coupling condition on slices separated by m in periods m and 2m. Their interior specifications agree. A four-link spatial plaquette near the midpoint differs in expectation by at most 4·2·2·17 θ^(−Dₘ). The derivative of the defect has prefactor 2m·3L³βₛ. Integrating proves the bound. The factor 2 from physical projection follows from 1≤S₂ₘᴾ, Sₘᴾ≤S̄ₘ and log S̄ₘ≤H̄ₘ for traces normalized by the shared leading eigenvalue.

### 3. Removing the temporal cutoff

Hold L and the spatial mesh fixed. Set temporal spacing h→0, βₜ=B/h and βₛ=bh. The preceding criterion holds for all sufficiently small h if bB<1/384, since hℓ→6B. On the slice Hilbert space define

    H₀=−(2B)⁻¹ Σₑ Δ_{S³,e},     V=b Σ_{p spatial} τ(Uₚ),     H=H₀−V.

The Laplacian has eigenvalue −(d²−1) on representation d. V is a bounded multiplication operator at each finite L. Divide out all scalar kinetic normalizations and write the transfer T_h=W_h K_h W_h, W_h=exp(hV/2). K_h is the product of the normalized rotor kernels. All these commute with the site gauge action; their restrictions define the physical problem. Clearing a scalar per step preserves the eigenvalue ratio and period defect.

We record the spectral convergence, since strong convergence of semigroups on its own would not identify the two lowest energy levels. In each fixed d, the angular integral for α_d and sin(dθ)/(d sin θ)=1−(d²−1)θ²/6+O_d(θ⁴) give β(1−α_d)→(d²−1)/2. Under the Haar tilt exp(β cos θ), βEθ²→3 and βEθ⁴→0 by θ↦√β θ, using 1−cos θ≥2θ²/π² on [0,π] for domination. Thus A_h⁰=(I−K_h)/h converges on each finite Peter–Weyl block to H₀. If any d_e>D, the kinetic energy there is bounded from below by [1−exp(−Dh/(B+h))]/h, whose limit is D/B. At fixed L the subspace with all d_e≤D is finite dimensional. First choose D large and then h small. This proves **norm** convergence of (A_h⁰+c)⁻¹ to (H₀+c)⁻¹ for c>0; the limit is compact.

Put J_h=(T_h−K_h)/h. Since (W_h−1)/h→V/2 in norm and K_h→1 strongly, J_h is uniformly bounded and tends strongly to V. For sufficiently large c the resolvent of A_h=(I−T_h)/h is (A_h⁰+c)⁻¹[I−J_h(A_h⁰+c)⁻¹]⁻¹. Strong convergence of uniformly bounded J_h is uniform after composition on the right with the compact limit resolvent. Thus this expression converges in norm to (H+c)⁻¹, also after restriction to gauge-invariant states. The top two resolvent eigenvalues converge by the variational principle. For small h they are the reciprocals of c+(1−λ_j(T_h))/h, j=0,1; the essential point c+1/h of the denominator is above both. Consequently λ₀(T_h)→1 and

    E₁−E₀ = lim (λ₀(T_h)−λ₁(T_h))/h
           ≥ lim λ₀(T_h)(1−2^(−1/ℓ))/h = log(2)/(6B).

No estimate in this conclusion depends on L. The proof of resolvent convergence is at each fixed L; it does not exchange the spatial and temporal limits.

The physical trace comparison also passes to any fixed time T>0. Choose integers m with mh→T. In decreasing order λ_j(T_h)≤exp(h‖V‖)λ_j(K_h), by the variational characterization of the squared singular values of W_h K_h^(1/2). Physical eigenvalues obey the same upper majorization by the full-space list. For small h, mh≤2T and mh/(B+h)≥T/(2B). Including the magnetic factor, the sorted eigenvalue bounds are therefore majorized by the decreasing rearrangement of exp[2T‖V‖−T Σₑ(dₑ−1)/(2B)] with multiplicities ∏ₑdₑ², a summable majorant at fixed L. Removing the largest J values leaves at most the sum outside any chosen J basis states. Thus the sorted trace tails are uniform as J→∞. The finite leading eigenvalues converge after taking their mth power, yielding the desired time-T Hamiltonian traces. In particular,

    log [(Tr_phys e^(−TH))² / Tr_phys e^(−2TH)]
      ≤ 4N S(e^(−T/B)) + 3264 b T L³ exp[−T log(2)/(12B)].

For fixed B,b and T proportional to L this tends to zero with a stated volume prefactor. The spatial lattice remains fixed throughout.

### 4. Independent checks

From `ledger/evidence/YM-R98`, run `python3 column_constants.py`, `python3 bridge_check.py` and `OPENBLAS_NUM_THREADS=1 python3 rotor_check.py`. Their outputs are in `checks.txt`. The bridge check enumerates all 128 six-bond binary conditional laws in its design and directly checks 5,376 single-perturbation inequalities using rational probabilities. It exercises fixed and changed endpoints independently of the abstract coupling proof. A separate 32-mode SU(2) character calculation uses direct angular quadrature and a tridiagonal magnetic class observable. It compares (1−λ_j)/h to the corresponding Hamiltonian energies as h decreases. It checks normalizations and convergence on a rotor model; it does not stand in for the many-link proof.

## Not done / not checked

This result addresses the strong-coupling Hamiltonian at fixed spatial cutoff. There is no uniform estimate here as the spatial lattice spacing is sent to zero on the four-dimensional asymptotically free trajectory. A finite-volume spectral gap uniform in L is distinct from construction and uniqueness of an infinite-volume ground state. The proof does not claim such uniqueness. The exact Wilson finite-strip solution, the optimal strong-coupling threshold, and a reviewed proof of these paper arguments remain open in this packet.
