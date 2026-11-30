# Slice mutual information as a sufficient seed estimate

**Conjectured.** Proposed finite-volume argument on paper, pending independent review. This note derives a sufficient information estimate and evaluates two controls. The finite composed inequality against any normalized positive product law is **kernel-checked** in `YMFormal.replica_purity_le_twice_information`. For the product of marginals its right side is twice the mutual information. The parity control and the last Gaussian rational comparison are **reproduced**. Establishing that estimate uniformly for four-dimensional Wilson SU(2) remains open.

## The joint law on two boundary slices

Take an even short period n and keep the transverse geometry (2n)³ fixed in both traces. Set A=T^{n/2}, Z=Tr Tⁿ, and ψ(x,y)=A(x,y)/√Z. C23 gives a symmetric, strictly positive kernel. The joint density q(x,y)=ψ(x,y)² of the opposite slices has integral one. Its two marginals coincide and have density h(x)=Tⁿ(x,x)/Z relative to normalized slice Haar measure. Define the mutual information in natural logarithms by

    I(X;Y) = ∫ q(x,y) log[q(x,y)/(h(x)h(y))] dx dy.

All densities here are continuous and strictly positive on the compact finite-volume configuration space. Let u(x)=√h(x), a unit vector in L². The Hellinger affinity B between q and its product of marginals is

    B = ∫ ψ(x,y)u(x)u(y) dx dy = ⟨u,Au⟩/√Z.

For the positive compact operator A, B ≤ λ₁(T)^{n/2}/√Z. Raising to the fourth power and retaining the top eigenvalue in the full trace gives B⁴ ≤ λ₁(T)^{2n}/Z² ≤ Tr T^{2n}/Z². Jensen's inequality for log, applied under q to √(h(x)h(y)/q(x,y)), gives log B ≥ −I/2. Therefore

    κ(n) ≤ 2 I(X;Y).

Thus I ≤ 1/160 nats on the whole pair of opposite slices suffices. The marginal h includes its full equilibrium weight, with no assumed Haar independence among the links. Positivity of the amplitude is essential to the inner-product step. A kernel with varying signs or phases requires a separate argument.

## Where a genuinely new estimate would enter

For any fixed ordering of the transverse links the chain rule gives I(X;Y)=Σₗ I(Xₗ;Y | X₁,…,Xₗ₋₁). This specifies a local quantity that can be summed. A proof would need a small enough *sum* at bounded physical separation uniformly in the cutoff. An upper bound on individual unconditioned correlations does not control these conditional terms. Data processing also gives a lower bound when most observables are discarded. Passing a test with a few chosen Wilson loops alone cannot certify this criterion.

In fact, for the Wilson kernel, every bare link with distinct endpoints on the first slice is independent of the *entire* second slice. The time-link average makes A invariant under separate gauge transformations of the two boundary configurations. Gauge-transform the source of the chosen link on the first slice only. Averaging the transform against Haar replaces any test function of that link by its Haar mean while leaving every second-slice test function fixed. This holds for every β. A sum of these unconditioned bare-link informations would therefore give zero even when the cost is positive.

An exact reduction removes some of this redundancy. Choose a rooted spanning tree of the spatial graph. Let G_v be the ordered product of the original links on the tree path from the root to v, using inverses on reversed edges, and set G_root=1. Keep W_e=G_s U_e G_t⁻¹ on every chord e from s to t. The map from links to the G_v and W_e is bijective. Tree links can be recovered recursively, and chord links satisfy U_e=G_s⁻¹ W_e G_t. Inversion and left/right Haar invariance triangularly carry the reference product measure to product Haar in these coordinates. Gauge invariance allows both boundary fields to be put independently in tree gauge. Consequently q and both marginals depend only on the W coordinates, and the log likelihood ratio integrates over all the tree G_v with unit factor. The mutual information of the full two-slice law equals that of the two collections of chords. For V vertices and 3V spatial links this retains 2V+1 group elements per slice. The common conjugation at the root can be left in place. This reduction keeps all spin-network and flux sectors and gives a smaller, still extensive family on which to attempt the conditional estimates.

For an explicit obstruction, take m≥2 independent binary coordinates as the state space with uniform measure. Put χ(x)=the product of its m signs and A(x,y)=1+εχ(x)χ(y), for 0<ε<1. This is a strictly positive symmetric kernel with operator eigenvalues 1, ε and zeros. Taking n=2 and T=A gives h=1 and q(x,y)=1+cχ(x)χ(y), with c=2ε/(1+ε²). Each single X coordinate is independent of the *entire* Y field, since the average of χ over any remaining bit vanishes. Yet

    I = [(1+c) log(1+c)+(1−c) log(1−c)]/2,
    exp(−κ) = (1+ε⁴)/(1+ε²)².

For ε=1/2 the purity is 17/25 and c=4/5, so the seed fails. The information sits in the last link conditional on the other m−1. A gauge-sector or loop-basis truncation can discard precisely such information.

## A massless control with an explicit physical scale

A single free harmonic oscillator of frequency ω>0 on a Euclidean time circle of period t has normalized transfer eigenvalues exp(−kωt), k≥0, after removal of the vacuum energy. Summing the geometric series gives purity tanh(ωt/2). The opposite-slice positions are jointly Gaussian with correlation ρ=sech(ωt/2). For example, the periodic covariance is proportional to cosh(ω(t/2−|s|)) for 0≤|s|≤t, giving this ratio at s=t/2. The covariance determinant then gives

    I = −(1/2) log(1−ρ²) = −log tanh(ωt/2) = κ.

A single transverse free Maxwell polarization at nonzero spatial momentum 2π/(2t) on a continuum spatial torus of side 2t has ωt=π. Its cost log coth(π/2) is about 0.0865, already above 1/80. The spatial zero mode, constraints on it, and the other modes are unnecessary in this factorized free-field comparison. This illustrates the scale obstruction in a massless theory. It is not an identification of compact four-dimensional lattice U(1) with free Maxwell theory.

The comparison isolates the question for SU(2). One needs control of all the statistical dependence between the two complete boundary configurations across a fixed physical distance. The chain rule and the Gaussian example identify which estimates would be relevant; neither supplies a nonperturbative weak-coupling estimate.

## A positive control uniform in the lattice cutoff

For a single real nearest-neighbor free scalar of mass m on this periodic lattice, put t=na, μ=mt and let k have three integer components in [−n,n−1]. Diagonalizing the real spatial quadratic form gives one real oscillator per eigenvalue with multiplicity. In Fourier language a non-self-conjugate pair supplies two real modes. The one-dimensional difference equation for each mode has solutions exp(±aE s) in integer time s, with 2(cosh(aE)−1)=(ma)²+4Σ sin²(πkᵢ/(2n)). Write M²=(ma)²+4Σ sin²(πkᵢ/(2n)) and e=aE. In dimensionless mode coordinates the single-step kernel is proportional to exp[−(1/2+M²/4)(x²+y²)+xy]. This is the Mehler kernel with frequency parameter sinh(e) and evolution parameter e, because cosh(e)=1+M²/2. Its normalized eigenvalues are exp(−je), j≥0. Thus the separation in physical action units is

    ε_k = tE_k = 2n asinh(√[(μ/(2n))² + Σ sin²(πkᵢ/(2n))]).

The periodic time covariance solves the same second-order difference equation with wrapping, so its opposite-slice correlation is sech(ε_k/2). In this model the entire pair of boundary fields has I=κ=Σₖ log[(1+exp(−ε_k))/(1−exp(−ε_k))]. This includes every oscillator occupation, not just one particle per momentum.

For n≥μ/2 the argument of asinh is at most 2. On [0,2] its derivative is at least 1/√5. Concavity of sine on [0,π/2] gives sin(π|kᵢ|/(2n))≥|kᵢ|/n. Consequently ε_k≥√(μ²+4‖k‖∞²)/√5 ≥ μ/4+‖k‖∞/2. Put z=exp(−μ/4), q=exp(−1/2). At shell radius j≥1 the full integer cube has 24j²+2 sites. Extending the momentum sum to all integer sites and using log[(1+x)/(1−x)]≤2x/(1−x²) yields

    κ ≤ [2z/(1−z²)] [1 + 24q(1+q)/(1−q)³ + 2q/(1−q)].

For example take μ=48 and n≥24. The Taylor polynomial of exp at 1/2 through degree two gives q<5/8, and that at 3 through degree eight gives exp(3)>20, so z<20⁻⁴. Substitution of these rational bounds gives I=κ<1/160 for every such cutoff, sufficient even through the general inequality κ≤2I. This is a paper proof with an exactly reproduced final rational comparison. In the massless control, the nonzero first mode has ε_k=2n asinh(sin(π/(2n)))≤π, so even that single lattice mode exceeds the seed cost at every finite n. This mode comparison needs no prescription for the zero mode.

The distinction in the two calculations is an independently supplied physical mass in the Gaussian dispersion. Assuming that dispersion or an independently positive renormalized mass for interacting four-dimensional Yang–Mills would leave the research problem unresolved. The controls test the quantifiers, the high-momentum tail, and all occupation multiplicities of a proposed argument.

## Exact finite gauge checks

We also tested the complete boundary law in four-dimensional periodic Z₂ Wilson boxes with spatial sides (2,1,1) and (2,2,1). The normalized weight of a negative plaquette is (a/b)². Fix a spatial tree, enumerate the 32 or 512 remaining binary link configurations, and average over every rooted gauge transform of the neighboring slice. If E is the number of spatial links, V the number of vertices, F(x) the spatial count of negative plaquettes and h(x,γy) the Hamming distance, the matrix on orbit representatives has entries

    T_xy = 2⁻ᴱ (a/b)^{F(x)+F(y)} Σ_γ (a/b)^{2h(x,γy)}.

The factor 2⁻ᴱ includes both the uniform orbit-state measure and the time-link gauge average, since their cardinalities multiply to 2ᴱ. A constant rescaling of T cancels in the normalized boundary law. The code keeps the scale for the independent partition-function comparison. Integer matrix powers give exact rational purity. Directed 45-digit decimal arithmetic encloses both logarithmic quantities. The three time-two traces on spatial (2,2,1) agree exactly with a separately computed plaquette-code weight enumerator. At a/b=1 the matrix is rank one, I=κ=0.

The frozen grid used a/b=1, 2/3 and 1/2, n=2,4,8,16 for (2,1,1) and n=2,4,8 for (2,2,1). All 21 runs completed. One additional (2,1,1) example at a/b=2/3, n=12 was chosen after inspecting the grid to separate the thresholds. There κ=0.00856158 and I=0.00855389. The exact cost is below 1/80, while the sufficient criterion 2I≤1/80 fails. At n=16 it passes. These boxes test the inequality and its loss in an actual finite gauge theory. Their geometry and gauge group differ from the SU(2) seed target. The stored table labels the additional case by its unique period 12.

See the [control table](../ledger/evidence/YM-R13/z2-controls.tsv) and [executable calculation](../ledger/evidence/YM-R13/check_z2_information.py).

## A nonabelian subgroup and the one-site transfer formula

Take Q₈={±1,±i,±j,±k} in its defining SU(2) representation and its cyclic subgroup C₄ generated by i. On a spatial torus (1,1,1) the three links are group elements and the three spatial plaquettes are their commutators. They can be nontrivial for Q₈. With β=2 log(b/a), a plaquette of energy e=1−Re tr(g)/2 has weight (a/b)²ᵉ. Time-link integration averages over the simultaneous conjugation of all three links on the neighboring slice. Passing to conjugacy orbits requires retaining each orbit's *size*. If K is the symmetric kernel on raw triples, its orbit matrix in the coordinate basis has entries Mᵢⱼ proportional to |Oⱼ|Kᵢⱼ. The unnormalized joint orbit masses are (Mⁿᐟ²)ᵢⱼ(Mⁿᐟ²)ⱼᵢ. Using the square of a single entry would bias the nonuniform orbits. Conjugacy labels inside an orbit carry no further boundary information because the time-link average is independently invariant at both ends.

The 18 calculations cover both groups at a/b=1, 2/3 and 1/2 and periods n=2,4,8. Q₈ yields 176 orbit states and C₄ yields 64. Both normalized time-one traces were checked against the four-link sum for all three couplings. At a/b=2/3 each time-two trace also matches a separate sum over the original spatial triples and two gauge links. In C₄ the full spectrum factorizes over three links. For w=(a/b)² the single-link convolution against normalized counting measure has eigenvalues (1+w)²/4, (1−w²)/4 twice, and (1−w)²/4. Both Z(n) and Z(2n) agree exactly with the cubed one-link traces at every listed point.

For Q₈, a/b=2/3, n=8, the cost is 0.00112228 and the complete-slice information is 0.00112204. This checks the criterion in a noncommuting subgroup on a degenerate spatial geometry. It supplies no evidence of cutoff-uniform decay for continuous SU(2). [Exact controls and logarithmic enclosures](../ledger/evidence/YM-R13/quaternion-controls.tsv) · [Calculation](../ledger/evidence/YM-R13/check_quaternion.py).
