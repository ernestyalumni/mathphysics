# Slice mutual information as a sufficient seed estimate

**Status.** Proposed finite-volume argument on paper, pending independent review. This note derives a sufficient information estimate and evaluates two controls. The finite composed inequality against any normalized positive product law is **kernel-checked** in `YMFormal.replica_purity_le_twice_information`. For the product of marginals its right side is twice the mutual information. The parity control and the last Gaussian rational comparison are **reproduced**. Establishing that estimate uniformly for four-dimensional Wilson SU(2) remains open.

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
