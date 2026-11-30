# Passing a mixed vacuum gap to every reconstructed phase

**Conjectured application, with a kernel-checked conditional step.** Suppose the infinite-volume continuum **mixed vacuum** obtained from the Wilson construction has a spectral gap of width Δ>0. Under the every-phase reconstruction, that same open energy interval is empty in each reconstructed vacuum sector, including a selected phase of probability zero. The missing premise is a mixed vacuum gap in the identified physical normalization. No numerical result in this program supplies it.

## Test the spectral window with the same words

Let the phase law have full support on the compact phase space. Take one finite linear combination A of field words with fixed labels and spacetime Schwartz tests. In each reconstruction let vₓ=AΩₓ. Assume time translations implement Uₓ(t)=exp(itHₓ), leave Ωₓ fixed, and translate all tests in the right-hand word by the same t. Include all such linear combinations in the common family, whose images are dense phase by phase.

For χ smooth of compact support in (0,Δ), put ρ=|χ|² and choose its Fourier kernel k with ρ(E)=∫ k(t) exp(itE) dt. The convention absorbs the Fourier normalization into k. Then

    Nₓ = ‖χ(Hₓ)vₓ‖² = ∫ k(t) ⟨vₓ,Uₓ(t)vₓ⟩ dt.

The spectral theorem justifies this integral since |⟨vₓ,Uₓ(t)vₓ⟩|≤‖vₓ‖² and k is Schwartz. For a left and a right word, form the tensor of the conjugate reversed left tests with the simultaneous translate of the right tests. Integrate this tensor against k. Each Schwartz seminorm of the tensor at fixed t grows at most polynomially in |t| by the triangle inequality for polynomial weights. Integrating against k therefore produces a fixed joint Schwartz test. The unweighted translate by itself need not be jointly Schwartz in t and the field arguments. Summing the resulting tests with the two word coefficients gives Nₓ as a finite sum of phase Wightman evaluations. The degree-zero term, when present, is killed by ρ(0)=0.

It follows that Nₓ is continuous and its phase average equals the same mixed response. A mixed gap sets that response to zero. A positive value at any phase would give a positive lower bound on an open set of positive probability. Thus χ(Hₓ) vanishes on every word vector. Boundedness and density give χ(Hₓ)=0 for every phase. A countable family of smooth windows with nonzero sets covering (0,Δ) now gives spectral projection zero on that interval. Endpoints remain available, including the vacuum atom. No direct-integral identification of the Hilbert spaces is needed.

**Kernel-checked.** The two lemmas in [PhaseFilter.lean](../formal/YMFormal/PhaseFilter.lean) are `YMFormal.phase_response_zero` and `YMFormal.phase_filter_zero`. The second accepts phase-dependent normed spaces, continuous linear filters, a common dense family and continuous integrable squared responses with zero phase averages. The translation calculation, the spectral projection argument and the application to the submitted construction are paper arguments.

## An observable criterion in Euclidean time

Alternatively fix a positive physical time τ. For each common vacuum word use its positive spectral measure in the variable z=exp(−τE) on [0,1]. A gap Δ is equivalent to support in K=[0,q]∪{1}, q=exp(−τΔ), for a dense family of words. If the finite-volume vacuum measures have that support and their moments converge for every integer m≥0 to the mixed moments, the mixed measure has the same support. Indeed the masses are bounded by convergence at m=0. Uniform approximation by polynomials then identifies the weak limit against every continuous test, including tests supported in (q,1). If only positive-time moments are available, tilt every measure by exp(−t₀E) for a fixed physical t₀>0 and establish the zeroth *tilted* moment. The tilt is strictly positive at each finite energy. A limiting atom at z=0 cannot create finite subgap energy. On lattices of spacing a use kₐ=ceil(τ/a) and times m kₐ lattice steps for this argument. A uniform physical lower gap Δ then places each nonvacuum eigenvalue of the rescaled transfer at most q.

For phase measures with continuous moments and a compact phase space, continuity of the zeroth moment bounds all masses uniformly. The same polynomial approximation gives continuity of every filtered phase integral. Its barycenter and full support finish the argument as above. This version requires only positive vacuum moments, provided that the limits and barycenter are independently identified.

There is a useful test that removes a possibly unknown vacuum expectation. If cₘ=∫ zᵐ dν, put dₘ=cₘ−cₘ₊₁=∫ zᵐ(1−z) dν. For a finite positive measure, K-support implies 0≤dₘ₊₁≤q dₘ for every m. Conversely, the inequalities at all m imply dₘ≤d₀qᵐ. For q<r≤s<1, the same moment is at least rᵐ(1−s)ν([r,s]). Letting m grow shows that ν([r,s])=0. Countably many such compact intervals cover (q,1). More generally an upper estimate Cqᵐ for all sufficiently large m suffices. This criterion permits a positive atom at z=1 and uses a positive measure. Finitely many successful inequalities leave subgap weight possible. A strict, rigorous violation at one m excludes the proposed support for that measure.

## Which construction has the required data?

**Source-claims, pinned source inspection.** In OpenAI-YM-20261028 at `3456e5e`, `YM/EveryPhase/Extension.lean:51–72` packages the realization in each phase, vacuum identification, low-energy shell and heat estimates, tested continuity and the two barycenter identities. The boundary barycenter is proved in `YM/EveryPhase/Barycenter.lean:75`. `YM/EveryPhase/Polynomials.lean:55,85` defines the vacuum word and the bounded-support word predicate used in the heat estimate. `YM/EveryPhase/Light.lean:132,173` defines the positive shell and word spectral measure. The existing bounds scale as u² at small positive energy and s⁻² at large heat time. A positive measure with density proportional to E near zero satisfies both types of upper estimate and has spectral weight in every positive interval near zero. Upgrading that polynomial decay is substantive.

**Open.** To use a Wilson seed one must identify the continuum mixed *vacuum* correlations of the same words with the finite-volume vacuum limit, including the common scale, calibrated coupling, field renormalizations, boundary conditions, contact prescriptions and order of spacetime and cutoff limits. A single finite spatial box does not establish a volume-uniform gap. The every-phase construction contains more information than the public existential interface. The argument also requires density of the chosen test words in the sector to which the conclusion is applied.

**Two controls.** On [0,1] with the uniform phase law, put νₓ=δ₀ for x>0 and ν₀=δᵣ for q<r<1. The mixture is supported in K, while the phase at zero has subgap weight. Tested continuity fails. For a thermal control take energy levels 0,1,1+ε with 0<ε<1 and A interchanging only the two excited levels. The vacuum correlation is zero. At inverse temperature b the real-time trace correlation is [exp(−b)exp(itε)+exp(−b(1+ε))exp(−itε)]/Z. It has lines at ±ε despite a vacuum gap of one. Periodic finite-time measurements require a separate vacuum projection or controlled zero-temperature limit before they enter the moment argument.

## Quantifying thermal contamination with the full-period trace

Write B for the temporal period in physical units. In a finite box suppose H has a unique normalized vacuum Ω at energy zero, wᵢ=exp(−BEᵢ) and u=Σ_{i>0} wᵢ<∞. A is a bounded insertion. Set C_A(t)=⟨AΩ,exp(−tH)AΩ⟩. For t in [0,B], the normalized thermal autocorrelation F_B(t) satisfies

    (1+u) F_B(t) = C_A(t) + C_{A*}(B−t) − |⟨Ω,AΩ⟩|² + R(t),
    0 ≤ R(t) ≤ u ‖A‖².

Indeed separate the sum over the two energy indices into a ground row, a ground column with its ground entry removed, and the doubly excited block. With θ=t/B, every entry of that last block is wᵢ^(1−θ) wⱼ^θ |Aⱼᵢ|². Bound the geometric mean by (1−θ)wᵢ+θwⱼ. Both the row sums and the column sums of squared matrix elements are at most ‖A‖² by Parseval. All summands are nonnegative, so the same calculation holds in a trace-class box with countably many states. At θ=0 or 1 use the endpoint traces directly.

For 0≤t≤B/2 the mirror excess C_{A*}(B−t)−|⟨Ω,AΩ⟩|² is bounded by ‖(1−P₀)A*Ω‖² min(1,u)^(1−θ). Subtract (1+u)C_A(t); the two potentially opposing contributions R and u C_A lie in [0,u‖A‖²]. This gives

    |F_B(t) − C_A(t)| ≤ [u ‖A‖² + ‖(1−P₀)A*Ω‖² min(1,u)^(1−θ)]/(1+u).

This uses only the full-period excited trace. The elementary bound using the shorter-period trace Tr_exc exp(−(B−t)H) can be weaker and can even require an additional trace-class assumption. At the midpoint the square root is necessary in general: take two energies and a unit exchange operator with excited Boltzmann weight u. Then C_A(B/2)=√u, and F_B(B/2)−C_A(B/2)=√u(1−u)/(1+u). Keeping the reflected vacuum term explicitly isolates a remainder of order u.

If there is already a short-side seed with sum of excited Boltzmann weights ≤η<1 in a *fixed* spatial box, extending time to k periods in that box gives u(kB)≤ηᵏ. The comparison then controls vacuum extraction for bounded insertions. For lattice approximants Aₐ with growing norms a sufficient condition at the midpoint is ‖Aₐ‖² η^(k/2)→0. Spatial enlargement, convergence to the prescribed mixed vacuum and renormalized local fields require their own estimates. In particular F_B(t) from a Monte Carlo finite-period stream gives neither η nor the exact thermal correction.

## Finite-moment controls and proof scope

**Reproduced.** For q=1/2, masses (1/6,2/3,1/6) at (0,1/2,1) have the same first three moments (1,1/2,1/3) as masses (5/9,1/3,1/9) at (1/4,3/4,1). Only the second charges the forbidden open interval. For any finite degree d, choose d+2 distinct rational nodes, including one forbidden node, with all the others in K. The signed weights 1/∏_{j≠i}(zᵢ−zⱼ) integrate every polynomial of degree ≤d to zero, by the leading coefficient in Lagrange interpolation. The positive and negative parts have equal mass and give the two examples after normalization. This is a failure of universal finite identification. Special moment data, for example zero variance at an allowed point, can determine the measure exactly. The rational checker covers degrees through 30 and 230 finite thermal decompositions. [Checker and results](../ledger/evidence/YM-R14/exact-controls.txt) · [Source](../ledger/evidence/YM-R14/check_moments.py).

**Kernel-checked.** The geometric decay argument used to exclude a compact interval is `YMFormal.phase_moment_interval_zero`. It checks the real comparison b rᵐ≤C qᵐ for all m and 0≤q<r, from which b=0 for b≥0. The spectral-measure estimates yielding that inequality are separate.

**Kernel-checked finite thermal estimate.** `YMFormal.thermal_excited_block_le` states the doubly excited bound for an arbitrary finite collection of nonnegative Boltzmann weights and a nonnegative matrix whose row and column sums are each ≤K. Kimi and Neon supplied independently accepted proof terms. Extending to a trace-class box and bounding an operator's matrix by its norm are the paper steps above.
