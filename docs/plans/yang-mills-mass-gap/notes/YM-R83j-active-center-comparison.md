# A positive active-plaquette comparison for compact Wilson center twists

## Result

Given a physical SU(2) Wilson configuration at a prescribed plaquette-sign field B, independently activate each plaquette with positive signed trace t_p with probability 1−exp(−2βt_p). For two sign fields B,B′, let G denote solvability of the mod-two link-sign equations for B+B′ on the active plaquettes. At every finite volume and β≥0,

    Z(B′)/Z(B) = Pr_B(G)/Pr_B′(G).

For closed sheets this gives an explicit uniform small-β area bound on all center-twist free energies. For general β, splitting a sheet into individual plaquette flips keeps each of the two common-event probabilities at least exp(−2β). With independent equilibrium configurations there is an unbiased stopped estimator of the log ratio with a volume-independent per-factor variance bound.

## Labels

**Conjectured** for the finite Wilson comparison and its consequences under the program's review convention. **Reproduced** for the exact competing center-sign fibers and independent compact-Haar two-dimensional transfer comparisons.

## Evidence

### The positive expansion and the common event

Take a finite rectangular periodic lattice, SU(2) Haar probability and t_p=(−1)^{B_p}τ(U_p), τ=Re tr/2. The action weight may be taken as exp(βΣt_p) since the usual shift and electric normalization are common. Disintegrate each Haar link over its adjoint SO(3) image and its two equally likely center lifts. A measurable lift on each edge gives fixed fundamental traces h_p at fixed adjoint links. For mod-two link bits z the signed trace is (−1)^{B_p+(δz)_p}h_p, where δ is the oriented cellular coboundary modulo two. A repeated link in a degenerate elementary plaquette is counted with its full mod-two multiplicity.

For h_p≠0 let s_p be its sign bit, h_p=(−1)^s_p |h_p|. The individual weight is exactly

    exp[β(−1)^(B_p+(δz)_p) h_p]
      = exp(−β|h_p|) [1+(exp(2β|h_p|)−1) 1{(δz)_p=B_p+s_p}].

A zero trace gives weight one and is always inactive. Introduce an active subset P of the terms selected in this expansion. Conditional on the actual physical field, activity is independent, with the probabilities in the Result and zero for t_p≤0. Thus simulation of the active subset needs only native signed plaquette traces. Conversely, at fixed adjoint links and P the weight after summing z is the common positive product of the coefficients times the fraction of z solving the active affine equations. This fraction is zero or 2^(−rank δ_P), independent of the right-hand side whenever solvable.

Define Δ=B+B′. If Δ restricted to P is in the image of δ_P, translation by one solution maps the active equations for B to those for B′. If it is outside that image, a given fixed set of adjoint links and P cannot be compatible with both. Let G be the first alternative. The total unnormalized mass on G agrees for both twists, fiber by fiber. It is positive since the empty active set has positive mass. Dividing by the respective full partition functions yields the formula. On the reduced space of adjoint links and active plaquettes the normalized measures therefore have proportional densities on their common support and disjoint densities elsewhere. Their total variation distance is 1−min(Pr_B(G),Pr_B′(G)). The event definition is invariant under the initial choice of lifts.

### Homology and uniform area suppression at strong coupling

A finite binary linear system has a solution exactly when its right-hand side pairs evenly with every left-null vector. Hence G fails precisely when some mod-two two-cycle carried by P evaluates oddly on Δ. For closed Δ, the same statement has a complementary dual form. On G there is a representative Δ+δz supported entirely on inactive plaquettes. Its dual plaquettes form a closed dual two-chain representing the Poincaré dual of Δ. Conversely any such representative gives a solution. For a nonzero closed class let

    A = min {LᵢLⱼ : the period of Δ through the (i,j) torus is odd}.

If G fails, one connected component of a witnessing cycle (faces joined by shared edges) still pairs oddly. Components have separately zero boundary, since faces of different components share no edge. Project the component to a coordinate plane for which both the homology and the period of Δ are odd. The only nonzero top-dimensional mod-two cycle on that plane uses all LᵢLⱼ faces. Thus an active connected component contains at least A faces.

For extents at least three the graph of elementary plaquettes joined at an edge has maximum degree at most 20. The joint active set is dominated by independent Bernoulli occupancy of parameter p=1−exp(−2β), by using the same independent uniforms conditional on the physical field. Any connected component with at least A faces has a connected subset of exactly A. The number of such subsets containing a designated root is at most binom(20A,A−1): fix an ordering of the at most 20 neighbors at each face and a breadth-first exploration of the set, pad each vertex to 20 slots and encode the slots where its children were first discovered. The root and that bit string reconstruct the embedded tree. There are 6W candidate roots with W=∏Lᵢ. Consequently for either ensemble

    Pr(Gᶜ) ≤ ε = 6W binom(20A,A−1) [1−exp(−2β)]^A.

Whenever ε<1, both probabilities in the exact ratio are in [1−ε,1], so |log[Z(B′)/Z(B)]|≤−log(1−ε). For example binom(20A,A−1)≤(20e)^A gives exponential decay in the wrapping area at fixed β with 20e[1−exp(−2β)]<1 on bounded-aspect growing boxes. This applies directly to the physical Wilson measure, including a prescribed magnetic background. In particular at such fixed small β the temporal ratios tend to one and its neutral electric character has probability tending to one. This is distinct from the fixed-geometry weak-coupling magnetic pairing described in YM-R83f.

### Conditional overlap cost for a finite twist calculation

Without a high-temperature assumption, G may be rare. With a single plaquette difference q, G always contains the event that q is inactive. Conditional on any field the latter has probability at least exp(−2β). A stronger criterion for a present q is available: G also holds when its boundary row is independent of the remaining active rows, since the system with one changed entry then has a solution. Keeping only the inactive event gives the usual two-sided Metropolis acceptance overlap. The full event can improve that overlap.

For a sign difference supported on k plaquettes, telescope through k individual toggles. The intermediate signs are valid positive Wilson ensembles even when the intermediate cochain is not closed. Suppose independent exact equilibrium samples are available, with fresh activation uniforms. For any one ensemble/event probability p, draw until its first success T and use the harmonic number H_{T−1} to estimate −log p. Writing x=1−p, the mean is Σ_{j≥1} x^j/j=−log p, the mean number of trials is 1/p, and the variance is Σ_{j≥1}x^j/j²≤π²/6. Indeed the off-diagonal terms in the second moment sum to 2Σ_{k>j}x^k/(kj), equal to log²p by expanding the logarithm's square. The stopped estimator therefore has bounded variance even when the event is rare, while its expected sample count properly records the rarity.

One independent log-ratio replicate sums the 2k signed estimates. It is unbiased, has variance at most kπ²/3 and costs at most 2k exp(2β) independent configurations in expectation. Averaging O(k/δ²) replicates followed by a standard median-of-means repetition O(log(1/η)) gives error δ with failure probability at most η. For example a batch of at least 4kπ²/(3δ²) replicates fails with probability at most 1/4 by Chebyshev, and independent batch medians obey a binomial tail bound. The expected number of configurations is O(k² exp(2β) δ⁻² log(1/η)). An actual Markov chain requires an independent autocorrelation or mixing analysis. This is a sample-overlap statement, including for β growing logarithmically in mesh denominator, and says nothing about the time to obtain a decorrelated field. On the original uncompounded closed sheet, R83f's fixed-box frustrated rate can force Pr_B(G) exponentially small when B is an unfrustrated reference.

### A prospective parity-resolved conditional Wilson estimator

In the joint physical/activation law condition on the sigma algebra generated by all adjoint link variables (the image of each link in SO(3)) and the entire active plaquette set P, with β and the prescribed signs fixed. The prior choices of center lifts need not be measurable output data. At fixed adjoint links, any two compatible center assignments differ by a uniform element of ker δ_P, and the joint conditional law on the affine solution space is uniform.

Let W(U) be a trace word or a product of trace words with a definite link-center parity c, so that W((−1)^zU)=(−1)^{c·z}W(U) for every link-sign change z. For fundamental loops compute c by adding the traversals of each link modulo two; adjoint words have zero parity. The exact conditional mean in the specified sigma algebra is

    W_cond(U,P) = W(U) 1{c belongs to the row space of δ_P}.

If c is in the row space, its character is fixed across the affine solution set and W(U) is constant there. Otherwise the character has zero mean on ker δ_P. This proves measurability of the displayed quantity, unbiasedness for the Wilson mean, and the exact finite variance identity

    Var(W)−Var(W_cond)=E[|W(U)|² 1{c is outside the row space of δ_P}].

For complex W use variance E|W−EW|². For a product compute its total parity before conditioning. For a sum with multiple parities, condition the individual components and then sum. The variance equality above applies to each definite-parity component; the general sum obeys the conditional variance decomposition. In particular c=0, or parity forced on every field of nonzero word magnitude, leaves the variance unchanged. Being neutral under three *global* center translations alone does not determine this finer linkwise condition. Drawing a uniform fresh element of ker δ_P and applying it as link signs is also an exact center-fiber heat bath; it preserves the adjoint field.

The supplemental check `center_estimator.py` directly sums all link signs on four competing projected fields on the two-site periodic Wilson geometry, with a uniform prior on those four adjoint configurations before Wilson reweighting. It separately sums the conditional Bernoulli activation law and tests row membership both by mod-two elimination and by direct character cancellation. Three Wilson means agree exactly. A single plaquette retains the fraction 94916509345/166829436981 of its raw variance. The product of two plaquettes with identical mod-two boundary has positive raw variance due to the adjoint-field mixture and retains exactly that whole variance. A different two-plaquette product retains 325/873 of its variance. These are finite controls under the specified discrete adjoint prior.

This is a prospective measurement for native Wilson ensembles. Existing summarized records without retained fields or sufficient plaquette/link parity inputs cannot be reprocessed by the displayed test. In particular the link-parity constraint must be evaluated for each specific two-point word in any new measurement. These per-draw variance statements give no assertion about autocorrelation after Markov-chain updates.

### Exact center-fiber and independent full-Haar controls

From `docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R83j` run

    python3 active_fibers.py
    python3 active_haar.py
    python3 center_estimator.py

The center-parity variance comparison is in `estimator-checks.txt`. The first output is in `fiber-checks.txt`. On a two-site four-dimensional torus choose noncommuting compact link lifts from the binary tetrahedral group. Set β=2 log q for rational q>1 so all weights are rational at these lifts. Directly sum all distinct center-curvature syndromes to get each Wilson partition. Independently enumerate the activation subsets with their conditional probabilities and test G by scanning all available curvature syndromes. This exercises both closed changes and an individual open toggle. For one competing-constraint example the direct ratio is 5184/9409; the good probabilities 1024/9409 and 16/81 yield the identical result. These are exact fixed-adjoint-fiber checks.

The second output in `active-haar-checks.txt` uses genuine continuous SU(2) Haar in two dimensions, where the only nonempty closed plaquette cycle on a torus uses the whole plane. For a unit flux difference, G is therefore the complement of all plaquettes being active. Define the positive class weights w(U)=exp(βτ(U)) and h(U)=[exp(βτ(U))−exp(−βτ(U))]₊. The unnormalized weight of an all-active ensemble is exactly the torus partition built from h, with the same center twist. The genus-one character formula gives Z_b(f)=Σ_{d≥1}(−1)^{b(d−1)} f̂_d^A, where A is its area and f̂_d=d⁻¹∫fχ_d dU. Here w−h=exp(−β|τ|) is center-even, so its coefficients vanish at every even d. Consequently Z_b(w)−Z_b(h), the full good mass, is independent of b. This independently proves the Haar identity on all two-dimensional torus areas for which the character sums converge absolutely.

For the computations w uses the Bessel coefficients 2I_d(β)/β. For h, expand 2sinh(βx) on x in [0,1], integrate the exact integer Gegenbauer/second-kind Chebyshev polynomials U_{d−1}(x) against the semicircle weight, and bound the Taylor remainder uniformly. Plancherel gives Σ d²|f̂_d|²=‖f‖₂², bounding the area-A tail past D by (‖f‖∞/(D+1))^A for A≥2. At β=1 and area 8 the direct ratio falls in [0.999977842,0.999977843] while independently enclosed good probabilities give [0.999977842,0.999977844]. Tests at two other areas/couplings also agree.

## Not done / not checked

The uniform area bound proved here is confined to small bare coupling. The event identity is exact outside this regime, but fresh native chains, overlap data and sampling-error analysis would be required for a production estimate. The stopping rule presumes independent configurations. The comparison isolates center twists and does not close the center-neutral excitation bound or the running-seed mass-gap problem.
