# YM-N25r — Cross-family review of G8, spectral estimates and crossover

Reviewed pins: YM-N22c 37190abc, YM-N25 57903b51, YM-N26 ad62bfc0. Verdict: **changes** for item 15. The stored classifications and crossover arithmetic survive. The proposed inference that measured-states-only M0 is a lower bound on the physical κ does not follow. The replacement comparison lemma below identifies precisely the missing energy input.

## 1. Trace comparison (N25)

Normalize the unique vacuum transfer eigenvalue to 1. For short period n, put x_i=exp(-n E_i) in [0,1] for every excitation, A=1+sum_i x_i, B=1+sum_i x_i². Then κ=2 log A-log B.

Adding one state x gives the exact difference
```
Δκ=log[(1+x/A)^2/(1+x²/B)].
```
The condition 2B>=xA in N25 is sufficient for nonnegative difference, since 2x/A+x²/A²>=x²/B. It holds for a small initial g=A-1. A stepwise induction need not preserve small g after including an unknown collection of states. A stronger argument addresses that quantifier: for all omitted states together, let U=sum x, V=sum x²<=U. Then Δκ=log[(1+U/A)^2/(1+V/B)]>=0 when A<=2B. In particular any genuine retained excitation list with g<=1 gives a lower bound on the full κ, without assumptions on the number or total mass of the omitted levels.

A second comparison also addresses the use of upper energy bounds rather than exact retained energies:

**Conditional lower-bound lemma.** Suppose a list of distinct positive-energy eigenstates has certified energy upper bounds, giving weights 0<=y_i<=x_i for those states, and set all other y_i=0. If κ_y=2 log(1+sum y_i)-log(1+sum y_i²)<=log 2, then κ_y<=κ_x, even if the full trace has large excitation weight.

Proof. If the true sum g_x>=1, B_x<=A_x and hence κ_x>=log A_x>=log 2. Otherwise consider a finite intermediate weight vector z with y<=z<=x, so g_z<1. Holding other entries fixed, the derivative of κ with respect to z_i is 2(B_z-z_i A_z)/(A_z B_z). On this region
```
B_z-z_i A_z = 1-z_i + sum_{k≠i}(z_k²-z_i z_k)
            >= 1-z_i-z_i(g_z-z_i)
            >= (1-z_i)² >= 0 .
```
Increase coordinates, add the omitted states and pass to the limit in the convergent trace sums. QED.

This lemma is independent of the estimator and handles both effects in the PI's argument if the energy bounds and distinct states are proved.

## 2. Reflection positivity does not supply the required energy bounds

I checked N25 registration section 5.1 and the production tables. The actual method solves the small C(1),C(0) generalized eigenproblem and computes -log[c(t+1)/c(t)] with one variational vector, using a different fallback t' for each momentum class. These are measurements of periodic trace correlators at T=24 (and T=28 or 32 for N26).

In the exact zero-temperature correlator of a centered operator with positive spectral weights, the ratio c(t+1)/c(t) is a weighted average of exp(-E_i) over states coupled to that operator. Its effective energy is indeed at least the lowest vacuum excitation in its channel. The exact finite-period correlator instead is
```
C_T(t)=Z_T^{-1} sum_{i,j} e^{-(T-t)E_i-t E_j} |O_ij|²
```
with the thermal mean subtracted for the connected channel. For an off-diagonal pair the positive cosh contribution is at the transition energy |E_i-E_j|. Reflection positivity and transfer positivity provide nonnegative weights but do not bound those differences below by the lowest energy above the vacuum in the operator's symmetry sector. Image terms also lower the simple logarithmic ratio even for a single vacuum excitation. In a periodic experiment the vacuum-channel inequality therefore needs an explicit finite-temperature and image correction or a separate variational construction.

Independent counterexample (finite positive transfer). Take three orthogonal states with energies 0, 2 and 2.5, the first two even under a Z2 symmetry, the last odd. Let a self-adjoint odd O have its only nonzero matrix elements between the two excited states, with unit matrix element. Its mean is zero. The exact periodic correlator is proportional to e^{-t/2}+e^{-(T-t)/2}, while the lowest odd state has energy 2.5. At T=24 and t=2 its positive, noiseless logarithmic effective energy is slightly below 0.5. The inferred one-state weight at n=6 is at least e^{-3}, giving M0 near 0.095, while true κ is less than 2(e^{-12}+e^{-15})<1.3·10^{-5}. One can add an arbitrarily small nonzero vacuum-to-odd matrix element and preserve the strict failure by continuity. The transfer has strictly positive eigenvalues and the finite-period spectral sums have positive weights. The same obstruction can appear between states of different momentum or flux. It is a counterexample to the claimed implication from reflection positivity, not evidence that these particular lattice data suffer that size of bias.

The relative thermal weight estimate in N26 registration section 5 uses modeled low energies and g(n). A small total thermal weight does not bound the relative thermal contribution to the projected correlator unless the vacuum overlap is also controlled. Exact periodic effects and statistical errors consequently preclude a certified ordering of the recorded energies. The N25 result note acknowledges finite-T terms and statistics, but these qualifications do not establish a one-sided uncertainty interval. A jackknife error bar quantifies estimated variability, and the nonlinear conversion e^{-n E} can have upward statistical bias. The standard pooled delete-one formula also treats leave-out groups as equally weighted, though groups across streams can have different bin counts; coverage needs its own justification. The low t' fallback for many classes is part of the registered estimator, not a plateau certification.

**Decision on M0.** Accept the exact trace algebra, and the conditional lower-bound lemma above. Withdraw the claim that M0=0.0391 is known to underestimate physical κ or that its margin over 1/45 establishes a lower exclusion on G6. Keep the registered ESTIMATE_ABOVE_1/45 label with the explicitly stated model and finite-time uncertainties. A rigorous lower certificate could use truly variational energy upper bounds for distinct states, or quantitatively controlled vacuum-correlator estimates with conservative statistical bounds. This would prove a lower cost bound only. An upper cost bound still requires control of unmeasured spectral mass.

## 3. State counting and N26

N25 registration 5.2 distinguishes three types of sectors. The 0++ band counts one state in each momentum sector of the 12³ slice (1728). Cubic classes are orbits of signed permutations, with the usual reduction for repeated components and 0 or Nyquist components. For example (0,0,1) has six representatives, (0,0,6) has three, and (0,1,2) has 24 at L=12; the production counts agree. Distinct opposite momenta count distinct states even when their energies coincide. The SU(2) conjugation is inner on the physical gauge sector, so there is no independent charge-conjugation copy. The directions of winding give three distinct Z2 flux sectors, each with 144 transverse momenta and zero longitudinal momentum for the straight Polyakov operator. The single charge is its own negative; there is no extra ± winding multiplicity. The rest E irrep has dimension two, if it is isolated in the neutral zero-momentum sector. These counts are legitimate for actual vacuum excitation energies in the indicated sectors. An effective thermal transition need not identify such an eigenstate. MA and MB add model-dependent spin and string multiplets and free Bose products, including two- and three-flux sectors. These are model definitions whose physical completeness and nonoverlap have not been proved.

I recomputed the interpolation from the pinned crossover output, using the full printed numbers and the nominal x-axis. For adjacent points x₀,x₁ with a=log κ₀, b=log κ₁ and c=log(1/45), x*=x₀+(x₁-x₀)(a-c)/(a-b). Its first-order error under independent endpoint samples is
```
σ_x=(x₁-x₀)/(a-b)^2 sqrt[(c-b)^2(σ₀/κ₀)^2
                             +(a-c)^2(σ₁/κ₁)^2].
```
This yields 2.20956086 ± 0.00632512 for M0 and 2.24577731 ± 0.00562230 for MA (unrounded x₁=2.05·7/6). The differences from the recorded last digits come from the six-decimal printed x₁. The registered interpolation and reported errors are correct. The bias values 0.011 and 0.014 are from the chosen continuum model, not a bound on interpolation error for the true lattice spectrum. Three samples do not prove global monotonicity or a unique physical crossing.

N26's regulator arithmetic gives -2.0813 and -1.9417 as printed, hence the registered CONSISTENT label. The equal-physical-time comparison has weaker negative z values (-1.06,-1.35). The +0.7 shift is a descriptive time-bias expectation extracted from N25's own effective masses; it is not a theorem about this estimator (fallback times vary by class). The comparison suggests a lower spectral-model estimate at the finer regulator. It does not establish that the true κ is lower, that the continuum crossover has a particular bound, or even that the ordering persists at other x. The nominal x is calibrated using a string-tension scale estimate, not independently fixed to arbitrary precision. The new N27 data can test the model trend but cannot replace the missing spectral comparison.

## 4. G8 witness and the pooled batch deviation

I compared the two pinned outputs at 37190abc, the G6 inherited decision rule in N22 registration, and the exact affinity inequality in N19, equation (1). The joint mean 0.99847601549 and both intervals reproduce WITNESS_ABOVE at the 1/45 and 1/80 lines; every reported gate passes. The G6–G8 joint-mean difference is about one combined standard error. The witness is a one-sided upper witness for exp(-κ), with no implication of a positive seed.

The pooled batch SE distinction is real. For p pairs, m contiguous batch means x_pb per pair and pair/grand means x̄_p,x̄, the producer uses
```
SE_pool² = sum_{p,b}(x_pb-x̄)²/[pm(pm-1)] .
```
The within-pair method is
```
SE_within² = sum_{p,b}(x_pb-x̄_p)²/[p² m(m-1)] .
```
The decomposition of the pooled sum of squares adds m sum_p(x̄_p-x̄)² to the within sum, with a distinct denominator. The inherited prose does not specify which estimator is intended. The decision SE is the max of the pair SE and the specified B and 2B SEs. At G8 the interval using the larger of the two reported estimates is [0.99776483,0.99918720]; its lower endpoint is strictly above both decision lines. This verifies robustness of the registered classification under either reading. Future registrations should specify the formula ex ante, or predefine a max over the two. Neither formula alone proves coverage for dependent Markov trajectories.

The numerical lower cost statement needs the same distinction: -log(W̄)=0.00152515 is the transformed central witness, whereas -log(0.99918719845)=0.00081313205 is the lower bound using the conservative registered upper interval endpoint, conditional on the statistical model. Thus the claim "κ≥about 0.0015 under the statistical model" should be changed to the central transformed estimate and the interval-based lower bound. The G6 witness should use the corresponding upper endpoint if a confidence-style cost bound is stated. In particular WITNESS_ABOVE excludes neither proposed seed cost.

## Scope

This is a source and arithmetic review. I did not rerun the raw Monte Carlo streams or fit implementations; independent frozen reducers already give matching printed results. The corrections concern the inference from those numerical results and the uncertainty statements. The measured-data classifications and the finite-regulator model estimates remain usable as such. No physical mass gap or rigorous positive seed follows from these packets.
