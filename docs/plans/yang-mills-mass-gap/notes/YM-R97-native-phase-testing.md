# YM-R97 — Testing the selected OS phase with native Wilson words

## Result

The selected centered stress trace has a computable four-time threshold and an ultraviolet spectral law. For its point state a physical time r/2 above the reflection plane, the normalized spectral distribution of rH tends to Gamma(shape 8, rate 1) as r decreases to zero. The short-time cubic at step r changes sign at a limiting q of 311021/85337600. This tests a specific nonconstant field of the constructed theory.

Ordinary finite Wilson rows converge to the phase mixture. Using the source's translated-word law, an explicit family of additional finite Wilson words recovers a specified phase, including one of measure zero. A lower bound on their four-time forms transfers to the selected chamber with a stated error budget. Independent noise in the last blocking step preserves the ratio of separated coarse plaquette curvatures exactly. A mixing compact model with that same noise has arbitrarily low visible energies.

## Labels

**Source-claims** for the pinned November declarations below. **Conjectured** under the program convention for their new mathematical consequences and the model deductions, pending independent review. **Reproduced** for the rational finite controls. The paper deductions here have not been checked in Lean.

## Evidence

### A named positive-time test in the selected chamber

All source paths in this note are relative to `OpenAI-YM-20261104@c1bb5a5566b2bad9d593980d470439f815895317`. In `lean/YangMills/WilsonProof/Hierarchy.lean:13` the public character, measure and selected point are those of the native selection. Its actual selected chamber is `leaps` in `lean/YM/Phase/Mixture.lean:124`. A future word is a finite list of distinct points strictly above the reflection plane with microscopic tokens, including the empty word. The adjoint reverses the list, mirrors time and transforms the tokens. The kernel pairs the adjoint of the left word with the translated right word. See `lean/YM/Euclid/Words.lean:34,58,64,119`, `lean/YM/OS/Schwinger.lean:26,79,89`, and `lean/YM/OS/Dynamics.lean:57`. Distinct sites within a word can have equal time. Finite complex combinations of these plants are the GNS core used by YM-R91b.

Let Θ be grade-four `centeredTrace` in this hierarchy and C(s) its selected `traceTwo(s)`, the two point values at −s/2 and +s/2 on the time axis. Choose one token projecting to Θ using `lean/YangMills/LatticeFields.lean:75`. The OS reflected token projects to the adjoint physical label, equal to the label of Θ by `lean/YangMills/WilsonProof/NativeSupport/IssuedBridge/OriginalPhaseContours.lean:33` and the selected-theory identification. Multilinearity on physical labels at distinct sites permits this replacement, by `lean/YangMills/VacuumReconstruction.lean:17`. The raw coefficients of that preimage need not be specified to establish the identity. They would be needed for a numerical measurement; the centered continuum trace cannot be replaced by an unnormalized plaquette.

Let v_r be this singleton plant at r/2, E(s) the selected heat operator and X_r=E(r). Native translation invariance and the Gram rule imply, for every r>0 and integer k≥0,

    ⟨v_r,X_r^k v_r⟩ = C((k+1)r).

In particular C(r)≥0 and is real. The source gives r⁸ log²(1/r) C(r)→A=3 dim(g)/π⁴>0; see `lean/YangMills/CorrelationHierarchy.lean:145,155,194` and its transport in `lean/YangMills/WilsonProof/NativeSupport/IssuedBridge/OriginalTraceTest.lean:56`. Thus C(r)>0 for all sufficiently small r. The probability law of X_r in v_r/√C(r) has moments tending to (k+1)⁻⁸. Indeed apply the limit at r and at (k+1)r, whose logarithms have ratio tending to one. X_r is a positive contraction. Polynomials are uniformly dense on [0,1], so the laws converge weakly to the unique measure with those moments,

    dν(x) = (−log x)⁷ dx / 7!      (0<x<1).                                  (1)

The moment identity follows by substituting y=−log x, or by taking the product of eight independent uniform variables on (0,1). The limit has no atom at zero. Applying −log therefore yields the claimed limiting Gamma law for rH in these states. All vectors and heat operators belong to the same selected chamber while r varies.

For d_n=n⁻⁸−2(n+1)⁻⁸+(n+2)⁻⁸, positivity follows from strict convexity. In the four-point form with coefficients q,−(2q+1),q+2,−1 and separations r,2r,3r,4r, the limiting sign is that of q−d₂/d₁ when the two differ. Exactly d₂/d₁=311021/85337600. At q=1/200 the form multiplied by r⁸log²(1/r) tends to A·578335/429981696>0; q=1/300 yields a strictly negative limit. Changing the future singleton time to 3r/2 changes the threshold to d₄/d₃≈0.0862471. Consequently **at the same sufficiently small step r** the first position passes q=1/200 and its translate fails. For fixed n these are statements at positive physical separations, without contact terms. The scaling law probes energy of order 1/r. It does not bound positive energies in a neighborhood of zero held fixed as r shrinks.

The subtraction constant in Θ presents no numerical obstacle for this particular cubic. Choose a grade-four raw preimage of the uncentered stress trace and subtract the selected mean times the grade-four raw unit. The common grade follows from the raw presentation onto all tokens and the grade-preserving projection. By finite linearity and the eventual exact unit in `lean/YangMills/LatticeFields.lean:31–48,75–83`, this gives a legitimate preimage of Θ. On every sufficiently fine row the uncentered and centered singleton pairings differ only by one-point terms and a constant, independent of the right shift by finite translation invariance. Thus the four-term form and both curvatures agree exactly before taking limits since their coefficients sum to zero. The needed raw stress-trace direction itself remains a genuine calibration input.

### What a raw finite Wilson form measures

For a finite future voice z=Σ_i c_i w_i and u_j=d+jτ (d≥0, τ>0, 0≤j≤3), define B_ij(u)=θw_i concatenated with the time translate of w_j by u. All its points are distinct: the left ones have negative time, the translated right ones have positive time. Set

    Lχ(z) = Re Σ_{i,k,j} conj(c_i)c_k b_j σ_χ(B_ik(u_j)),
    b=(q,−(2q+1),q+2,−1),

where σ_χ denotes the phase word reading. The exact native identifications are `lean/YangMills/WilsonProof/NativeSupport/IssuedBridge/OriginalPhaseWords.lean:21` and `OriginalUnselectedWords.lean:11,21` in the same directory. They identify σ_χ with that chamber's separated word expectation and the unselected reading with the mixed native table.

Fix the requested increasing physical-volume sequence p, its returned refinement p_k=p(indices k), every tested word, and every physical time before taking limits. In each sufficiently large box, round each original position to the nearest grid point; reflect the rounded left positions and add the same rounded temporal translation to all slots on each right word. These positions converge to the required physical sites as the mesh tends to zero. Handle ties consistently and stay away from the displayed period faces. At fixed suitable p_k the source's compact point return on a finite set of target tuples gives the full N→∞ limit. Along k→∞ the returned functions converge locally uniformly on that same finite compact set to the unselected table. See `lean/YangMills/FiniteVolume.lean:16,33`, `lean/YangMills/Existence.lean:20,41`, and the actual internal row and outer identifications in `lean/YangMills/WilsonProof/NativeSupport/IssuedBridge/OriginalPointReturns.lean:19,43`. Use `finiteMoment` at the actual row coupling with the same microscopic tokens. The reflection rule needed for a raw reflected observable holds eventually in N, uniformly in the period for the finite token list, by `lean/YangMills/LatticeFields.lean:55,64`. Fixed separated smears use the distinct `smear` definition in `lean/YangMills/WilsonLattice.lean:62`.

It follows that the two successive limits of the raw four-time form equal ∫Lχ(z)dμ(χ). No finite thermal trace is being silently equated with a zero-temperature vacuum. The source matches the actual raw periodic correlators in the stated order. Entrywise errors at most δ on this finite list produce a form error at most 4(1+q)(Σ_i |c_i|)²δ for 0≤q≤1. A single fixed window returns this phase average. The next construction explains when it determines a selected value.

### Recovering a selected four-time form from finite Wilson words

The compact phase space has full-support probability μ, continuous word signatures and a separating family of those signatures. The source gives mixed readings of translated trains as all joint character moments, with reflection providing complex conjugation. See `lean/YangMills/CorrelationHierarchy.lean:117,131`, `lean/YangMills/Phases.lean:13,26,40`, and `lean/YangMills/WilsonProof/NativeSupport/IssuedBridge/OriginalObservablePhases.lean:13`. The required native OS-star identification is a defining field at `lean/YangMills/WilsonProof/NativeSupport/IssuedRuns/FinalWilsonData.lean:45`; the returned publication applies the train law to its actual pupil with that equality by reflexivity in `lean/YangMills/WilsonProof/NativeSupport/ContinuumConstruction/PreElectedPublication.lean:107`.

For a complex polynomial P in finitely many signatures and their conjugates put I_P=∫|P|²dμ. For each monomial, append its constituent words to each future word w_i, at slots R,2R,…,KR on the time axis, using empty slots for padding and reflected words for conjugates. Sum the resulting future words with the monomial and c_i coefficients to form z_{P,R}. For sufficiently large integer R every summand is a distinct-site, positive-time word. Then

    lim_{R→∞} lim_{k→∞} lim_{N→∞} L_raw(N,p_k; z_{P,R})
       = ∫ |P(χ)|² Lχ(z) dμ(χ).                                               (2)

Indeed, reflect the left decorated word. Its K slots are centered at −KR,…,−R, followed by B_ik(u_j) at bounded time, then K right slots centered at R,…,KR with an additional u_j. Translate the whole term by KR and permute the separated slots into order. For each fixed u_j these are precisely source trains with spacing R and fixed individual words. The phase tables are translation invariant by `lean/YM/Phase/Mixture.lean:133`, `lean/YM/Euclid/Words.lean:141` and `lean/YM/OS/Schwinger.lean:100`. Each right slot's offset u_j therefore disappears from its phase signature. Reflected left slots give the conjugate polynomial. Expanding the finite sums proves (2). The denominator I_P is obtained the same way with an empty central word and its single zero-shift Gram entry. This last entry is an ordinary Gram correlation; the four-time form itself kills the empty central word in the train limit.

Here is a quantitative localization. Fix the selected χ* and a neighborhood U on which |Lχ(z)−Lχ*(z)|≤η. For each χ outside U choose a signature separating χ from χ*. By continuity and compactness of the complement finitely many suffice. If the complement is empty use P=1. Otherwise take a common scale B>0 large enough that

    D(χ) = Σ_j |σ_χ(a_j)−σ_χ*(a_j)|² / B   lies in [0,1/2].

Then D(χ*)=0 and a=min_{χ outside U}D(χ)>0. For P_m=(1−D)^m, I_m≥μ(D<a/2)(1−a/2)^(2m)>0. Thus

    | I_m⁻¹∫|P_m|² Lχ(z)dμ − Lχ*(z) |
       ≤ η + [2‖L(z)‖∞ / μ(D<a/2)] [(1−a)/(1−a/2)]^(2m).                   (3)

The bound follows by splitting U and its complement. The selector uses the named target signature values. An unlabeled mixed dataset alone need not identify which phase the construction designated. The underlying native theorems also give no rates for k, N, or R.

As a transfer rule, if for every fixed finite native future voice Z the raw periodic form has iterated lower limit ≥0, apply that premise to each z_{P,R}. Equations (2)–(3) give Lχ*(z)≥0, and the same reasoning applies to every χ. For a single target it suffices that the decorated forms in (2) have lower errors o(I_m) along selectors for η tending to zero. The error can also be zero after the N and k limits separately for each fixed R. Fixed R means a finite physical testing window, whose size can subsequently grow. This transfers a verified finite-row inequality to the *specific selected chamber* tested in YM-R91b without requiring a zero-temperature estimate for every charged partition function. A lower bound on the undecorated form of just one z does not suffice. YM-R14 uses positive spectral filters and a barycenter to transmit a mixed spectral gap. Equation (2) instead reconstructs a signed individual local form and provides a normalization for targeted tests without a mixed-gap premise.

### What the retained noise does to a time correlation

For the selected step from j+1 to j, `lean/YM/RG/History.lean:204,214,225` and `lean/YM/RG/Block.lean:44,63` give conditionally independent noisy coarse links V_e=E_e Q_e after sampling the finer field and tags. At fixed row all E_e have central Wilson density proportional to exp(γτ(E_e)); write h=Eτ(E_e)=I₂(γ)/I₁(γ)>0 in fundamental SU(2). For the reflected pair of identical simple spatial plaquettes at distinct retained times the eight links are independent given the predictions. Integrating each once yields, **at the actual retained row**,

    E[W_−(V) W_+(V)] = h⁸ E[W_−(Q) W_+(Q)].

The factor is the same at all four separations on that row, so it cancels from every curvature ratio with a nonzero denominator and preserves the sign of the four-time form. A prediction-based estimator can integrate out that noise exactly. This identity applies directly to the stated coarse plaquettes; matching them to a public renormalized field requires a separate argument.

To test the temporal information available from this kernel alone, take independent stationary symmetric telegraph signs S_i(t) with time-one eigenvalues x_i=1−2^(−i), i≥1. At each observed time choose a sign B_t independently conditional on the latent path, with conditional mean Σ_i 2^(−i) S_i(t). Choose a four-link predictor on the gauge orbit of a plaquette with holonomy B_t times identity; sample independent Haar vertex gauges, then apply exactly the compact Wilson noise above. The observed normalized plaquette W_t has, at distinct times,

    E W_0 W_t = h⁸ Σ_i 4^(−i) x_i^|t|.

The latent reversible product process is mixing: cylinder functions mix by the strictly positive flip rates in each finite subsystem, and L² density and contraction extend the result. Independent emission and gauge randomization preserve mixing of finite-time observations. Time reflection positivity here follows by conditioning the reflected past and the future on the latent state at the reflection plane; they are independent with mirrored conditional laws. Conditional noise at distinct times is independent, and the finite one-time emitted configuration law is the same for any choice of positive flip rates. Nevertheless this single closed plaquette sees every positive energy −log x_i, accumulating at zero. This is a compact gauge-invariant emission model illustrating the exact blocking channel. It is not a four-dimensional Wilson Gibbs trajectory.

### Checks

Run `python3 -B ledger/evidence/YM-R97/native_phase.py` from the plan directory. The exact transcript is `ledger/evidence/YM-R97/native-phase.txt`. It verifies the rational UV thresholds, the cubic evaluation via an independent Gamma-moment expansion, and the curvature ratios of eight visible slow modes. A two-phase periodic sign transfer with common emission mean h⁴=2/3 has x=1/4,3/4 with phase weights 3/4,1/4. At q=1/2 a singleton at time one has positive mixed stencil 1/512 and negative selected slow-phase stencil −1/256. The additional future word multiplies this singleton by W_R W_{R+1}−(2/3)²/4. Its phase signature vanishes in the fast phase. The checker evaluates all decorated finite periodic correlators by independent 2-by-2 transfer traces and parity sums. At R=8 and period 128, the normalized marked stencil agrees with −1/256 to within 4·10⁻¹⁷. The continuous-time sign process and the compact emitted plaquette have identical distinct-time word formulas after matching the conditional mean.

## Not done / not checked

No hypothesis of (2)–(3) giving a strict common infrared q for all future voices has been established on the selected four-dimensional rows. The UV result provides no rate in r, no numerical bare token for Θ, and no estimate at fixed low energy. The weakest missing estimate is a one-sided lower bound for the decorated finite-row forms for a chosen physical step, with errors paid relative to the phase normalization in (3) if needed. Independence of the hierarchy from the outer volume sequence and the continuum mass gap remain open.
