# Recovering vacuum moments from periodic Wilson moments on the same box

A full short-side seed gives two kinds of information. It controls individual excited energies and forces the total thermal weight above the vacuum to vanish on larger hypercubes. The latter can be used to compare a possibly large lattice field insertion with its vacuum expectation. The cost is a reflected second moment measured on the **same periodic cube**, with both insertions supported in a fixed physical region.

**Kernel-checked finite transfer and countable scalar comparison.** Normalize the positive transfer to have its leading eigenvalue one. For a finite-volume Hamiltonian H use a normalized unique vacuum Ω with energy zero, a full period B, and Z=Tr(exp(−BH))=1+u. Let D be a transfer block representing an insertion or a word of internal duration d, in those same per-slice normalization units. It may be complex and non-self-adjoint. For 0<r<B−2d put

    F = Tr(exp[−(B−d)H] D)/Z,                     v = ⟨Ω,DΩ⟩,
    J = Σᵢⱼ exp(−rEᵢ−(B−2d−r)Eⱼ) |Dᵢⱼ|².

Here J=Tr(exp(−rH)D exp(−(B−2d−r)H)D*). Then

    |F−v|² ≤ u [ J/Z − |F|² ].

A positive r and a positive complementary gap keep the reflected copies apart. The right side is invariant under D↦D+c exp(−dH) for any complex scalar c. With fixed r, d and word supports, the short portion containing the two copies fits in a region of duration 2d+r regardless of B. For a two-point function the block contains both insertions, so its reflected second moment is a four-point function.

## Proof and sharpness

In a heat eigenbasis define aᵢ=exp(−BEᵢ/2) and zᵢ=exp(−(B/2−d)Eᵢ)Dᵢᵢ for i>0. Then Σaᵢ²=u, ZF=v+Σaᵢzᵢ and |v|²+Σ|zᵢ|²≤J. The last inequality retains the diagonal i=j in the positive double sum. By complex Cauchy–Schwarz, |ZF−v|²≤u(J−|v|²). Expand the square and use Z=1+u to get the stated inequality. This works independently of any symmetry of |Dᵢⱼ| under exchange of indices. For a countable transfer, assume the displayed traces exist; finiteness of J and u gives absolute summability of the diagonal cross sum by Cauchy–Schwarz.

The finite Lean theorem uses eigenvalues wᵢ≥0 with w₀=1, period 2(d+h) and r≤2h. Its period, first trace, double trace, normalization, and dagger through squared moduli are explicit. It allows zero eigenvalues and permits distinct excited labels with equal eigenvalues. The countable theorem takes the spectral sums and diagonal domination as hypotheses. Two-state diagonal examples attain equality, so replacing u by u² fails in general. The exact checker verified 1,008 complex rational comparisons, 84 two-state diagonal equalities and 1,008 scalar shifts. DeepSeek wrote an independent two-state control; its 1,920 cases passed for the earlier uncentered inequality. Neon and Kimi contributed independently accepted Lean terms for complex Cauchy–Schwarz and the variance rearrangement. [Lean](../formal/YMFormal/SlabComparison.lean) · [Registered checks](../ledger/evidence/YM-R24/design.md) · [Exact results](../ledger/evidence/YM-R24/controls.txt).

## What the full short-side seed buys

**Kernel-checked.** The declaration `YMFormal.full_period_excited_bound` applies directly to the complete directional spectra. Assume the directional rectangular trace identities of C44 and that every initial short-side cost is at most 1/45. Put m=2ᵏn and Aₖ=(44/45)^(2ᵏ)/44. The same physical doubling recurrence gives κᵢ(m)≤Aₖ, since A₀=1/45 and Aₖ₊₁=44Aₖ². Purity gives s_m≤exp(κᵢ(m))−1≤2Aₖ and s_{2m}≤s_m². On the actual hypercube of side 2m, u is exactly s_{2m} for the transfer with transverse side 2m. It follows that

    u ≤ [(44/45)^(2ᵏ)/22]².

Thus for fixed word, a uniform upper bound on its normalized J controls the periodic-to-vacuum error as the physical box grows, even if the norm of the microscopic insertion diverges with the cutoff. The bound applies separately at the coupling and lattice spacing of each hypercube; the seed at n must apply to that same coupling. If n times the spacing is at most L, and B=2m times the spacing, then 2ᵏ≥B/(2L). [Conditional F03 theorem](YM-R21-wider-short-side-seed.md) · [Earlier comparison in insertion norm](YM-R14-phase-gap.md).

## Ordered limits in the construction

**Conjectured application.** The submitted Wilson law uses normalized periodic expectations. At pin 3456e5e, `PublicWilson.lean:54–90` defines the finite moment, the smooth compact test supported on separated configurations, and convergence first over all mesh sizes at fixed suitable volume, then along the selected volume refinement. In the actual family the C.S period and denominator and C.beta are used by `WilsonBridge.lean:20–30`. The finite-stencil hypothesis is `ChallengeSpec.lean:19–22`; the constructed operators respect complex conjugation and signed lattice transformations eventually in the mesh at `YM/Source/Construction.lean:74–98`. These are inputs for representing the adjoint word by reflected insertions.

For a fixed admitted compact word, if both F and J/Z are the periodic tests supplied by this convergence, then the fixed-volume limiting values of J/Z stay bounded along the outer refinement. More precisely there is a constant C such that for every sufficiently late volume, J/Z≤C at all sufficiently fine meshes in that volume. A mesh threshold depending on volume is enough. If the seed or another same-box argument also gives u≤η_B with η_B→0 in this order, then |F−v|≤√(Cη_B). Triangle inequality with the known periodic limit gives the **iterated eventual** vacuum matching: for each ε>0 all late volumes have all sufficiently fine meshes within ε of the mixed value. The Lean declarations `YMFormal.ordered_rows_tendsto` and `YMFormal.ordered_vacuum_from_periodic` check this implication for complex first moments and real reflected second moments using the iterated filter. Existence of a separate vacuum limit at each fixed volume is unnecessary for that conclusion. It does not follow that an arbitrary joint diagonal of meshes and volumes converges.

To use the vacuum gap argument in R08, apply the comparison to the scalar one-point function, the positive-time two-point word and its fixed positive-time norm control. One can damp the common vector to avoid a coincident-point norm; density of the damped vector class must then be shown. The operator argument requires matching each lattice slab and its adjoint to the source's smeared tokens, obtaining a fixed separated reflected test with the right normalization, and retaining sufficient vectors for the reconstructed Hilbert space. Distinct times or nonoverlapping supports within a finite smearing can enforce separation; simply squaring a distribution at the same point does not. Membership of every needed reflected test and density have not been established here.

The four-dimensional physical hypothesis is still a complete seed at bounded physical size on the couplings of a compatible hypercube sequence. The finite strong-coupling example does not furnish that trajectory. [Infrared source interface](YM-R08-infrared-interface.md) · [Concrete strong-coupling cube](YM-R23-continuous-cube.md).
