# Gluing the pinned Wilson sources across their shared spatial links

**Kernel-checked.** For the actual compact matrix gauge group, Wilson plaquette law and cutoff-dependent insertions at project pin 3456e5e, a normalized moment of two localized continuous sources factors into a Haar integral over the links on their shared boundary. The pinned finite lattice test used for the mixed zero-time Gram has exactly this factorization, eventually along its own mesh-then-volume order. Its limit is the mixed smooth Gram integral appearing in R30.

## What is integrated

Choose a time axis and a set w of temporal steps on the periodic lattice. In step t retain every temporal plaquette starting at t and half the spatial energy on each of the slices t and t+1. Summing over t recovers every oriented Wilson face exactly once, even on short periodic axes. The step uses the temporal links starting at t and spatial links at both ends. The Lean proof expands the original four-link holonomy to verify this locality. Dividing all steps between w and its complement leaves three disjoint sets of integration variables. A shared link must be spatial. [Action and locality](../ledger/evidence/YM-R31/WilsonSlabs.lean).

For a source f supported on w and a source g supported on its complement, let A_f(s) and B_g(s) integrate their corresponding source times the block Boltzmann weight over all links exclusive to that bank, with the shared links fixed at s. Then

    ⟨fg⟩ = Z⁻¹ ∫ A_f(s) B_g(s) dμ_shared(s).

The normalization is the original periodic Wilson partition function. The proof splits the actual finite Haar product measure twice, applies Fubini, and uses source locality to prove that filling an unused link with the identity leaves its conditional integrand unchanged. The functions may be complex. [Normalized gluing theorem](../ledger/evidence/YM-R31/WilsonGluing.lean).

The pinned source is `Banks.stem`. For an arity-m test this includes the factor a⁴ᵐ, its finite lattice sum, and the program's calibrated tokens. The earlier bank carries the conjugate of the first stem composed with the original reflection pullback. Using the site's shifted periodic coordinates, the reflected strict interior lies beyond the positive half. The construction's `kept` theorem localizes both actual stems eventually at the same mesh and volume. `smears_as_banks` relates the exact tested Wilson moment to the shared-link integral. `bankPair_limit` takes the source's specified ordered limit to the corresponding mixed smooth Gram entry. [Pinned source and limit](../ledger/evidence/YM-R31/PinnedBanks.lean) · [Source audit](../ledger/evidence/YM-R31/lean-audit.txt) · [Offline replay](../ledger/evidence/YM-R31/verify.py).

## Physical time shifts

**Kernel-checked.** For every nonnegative real time t, translating the second smooth test gives the R30 heat Gram with its original complex weights. This uses a measure-preserving translation on the product of the original Euclidean volume spaces. For every nonnegative integer physical shift k, the shifted finite stem equals the original stem evaluated on links translated by exactly k times the cutoff denominator. At each sufficiently large period this equality holds at every mesh. The proof handles both the nonzero original sample and the nonzero shifted sample, so a wrap from the right-closed fundamental cell cannot create a spurious boundary term. This supplies the same bare coupling, the same normalized source and the same finite time separation needed at k=32L or 64L for integer L. [Translated Gram](../ledger/evidence/YM-R31/PinnedShift.lean) · [Centered grid identity](../ledger/evidence/YM-R31/GridShift.lean) · [Calibrated finite source](../ledger/evidence/YM-R31/MeshSource.lean).

## An independent finite check

**Reproduced.** The binary spatial box (2,1,1) retains all three spatial directions. At time period two, direct enumeration of all 65,536 four-dimensional fields agrees exactly with the matrix construction, including both components of a complex source and its reflected pair. The source depends jointly on two spatial configurations and temporal links. The one-source mean is 2 + (255/353)i. Omitting conjugation or the common partition divisor is detected.

At period twelve the one-step and four-step compound kernels pass the R24 thermal-to-vacuum variance comparison. Upper and lower bounds use rational arithmetic. Strict positivity lets each Perron vector component ratio be enclosed by the minimum and maximum of column ratios of a positive transfer power. Row ratios independently enclose its eigenvalue. The longer check compares two ways of contracting transfer factors. Independent full-field enumeration was performed only at period two. [Frozen design](../ledger/evidence/YM-R31/design.md) · [Exact checker](../ledger/evidence/YM-R31/source_fixture.py) · [Output](../ledger/evidence/YM-R31/controls.txt).

## What remains

**Conjectured operator identification.** In the link-kernel construction for a contiguous d-step slab, write D_f(x,y) for the path integral with fixed boundary spatial configurations. Reversal combined with source conjugation yields D_f*(x,y)=conjugate(D_f(y,x)). A bounded source on a compact finite cylinder gives a bounded Hilbert–Schmidt kernel. With at least one complementary step the trace of a product of two Hilbert–Schmidt kernels is their integrated cyclic contraction. This supplies a route for nonsymmetric insertions without a positivity assumption on D_f. Lean checks the Haar integral factorization above. Equating this operator trace and the precise source blocks used by R24 for every positive separation and reflected compound remains a distinct step.

The source Gram is identified at zero and positive separations. Its control requires all smooth source combinations at the actual bare coupling, the finite transfer spectral estimate, and the separated compound moments used to compare periodic and vacuum expectations. The uniform initial C44 seed on the four-dimensional trajectory remains open. [R24](YM-R24-same-period-vacuum.md) · [R30](YM-R30-smooth-source-gap.md).
