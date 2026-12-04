# A smooth Euclidean source criterion for the selected energy gap

**Kernel-checked conditional theorem.** In the original construction at pin 3456e5e, it suffices to bound three scalar Wilson source integrals on the mixed Euclidean table. The test functions are smooth, compactly supported and strictly on the positive side of the reflection plane. The points within any one test configuration are distinct. The mesh and volume estimates can be proved for each fixed test before shrinking supports.

For a positive test f, write w_f(x) for its source word at coordinates x and d_f for its complex coefficient in a finite linear combination. Let S be the original mixed table, θ the conjugate word reflection, and τ_s the translation of **every** point of a word forward by s. The three quantities are

    H_s = Σ_fg conjugate(d_f) d_g ∫ conjugate(f(x)) g(y) S(θ w_f(x), τ_s w_g(y)) dx dy,
    H_0 = H_s at s=0,
    b   = Σ_f d_f ∫ f(y) S(w_f(y)) dy.

The same positive source g(y) enters both H_0 and H_s. Its integration coordinates stay fixed and the word inside S moves. For a time step τ>0 and 0≤q<1, assume for every finite combination that

    Re H_{2τ} − |b|² ≤ q² (Re H_0 − |b|²).

Then the joint Minkowski momentum projection of the attached selected theory on 0 < p₀ ≤ e vanishes for every e satisfying q < exp(−τe). For q=1/2 this excludes all positive energies strictly below log(2)/τ. The theorem uses the attachment and character-resolution hypotheses of R26 on `timeAxis`, including `Homogeneous`, and additionally assumes `B.Smooth`. [Final declaration](../ledger/evidence/YM-R30/SmearedBand.lean) · [R26](YM-R26-source-chamber.md).

## Why the test class suffices

For each set of tokens, take the GNS plant of the associated point word on the open positive separated region. Its mixed and diagonal inner products are continuous there by the source's smoothness and permutation laws. The polarization estimate for Hilbert norm differences makes the plant norm-continuous on this region. Extend the plant by zero outside. Multiplication by a test function makes the resulting vector-valued function continuous with compact support, since the test vanishes near every point outside its closed support. The Bochner integral therefore exists even when the ambient OS Hilbert space is nonseparable. Kimi independently flagged this local support argument.

A normalized real bump centered on any positive word gives smeared vectors converging in Hilbert norm to its GNS plant. The explicit integral estimate uses positivity, unit mass and the support shrinking to that word. The source's own GNS density now gives density of the complex span of the smeared vectors. The finite integrals above are exactly its inner products. The product-integrability argument bounds an inner product by the product of two integrable norms. Conjugation on the first source commutes with real Bochner integration. The actual OS time-translation law then identifies the shifted word inside the scalar integral. These identities also cover the empty word. [Pinned-source proofs](../ledger/evidence/YM-R30/SmearedWords.lean).

**Reproduced.** Four companion modules compiled in network-isolated Docker with the pinned Lean 4.32.0 project. The audit checked every one of the 11 R26 and 14 R30 declarations and returned only the three standard axioms. [Audit output](../ledger/evidence/YM-R30/lean-audit.txt) · [Replay](../ledger/evidence/YM-R30/verify.py).

**Conjectured application.** A uniform four-dimensional C44 seed at physical length L would supply q=1/2 and τ=32L if its finite source transfer estimates converge to these three integrals along the chosen family. The periodic-to-vacuum comparison also needs control of separated reflected copies of the compound sources, with their common periodic partition normalization. Those finite matching and limiting obligations and the bare-trajectory seed remain open. [Same-period comparison](YM-R24-same-period-vacuum.md).
