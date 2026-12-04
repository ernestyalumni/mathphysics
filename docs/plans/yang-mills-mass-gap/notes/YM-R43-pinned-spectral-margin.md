# From the actual short-period Wilson rectangle to the complete sampled spectrum

**Kernel-checked conditional implication in the original Wilson toolchain.** Fix β≥0, native base duration b, dyadic index j and spatial side N=2·2ʲb. Write Zₕ for the rectangular SU(2)-compatible Wilson Haar integral defined in R37 from the pinned slice laws with transverse side N and time 2ʲb, and Z for the original full cube partition. Put Aⱼ=(44/45)^(2ʲ)/44. The sole quantitative hypothesis of this fixed-regulator theorem is

    Re(Zₕ² / Z) − 1 ≤ 2Aⱼ.

Eventually along the pinned common spatial quadrature sequence `wilsonQuad`, the actual sampled Wilson transfer has a positive top eigenvalue L. Choose a corresponding unitary basis and write wᵢ=λᵢ/L, with distinguished index o. Then

    0 ≤ wᵢ ≤ 1,     wₒ=1,
    wᵢᵇ ≤ 44/45 for every i≠o,
    ∑ᵢ≠ₒ wᵢᴺ ≤ (3Aⱼ)².

This controls the whole finite matrix spectrum, including any zero eigenvalues. Its dimension, top eigenvalue, and source matrices can change with the quadrature. [Original Wilson theorem](../ledger/evidence/YM-R43/WilsonMargin.lean).

The two traces of the same sampled matrix approximate the two indicated Wilson integrals; its positive semidefiniteness comes from the original heat kernel. Convergence to the positive full cube partition makes the finite matrix nonzero eventually. Dividing the transfer by its top eigenvalue cancels out of the half/full ratio. On each finite eigenbasis, the half-period excited sum S is at most the inverse sampled purity minus one: the full trace is at most 1+S, while the squared half trace is (1+S)². The full-period excited sum is at most S². The strict allowance from 2Aⱼ to 3Aⱼ accommodates the fixed-regulator quadrature error. Taking a positive 2ʲ-th root gives the uniform bound in native base duration. [Finite derivation](../ledger/evidence/YM-R43/FiniteMargin.lean) · [Rectangle normalization](YM-R37-original-rectangular-heat.md).

The integrated audit checked 28 declarations with the original project's exact version of Lean and the allowed axioms. The result supplies the finite spectral inputs for the R42 thermal variance estimate on the same Wilson quadrature. Establishing the assumed complete rectangle ratio at the actual running bare couplings is still open. A finite list of measured energy bands is insufficient for that task. [Replay](../ledger/evidence/YM-R43/verify.py) · [Declaration receipt](../ledger/evidence/YM-R43/lean-audit.txt) · [Thermal variance](YM-R42-original-matrix-variance.md).
