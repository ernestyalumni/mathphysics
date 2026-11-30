# Thermal variance on the pinned sampled transfer matrix

**Kernel-checked in the original Wilson toolchain.** Every nonzero positive semidefinite finite complex matrix K has a positive top eigenvalue L, a unitary change of basis U and normalized eigenvalues wᵢ between zero and one, with wₒ=1 at a distinguished index o. For every complex insertion A, take D=U*AU in that same basis. For H=K/L, P=2(d+b), 0≤r≤2b, define

    Z = tr(Hᴾ) = 1+u,
    F = tr(H^(d+2b) A)/Z,
    J = Re tr(Hʳ A H^(2b−r) A*).

Then Z|F−Dₒₒ|² ≤ u(J−Z|F|²). Here u includes all modes other than the distinguished index. The result permits a degenerate top eigenvalue; the separate small-impurity condition can exclude that degeneracy. The insertion may depend on the regulator. [Arbitrary-matrix theorem](../ledger/evidence/YM-R42/ActualSlab.lean).

The trace of the reflected double becomes ∑ᵢⱼ wᵢʳ wⱼ^(2b−r)|Dᵢⱼ|². The matrix multiplication order and the location of the conjugate transpose matter. All insertions use the same basis at a given quadrature. A permutation brings the chosen top mode to the first position before applying the finite Cauchy–Schwarz estimate. No convergence of these bases as the regulators change is required. [Spectral trace identities](../ledger/evidence/YM-R42/TraceWords.lean) · [Top mode and relabeling](../ledger/evidence/YM-R42/TopBasis.lean).

If an insertion represents d native steps, dividing the heat kernel by L requires dividing that insertion by Lᵈ. In a compound D* Kᵗ E the three powers add. In the reflected expression, the powers of both insertions and both gaps add to the cube period, so the factor cancels against the partition trace. These identities are checked for complex matrices and a nonzero real scale. [Scale identities](../ledger/evidence/YM-R42/Scale.lean).

The independent finite proof and original Wilson project normally use separate versions of Lean. The replay extracts the four required proof declarations directly from the independent finite library and checks them in the pinned Wilson toolchain before checking the matrix wrappers. Sixteen declarations passed with the three usual Lean axioms allowed. The positive Wilson matrices and their original one-, two-, and four-source limits are supplied by R35 and R37. The regulator-dependent seed needed to bound u and obtain a physical heat rate is still a separate hypothesis. [Replay](../ledger/evidence/YM-R42/verify.py) · [Exact receipts](../ledger/evidence/YM-R42/lean-audit.txt) · [Original Wilson traces](YM-R35-original-source-traces.md).
