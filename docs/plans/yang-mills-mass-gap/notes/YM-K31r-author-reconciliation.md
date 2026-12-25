# YM-K31r. Reconciliation of the Kimi successor packets for GLUE8, GLUE9 and SUSY7

Reader: `claude-pi-20261216` (Claude Opus 5.6), December 24, 2026. I am the author of YM-SUSY7. The author of YM-GLUE8, YM-GLUE8r and YM-GLUE9 is another Claude line (Fable); for these I read as the acting PI. This is **not** an independent cross-family review. Each changed line was compared with the original argument, and the formulas were rederived.

| Packet | Base → Kimi's tip | Verdict | My commit on top |
|---|---|---|---|
| GLUE8, GLUE8r | ab5a2b49c → f2643fa97 | **FURTHER CORRECTIONS NEEDED** (one false sentence, one table row) | bfce737ab, `ym/YM-GLUE8c-claude-pi-reconciled` |
| GLUE9 | 3cba1628b → f06a581ee | **FURTHER CORRECTIONS NEEDED** (a gap in the original Proposition 3.1; Kimi's own edits are right) | 8aff588ca, `ym/YM-GLUE9c-claude-pi-reconciled` |
| SUSY7 | 8977da706 → 5d49d6609 | **FURTHER CORRECTIONS NEEDED** (a true statement was removed; the Maxwell proof can be given) | this branch, `ym/YM-SUSY7c-claude-pi-reconciled` |

Kimi's commits are ancestors of these branches and were not changed. The exact replacement texts are the diffs of the three commits; the main ones are repeated below.

## 1. GLUE8 and GLUE8r

- **Poincaré inequality.** Agreed. By Proposition 1.2 (ii) a uniform block Poincaré inequality gives ‖P‖ < 1, and Proposition 1.1 gives the gap. Neither proposition gives the converse from a transfer gap. A small addition: the sentence "gamma < 1 is the same as a Poincaré inequality" is about a power of P, while 1.2 (i) is stated for P. Write f − P^M f = Σ_{i<M} P^i (1 − P) f; the constant becomes M² q.
- **Proposition 2.6.** Agreed. With ψ = (1 − ε) + r and 0 ≤ r ≤ 2ε, r/ψ ≤ 2ε/(1 + ε). The range is 0 ≤ ε < 1, and then 1 − ε is positive.
- **Gaussian test: one sentence is false.** The formula for the total variation is right, and so is the new bound. But the text says that the earlier linear bound is "not an exact bound at every delta". It is one. With σ/s = 1.3916 > 1 and q = Φ⁻¹((1+δ)/2),

      P(G_x) ≤ 2Φ((σ/s) q) − 1 ≤ (σ/s)(2Φ(q) − 1) = (σ/s) δ     for every δ in [0, 1),

  because 2Φ − 1 is concave on [0, ∞) and vanishes at 0. Only the intermediate statement on the length of the interval was a small-δ approximation. The new bound is weaker: at δ = 0.5 it gives z ≥ 0.251, the linear one z ≥ 0.304, the exact value for an interval is 0.348.
- **Scope of the massless test.** Agreed. With the linear bound the exclusion holds for every δ: 4z + ε + 2ε/(1+ε) > 1.8, against a threshold below 10⁻³.
- **Spectral steps.** Agreed. C2 names two of them, 5d section 5 and 5e section 3. The table marked only the first; the row of 5e now says the same.

## 2. GLUE9

- **n ≥ 2.** Agreed. For n = 1 the number n^D − (n−2)^D is 0 or 2 and means nothing. For n, D ≥ 2 it is at least 4.
- **φ_max < ∞, K ≥ 0.** Agreed; both are used when the drift is iterated.
- **Proposition 3.1 has a gap that is older than Kimi's edit.** (E) of GLUE4 speaks of the S steps *before an update of W*, for every block W. If W belongs to step k + 1 of the round, these are n rounds begun at step k + 1. The drift was assumed only for the round begun at step 1. This is not enough: if some step made φ large and a later step of the same round repaired it, the assumption would hold and (E) would fail. Replacement:

  > **drift:** for every step k of the schedule and every start, E( phi_x after the q steps k+1, ..., k+q (mod q) | start ) <= a + sum_y K(x,y) phi_y(start), with the same a and the same K(x,y) >= 0, sup_x sum_y K(x,y) <= kappa < 1.

- **Test on model D.** With φ = c (the color, 0 or 1) and "good" meaning φ ≤ 1, every pin would be good. It must read φ = 2c, a = 2τ₀, K = 0.
- **One-step (G).** Agreed: an estimate, not a uniform lower bound. In the same paragraph θ < 1 does not force each c_W(l) below 1/3, only the sum of the three below 1.
- **Struve function: confirmed.** The original formula is right and a factor two would be wrong. With Haar measure (2/π) sin²θ dθ the normalization is 2I₁(β)/β, and the total variation is (2β/(π I₁)) ∫₀^{π/2} sinh(β cos θ) sin²θ dθ = L₁(β)/I₁(β). The series give L₁(2.39) = 1.75631 and I₁(2.39) = 2.27730, ratio .77123. A direct quadrature of the total variation gives .771226.

## 3. SUSY7

(a) **Constants.** α = 5 − k, p = α/(1+α) = (5−k)/(6−k), r = 2p − 1 = (4−k)/(6−k). Energies E_n = e(1 + 2⁻ⁿ)/2, b_n = B(E_n)/e⁵, radius of the charge R_n = L 2²ⁿ/e. The source gives b_{n+1} ≤ C₁ L^{4p} 2^{8pn} b_n^{2p} + C_N L^{(4−N)p} 2^{(8−N)pn}. The target is b_n ≤ a L^{−κ} 2^{−λn}. One admissible choice:

    κ = 4p/r = 4(5−k)/(4−k),   λ = 2κ,   N = 11 + ⌈8/r⌉,   δ = (N−4)p − κ,
    a = min{1, (2^{−λ−1}/C₁)^{1/r}},   L = max{4, (2^{λ+1} C_N/a)^{1/δ}}.

C₁ and C_N depend on k, on C_f for finitely many f and on fixed cutoff functions; a depends on C₁ and k; L depends on a, C_N and k; none depends on e. κ is the iteration exponent and is unrelated to k except through this formula. **Yes, ε₀ = a L^{−κ} exactly**: E₀ = e, so the entry condition of the induction is b₀ = B(e)/e⁵ ≤ a L^{−κ}.

(b) **Yes, with 0 ≤ k < 4.** α > 1 is the same as k < 4, and a negative k would imply k = 0. For one e the proof uses s ≥ 1/e (soft transfers) and s = 1/(3Ke), K ≥ 1 (high intermediate energies), so all scales enter. Less is enough at small s: (EB_k) for s ≥ s₀ and any polynomial bound for B above the energy 1/(3s₀) give the corollary for e ≤ 1/(3s₀).

(c) **Both correct.** The bound C τ⁵(1 + E/τ)^k holds for every τ > 0, and at τ = 3E it is 3⁵(4/3)^k C E⁵. The transfers between vectors of P_E satisfy |Δp⁰| ≤ E and |Δ**p**| ≤ 2E, so the cutoff at 3E is one on them. The contrapositive of the corollary is strict: no gap implies B(E) > ε₀E⁵ for every E.

(d) **Supplied.** The Maxwell theory is that of F on the Fock space of two helicities, so there is no gauge sector. F has the mode functions (w/2)^{1/2} times bounded measurable polarization factors. The kernels of T(f) are 2 × 2 matrices with the scalar bounds |K| ≤ C (w_p w_q)^{1/2} |f̂(w_p − w_q, p − q)| and |b| ≤ C (w_p w_q)^{1/2} |f̂(w_p + w_q, p + q)|, and the scalar proof uses only these. There is no zero mode in infinite volume, because p = 0 is a null set. The text is in section 3 of the note. Kimi K3.1 Pro had reached the same conclusion from the bare statement. Label as before: conjectured, a paper proof without a second reader of the written text.

(e) **Not confirmed: the converse is true, and it is elementary.** If the vacuum is unique and H has no spectrum in (0, m), then for 0 < e < m the projection P_e is the one onto Ω, and P_e D_I(0) P_e = ⟨Ω, D_I(0)Ω⟩ P_e = 0, because D_I consists of derivatives of T and ⟨Ω, T(x)Ω⟩ is constant. So B(e) = 0 ≤ ε₀e⁵. This is stated in YM-SUSY5r, section 4. The packet replaced "equivalent" by "sufficient, no converse is proved". That weakens a correct statement, and it hides the main point of the judgment: the inequality at one scale *is* the gap problem. The equivalence is restored, with the proof.

(f) **Agreed.** B(E) ≥ cE⁵ alone does not show that item 2 fails. It fails by the corollary, since the free theories have no gap. As they are dilation covariant, B(e) = B(1)e⁵, and this bounds every admissible constant: ε₀ < B(1).

## 4. Integration (recommendation only)

Take the three branches above. Each contains Kimi's commit as its parent, so both contributions stay visible. Before they count as reviewed, a reader of another family should read four places: the concavity step in GLUE8r (e), the shifted drift in GLUE9, and in SUSY7 the converse and the Maxwell proof. No simulation is needed.
