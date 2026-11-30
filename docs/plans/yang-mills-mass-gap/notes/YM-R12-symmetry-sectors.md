# YM-R12: the short-side cost split by symmetry sector

Label: proved here from the purity proposition of the mono-notes (§3), checked on exact ℤ₂ data and on a toy transfer matrix (§4); the reading for SU(2) in §5 uses Monte Carlo energies and one assumed dispersion relation and is an estimate. Two hosted referee passes by one model (§6); not reviewed by a person. Author: Claude Fable 5.2 (strategist), 2026-11-28.

## 1. Result

1. **Exact split.** Let Γ be a finite abelian group of symmetries that commute with the transfer operator 𝖳 of the short direction (for SU(2): the center flips of the three transverse directions and the translations of the transverse torus, |Γ| = 8·(2n)³). Let z_g(n) = Z_g(n)/Z(n), where Z_g(n) is the partition function of the box closed in the short direction with the gluing g (a twist, a shift, or both), and w(n) = |Γ|⁻¹ Σ_g z_g(n). Then w(n) is the weight of the Γ-invariant sector in Tr 𝖳ⁿ, and

   κ(n) = κ_Γ(n) − 2 log w(n) + log w(2n),

   where κ_Γ(n) ≥ 0 is the same cost computed in the invariant sector alone and w(2n) belongs to the doubled box.
2. **What the seed needs.** F(min(1/w(n) − 1, 1)) ≤ κ(n). So κ(n) ≤ 1/80 forces 1 − w(n) < 0.006251: averaged over all gluings g, the partition function of the seed box changes by less than 0.6251%. For the center alone: the seven twist ratios satisfy Σ_{k≠0} (1 − z_k) < 0.050002, so every twist free energy in a plane through the short direction is at most 0.0513.
3. **What the ratios give.** κ(n) ≤ κ_Γ(n) + 2 log(1/w(n)). If 1 − w(n) ≤ 0.003 and the invariant sector has κ_Γ(n) ≤ 0.006, then κ(n) ≤ 1/80.
4. **So the two conjectures are related as follows.** The seed implies the twist statement on the seed box, with the rate in item 2. The twist statement does not imply the seed: it controls the nonzero electric-flux sectors only. Two more parts remain, the nonzero-momentum sectors (shifts) and the invariant sector.
5. **Which part binds.** For ℤ₂ at strong coupling the flux part is everything: at the exact crossing κ(1) = 1/80 (β = 0.0227842), Σ_k (1 − z_k) = 0.04977 of the allowed 0.05000. For SU(2) in the scaling window the estimate of YM-N06 says the opposite: at n = 8, β = 2.35 the flux sectors carry 0.3% of the excited trace and the nonzero-momentum sectors 96%.
6. **The ℤ₂ weak-coupling value explained.** κ_β(1) → 3 log 2 as β → ∞ is the flux term alone: the eight flux sectors become degenerate, w → 1/8 on both boxes, and −2 log(1/8) + log(1/8) = 3 log 2, while κ_Γ → 0.

## 2. Setting

Notation of the mono-notes, Section "Lattice Yang–Mills theory": the box b = (n, 2n, 2n, 2n) with short direction i, the transfer operator 𝖳 of direction i on the transverse torus, self-adjoint, nonnegative and trace class, with eigenvalues λ₁ ≥ λ₂ ≥ … ≥ 0, Z(n) = Tr 𝖳ⁿ, κ(n) = 2 log Z(n) − log Z(2n), s_n = Σ_{j≥2} (λ_j/λ₁)ⁿ, and F(s) = log[(1+s)²/(1+s²)].

**Symmetries.** A measure-preserving map γ of the space of transverse configurations acts on functions by (gf)(U) = f(γ⁻¹U). If the kernel satisfies 𝖳(γU, γU′) = 𝖳(U, U′), then g is unitary and commutes with 𝖳. Two families:

- *Center flips.* For a transverse direction j, γ_j multiplies by −1 every link U(x, j) with x^j = 0. A plaquette in a plane (j, l) contains two such links or none, and a plaquette joining two time slices contains U(x, j) and U′(x, j), both flipped or neither. So the kernel is invariant. The γ_j commute and square to the identity: a group ℤ₂³, with elements γ^k, k ∈ 𝔽₂³.
- *Translations* τ_a of the transverse torus, a ∈ (ℤ_{2n})³.

As maps of configurations a flip and a translation do not commute: τ_a γ_j τ_a⁻¹ flips the links at x^j = a^j instead of x^j = 0. The two flips differ by the gauge transformation Ω(x) = −1 for 0 < x^j ≤ a^j, Ω(x) = 1 otherwise. The kernel satisfies 𝖳(U^Ω, U′) = 𝖳(U, U′) for every gauge transformation Ω of a time slice: substitute V(x) → Ω(x)V(x) in the integral over the links V of the short direction and use the invariance of Haar measure and of the trace. So 𝖳 = 𝖳Π = Π𝖳 with Π the projection onto the gauge-invariant functions, the flips and translations map gauge-invariant functions to gauge-invariant functions, and on that subspace the flips at different hyperplanes are the same operator. **On the gauge-invariant functions** the γ^k and τ_a commute and form the abelian group Γ = ℤ₂³ × (ℤ_{2n})³. All traces below are traces on that subspace; since 𝖳 = Π𝖳Π they equal the traces of g𝖳ⁿ on the whole space for the representative g = τ_a γ^k.

**Glued partition functions.** Z_g(n) = Tr(g𝖳ⁿ) = ∫ 𝖳ⁿ(γ⁻¹U, U) dU is the integral of the Boltzmann weight over the configurations of the box whose last time slice is identified with the first after applying γ. For a center flip this is the twisted partition function Z_β[Σ] of the mono-notes with Σ the plaquettes in the planes (i, j), k_j = 1, at the sites with y^i = y^j = 0. For a translation it is the partition function of the sheared torus. The integrand is positive, so Z_g(n) > 0.

## 3. Statements and proofs

Characters χ of Γ; P_χ = |Γ|⁻¹ Σ_g χ̄(g) g are the orthogonal projections onto the sectors of the space on which Γ acts (for the full group, the gauge-invariant functions), they commute with 𝖳 and sum to the identity there. Put t_χ(n) = Tr(P_χ 𝖳ⁿ) and, as in §1, z_g(n) = Z_g(n)/Z(n).

**(a) Sector traces.** t_χ(n) = |Γ|⁻¹ Σ_g χ̄(g) Z_g(n) ≥ 0, Σ_χ t_χ(n) = Z(n), and 0 < z_g(n) ≤ 1.

*Proof.* The formula is linearity of the trace. P_χ𝖳ⁿ = P_χ𝖳ⁿP_χ is nonnegative, so its trace is. The projections sum to the identity. By Fourier inversion Z_g = Σ_χ χ(g) t_χ, so |Z_g| ≤ Σ_χ t_χ = Z. ∎

**(b) The invariant sector is the largest.** For every χ, t_χ(n)/Z(n) ≤ w(n) := |Γ|⁻¹ Σ_g z_g(n) = t_1(n)/Z(n), where 1 is the trivial character.

*Proof.* t_χ/Z = |Γ|⁻¹ Σ_g χ̄(g) z_g is real, |χ̄(g)| = 1 and z_g > 0, so it is at most |Γ|⁻¹ Σ_g z_g. ∎

This uses positivity of the glued partition functions only, not a positive ground state.

**(c) Lower bound.** λ₁ⁿ/Z(n) ≤ w(n), hence s_n ≥ 1/w(n) − 1 and κ(n) ≥ F(min(1/w(n) − 1, 1)).

*Proof.* The eigenspace of λ₁ > 0 is finite dimensional and invariant under the commuting unitaries of Γ, so it contains a common eigenvector ψ with some character χ₁. Then t_{χ₁}(n) ≥ λ₁ⁿ, and (b) gives λ₁ⁿ ≤ w(n) Z(n). Since Z(n) = λ₁ⁿ(1 + s_n), s_n ≥ 1/w(n) − 1. The last step is the bound κ(n) ≥ F(min(s_low, 1)) for every s_low ≤ s_n (mono-notes, Section "The short-side cost as a sum over excited states"). ∎

**(d) Seed.** If κ(n) ≤ 1/80 then 1 − w(n) ≤ s_*/(1 + s_*) ≈ 0.00625016, with s_* = 0.0062895 the root of F(s) = 1/80.

*Proof.* κ(n) ≤ 1/80 < log 2 gives s_n ≤ s_* (same section), and 1/w − 1 ≤ s_n. ∎

For a subgroup the same holds with its own average. For the center ℤ₂³: 1 − w = (1/8) Σ_{k≠0} (1 − z_k), so Σ_{k≠0} (1 − z_k) ≤ 8 s_*/(1 + s_*) < 0.050002, each 1 − z_k < 0.050002, and each twist free energy −log z_k < −log(1 − 0.050002) < 0.0513.

**(e) Exact split and upper bound.** With κ_Γ(n) := 2 log t_1(n) − log t_1(2n),

  κ(n) = κ_Γ(n) − 2 log w(n) + log w(2n),  0 ≤ κ_Γ(n),  κ(n) ≤ κ_Γ(n) + 2 log(1/w(n)).

*Proof.* Z(n) = t_1(n)/w(n) and Z(2n) = t_1(2n)/w(2n); insert into κ(n) = 2 log Z(n) − log Z(2n). κ_Γ(n) is minus the logarithm of the purity of the nonnegative trace-class operator P_1𝖳P_1, which is at most 1. w(2n) ≤ 1. ∎

Here w(2n) is formed with the same group on the box whose short side is doubled, the cube (2n)⁴.

**(f) In terms of electric flux.** For the center, the weights of the flux sectors e ∈ 𝔽₂³ are w_e = t_e/Z, and 1 − z_k = 2 Σ_{e: k·e odd} w_e. Each e ≠ 0 is odd for four of the eight k, so Σ_{k≠0} (1 − z_k) = 8 Σ_{e≠0} w_e: the seed allows the nonzero-flux sectors a total weight below 0.6251%.

## 4. Checks

**ℤ₂, exact** (`ledger/evidence/YM-R12/z2_sectors.py`, output `z2_sectors.txt`; enumerators of `z2_exact` for the boxes (1,2,2,2) and (2,2,2,2) with the temporal twists 01, 01+02, 01+02+03, in 80-digit arithmetic because the sector traces are differences of nearly equal numbers):

| β | κ(1) | κ_Γ(1) | flux term | Σ_k (1 − z_k) | flux weight |
|---:|---:|---:|---:|---:|---:|
| 0.01 | 2.4015·10⁻³ | 8.40·10⁻⁷ | 2.4007·10⁻³ | 9.597·10⁻³ | 1.200·10⁻³ |
| 0.0227842 | 1.2500·10⁻² | 2.27·10⁻⁵ | 1.2477·10⁻² | 4.977·10⁻² | 6.221·10⁻³ |
| 0.1 | 0.25604 | 8.69·10⁻³ | 0.24735 | 0.9349 | 0.1169 |
| 0.44 | 4.7567 | 2.2422 | 2.5145 | 6.726 | 0.8408 |
| 1.0 | 2.1102 | 3.07·10⁻² | 2.0795 | 6.998 | 0.8747 |
| 3.0 | 2.0794 | 3.2·10⁻⁹ | 2.0794 | 7.000 | 0.8750 |

At every β of the table in the output file: all sixteen sector traces are nonnegative, t_e(2) ≤ t_e(1)² for every e (the trace of the square of a nonnegative operator), and κ = κ_Γ + flux term. The second check tests the identification of the Fourier-transformed twisted partition functions with sector traces; it failed in double precision at β = 0.01 and holds in 80 digits. κ(1) agrees with the exact values of YM-T10 (0.060965 at β = 0.05).

**General statement, toy** (`toy_sectors.py`, output `toy_sectors.txt`): the Ising model on a ring of six sites, symmetric transfer matrix, Γ = translations × global flip of order 12. For K = 0.2, 0.44, 0.7 and n = 1, 2, 3, 4 all of (a) to (e) hold; for example K = 0.2, n = 4: 0.027528 ≤ κ = 0.027714 ≤ 0.027784.

## 5. Reading for SU(2)

From the energies of YM-N06 (`ledger/evidence/YM-N06/reduction.json`), with the glueball at nonzero momentum on the free lattice dispersion relation (the assumption that YM-N07 is measuring):

| n | β | flux sectors, 3e^{−nE_T} | invariant sector, e^{−nm₀} | momentum sectors | 1 − w(n), estimate | allowed |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 2.00 | 6.3·10⁻⁷ | 1.76·10⁻⁴ | 1.47·10⁻² | 1.45·10⁻² | 6.25·10⁻³ |
| 6 | 2.25 | 1.0·10⁻⁵ | 2.76·10⁻⁴ | 9.57·10⁻³ | 9.49·10⁻³ | 6.25·10⁻³ |
| 8 | 2.35 | 1.4·10⁻⁵ | 1.69·10⁻⁴ | 4.31·10⁻³ | 4.31·10⁻³ | 6.25·10⁻³ |
| 8 | 2.40 | 6.2·10⁻⁴ | 4.33·10⁻⁴ | 8.71·10⁻³ | 9.24·10⁻³ | 6.25·10⁻³ |

- The momentum sectors carry 89% to 99% of the estimated excited trace at these points. The center flux is at most 6% and the invariant sector 1% to 5%.
- So the condition that binds is insensitivity to shifts: |Γ|⁻¹ Σ_a (1 − z_a) small over the (2n)³ sheared closings of the box. A proof of the vanishing twist free energy would settle the smallest of the three parts.
- **Wilson loops** (source-claims): Kovács and Tomboulis, hep-lat/0002004, Eq. (4), state for a reflection-positive plaquette action and a rectangular loop C in a plane with sides L₁, L₂ that ⟨tr U[C]⟩ ≤ (1 − Z(−1)/Z)^{A_C/(L₁L₂)}, and cite Tomboulis and Yaffe, Commun. Math. Phys. 100 (1985) 313. Read through a fetching subagent in the HTML of the arXiv paper; the original was not opened, and the normalization of the trace was not checked. With item (d), a seed box would give ⟨tr U[C]⟩ ≤ 0.050002^{A_C/(2n²)} for loops in the planes through its short direction.

## 6. Not done / not checked

- Two hosted referee passes by one model, no review by a person. Kimi K3.1 Pro (one sample, §2 and §3 of the first version of this note) returned FLAWED: the first version said that center flips and translations commute, and they do not as maps of configurations (its counterexample: two links, γ flips the first, τ exchanges them). It accepted (a) to (f) for a genuine abelian group, the diagonal formula for Tr(g𝖳ⁿ), its positivity, and the center-only bounds. The same gap was found here while its report was pending; §2 now restricts the action to the gauge-invariant functions. The revised §2 and §3 were sent again; after two timeouts the third call returned CORRECT, with every statement and the setting marked ok and the remark that the group generated on the gauge-invariant functions may be a quotient of ℤ₂³ × (ℤ_{2n})³, which does not affect the statements (the reason section of that report is cut at the output limit). Kimi K3 returned no report on the first version (output limit reached twice).
- Cross-model pass of 2026-11-29, same prompt as the second Kimi pass. DeepSeek V4 Pro (one sample, thinking off) returned FLAWED. First error named: the sentence of §2 that the γ^k and τ_a commute on the gauge-invariant functions. Its reason: the gauge transformation that relates flips at two hyperplanes "flips links at multiple boundaries, not a single translated hyperplane", and gauge-invariant functions can tell twist sectors apart. Checked and not accepted. The center-valued gauge function equal to −1 on the slab c < x_i ≤ c′ changes exactly the links leaving the hyperplanes c and c′, so γ_i^(c) γ_i^(c′) is that gauge transformation and the two flips agree on gauge-invariant functions; said another way, a closed path crosses every hyperplane of direction i with the same parity, its winding number. That the flip acts nontrivially there (traces of odd-winding loops change sign) is true and is what makes the sectors differ; it does not contradict the commutation. `ledger/evidence/YM-R12/flip_translation_check.py` tests it on a random SU(2) configuration of a 4 × 4 × 2 torus with 300 gauge-invariant functions: flips at different hyperplanes agree and flip and translation commute exactly (deviation 0), while the configurations themselves differ in all 64 cases and a function that is not gauge invariant differs by 2.15. The other statements were marked wrong only as consequences of this one. An earlier call of the same model at low thinking ended at the output limit without a report.
- Same day, Gemini 4 Argon (one sample): it printed FLAWED for the kernel identity 𝖳(U^Ω, U′) = 𝖳(U, U′) of §2, then re-derived the identity in the same answer, wrote that it holds, that the trace over the gauge-invariant functions equals the trace over L² for n ≥ 1, and that the slab gauge transformation changes exactly the links at the two hyperplanes. Its per-statement line marks (a) to (f) ok. Two remarks remain: z_g was not defined in the excerpt it was given (§3 now repeats the definition), and faithfulness of the group action is not proved (a quotient suffices, as said above). This is not a clean verdict; its content supports §2 and contradicts the DeepSeek objection. Gemini 4 Neon gave no output in three calls of up to 15 minutes, and Kimi K3 timed out.
- The place most worth attacking remains §2: that 𝖳 is supported on the gauge-invariant functions for the kernel of the mono-notes, and that the group acting there is the stated one.
- No SU(2) ratio z_g was measured. The table of §5 is built from energies and one assumed dispersion relation.
- The point group and charge conjugation were left out of Γ. They make the invariant sector smaller and need non-abelian characters.
- No formal proof. Statements (a) to (e) are finite-dimensional linear algebra plus the purity proposition and would fit `formal/YMFormal`.
- The Tomboulis–Yaffe paper was not opened.

## 7. Questions for the strategist

1. Measure the seven twist ratios z_k on (4,8,8,8) and (8,16,16,16) with `twist_z`? The stack has (2n)² plaquettes, not the 6·(2n)⁴ of the direct estimator of κ, so a precision of 10⁻³ may be reachable. It would measure the whole flux part, with all its excited strings.
2. Is there any inequality in the literature for the ratio of a sheared to an unsheared partition function of a reflection-positive lattice theory? That is the part that binds.
