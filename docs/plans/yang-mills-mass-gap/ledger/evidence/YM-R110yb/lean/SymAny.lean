import LogDet
import SymDefs
import Symbol
import SymbolReal
import AltAny

/-!
# YM-R110yb, part 4: short circles against long ones, for the quadratic form of a Wilson-type action

`gs c j l G` is the sum of a function `G` of four momenta over the momenta of the box `(j l, c l, l, l)` with its three colors.
**`symbol_any`**: for `G = log det K - 2 log w` of an admissible symbol, `|j gs c 1 l G - gs c j l G| ≤ K j` for all `l, j ≥ 1`, with a
constant `K` that depends on `σ`, `lam`, `C` and `c` only.  (The proofs follow `SymTwo.lean`, YM-R110xu.)
-/

set_option maxHeartbeats 1000000

open Finset Real Matrix

noncomputable section

namespace YMAlt

/-- The sum over the momenta of the box `(j l, c l, l, l)`. -/
def gs (c j l : ℕ) (G : ℝ → ℝ → ℝ → ℝ → ℝ) : ℝ :=
  gridN (c * l) l fun k2 m3 m4 => cir (j * l) fun t => G t (2 * π * k2 / ((c * l : ℕ) : ℝ)) (π * m3 / l) (π * m4 / l)

/-- The statement for a matrix function `K`. -/
theorem any_K {σ C lam c0 : ℝ} (hσ : 0 < σ) (hC : 1 ≤ C) (hlam : 0 < lam)
    (hlam1 : lam ≤ 1) (hc0 : 0 < c0) {c : ℕ} (hc : 0 < c) :
    ∃ K₀ : ℝ, 0 ≤ K₀ ∧ ∀ (K : ℝ → ℝ → ℝ → ℂ → Matrix (Fin 4) (Fin 4) ℂ),
      (∀ a b c' z, K a b c' (z + ((2 * π : ℝ) : ℂ)) = K a b c' z) →
      (∀ a b c' (z : ℂ), |z.im| < σ → ∀ i j,
        DifferentiableAt ℂ (fun z => K a b c' z i j) z ∧ ‖K a b c' z i j‖ ≤ C) →
      (∀ a b c' (t : ℝ) (z : ℂ), 0 < W3 a b c' → ‖z - t‖ < c0 * √(wr t a b c') → ∀ i j,
        ‖(K a b c' z - wc z a b c' • (1 : Matrix (Fin 4) (Fin 4) ℂ)) i j‖
          ≤ C * √(wr t a b c') ^ 3) →
      (∀ a b c' (t : ℝ), 0 < W3 a b c' →
        ((K a b c' (t : ℂ)).det).im = 0
          ∧ lam ^ 4 * wr t a b c' ^ 4 ≤ ((K a b c' (t : ℂ)).det).re) →
      ∀ l j : ℕ, 0 < l → 0 < j →
        |(j : ℝ) * gs c 1 l (fun t a b c' => Real.log ((K a b c' (t : ℂ)).det.re) - 2 * Real.log (wr t a b c'))
          - gs c j l (fun t a b c' => Real.log ((K a b c' (t : ℂ)).det.re) - 2 * Real.log (wr t a b c'))| ≤ K₀ * j := by
  obtain ⟨c₁, B, hc₁, hB, hH⟩ := H_of_K hσ hC hlam hlam1 hc0
  obtain ⟨K₀, hK₀, H⟩ := any_core hc₁ hB hc
  refine ⟨K₀, hK₀, fun K hK0 hK1 hK2 hK3 l j hl hj => ?_⟩
  have hper : ∀ a b c' z, (fun a b c' z => Complex.log ((K a b c' z).det / wc z a b c' ^ 4))
      a b c' (z + ((2 * π : ℝ) : ℂ))
      = (fun a b c' z => Complex.log ((K a b c' z).det / wc z a b c' ^ 4)) a b c' z := by
    intro a b c' z
    show Complex.log ((K a b c' (z + ((2 * π : ℝ) : ℂ))).det
        / wc (z + ((2 * π : ℝ) : ℂ)) a b c' ^ 4)
      = Complex.log ((K a b c' z).det / wc z a b c' ^ 4)
    rw [hK0, wc_periodic]
  have hG : ∀ t a b c', 0 < W3 a b c' →
      (fun t a b c' => Real.log ((K a b c' ((t : ℝ) : ℂ)).det.re) - 2 * Real.log (wr t a b c')) t a b c'
        = 2 * Real.log (wr t a b c')
          + ((fun a b c' z => Complex.log ((K a b c' z).det / wc z a b c' ^ 4)) a b c' (t : ℂ)).re := by
    intro t a b c' hW0
    obtain ⟨him, hre⟩ := hK3 a b c' t hW0
    have hwp : 0 < wr t a b c' := lt_of_lt_of_le hW0 (W3_le_wr _ _ _ _)
    have hr := r_re hwp hlam him hre
    rw [← wc_ofReal] at hr
    beta_reduce
    rw [hr]; ring
  have h := H (fun a b c' z => Complex.log ((K a b c' z).det / wc z a b c' ^ 4)) hper (hH K hK1 hK2 hK3) _ hG l j hl hj
  unfold gs
  rw [one_mul]
  exact h

/-- **`j` short boxes against one long box, for an admissible symbol.** -/
theorem symbol_any {σ lam C : ℝ} (hσ : 0 < σ) (hlam : 0 < lam) (hlam1 : lam ≤ 1) (hC : 0 ≤ C) {c : ℕ} (hc : 0 < c) :
    ∃ K₀ : ℝ, 0 ≤ K₀ ∧ ∀ (S : Type) [Fintype S] [Nonempty S] (Y : Symbol S), Y.Admissible σ lam C →
      ∀ l j : ℕ, 0 < l → 0 < j →
        |(j : ℝ) * gs c 1 l (fun t a b c' => Real.log ((Y.KR lam ![t, a, b, c']).det.re) - 2 * Real.log (wR ![t, a, b, c']))
          - gs c j l (fun t a b c' => Real.log ((Y.KR lam ![t, a, b, c']).det.re) - 2 * Real.log (wR ![t, a, b, c']))|
          ≤ K₀ * j := by
  obtain ⟨CK, hCK⟩ : ∃ CK : ℝ,
      CK = 144 * (Real.exp σ + 1) ^ 2 * (1 + 6 * C ^ 2) + (Real.exp σ + 1) ^ 2 := ⟨_, rfl⟩
  obtain ⟨C2, hC2⟩ : ∃ C2 : ℝ, C2 = 11664 * C ^ 2 / σ := ⟨_, rfl⟩
  have hCK0 : 0 ≤ CK := by rw [hCK]; positivity
  have hC20 : 0 ≤ C2 := by rw [hC2]; positivity
  have hc0 : 0 < min (1 / 4 : ℝ) (σ / 16) := lt_min (by norm_num) (by positivity)
  obtain ⟨K₀, hK₀, H⟩ := any_K (σ := σ) (C := 1 + CK + C2) (lam := lam)
    (c0 := min (1 / 4) (σ / 16)) hσ (by linarith) hlam hlam1 hc0 hc
  refine ⟨K₀, hK₀, fun S _ _ Y hY l j hl hj => ?_⟩
  simp only [Y.KR_pt, ← wr_eq_wR]
  refine H (fun a b c z => Y.Kc lam (pt z a b c)) ?_ ?_ ?_ ?_ l j hl hj
  · intro a b c z
    exact Y.Kc_per lam z a b c
  · intro a b c z hz i j
    obtain ⟨h1, h2⟩ := Y.Kc_strip hlam hlam1 hY hC a b c z hz i j
    refine ⟨h1, h2.trans ?_⟩
    rw [← hCK]; linarith
  · intro a b c t z _ hz i j
    refine (Y.Kc_near hσ hY hC t a b c z hz i j).trans ?_
    rw [← hC2]
    have h3 : 0 ≤ √(wr t a b c) ^ 3 := by positivity
    nlinarith
  · intro a b c t _
    exact Y.Kc_real_det hlam hlam1 t a b c

end YMAlt

end
#print axioms YMAlt.symbol_any
