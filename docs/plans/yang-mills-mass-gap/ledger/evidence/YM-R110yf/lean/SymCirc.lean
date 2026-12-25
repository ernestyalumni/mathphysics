import Mathlib
import AltDiff
import AltGrid
import AltProduct
import AltNum
import AltFree
import Alternating
import LogDet
import SymDefs
import Symbol
import SymbolReal
import AltCirc

/-!
# YM-R110yf, part 2: boxes with a side of any number of cells, for the quadratic form of a Wilson-type action

`symbol_six` is `symbol_two` (YM-R110xu) for the lengths `(3ql, cl)` and `(6ql, cl)`, `c ≥ 1`, with `altSix` in place of `altGrid`.  The proof is the
same, from `alternating_six`.  `l0` depends on `σ`, `lam`, `C`, `c` and `q` only.
-/

set_option maxHeartbeats 1000000

open Finset Real Matrix

noncomputable section

namespace YMAlt

/-- The alternating sum for a matrix function `K`. -/
theorem alternating_K_six {σ C lam c0 : ℝ} (hσ : 0 < σ) (hC : 1 ≤ C) (hlam : 0 < lam)
    (hlam1 : lam ≤ 1) (hc0 : 0 < c0) {p q : ℕ} (hp : 0 < p) (hq : 0 < q) :
    ∃ l0 : ℕ, ∀ (K : ℝ → ℝ → ℝ → ℂ → Matrix (Fin 4) (Fin 4) ℂ),
      (∀ a b c' z, K a b c' (z + ((2 * π : ℝ) : ℂ)) = K a b c' z) →
      (∀ a b c' (z : ℂ), |z.im| < σ → ∀ i j,
        DifferentiableAt ℂ (fun z => K a b c' z i j) z ∧ ‖K a b c' z i j‖ ≤ C) →
      (∀ a b c' (t : ℝ) (z : ℂ), 0 < W3 a b c' → ‖z - t‖ < c0 * √(wr t a b c') → ∀ i j,
        ‖(K a b c' z - wc z a b c' • (1 : Matrix (Fin 4) (Fin 4) ℂ)) i j‖
          ≤ C * √(wr t a b c') ^ 3) →
      (∀ a b c' (t : ℝ), 0 < W3 a b c' →
        ((K a b c' (t : ℂ)).det).im = 0
          ∧ lam ^ 4 * wr t a b c' ^ 4 ≤ ((K a b c' (t : ℂ)).det).re) →
      ∀ l P Q : ℕ, l0 ≤ l → P = p * l → Q = q * l →
        3 * Real.exp (-(3 * π * q))
            ≤ -(1 / 2) * altSix l P Q (fun t a b c' =>
                Real.log ((K a b c' (t : ℂ)).det.re) - 2 * Real.log (wr t a b c'))
          ∧ -(1 / 2) * altSix l P Q (fun t a b c' =>
                Real.log ((K a b c' (t : ℂ)).det.re) - 2 * Real.log (wr t a b c'))
            ≤ 100 * p * Real.exp (-(3 * π * q)) := by
  obtain ⟨c, B, hc, hB, hH⟩ := H_of_K hσ hC hlam hlam1 hc0
  obtain ⟨l0, hl0⟩ := alternating_six hc hB hp hq
  refine ⟨max l0 1, fun K hK0 hK1 hK2 hK3 l P Q hl hP hQ => ?_⟩
  have hl0' : l0 ≤ l := le_trans (le_max_left _ _) hl
  have hlpos : 0 < l := lt_of_lt_of_le (by norm_num) (le_trans (le_max_right l0 1) hl)
  have hper : ∀ a b c' z, (fun a b c' z => Complex.log ((K a b c' z).det / wc z a b c' ^ 4))
      a b c' (z + ((2 * π : ℝ) : ℂ))
      = (fun a b c' z => Complex.log ((K a b c' z).det / wc z a b c' ^ 4)) a b c' z := by
    intro a b c' z
    show Complex.log ((K a b c' (z + ((2 * π : ℝ) : ℂ))).det
        / wc (z + ((2 * π : ℝ) : ℂ)) a b c' ^ 4)
      = Complex.log ((K a b c' z).det / wc z a b c' ^ 4)
    rw [hK0, wc_periodic]
  have h := hl0 (fun a b c' z => Complex.log ((K a b c' z).det / wc z a b c' ^ 4)) hper
    (hH K hK1 hK2 hK3) l P Q hl0' hP hQ
  have e : altSix l P Q (fun t a b c' =>
        Real.log ((K a b c' (t : ℂ)).det.re) - 2 * Real.log (wr t a b c'))
      = altSix l P Q (fun t a b c' => 2 * Real.log (wr t a b c')
          + (Complex.log ((K a b c' (t : ℂ)).det / wc (t : ℂ) a b c' ^ 4)).re) := by
    refine altSix_congr hlpos fun t a b c' hW0 => ?_
    obtain ⟨him, hre⟩ := hK3 a b c' t hW0
    have hwp : 0 < wr t a b c' := lt_of_lt_of_le hW0 (W3_le_wr _ _ _ _)
    have hr := r_re hwp hlam him hre
    rw [← wc_ofReal] at hr
    rw [hr]; ring
  rw [e]
  exact h

/-- **Lemma 11 of the small-torus text for a side of `p` cells, from below and from above.** -/
theorem symbol_six {σ lam C : ℝ} (hσ : 0 < σ) (hlam : 0 < lam) (hlam1 : lam ≤ 1) (hC : 0 ≤ C)
    {p q : ℕ} (hp : 0 < p) (hq : 0 < q) :
    ∃ l0 : ℕ, ∀ (S : Type) [Fintype S] [Nonempty S] (Y : Symbol S), Y.Admissible σ lam C →
      ∀ l P Q : ℕ, l0 ≤ l → P = p * l → Q = q * l →
        3 * Real.exp (-(3 * π * q))
            ≤ -(1 / 2) * altSix l P Q (fun t a b c' =>
                Real.log ((Y.KR lam ![t, a, b, c']).det.re) - 2 * Real.log (wR ![t, a, b, c']))
          ∧ -(1 / 2) * altSix l P Q (fun t a b c' =>
                Real.log ((Y.KR lam ![t, a, b, c']).det.re) - 2 * Real.log (wR ![t, a, b, c']))
            ≤ 100 * p * Real.exp (-(3 * π * q)) := by
  obtain ⟨CK, hCK⟩ : ∃ CK : ℝ,
      CK = 144 * (Real.exp σ + 1) ^ 2 * (1 + 6 * C ^ 2) + (Real.exp σ + 1) ^ 2 := ⟨_, rfl⟩
  obtain ⟨C2, hC2⟩ : ∃ C2 : ℝ, C2 = 11664 * C ^ 2 / σ := ⟨_, rfl⟩
  have hCK0 : 0 ≤ CK := by rw [hCK]; positivity
  have hC20 : 0 ≤ C2 := by rw [hC2]; positivity
  have hc0 : 0 < min (1 / 4 : ℝ) (σ / 16) := lt_min (by norm_num) (by positivity)
  obtain ⟨l0, hl0⟩ := alternating_K_six (σ := σ) (C := 1 + CK + C2) (lam := lam)
    (c0 := min (1 / 4) (σ / 16)) hσ (by linarith) hlam hlam1 hc0 hp hq
  refine ⟨l0, fun S _ _ Y hY l P Q hl hP hQ => ?_⟩
  simp only [Y.KR_pt, ← wr_eq_wR]
  refine hl0 (fun a b c z => Y.Kc lam (pt z a b c)) ?_ ?_ ?_ ?_ l P Q hl hP hQ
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
#print axioms YMAlt.symbol_six
