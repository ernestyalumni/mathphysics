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

/-!
# YM-R110xa, part 11: the hypotheses can be met

`trivialSymbol lam`: one channel, `R = √(1 - lam)` times the unit matrix, no frequencies.  It is
admissible with `C = 1` for every `σ`.  So `Symbol.Admissible` is not contradictory, and
`symbol_alternating` is not empty.
-/

set_option maxHeartbeats 1000000

open Finset Real Matrix

noncomputable section

namespace YMAlt

/-- The simplest symbol: one channel, `R = √(1 - lam)` times the unit matrix. -/
def trivialSymbol (lam : ℝ) : Symbol Unit where
  c := fun _ _ k => if k = 0 then Real.sqrt (1 - lam) else 0
  q := fun _ P _ => P
  n := fun _ _ _ _ => 0

theorem trivialSymbol_R0 (lam : ℝ) (s : Unit) (P Q : Pl) :
    (trivialSymbol lam).R0 s P Q = if P = Q then Real.sqrt (1 - lam) else 0 := by
  unfold Symbol.R0 trivialSymbol
  simp only
  rw [tsum_eq_single 0]
  · simp
  · intro k hk
    simp [hk]

theorem trivialSymbol_admissible {lam : ℝ} (hlam : 0 ≤ lam) (hlam1 : lam ≤ 1) (σ : ℝ) :
    (trivialSymbol lam).Admissible σ lam 1 := by
  have hr0 : 0 ≤ Real.sqrt (1 - lam) := Real.sqrt_nonneg _
  have hr1 : Real.sqrt (1 - lam) ≤ 1 :=
    (Real.sqrt_le_sqrt (by linarith : 1 - lam ≤ 1)).trans (le_of_eq Real.sqrt_one)
  have hrr : Real.sqrt (1 - lam) * Real.sqrt (1 - lam) = 1 - lam :=
    Real.mul_self_sqrt (by linarith)
  refine ⟨?_, ?_, ?_⟩
  · intro s P
    apply summable_of_ne_finset_zero (s := {0})
    intro k hk
    have hk' : k ≠ 0 := by simpa using hk
    simp [trivialSymbol, hk']
  · intro s P
    rw [tsum_eq_single 0]
    · simp [trivialSymbol, abs_of_nonneg hr0, hr1]
    · intro k hk
      simp [trivialSymbol, hk]
  · intro s Q Q'
    simp only [trivialSymbol_R0]
    have h1 : ∀ P : Pl, (if P = Q then Real.sqrt (1 - lam) else 0)
        * (if P = Q' then Real.sqrt (1 - lam) else 0)
        = if P = Q then (if Q = Q' then 1 - lam else 0) else 0 := by
      intro P
      by_cases hP : P = Q
      · subst hP
        by_cases hQ : P = Q'
        · simp [hQ, hrr]
        · simp [hQ]
      · simp [hP]
    simp only [h1, Finset.sum_ite_eq', Finset.mem_univ, if_true]
    split_ifs <;> ring

end YMAlt

end
