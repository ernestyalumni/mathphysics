import BridgeFinal
/-!
# YM-R110ye: the couplings of all lattices, from both sides

The source fixes the coupling of one step of the renormalization group up to `1/16` of the logarithm of the block (`coupling_step`).  The sum over the
steps gives the coupling of every lattice up to `1/16` of the logarithm of its side (`coupling_both`).  For `K` copies of SU(2) the slope is `K` times
the slope of one copy, but the error is not, so for one copy it is `1 / (16 K)` (`coupling_window`): less than `10⁻⁶`, if `K ≥ 62500`.

So **every single lattice** of the sequence carries the leading law of asymptotic freedom, and not only the limit `N → ∞`.
-/
set_option autoImplicit false
set_option linter.unusedSectionVars false
noncomputable section

namespace YM.Sectors
open Lattice Wilson RG

variable {G : Gauge} {A : History G}

/-- (S3), summed over the steps: the coupling of the level `m` from both sides. -/
theorem coupling_both (hA : A.Selected) {N p m : ℕ} (hm : m ≤ N) :
    |A.β N p m - A.levels.clock.bar - G.slopeConstant * Real.log ((A.S.denominator m).val : ℝ)| ≤
      1/16 * Real.log ((A.S.denominator m).val : ℝ) := by
  induction m with
  | zero => rw [hA.reaches N p]; simp
  | succ m ih =>
    have h1 := abs_le.1 (ih (by omega))
    have h2 := abs_le.1 (History.coupling_step hA (p := p) (Nat.lt_of_succ_le hm))
    have h3 : Real.log ((A.S.denominator (m+1)).val : ℝ) =
        Real.log ((A.S.denominator m).val : ℝ) + Real.log ((A.S.block m).val : ℝ) := by
      rw [← Real.log_mul (by exact_mod_cast (A.S.denominator m).pos.ne') (by exact_mod_cast (A.S.block m).pos.ne')]
      congr 1; simp [Schedule.denominator]
    rw [h3, abs_le]
    constructor <;> linarith [h1.1, h1.2, h2.1, h2.2]

end YM.Sectors

namespace YM.Bridge
open Lattice Wilson RG
open YM.Pairs (pairGroup)

/-- **The coupling of every lattice**, for one of the `m₀ m₁` copies of SU(2). -/
theorem coupling_window {m₀ m₁ : ℕ} [NeZero m₀] [NeZero m₁] (h : 62500 ≤ m₀ * m₁) {A : History (pairGroup (ZMod m₀ × ZMod m₁))}
    (hA : A.Selected) (N : ℕ) :
    |A.β N 0 N / ((m₀ * m₁ : ℕ) : ℝ) - A.β 0 0 0 / ((m₀ * m₁ : ℕ) : ℝ) - 11 / (3 * Real.pi ^ 2) * Real.log ((A.S.denominator N).val : ℝ)| ≤
      Real.log ((A.S.denominator N).val : ℝ) / 10 ^ 6 := by
  have hK : (62500 : ℝ) ≤ ((m₀ * m₁ : ℕ) : ℝ) := by exact_mod_cast h
  have hK0 : (0 : ℝ) < ((m₀ * m₁ : ℕ) : ℝ) := by linarith
  have h1 := YM.Sectors.coupling_both hA (N := N) (p := 0) (m := N) le_rfl
  have h2 := hA.reaches 0 0
  have h3 : 0 ≤ Real.log ((A.S.denominator N).val : ℝ) := Real.log_nonneg (Nat.one_le_cast.2 (A.S.denominator N).pos)
  rw [YM.Pairs.pairGroup_slope, YM.Pairs.card_C, ← h2] at h1
  have e : A.β N 0 N / ((m₀ * m₁ : ℕ) : ℝ) - A.β 0 0 0 / ((m₀ * m₁ : ℕ) : ℝ)
        - 11 / (3 * Real.pi ^ 2) * Real.log ((A.S.denominator N).val : ℝ) =
      (A.β N 0 N - A.β 0 0 0 - ((m₀ * m₁ : ℕ) : ℝ) * (11 / (3 * Real.pi ^ 2)) * Real.log ((A.S.denominator N).val : ℝ)) / ((m₀ * m₁ : ℕ) : ℝ) := by
    field_simp
  rw [e, abs_div, abs_of_pos hK0, div_le_iff₀ hK0]
  refine h1.trans ?_
  have h4 := mul_le_mul_of_nonneg_right hK h3
  linarith

end YM.Bridge
#print axioms YM.Bridge.coupling_window
