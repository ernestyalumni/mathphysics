import ColumnDecay

/-! Estimate each autocorrelation on a common sampled row at its actual delay. -/
set_option autoImplicit false
set_option maxHeartbeats 1800000
noncomputable section
namespace YMR139
open Matrix Unitary YM.Independent.FiniteTransfer YMR134S
open scoped BigOperators ComplexOrder Classical

variable {s n a k L M P j : ℕ} {ε J z : ℝ} {K : MatrixAt s}

def pulseSlab (h : Fits a k (j*L) M P n) (A : MatrixAt s) :
    Slabs Unit s (j*L*M) n := h.slabs (fun _ => A)

def measured (h : Fits a k (j*L) M P n) (K A : MatrixAt s) : ℝ :=
  ((pulseSlab h A).pair K () () true).re

def reflected (h : Fits a k (j*L) M P n) (K A : MatrixAt s) : ℝ :=
  ((pulseSlab h A).four K () () true).re

theorem column_error (h : Fits a k (j*L) M P n) (A : MatrixAt s)
    (U : unitary (MatrixAt s)) (c : ℝ) (hc : c ≠ 0)
    (w : Fin s → ℝ) (o : Fin s) (ho : w o = 1) (hw : ∀ i, 0 ≤ w i)
    (hK : (c:ℂ) • K = conjStarAlgAut ℂ _ U (diagHeat w))
    (tail : oddsTail w o (2*n) ≤ ε^2/J) (he : 0 < ε) (hp : 0 < J)
    (f : reflected h K A ≤ J) :
    |column w o (coordinate U c (a*M) A) (L*M) j - measured h K A| ≤ ε := by
  have H := (pulseSlab h A).pair_variance K U c hc w o ho hw hK () () true
  have low : 0 ≤ oddsTail w o (2*n) :=
    Finset.sum_nonneg fun i _ => pow_nonneg (hw i) _
  have t := (error_bound low tail H f hp.le).trans_eq (div_mul_cancel₀ (ε^2) hp.ne')
  have le := le_of_sq_le_sq t he.le
  have re := (Complex.abs_re_le_norm _).trans le
  rw [Complex.sub_re] at re
  simpa only [column, measured, Slabs.coords, pulseSlab, Fits.slabs, delay, ↓reduceIte,
    Nat.mul_assoc] using re

/-- Use one diagonalization, one source and one width for all three terms. -/
theorem measured_step {k₁ k₂ : ℕ} (A : MatrixAt s) (h₀ : Fits a k (j*L) M P n)
    (h₁ : Fits a k₁ ((j+1)*L) M P n) (h₂ : Fits a k₂ ((j+2)*L) M P n)
    (edge : YMR134.Margin K (L*M) (2*n) (99/100) z)
    (tail : 9*z^2/16 ≤ ε^2/J) (he : 0 < ε) (hp : 0 < J)
    (f₀ : reflected h₀ K A ≤ J) (f₁ : reflected h₁ K A ≤ J)
    (f₂ : reflected h₂ K A ≤ J) :
    measured h₁ K A - measured h₂ K A ≤
      (99/100:ℝ)^2 * (measured h₀ K A - measured h₁ K A) + 4*ε := by
  obtain ⟨U,w,o,R,rp,ho,hw,hK,gate,weight⟩ := edge
  have nn (i) := (hw i).1
  have dd (i) := (hw i).2
  have nz : R⁻¹ ≠ 0 := inv_ne_zero rp.ne'
  change ((R⁻¹ : ℝ) : ℂ) • K = conjStarAlgAut ℂ _ U (diagHeat w) at hK
  have tiny := weight.le.trans tail
  have b₀ := (abs_le.mp (column_error h₀ A U R⁻¹ nz w o ho nn hK tiny he hp f₀)).2
  have b₁ := (abs_le.mp (column_error h₁ A U R⁻¹ nz w o ho nn hK tiny he hp f₁)).1
  have b₂ := (abs_le.mp (column_error h₂ A U R⁻¹ nz w o ho nn hK tiny he hp f₂)).2
  have step := column_step (j := j) w o (coordinate U R⁻¹ (a*M) A) ho nn dd gate
  linarith only [b₀, b₁, b₂, step, he]

#print axioms column_error
#print axioms measured_step
end YMR139
end
