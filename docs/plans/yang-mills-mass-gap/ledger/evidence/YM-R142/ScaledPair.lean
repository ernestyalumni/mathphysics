import RowsBound

/-! Compare periods n and 2n without losing the normalization of
an arbitrary complex pulse. -/
set_option autoImplicit false
set_option maxHeartbeats 2300000
noncomputable section
namespace YMR142
open Matrix Unitary YM.Independent.FiniteTransfer YMR134S
open scoped BigOperators ComplexOrder Classical

variable {s : ℕ} {K : MatrixAt s}

def word (K A : MatrixAt s) (t h : ℕ) : ℂ := (Aᴴ * K^t * A * K^h).trace

variable (U : unitary (MatrixAt s)) (c : ℝ) (w : Fin s → ℝ)
    (diag : (c:ℂ) • K = conjStarAlgAut ℂ _ U (diagHeat w))

include diag in
theorem scaled_part (n : ℕ) :
    (c:ℂ)^n * (K ^ n).trace = (part w n : ℂ) := by
  have st := normalized_spectral_trace U w n
  rw [← diag, smul_pow, trace_smul] at st
  exact st

include diag in
theorem scaled_word (A : MatrixAt s) (d t h N : ℕ)
    (degree : N = t+d+h+d) :
    (c:ℂ)^N * word K A t h = (mass w (coordinate U c d A) t h : ℂ) := by
  let B := ((c:ℂ)^d) • A
  let D := coordinate U c d A
  let T := conjStarAlgAut ℂ (MatrixAt s) U
  have coord : B = T D := (T.apply_symm_apply _).symm
  have cyc : word K A t h = (K^t*A*K^h*Aᴴ).trace := by
    unfold word
    calc
      _ = (Aᴴ*(K^t*A*K^h)).trace := by simp only [Matrix.mul_assoc]
      _ = _ := Matrix.trace_mul_comm ..
  have scaled : (((c:ℂ) • K)^t) * B * (((c:ℂ) • K)^h) * Bᴴ =
      (c:ℂ)^N • (K^t*A*K^h*Aᴴ) := by
    simp only [B, degree, conjTranspose_smul, star_pow, Complex.star_def, Complex.conj_ofReal,
      smul_pow, smul_mul_assoc, mul_smul_comm, smul_smul, pow_add]
    congr 1
    ring
  rw [cyc]
  change ((c:ℂ)^N) • (K^t*A*K^h*Aᴴ).trace = _
  rw [← trace_smul, ← scaled, diag, coord]
  change ((T (diagHeat w))^t * T D * (T (diagHeat w))^h * star (T D)).trace = _
  rw [← map_star, ← map_pow, ← map_pow, ← map_mul, ← map_mul, ← map_mul, trace_change]
  exact diag_reflected w D t h

def ratio (K A : MatrixAt s) (n t h : ℕ) : ℝ :=
  (word K A t h / (K^(2*n)).trace).re

def budget (K A : MatrixAt s) (n b : ℕ) : ℝ :=
  (word K A 0 b * (K^n).trace / (K^(2*n)).trace).re

include diag in
theorem ratio_eq (hc : c ≠ 0) (A : MatrixAt s) (d n t h : ℕ)
    (degree : 2*n = t+d+h+d) :
    ratio K A n t h = mass w (coordinate U c d A) t h / part w (2*n) := by
  have nz := pow_ne_zero (2*n) (Complex.ofReal_ne_zero.mpr hc)
  rw [ratio, ← mul_div_mul_left _ _ nz, scaled_part U c w diag,
    scaled_word U c w diag A d t h _ degree, ← Complex.ofReal_div, Complex.ofReal_re]

include diag in
theorem budget_eq (hc : c ≠ 0) (A : MatrixAt s) (d n b : ℕ)
    (degree : n = 0+d+b+d) :
    budget K A n b = mass w (coordinate U c d A) 0 b * part w n / part w (2*n) := by
  have nz := pow_ne_zero (2*n) (Complex.ofReal_ne_zero.mpr hc)
  have split : (c:ℂ)^(2*n) * (word K A 0 b * (K^n).trace) =
      ((c:ℂ)^n * word K A 0 b) * ((c:ℂ)^n * (K^n).trace) := by
    rw [two_mul, pow_add]
    ring
  rw [budget, ← mul_div_mul_left _ _ nz, scaled_part U c w diag, split,
    scaled_word U c w diag A d 0 b _ degree, scaled_part U c w diag,
    ← Complex.ofReal_mul, ← Complex.ofReal_div, Complex.ofReal_re]

#print axioms scaled_part
#print axioms scaled_word
#print axioms ratio_eq
#print axioms budget_eq
end YMR142
end
