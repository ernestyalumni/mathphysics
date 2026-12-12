import Mathlib

set_option autoImplicit false
set_option maxHeartbeats 1600000

noncomputable section
namespace YMR234

/-- Cut estimates for one approximating optimizer. The two inequalities
with P are data processing and the variational comparison with the true
input. The Fisher and entropy estimates concern the optimizer only. -/
structure Cut (t q C a b ε : ℝ) where
  d : ℝ
  Q : ℝ
  D : ℝ
  E : ℝ
  P : ℝ
  length : 0 < d
  weight : 0 < Q
  fisher : (q*d)^2 * E ≤ t*Q*D
  entropy : D ≤ (q*d)^2/(2*t*Q) * E + C
  projection : P ≤ d*D
  comparison : d*(b-ε) - q*d*a ≤ P - q*d*D

variable {t q C a b ε : ℝ}

/-- Permit simultaneous approximation by finite labels and by compactly
supported weights, with the error charged in the comparison. -/
def Step (t q C a b : ℝ) : Prop :=
  ∀ ε : ℝ, 0 < ε → Nonempty (Cut t q C a b ε)

theorem optimizer_entropy (ht : 0 < t) (h : Cut t q C a b ε) :
    h.D ≤ 2*C := by
  have hp : 0 < 2*t*h.Q := mul_pos (by positivity) h.weight
  have left : (q*h.d)^2/(2*t*h.Q)*h.E ≤ h.D/2 := by
    rw [div_mul_eq_mul_div, div_le_iff₀ hp]
    linarith only [h.fisher]
  linarith only [left, h.entropy]

theorem approximate_step (ht : 0 < t) (hq : q ≤ 1) (h : Cut t q C a b ε) :
    b-ε ≤ q*a + 2*(1-q)*C := by
  apply le_of_mul_le_mul_left _ h.length
  have hD := mul_le_mul_of_nonneg_left (optimizer_entropy ht h)
    (mul_nonneg h.length.le (sub_nonneg.mpr hq))
  linarith only [hD, h.projection, h.comparison]

theorem information_step (ht : 0 < t) (hq : q ≤ 1) (H : Step t q C a b) :
    b ≤ q*a + 2*(1-q)*C := by
  by_contra! h
  let ε := (b - (q*a + 2*(1-q)*C))/2
  have he : 0 < ε := half_pos (sub_pos.mpr h)
  obtain ⟨u⟩ := H ε he
  have r := approximate_step ht hq u
  dsimp [ε] at r
  linarith

/-- The selected and residual energies satisfy a split estimate.
No claim is made about the corresponding probability densities. -/
theorem residual_entropy {θ D E Dx Ex Ey Ew : ℝ}
    (htime : 16 ≤ θ) (hy : 0 ≤ Ey)
    (hE : Ex + Ey ≤ E) (hD : D ≤ Dx + 8*Ey)
    (hw : Ew ≤ Ex + Ey/2) (hC : Dx ≤ θ*Ew + C) :
    D ≤ θ*E + C := by
  have h : Ew ≤ E - Ey/2 := by linarith only [hw,hE]
  have res := mul_le_mul_of_nonneg_left h (show 0 ≤ θ by linarith)
  linarith only [hD, hC, res, mul_le_mul_of_nonneg_right htime hy]

theorem large_time {α : ℝ} (ht : 0 < t)
    (size : 400*(t + Real.sqrt t) ≤ α) : 5000 ≤ α^2/(2*t*16) := by
  have hh : 400*Real.sqrt t ≤ α := by linarith
  rw [le_div_iff₀ (by positivity)]
  have y := pow_le_pow_left₀ (by positivity) hh 2
  rw [mul_pow, Real.sq_sqrt ht.le] at y
  linarith only [y]

theorem spin_oscillation {α : ℝ} (ht : 0 < t)
    (size : 400*(t + Real.sqrt t) ≤ α) : 72 * Real.pi * t / α < Real.log 2 := by
  have hh : 400 * t ≤ α := by linarith [Real.sqrt_nonneg t]
  have hp : 0 < α := by linarith
  have low : (3:ℝ)/5 < Real.log 2 := by linarith [Real.log_two_gt_d9]
  apply lt_trans _ low
  rw [div_lt_iff₀ hp]
  linarith only [hh, ht, mul_lt_mul_of_pos_right Real.pi_lt_d2 ht]

/-- A sufficient test at Q = 16. Here omega is the observation weight cost
before it is enlarged. -/
def ResidualStep (t q C a b : ℝ) : Prop :=
  ∀ ε : ℝ, 0 < ε → ∃ d D E P Dx Ex Ey Ew omega : ℝ,
    0 < d ∧ 400*(t + Real.sqrt t) ≤ q*d ∧
    omega ≤ 16 ∧ 0 ≤ D ∧ 0 ≤ Ey ∧
    (q*d)^2 * E ≤ t*omega*D ∧
    Ex + Ey ≤ E ∧ D ≤ Dx + 8*Ey ∧ Ew ≤ Ex + Ey/2 ∧
    Dx ≤ (q*d)^2/(2*t*16)*Ew + C ∧
    P ≤ d*D ∧ d*(b-ε) - q*d*a ≤ P - q*d*D

theorem step_of_residual (ht : 0 < t) (h : ResidualStep t q C a b) :
    Step t q C a b := by
  intro ε he
  obtain ⟨d,D,E,P,Dx,Ex,Ey,Ew,ω,hd,hs,hw,hD,hy,hF,he₁,he₂,he₃,hc,hu,hl⟩ := h ε he
  have hθ := (show (16:ℝ) ≤ 5000 by norm_num).trans (large_time ht hs)
  exact ⟨⟨d,16,D,E,P,hd,by norm_num,
    hF.trans (mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left hw ht.le) hD),
    residual_entropy hθ hy he₁ he₂ he₃ hc,hu,hl⟩⟩

#print axioms optimizer_entropy
#print axioms approximate_step
#print axioms information_step
#print axioms residual_entropy
#print axioms large_time
#print axioms spin_oscillation
#print axioms step_of_residual

end YMR234
end
