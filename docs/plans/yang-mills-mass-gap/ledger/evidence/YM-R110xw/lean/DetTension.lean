import DetMain
import Tension
/-!
# YM-R110xw: from one detector to a linear growth of the energy of electric flux

`fluxE h0 h1 y = log (λ₀(y) / λ₁(y))` is the energy of one unit of electric flux on the circle `y` (`Tension.lean`, YM-R110xv).

* `relErr`: the number `q = (I4 · λ₀(2y - l)^((K+1) l) / λ₀(y)^(2 (K+1) l))^(1/4)`, the size of the error of a detector on the circle
  `y`.
* `detector_flux`: `log ((1 + 2 c) / (1 + 2 q)) ≤ h * fluxE h0 h1 y`, `l = 2 h`.
* `detector_tension`: with the criterion of the small-torus theorem on the box `(3 l, 6 l)` and a detector on the circle
  `y = 2^i * 3 l`, the energy of the flux grows linearly:
  `2^j * (log ((1 + 2 c) / (1 + 2 q)) / h - (2/3) flDelta i / y) ≤ fluxE h0 h1 (2^j * y)` for every `j`.

Nothing here says that there is a detector with a small `q`.  That is the content of the estimate on the cube (Lemma 3 of the note
YM-R110xv), which is a hypothesis.
-/
set_option autoImplicit false
set_option maxHeartbeats 800000
noncomputable section
namespace YMR110x.Det
open Real

variable {β : ℝ} {K h l : ℕ}

/-- The size of the error of a detector with the integral `I` on the circle `y`. -/
def relErr (h0 : Strip (Abox l 1 β)) (K y : ℕ) (I : ℝ) : ℝ :=
  (I * h0.topv (2*y - l) ^ ((K+1)*l) / h0.topv y ^ (2*((K+1)*l))) ^ ((1:ℝ)/4)

/-- **The energy of the flux on one circle, from one detector.** -/
theorem detector_flux (hβ : 0 ≤ β) [NeZero l] (hl : l = 2 * h) (h0 : Strip (Abox l 1 β)) (h1 : Strip (Abox l (-1) β)) {y : ℕ}
    (hy : h < y) {a b : ℕ} (ha : 1 ≤ a) (ha' : a + 2 ≤ h) (hb : 1 ≤ b) (hb' : b + 2 ≤ h) {O : FK (K+1) (sd l ![l, l, l]) → ℝ}
    (hOm : Measurable O) (o0 : ∀ U, 0 ≤ O U) (o1 : ∀ U, O U ≤ 1) (hO : InCell h O) {c : ℝ} (hc : 0 ≤ c) :
    log ((1 + 2*c) / (1 + 2 * relErr h0 K y (I4 β fun U => O U - c * stack β a b U))) ≤ h * fluxE h0 h1 y := by
  obtain ⟨ι₀, lam₀, top₀, H₀⟩ := h0.spec y (by omega)
  obtain ⟨ι₁, lam₁, top₁, H₁⟩ := h1.spec y (by omega)
  obtain ⟨ι₂, lam₂, top₂, H₂⟩ := h0.spec (2*y - l) (by omega)
  have hd := detector hβ hl hy ha ha' hb hb' hOm o0 o1 hO c H₀ H₁ H₂
  have hI := I4_nonneg hβ hl ha ha' hb hb' hOm o0 o1 hO c
  rw [← h0.topv_eq (by omega) H₀, ← h1.topv_eq (by omega) H₁, ← h0.topv_eq (by omega) H₂] at hd
  have p0 := h0.topv_pos y
  have p1 := h1.topv_pos y
  have p2 := h0.topv_pos (2*y - l)
  set I : ℝ := I4 β fun U => O U - c * stack β a b U
  set L0 := h0.topv y
  set L1 := h1.topv y
  set L2 := h0.topv (2*y - l)
  have hA : 0 ≤ I * L2 ^ ((K+1)*l) := mul_nonneg hI (pow_nonneg p2.le _)
  have pN : 0 < L0 ^ ((K+1)*h) := pow_pos p0 _
  -- the error as a quotient
  have hq : relErr h0 K y I = (I * L2 ^ ((K+1)*l)) ^ ((1:ℝ)/4) / L0 ^ ((K+1)*h) := by
    change (I * L2 ^ ((K+1)*l) / L0 ^ (2*((K+1)*l))) ^ ((1:ℝ)/4) = _
    rw [div_rpow hA (pow_nonneg p0.le _)]
    congr 1
    have e1 : 2*((K+1)*l) = ((K+1)*h) * 4 := by rw [hl]; ring
    have h6 := pow_rpow_inv_natCast pN.le (show (4:ℕ) ≠ 0 by norm_num)
    rw [e1, pow_mul, show ((1:ℝ)/4) = (((4:ℕ) : ℝ))⁻¹ by norm_num]
    exact h6
  have q0 : 0 ≤ relErr h0 K y I := by rw [hq]; exact div_nonneg (rpow_nonneg hA _) pN.le
  -- the inequality of the detector, divided by the power of the largest eigenvalue
  have h2 : (1 + 2*c) * L1 ^ h ≤ (1 + 2 * relErr h0 K y I) * L0 ^ h := by
    have pK : 0 < L0 ^ (K*h) := pow_pos p0 _
    have e2 : L0 ^ ((K+1)*h) = L0 ^ h * L0 ^ (K*h) := by rw [← pow_add]; congr 1; ring
    have e3 : (I * L2 ^ ((K+1)*l)) ^ ((1:ℝ)/4) = relErr h0 K y I * L0 ^ ((K+1)*h) := ((eq_div_iff pN.ne').1 hq).symm
    rw [e3, e2] at hd
    refine le_of_mul_le_mul_right ?_ pK
    exact le_trans (le_of_eq (by ring)) (hd.trans (le_of_eq (by ring)))
  have h3 : (1 + 2*c) / (1 + 2 * relErr h0 K y I) ≤ (L0 / L1) ^ h := by
    rw [div_pow, div_le_div_iff₀ (by linarith) (pow_pos p1 _)]
    linarith
  have h4 := log_le_log (div_pos (by linarith) (by linarith)) h3
  rw [log_pow] at h4
  exact h4

/-- **From one detector to a string tension.** -/
theorem detector_tension (hβ : 0 ≤ β) [NeZero l] (hl : l = 2 * h) (h0 : Strip (Abox l 1 β)) (h1 : Strip (Abox l (-1) β))
    (hk : cost (Abox l 1 β) (3*l) (6*l) ≤ 84/10000) (i j : ℕ) {a b : ℕ} (ha : 1 ≤ a) (ha' : a + 2 ≤ h) (hb : 1 ≤ b) (hb' : b + 2 ≤ h)
    {O : FK (K+1) (sd l ![l, l, l]) → ℝ} (hOm : Measurable O) (o0 : ∀ U, 0 ≤ O U) (o1 : ∀ U, O U ≤ 1) (hO : InCell h O) {c : ℝ}
    (hc : 0 ≤ c) :
    2^j * (log ((1 + 2*c) / (1 + 2 * relErr h0 K (2^i * (3*l)) (I4 β fun U => O U - c * stack β a b U))) / h -
      2/3 * flDelta i / ((2^i * (3*l) : ℕ) : ℝ)) ≤ fluxE h0 h1 (2^j * (2^i * (3*l))) := by
  have hy : h < 2^i * (3*l) := lt_of_lt_of_le (by omega) (Nat.le_mul_of_pos_left _ (Nat.two_pow_pos i))
  have h2 := detector_flux hβ hl h0 h1 hy ha ha' hb hb' hOm o0 o1 hO hc
  have hh : (0:ℝ) < h := by exact_mod_cast (show 0 < h by omega)
  have h3 := flux_linear h0 h1 (show 1 ≤ l by omega) hk i j
  refine le_trans (mul_le_mul_of_nonneg_left (sub_le_sub_right ?_ _) (by positivity)) h3
  rw [div_le_iff₀ hh]
  exact h2.trans (le_of_eq (mul_comm _ _))
end YMR110x.Det
#print axioms YMR110x.Det.detector_flux
#print axioms YMR110x.Det.detector_tension
