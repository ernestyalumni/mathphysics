import Concrete
import CostNum
import TailNumbers
/-!
# YM-R110sd, Lemma 2: all conditions hold for a large coupling

`mm b = exp ((log log b) ^ 2)`; the threshold of the source is `t₀ = mm b / √b`, the threshold of the detector is `t⋆ = √(mm b) / √b`.  The level is
chosen such that `2 P √b ≤ n ^ 2 mm b ≤ B √b`.

* `Large σ rel e b`: a short list of inequalities that say that `b` is large, for a small number `e`; `sm_ev`: they hold for all large `b`;
* `Lev`: the list of what follows for the lattice;
* **`frame_num`**: then the structure `Frame` holds with `c = exp (- 20 P ^ 2 b / κ)`; `P` is an absolute constant.
-/
set_option autoImplicit false
set_option maxHeartbeats 1000000
set_option linter.unusedVariables false
noncomputable section
namespace YMR110sd
open YM YM.RG YM.Lattice YM.Wilson YM.Pairs MeasureTheory Set Function Filter
open YM.Sectors.TailNumbers
open scoped BigOperators

/-- `b` is large. -/
structure Large (σ rel e b : ℝ) : Prop where
  b1 : 1 ≤ b
  l1 : 1 ≤ Real.log b
  mu1 : 1 ≤ e ^ 2 * mm b
  lg : mm b ^ 2 * (1 + Real.log b) ^ 8 ≤ e ^ 4 * b
  lo : 1 + Real.log b ≤ e * mm b
  ex : Real.exp (-(σ * Real.log b ^ 2)) ≤ e
  rg : 2 * Real.sqrt b ≤ mm b * Real.exp (Real.log b ^ 2 / rel)

theorem sm_ev {σ rel e : ℝ} (hσ : 0 < σ) (hrel : 0 < rel) (e0 : 0 < e) : ∀ᶠ b : ℝ in atTop, Large σ rel e b := by
  have hl := Real.tendsto_log_atTop
  filter_upwards [hl.eventually_ge_atTop 1, hl.eventually_ge_atTop rel, hl.eventually_ge_atTop (-Real.log e / σ), eventually_ge_atTop (4:ℝ),
    power_small 2 8 one_pos (pow_pos e0 4), log_small 1 1 e0, log_small 1 0 (pow_pos e0 2)] with b h1 h2 h3 h4 h5 h6 h7
  have b0 : 0 < b := by linarith
  have m0 : 0 ≤ mm b := zero_le_one.trans (mm_one b)
  refine ⟨by linarith, h1, ?_, ?_, ?_, ?_, ?_⟩
  · simpa using h7
  · have he : Real.exp 1 ≤ b := by linarith [Real.exp_one_lt_d9]
    have h8 : mm b ≤ mm (2 * b) := mm_mono he (by linarith)
    have h9 : mm b ^ 2 * (1 + Real.log b) ^ 8 * b ^ (-1 : ℝ) ≤ e ^ 4 :=
      (mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right (pow_le_pow_left₀ m0 h8 2) (pow_nonneg (by linarith) 8))
        (Real.rpow_nonneg b0.le _)).trans h5
    rw [Real.rpow_neg_one, ← div_eq_mul_inv, div_le_iff₀ b0] at h9
    exact h9
  · simpa using h6
  · have h8 : -Real.log e ≤ σ * Real.log b := by rw [div_le_iff₀ hσ] at h3; linarith
    have h9 : σ * Real.log b ≤ σ * Real.log b ^ 2 := mul_le_mul_of_nonneg_left (by nlinarith) hσ.le
    calc Real.exp (-(σ * Real.log b ^ 2)) ≤ Real.exp (Real.log e) := Real.exp_le_exp.2 (by linarith)
      _ = e := Real.exp_log e0
  · have h8 : Real.log b ≤ Real.log b ^ 2 / rel := by rw [le_div_iff₀ hrel]; nlinarith
    have h9 : b ≤ Real.exp (Real.log b ^ 2 / rel) := by
      calc b = Real.exp (Real.log b) := (Real.exp_log b0).symm
        _ ≤ _ := Real.exp_le_exp.2 h8
    have s0 := Real.sq_sqrt b0.le
    have s2 : 2 ≤ Real.sqrt b := Real.le_sqrt_of_sq_le (by linarith)
    have h10 : 2 * Real.sqrt b ≤ b := by nlinarith
    exact h10.trans (h9.trans (le_mul_of_one_le_left (Real.exp_pos _).le (mm_one b)))

/-- The threshold of the detector. -/
def tst (b : ℝ) : ℝ := Real.sqrt (mm b) * (Real.sqrt b)⁻¹
/-- The threshold of the source. -/
def thr (b : ℝ) : ℝ := mm b * (Real.sqrt b)⁻¹

/-- What follows for the lattice of the level. -/
structure Lev (P B e b X : ℝ) : Prop where
  X1 : 1 ≤ e * X
  lgX : (1 + Real.log b) ^ 2 ≤ e * X
  ts0 : 0 ≤ tst b
  tb : tst b ≤ e * thr b
  ib : 1 / b ≤ e * thr b
  te : thr b ≤ e
  t0 : 0 < thr b
  yt : X ^ 2 * tst b ≤ B * e
  yb : X ^ 2 * (1 / b) ≤ B * e
  yT : 2 * P ≤ X ^ 2 * thr b
  mb : mm b ≤ e * b
  vol : X ^ 4 * (1 + Real.log b) ≤ B ^ 2 * e * b

theorem lev_of {σ rel P B e b X : ℝ} (h : Large σ rel e b) (e0 : 0 < e) (e1 : e ≤ 1) (P1 : 1 ≤ P) (X0 : 0 < X)
    (n1 : 2 * P * Real.sqrt b ≤ X ^ 2 * mm b) (n2 : X ^ 2 * mm b ≤ B * Real.sqrt b) : Lev P B e b X := by
  obtain ⟨μ, hμ⟩ : ∃ μ, μ = mm b := ⟨_, rfl⟩
  have m1 : 1 ≤ μ := hμ ▸ mm_one b
  have b0 : 0 < b := by linarith [h.b1]
  obtain ⟨s, hs⟩ : ∃ s, s = Real.sqrt b := ⟨_, rfl⟩
  have s1 : 1 ≤ s := by rw [hs]; exact Real.one_le_sqrt.2 h.b1
  have ss : s ^ 2 = b := by rw [hs]; exact Real.sq_sqrt b0.le
  obtain ⟨z, hz⟩ : ∃ z, z = Real.sqrt μ := ⟨_, rfl⟩
  have z1 : 1 ≤ z := by rw [hz]; exact Real.one_le_sqrt.2 m1
  have zz : z ^ 2 = μ := by rw [hz]; exact Real.sq_sqrt (by linarith)
  have hmu := h.mu1
  have hlg := h.lg
  have hlo := h.lo
  rw [← hμ] at hmu hlg hlo n1 n2
  rw [← hs] at n1 n2
  have s0 : 0 < s := by linarith
  have z0 : 0 < z := by linarith
  have μ0 : 0 < μ := by linarith
  have l0 : 1 ≤ 1 + Real.log b := by linarith [h.l1]
  have ez : 1 ≤ e * z := by
    refine le_of_sq_le_sq ?_ (by positivity)
    rw [mul_pow, zz]; linarith
  have eT : thr b = μ * s⁻¹ := by unfold thr; rw [← hμ, ← hs]
  have et : tst b = z * s⁻¹ := by unfold tst; rw [← hμ, ← hs, ← hz]
  have si : 0 < s⁻¹ := inv_pos.2 s0
  have t0 : 0 < thr b := by rw [eT]; positivity
  have μμ : μ ≤ μ ^ 2 := le_self_pow₀ m1 two_ne_zero
  have zeμ : z ≤ e * μ := by
    calc z ≤ e * z * z := le_mul_of_one_le_left z0.le ez
      _ = e * μ := by rw [← zz]; ring
  have eμ1 : 1 ≤ e * μ := z1.trans zeμ
  have zμ : z ≤ μ := by
    calc z ≤ z * z := le_mul_of_one_le_left z0.le z1
      _ = μ := by rw [← zz]; ring
  have l8 : (1:ℝ) ≤ (1 + Real.log b) ^ 8 := one_le_pow₀ l0
  have e4 : e ^ 4 ≤ e := by
    calc e ^ 4 ≤ e ^ 1 := pow_le_pow_of_le_one e0.le e1 (by norm_num)
      _ = e := pow_one e
  have e42 : e ^ 4 ≤ e ^ 2 := pow_le_pow_of_le_one e0.le e1 (by norm_num)
  have m2 : μ ^ 2 ≤ e ^ 4 * b := (le_mul_of_one_le_right (by positivity) l8).trans hlg
  have lgX : (1 + Real.log b) ^ 2 ≤ e * X := by
    -- the fourth powers
    have h1 : s ≤ X ^ 2 * μ := (le_mul_of_one_le_left s0.le (by linarith)).trans n1
    have h2 : b ≤ X ^ 4 * μ ^ 2 := by
      calc b = s ^ 2 := ss.symm
        _ ≤ (X ^ 2 * μ) ^ 2 := pow_le_pow_left₀ s0.le h1 2
        _ = _ := by ring
    have h3 : μ ^ 2 * (1 + Real.log b) ^ 8 ≤ μ ^ 2 * (e * X) ^ 4 := by
      calc _ ≤ e ^ 4 * b := hlg
        _ ≤ e ^ 4 * (X ^ 4 * μ ^ 2) := mul_le_mul_of_nonneg_left h2 (by positivity)
        _ = _ := by ring
    have h4 : ((1 + Real.log b) ^ 2) ^ 4 ≤ (e * X) ^ 4 := by
      rw [← pow_mul]; exact le_of_mul_le_mul_left h3 (by positivity)
    exact le_of_pow_le_pow_left₀ (by norm_num) (by positivity) h4
  have yt : X ^ 2 * tst b ≤ B * e := by
    have h1 : X ^ 2 * z * z ≤ B * s := by
      calc X ^ 2 * z * z = X ^ 2 * μ := by rw [← zz]; ring
        _ ≤ _ := n2
    have h2 : X ^ 2 * z ≤ B * s * e := by
      calc X ^ 2 * z = X ^ 2 * z * 1 := by ring
        _ ≤ X ^ 2 * z * (e * z) := mul_le_mul_of_nonneg_left ez (by positivity)
        _ = X ^ 2 * z * z * e := by ring
        _ ≤ B * s * e := mul_le_mul_of_nonneg_right h1 e0.le
    rw [et, ← mul_assoc, ← div_eq_mul_inv, div_le_iff₀ s0]
    linarith
  have B0 : 0 ≤ B := by
    have h1 : 0 ≤ X ^ 2 * tst b := by rw [et]; positivity
    exact nonneg_of_mul_nonneg_left (h1.trans yt) e0
  have ib : 1 / b ≤ e * thr b := by
    rw [eT, ← ss, div_le_iff₀ (by positivity)]
    have h1 : e * (μ * s⁻¹) * s ^ 2 = e * μ * s := by field_simp
    rw [h1]
    exact eμ1.trans (le_mul_of_one_le_right (by positivity) s1)
  have yb : X ^ 2 * (1 / b) ≤ B * e := by
    have h1 : X ^ 2 * (1 / b) * (μ * s) ≤ B := by
      have h2 : X ^ 2 * (1 / b) * (μ * s) = X ^ 2 * μ / s := by rw [← ss]; field_simp
      rw [h2, div_le_iff₀ s0]; exact n2
    have h2 : 1 ≤ e * (μ * s) := by
      have h3 : z ≤ μ * s := zμ.trans (le_mul_of_one_le_right μ0.le s1)
      exact ez.trans (mul_le_mul_of_nonneg_left h3 e0.le)
    calc X ^ 2 * (1 / b) = X ^ 2 * (1 / b) * 1 := by ring
      _ ≤ X ^ 2 * (1 / b) * (e * (μ * s)) := mul_le_mul_of_nonneg_left h2 (by positivity)
      _ = X ^ 2 * (1 / b) * (μ * s) * e := by ring
      _ ≤ B * e := mul_le_mul_of_nonneg_right h1 e0.le
  refine ⟨(one_le_pow₀ l0).trans lgX, lgX, by rw [et]; positivity, ?_, ib, ?_, t0, yt, yb, ?_, ?_, ?_⟩
  · rw [et, eT, ← mul_assoc]
    exact mul_le_mul_of_nonneg_right zeμ si.le
  · rw [eT, ← div_eq_mul_inv, div_le_iff₀ s0]
    refine le_of_sq_le_sq ?_ (by positivity)
    rw [mul_pow, ss]
    exact m2.trans (mul_le_mul_of_nonneg_right e42 b0.le)
  · rw [eT, ← mul_assoc, ← div_eq_mul_inv, le_div_iff₀ s0]; exact n1
  · rw [← hμ]
    calc μ ≤ μ ^ 2 := μμ
      _ ≤ e ^ 4 * b := m2
      _ ≤ e * b := mul_le_mul_of_nonneg_right e4 b0.le
  · have X40 : 0 ≤ X ^ 4 := by positivity
    have h1 : (X ^ 2 * μ) ^ 2 ≤ (B * s) ^ 2 := pow_le_pow_left₀ (by positivity) n2 2
    have h2 : X ^ 4 * μ ^ 2 ≤ B ^ 2 * b := by
      calc X ^ 4 * μ ^ 2 = (X ^ 2 * μ) ^ 2 := by ring
        _ ≤ _ := h1
        _ = _ := by rw [mul_pow, ss]
    calc X ^ 4 * (1 + Real.log b) ≤ X ^ 4 * (e * μ) := mul_le_mul_of_nonneg_left hlo (by positivity)
      _ ≤ X ^ 4 * (e * μ ^ 2) := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left μμ e0.le) X40
      _ = X ^ 4 * μ ^ 2 * e := by ring
      _ ≤ B ^ 2 * b * e := mul_le_mul_of_nonneg_right h2 e0.le
      _ = _ := by ring
end YMR110sd
#print axioms YMR110sd.sm_ev
#print axioms YMR110sd.lev_of
