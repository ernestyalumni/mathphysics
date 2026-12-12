import Mathlib

set_option autoImplicit false
set_option maxHeartbeats 1600000

noncomputable section
namespace YMR185
open Set Real MeasureTheory

/-- A cut on the closed log-tilt window. The derivative is assumed on
the entire line so endpoints require no convention on one-sided derivatives. -/
structure Cut where
  H : ℝ → ℝ
  energy : ℝ → ℝ
  aff : ℝ → ℝ
  deriv : ∀ s, HasDerivAt H (2 * energy s) s
  continuous : Continuous energy
  nonneg : ∀ s, 0 ≤ energy s
  bounded : ∀ s, H s ≤ 1
  separation : ∀ s, 1 - aff s ≤ H s

/-- The affinity input is separate from the gradient test. -/
def Tracks (c : Cut) (a b : ℝ) : Prop :=
  ∀ s, (c.aff s)^4 * a^2 ≤ b

def Tests (c : Cut) (m : ℝ) (S : Set ℝ) : Prop :=
  S ⊆ Ioc (-1) 1 ∧ ∀ s ∈ S, c.H s ≤ 1/144 + m/10 * c.energy s

def above (c : Cut) (s : ℝ) := c.H s - 1/144

def slope (c : Cut) (s : ℝ) := 2 * c.energy s / above c s

variable {a b m : ℝ} {S : Set ℝ} {c : Cut}

theorem lower (ha : 0 < a) (h : 53*b ≤ 50*a^2) (hc : Tracks c a b) (s : ℝ) :
    1/144 < above c s := by
  have h₀ : c.aff s < 71/72 := by
    by_contra! h₁
    have p := mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (by norm_num) h₁ 4)
      (sq_nonneg a)
    linarith only [p, hc s, h, sq_pos_of_pos ha]
  unfold above
  linarith only [c.separation s, h₀]

theorem rate (hm : 0 < m) (lo : ∀ s, 1/144 < above c s)
    (test : Tests c m S) {s : ℝ} (hs : s ∈ S) :
    20 / m ≤ slope c s := by
  have h : 0 < above c s := lt_trans (by norm_num) (lo s)
  unfold slope
  apply (div_le_div_iff₀ hm h).mpr
  unfold above
  linarith only [test.2 s hs]

theorem log_change (lo : ∀ s, 1/144 < above c s) :
    (∫ s in (-1:ℝ)..1, slope c s) = log (above c 1) - log (above c (-1)) := by
  have pos : ∀ s, 0 < above c s := fun s => lt_trans (by norm_num) (lo s)
  have diff : ∀ s, HasDerivAt (above c) (2 * c.energy s) s :=
    fun s => (c.deriv s).sub_const _
  have con : Continuous (above c) :=
    continuous_iff_continuousAt.mpr fun s => (diff s).continuousAt
  have der : ∀ s, HasDerivAt (fun x => log (above c x)) (slope c s) s :=
    fun s => (diff s).log (pos s).ne'
  have reg : Continuous (slope c) :=
    (continuous_const.mul c.continuous).div con (fun s => (pos s).ne')
  exact intervalIntegral.integral_eq_sub_of_hasDerivAt
    (fun s _ => der s) (reg.intervalIntegrable _ _)

theorem pay (hm : 0 < m) (lo : ∀ s, 1/144 < above c s)
    (test : Tests c m S) (meas : MeasurableSet S) :
    20 / m * volume.real S ≤ log (above c 1) - log (above c (-1)) := by
  have pos : ∀ s, 0 < above c s := fun s => lt_trans (by norm_num) (lo s)
  have con : Continuous (above c) :=
    continuous_iff_continuousAt.mpr fun s => ((c.deriv s).sub_const _).continuousAt
  have reg : Continuous (slope c) :=
    (continuous_const.mul c.continuous).div con (fun s => (pos s).ne')
  have int : IntegrableOn (slope c) (Ioc (-1) 1) :=
    (reg.integrableOn_Icc (a := -1) (b := 1)).mono_set Ioc_subset_Icc_self
  have hct : IntegrableOn (fun _ : ℝ => 20 / m) S :=
    ((continuous_const : Continuous (fun _ : ℝ => 20 / m)).integrableOn_Icc (a := -1) (b := 1)).mono_set
      (test.1.trans Ioc_subset_Icc_self)
  rw [← log_change lo, intervalIntegral.integral_of_le (by norm_num : (-1:ℝ) ≤ 1)]
  calc
    _ = ∫ _ in S, 20 / m := by rw [setIntegral_const, smul_eq_mul, mul_comm]
    _ ≤ ∫ s in S, slope c s :=
      setIntegral_mono_on hct (int.mono_set test.1) meas (fun _ hs => rate hm lo test hs)
    _ ≤ _ := setIntegral_mono_set int
      (Filter.Eventually.of_forall fun s => div_nonneg
        (mul_nonneg (by norm_num) (c.nonneg s)) (pos s).le) (ae_of_all _ fun _ h => test.1 h)

#print axioms lower
#print axioms rate
#print axioms log_change
#print axioms pay

end YMR185
end
