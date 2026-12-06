import YM.AnalyticBridge.VERIFIED_RESET_STEP.Opening
import YM.AnalyticBridge.VERIFIED_RESET_STEP.Trays

/-! The discarded part of the native scalar reset, estimated at one anchor.
The weight uses the connected covering number of the original, unexpanded support. -/
set_option autoImplicit false
noncomputable section

namespace YM.R69b
open Lattice RG AnalyticBridge.VerifiedReset
open Averaging Collection

variable {G : Gauge} {n : Side}

def tailCoeff (p : BudgetPoint) (X : Listing G n) (v : Source G n) (K i : ℕ) : ℝ :=
  if (X.reg i).site = 0 ∧ K ≤ coverNumber p.B (X.reg i).support then
    projection (X.reg i) (v.logRead i) axes01 axes01
  else 0

theorem local_reset_tail {p : BudgetPoint} {X : Listing G n} {v : Source G n}
    {H w : ℝ} (g : G.Simple) (hv : Local X p v H w) (K : ℕ) :
    (p.threshold^2 * Real.exp (Quotes.preExponent p * K)) *
        (∑' i, |tailCoeff p X v K i|) ≤ H := by
  obtain ⟨u,hu,cheap⟩ := hv.cheap
  let paid (i : ℕ) : ℝ := if (X.reg i).site = 0 then
    u i * Real.exp (Quotes.preExponent p * coverNumber p.B (X.reg i).support) else 0
  have budget : SumBudget paid H := cheap 0
  let scale : ℝ := p.threshold^2 * Real.exp (Quotes.preExponent p * K)
  have scale_nn : 0 ≤ scale := by dsimp [scale]; positivity
  have a_nn : 0 ≤ Quotes.preExponent p := by
    unfold Quotes.preExponent
    linarith [p.exponent_pos]
  have major (i : ℕ) : scale * |tailCoeff p X v K i| ≤ paid i := by
    by_cases atAnchor : (X.reg i).site = 0 ∧ K ≤ coverNumber p.B (X.reg i).support
    · obtain ⟨hs, hk⟩ := atAnchor
      have size : (K : ℝ) ≤ (coverNumber p.B (X.reg i).support : ℝ) := by exact_mod_cast hk
      have diag := projection_diag (X.reg i) g (hv.smooth i) (hu i) axes01
      simp only [tailCoeff, hs, hk, and_self, if_true, paid, scale]
      calc
        _ = (p.threshold^2 * |projection (X.reg i) (v.logRead i) axes01 axes01|) *
              Real.exp (Quotes.preExponent p * K) := by ring
        _ ≤ u i * Real.exp (Quotes.preExponent p * K) :=
          mul_le_mul_of_nonneg_right diag (Real.exp_pos _).le
        _ ≤ _ := mul_le_mul_of_nonneg_left
          (Real.exp_le_exp.mpr (mul_le_mul_of_nonneg_left size a_nn)) (hu i).1
    · simpa [tailCoeff, atAnchor] using (budget.1 i)
  have hs : Summable (fun i => scale * |tailCoeff p X v K i|) :=
    Summable.of_nonneg_of_le (fun _ => mul_nonneg scale_nn (abs_nonneg _)) major budget.2.1
  change scale * (∑' i, |tailCoeff p X v K i|) ≤ H
  rw [← tsum_mul_left]
  exact (hs.tsum_le_tsum major budget.2.1).trans budget.2.2

theorem forecast_le (a : Levels G) (m : ℕ) :
    Time.forecastE a m ≤ (64 : ℝ)⁻¹ * (a.budget m).threshold^2 := by
  let g := a.clock.hatCoupling m
  let M := a.clock.monitor m
  have hg : 0 < g := inv_pos.mpr (Real.sqrt_pos.mpr
    (zero_lt_one.trans (a.fits.delayed m)))
  have h1 : g ≤ 1 := inv_le_one_of_one_le₀ (Real.one_le_sqrt.mpr (a.fits.delayed m).le)
  have hM : 1 ≤ M := Real.one_le_exp (sq_nonneg _)
  have hpow : g ^ ((11 : ℝ)/5) ≤ g^2 := by
    rw [← Real.rpow_two]
    exact Real.rpow_le_rpow_of_exponent_ge hg h1 (by norm_num)
  change Time.credit G (a.params m) * g ^ ((11 : ℝ)/5) ≤ (64 : ℝ)⁻¹ * (g * M)^2
  calc
    _ ≤ (64 : ℝ)⁻¹ * g ^ ((11 : ℝ)/5) :=
      mul_le_mul_of_nonneg_right (Time.authorized G (a.params m)).1 (Real.rpow_nonneg hg.le _)
    _ ≤ (64 : ℝ)⁻¹ * g^2 := mul_le_mul_of_nonneg_left hpow (by norm_num)
    _ ≤ _ := by
      apply mul_le_mul_of_nonneg_left _ (by norm_num)
      apply pow_le_pow_left₀ hg.le (le_mul_of_one_le_right hg.le hM)

theorem native_reset_tail (a : Levels G) (m : ℕ)
    {X : Listing G n} {v : Source G n} {w : ℝ} (g : G.Simple)
    (hv : Local X (a.budget m) v (Time.forecastE a m) w) (K : ℕ) :
    Real.exp (Quotes.preExponent (a.budget m) * K) *
        (∑' i, |tailCoeff (a.budget m) X v K i|) ≤ (64 : ℝ)⁻¹ := by
  apply le_of_mul_le_mul_left (a := (a.budget m).threshold^2) ?_
    (sq_pos_of_pos (a.budget m).threshold_pos)
  rw [← mul_assoc]
  exact (local_reset_tail g hv K).trans ((forecast_le a m).trans_eq (mul_comm _ _))

def shortCoeff (p : BudgetPoint) (X : Listing G n) (v : Source G n) (K i : ℕ) : ℝ :=
  if coverNumber p.B (X.reg i).support < K then censusAt (X.read v) 0 axes01 axes01 i else 0

theorem split_delta {p : BudgetPoint} {X : Listing G n} {v : Source G n}
    {H w : ℝ} (g : G.Simple) (hv : Local X p v H w) (K : ℕ) :
    delta (X.read v) = (∑' i, shortCoeff p X v K i) + (∑' i, tailCoeff p X v K i) := by
  have full := hv.projects.seriesAt g axes01 axes01 0
  have hs : Summable (shortCoeff p X v K) := by
    apply Summable.of_norm_bounded full.norm
    intro i
    by_cases hk : coverNumber p.B (X.reg i).support < K <;> simp [shortCoeff, hk]
  have ht : Summable (tailCoeff p X v K) := by
    apply Summable.of_norm_bounded full.norm
    intro i
    by_cases ho : (X.reg i).site = 0
    · by_cases hk : K ≤ coverNumber p.B (X.reg i).support <;>
        simp [tailCoeff, censusAt, Listing.read, ho, hk]
    · simp [tailCoeff, censusAt, Listing.read, ho]
  rw [← hs.tsum_add ht]
  change (∑' i, censusAt (X.read v) 0 axes01 axes01 i) = _
  apply tsum_congr
  intro i
  by_cases ho : (X.reg i).site = 0
  · by_cases hk : coverNumber p.B (X.reg i).support < K
    · simp [tailCoeff, shortCoeff, censusAt, Listing.read, ho, hk, Nat.not_le.mpr hk]
    · simp [tailCoeff, shortCoeff, censusAt, Listing.read, ho, hk, Nat.le_of_not_lt hk]
  · simp [tailCoeff, shortCoeff, censusAt, Listing.read, ho]

#print axioms split_delta
#print axioms native_reset_tail
#print axioms local_reset_tail
#print axioms forecast_le

end YM.R69b
