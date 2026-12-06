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

/-! Review additions (R-13): witness independence of the short-support sum,
the same comparison across two periods, and the summed telescope over all steps. -/
namespace YM.R69bReview
open Lattice RG AnalyticBridge.VerifiedReset
open Averaging Collection YM.R69b

variable {G : Gauge}

theorem three_le_preExponent (p : BudgetPoint) : (3:ℝ) ≤ Quotes.preExponent p := by
  unfold Quotes.preExponent
  linarith [p.exponent_pos]

theorem tail_summable {n : Side} {p : BudgetPoint} {X : Listing G n} {v : Source G n} {H w : ℝ}
    (g : G.Simple) (hv : Local X p v H w) (K : ℕ) : Summable (tailCoeff p X v K) := by
  have full := hv.projects.seriesAt g axes01 axes01 0
  apply Summable.of_norm_bounded full.norm
  intro i
  by_cases ho : (X.reg i).site = 0
  · by_cases hk : K ≤ coverNumber p.B (X.reg i).support <;>
      simp [tailCoeff, censusAt, Listing.read, ho, hk]
  · simp [tailCoeff, censusAt, Listing.read, ho]

/-- One step: the discarded part is at most `exp(-3K)/64`, using `preExponent ≥ 3`. -/
theorem step_split {n : Side} (a : Levels G) (m : ℕ) {X : Listing G n} {v : Source G n} {w : ℝ}
    (g : G.Simple) (hv : Local X (a.budget m) v (Time.forecastE a m) w) (K : ℕ) :
    |delta (X.read v) - ∑' i, shortCoeff (a.budget m) X v K i| ≤
      (64:ℝ)⁻¹ * Real.exp (-(3 * (K:ℝ))) := by
  have h := native_reset_tail a m g hv K
  have h3 := three_le_preExponent (a.budget m)
  have hK : (0:ℝ) ≤ K := Nat.cast_nonneg K
  have hexp : Real.exp (3 * (K:ℝ)) ≤ Real.exp (Quotes.preExponent (a.budget m) * K) :=
    Real.exp_le_exp.mpr (mul_le_mul_of_nonneg_right h3 hK)
  have hS : 0 ≤ ∑' i, |tailCoeff (a.budget m) X v K i| := tsum_nonneg (fun _ => abs_nonneg _)
  have h1 : Real.exp (3 * (K:ℝ)) * (∑' i, |tailCoeff (a.budget m) X v K i|) ≤ (64:ℝ)⁻¹ :=
    (mul_le_mul_of_nonneg_right hexp hS).trans h
  have hT : (∑' i, |tailCoeff (a.budget m) X v K i|) ≤ (64:ℝ)⁻¹ * Real.exp (-(3 * (K:ℝ))) := by
    rw [Real.exp_neg, ← div_eq_mul_inv, le_div_iff₀ (Real.exp_pos _), mul_comm]
    exact h1
  have hs := tail_summable g hv K
  have habs : |∑' i, tailCoeff (a.budget m) X v K i| ≤ ∑' i, |tailCoeff (a.budget m) X v K i| := by
    have := norm_tsum_le_tsum_norm hs.norm
    simpa only [Real.norm_eq_abs] using this
  have e : delta (X.read v) - ∑' i, shortCoeff (a.budget m) X v K i =
      ∑' i, tailCoeff (a.budget m) X v K i := by
    rw [split_delta g hv K]; ring
  rw [e]
  exact habs.trans hT

/-- Two witnesses at the same level, on possibly different periods (sides `n`, `n'`). -/
theorem short_gap {n n' : Side} (a : Levels G) (m : ℕ) {X : Listing G n} {v : Source G n}
    {X' : Listing G n'} {v' : Source G n'} {w w' : ℝ} (g : G.Simple)
    (hv : Local X (a.budget m) v (Time.forecastE a m) w)
    (hv' : Local X' (a.budget m) v' (Time.forecastE a m) w') (K : ℕ) :
    |(delta (X'.read v') - delta (X.read v)) -
      ((∑' i, shortCoeff (a.budget m) X' v' K i) - ∑' i, shortCoeff (a.budget m) X v K i)|
      ≤ (32:ℝ)⁻¹ * Real.exp (-(3 * (K:ℝ))) := by
  have h1 := abs_le.mp (step_split a m g hv K)
  have h2 := abs_le.mp (step_split a m g hv' K)
  apply abs_le.mpr
  constructor <;> linarith [h1.1, h1.2, h2.1, h2.2]

/-- Witness independence: two admissible witnesses with the same scalar reset have
short-support sums within `exp(-3K)/32`. -/
theorem short_witness {n : Side} (a : Levels G) (m : ℕ) {X X' : Listing G n} {v v' : Source G n}
    {w w' : ℝ} (g : G.Simple)
    (hv : Local X (a.budget m) v (Time.forecastE a m) w)
    (hv' : Local X' (a.budget m) v' (Time.forecastE a m) w')
    (hd : delta (X.read v) = delta (X'.read v')) (K : ℕ) :
    |(∑' i, shortCoeff (a.budget m) X' v' K i) - ∑' i, shortCoeff (a.budget m) X v K i|
      ≤ (32:ℝ)⁻¹ * Real.exp (-(3 * (K:ℝ))) := by
  have h := short_gap a m g hv hv' K
  rw [hd, sub_self, zero_sub, abs_neg] at h
  exact h

/-- The summed telescope with cutoff `K_m = L + m`, uniform in the number of steps `N`. -/
theorem telescope {n n' : ℕ → Side} (a : Levels G) (g : G.Simple)
    (X : ∀ m, Listing G (n m)) (v : ∀ m, Source G (n m))
    (X' : ∀ m, Listing G (n' m)) (v' : ∀ m, Source G (n' m)) (w w' : ℕ → ℝ)
    (hv : ∀ m, Local (X m) (a.budget m) (v m) (Time.forecastE a m) (w m))
    (hv' : ∀ m, Local (X' m) (a.budget m) (v' m) (Time.forecastE a m) (w' m)) (L N : ℕ) :
    |(∑ m ∈ Finset.range N, (delta ((X' m).read (v' m)) - delta ((X m).read (v m)))) -
      ∑ m ∈ Finset.range N, ((∑' i, shortCoeff (a.budget m) (X' m) (v' m) (L+m) i) -
        ∑' i, shortCoeff (a.budget m) (X m) (v m) (L+m) i)|
      ≤ Real.exp (-(3 * (L:ℝ))) / (32 * (1 - Real.exp (-3))) := by
  have q0 : 0 ≤ Real.exp (-3) := (Real.exp_pos _).le
  have q1 : Real.exp (-3) < 1 := by
    rw [Real.exp_lt_one_iff]; norm_num
  rw [← Finset.sum_sub_distrib]
  calc _ ≤ ∑ m ∈ Finset.range N, |(delta ((X' m).read (v' m)) - delta ((X m).read (v m))) -
          ((∑' i, shortCoeff (a.budget m) (X' m) (v' m) (L+m) i) -
            ∑' i, shortCoeff (a.budget m) (X m) (v m) (L+m) i)| :=
        Finset.abs_sum_le_sum_abs _ _
    _ ≤ ∑ m ∈ Finset.range N, (32:ℝ)⁻¹ * Real.exp (-(3 * ((L+m : ℕ) : ℝ))) :=
        Finset.sum_le_sum (fun m _ => short_gap a m g (hv m) (hv' m) (L+m))
    _ = ∑ m ∈ Finset.range N, (32:ℝ)⁻¹ * Real.exp (-(3 * (L:ℝ))) * Real.exp (-3) ^ m := by
        apply Finset.sum_congr rfl
        intro m _
        have e : Real.exp (-(3 * ((L + m : ℕ) : ℝ))) =
            Real.exp (-(3 * (L:ℝ))) * Real.exp (-3) ^ m := by
          rw [← Real.exp_nat_mul, ← Real.exp_add]
          congr 1
          push_cast
          ring
        rw [e]; ring
    _ = (32:ℝ)⁻¹ * Real.exp (-(3 * (L:ℝ))) * ∑ m ∈ Finset.range N, Real.exp (-3) ^ m := by
        rw [Finset.mul_sum]
    _ ≤ (32:ℝ)⁻¹ * Real.exp (-(3 * (L:ℝ))) * (1 - Real.exp (-3))⁻¹ := by
        apply mul_le_mul_of_nonneg_left _ (by positivity)
        rw [← tsum_geometric_of_lt_one q0 q1]
        exact Summable.sum_le_tsum (Finset.range N) (fun i _ => pow_nonneg q0 i)
          (summable_geometric_of_lt_one q0 q1)
    _ = _ := by
        rw [div_eq_mul_inv, mul_inv]; ring

#print axioms YM.R69bReview.step_split
#print axioms YM.R69bReview.short_gap
#print axioms YM.R69bReview.short_witness
#print axioms YM.R69bReview.telescope

end YM.R69bReview
