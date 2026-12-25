import Tail
import TailNumbers
/-!
# YM-R110s: the bound (M), uniform in the cutoff

All levels `i ≤ m` belong to the first stage, whose constants are fixed before the bar.  The cube has at most `C (log bar) ^ q`
sites at level `0` and at most `bar` sites at level `m`.  Then for a large bar (`loud_small`)

  `loud (level m) ≤ exp (- (g/2) * monitor (m+1) ^ 2) * Z`,

for every cutoff `N > m`.  `loud` is the integral over the fields with a large plaquette with all cluster weights replaced by their
suprema.  The bar that is needed depends only on the constants of the first stage.
-/
set_option autoImplicit false
set_option maxHeartbeats 800000
noncomputable section
namespace YM.RGComparison.Core16.Unmarked
open Function Filter Lattice RG Pressure Pressure.Testing Tree Wilson Finset
open Push Push.AbsoluteSums Precision Exterior Next.Fluctuations SectorMeasure Work.E03 Work.F03
open ConnectedActivityE6 Channel Oriented SliceRows Control Window Coat DataKernel Pulse Animals
open PhysicalNext PhysicalNext.Repeat
open Further.PhysicalPeriodLimitF933 Macrame Bloch Laurent Shell Census Raw Footprint Matter Deck Mint Greenbelt
open Poll Pond MeasureTheory ProbabilityTheory Stellar Gas Ursell Trees Blaze March
open AnalyticBridge VerifiedReset Collection Quotes Next.Scheduling Extra.Iteration Song Geo RG.Shoot
open Push.Uniform Brush Blaze.Frond Sienna Fare Lapis Metric Further.LogJets Height Input Org Supply Pane Slide
open Push.PriceCompiler ThroughLaunch Height Opera Boulevard Marlin Lantern Trio Roof Roost
open Progress.DirectedRecipe Time Rain
open UVExtension UVExtension.Guild UVExtension.Concert UVExtension.Spire UVExtension.Dales UVExtension.Camp.Cart
open UVExtension.Oriel
open YM.Sectors.TailNumbers YM.Sectors.Coupling
open scoped Topology BigOperators Classical Matrix.Norms.Frobenius ContDiff Interval InnerProductSpace

variable {G : Gauge}

section volumes
variable (a : Levels G) (n : ℕ)

theorem vol_eq (i : ℕ) : vol a n i = ((a.S.side i n).val : ℝ)^4 := by
  unfold vol; rw [site_card]; push_cast; rfl

theorem side_step (i : ℕ) : (a.S.side (i+1) n).val = (a.S.side i n).val * (a.S.block i).val := by
  simp [Schedule.side, Schedule.denominator, PNat.mul_coe, mul_assoc]

theorem vol_step (i : ℕ) : 2 * vol a n i ≤ vol a n (i+1) := by
  rw [vol_eq, vol_eq, side_step]
  push_cast
  rw [mul_pow]
  have h : (3:ℝ) ≤ ((a.S.block i).val : ℝ) := by exact_mod_cast a.S.block_large i
  have h1 : (2:ℝ) ≤ ((a.S.block i).val : ℝ)^4 := by
    calc (2:ℝ) ≤ 3^4 := by norm_num
      _ ≤ _ := pow_le_pow_left₀ (by norm_num) h 4
  have h2 : (0:ℝ) ≤ ((a.S.side i n).val : ℝ)^4 := by positivity
  have h3 := mul_le_mul_of_nonneg_left h1 h2
  linarith

theorem vol_mono {i j : ℕ} (h : i ≤ j) : vol a n i ≤ vol a n j := by
  induction j, h using Nat.le_induction with
  | base => exact le_rfl
  | succ k _ ih => exact ih.trans (by linarith [vol_step a n k, vol_pos a n k])

theorem vol_sum (m : ℕ) : ∑ i ∈ Finset.range m, vol a n (i+1) ≤ 2 * vol a n m := by
  induction m with
  | zero => simp [(vol_pos a n 0).le]
  | succ m ih => rw [Finset.sum_range_succ]; linarith [vol_step a n m]

theorem den_le (i : ℕ) : ((a.S.denominator i).val : ℝ) ≤ vol a n i := by
  rw [vol_eq]
  have h : (a.S.denominator i).val ≤ (a.S.side i n).val := by
    simp only [Schedule.side, PNat.mul_coe]
    exact Nat.le_mul_of_pos_left _ (a.S.period n).pos
  have h1 : (1:ℝ) ≤ ((a.S.side i n).val : ℝ) := by exact_mod_cast (a.S.side i n).pos
  calc ((a.S.denominator i).val : ℝ) ≤ ((a.S.side i n).val : ℝ) := by exact_mod_cast h
    _ ≤ _ := le_self_pow₀ h1 (by norm_num)

theorem level_log (i : ℕ) : (i:ℝ) ≤ a.S.scale i := by
  induction i with
  | zero => simp
  | succ i ih =>
    rw [Schedule.scale_succ]
    have h : (3:ℝ) ≤ ((a.S.block i).val : ℝ) := by exact_mod_cast a.S.block_large i
    have h1 : 1 ≤ Real.log ((a.S.block i).val : ℝ) := by
      rw [Real.le_log_iff_exp_le (by linarith)]
      linarith [Real.exp_one_lt_d9]
    push_cast
    linarith

theorem scale_le {y : ℝ} (i : ℕ) (h : vol a n i ≤ y) : a.S.scale i ≤ Real.log y := by
  have e : a.S.scale i = Real.log ((a.S.denominator i).val : ℝ) := by simp [Schedule.scale, Schedule.a]
  rw [e]
  exact Real.log_le_log (by exact_mod_cast (a.S.denominator i).pos) ((den_le a n i).trans h)
end volumes

/-- The conditions on the bar.  All other letters are fixed before the bar. -/
structure LargeBar (σ A₀ K₁ K₂ K₃ C₀ g : ℝ) (q : ℕ) (y : ℝ) : Prop where
  size : 32 ≤ y
  slope : σ * Real.log y ≤ y
  loops : (4 * A₀ + 2) * (mm (2*y) ^ 3 * y ^ (-(1/2) : ℝ)) ≤ 1
  rest : 2 * y ^ (-(1/10) : ℝ) ≤ 1/4
  drift1 : 4 * K₂ * (mm (2*y) ^ 2 * (1 + Real.log y) * y ^ (-(8/100) : ℝ)) ≤ 1/4
  drift2 : 8 * (4 * K₃ + 3) * ((1 + Real.log y) ^ 2 * y ^ (-(8/100) : ℝ)) ≤ 1/4
  drift0 : 2 * ((1 + Real.log y) * y ^ (-(8/100) : ℝ)) ≤ 1
  start : C₀ * K₁ * (1 + Real.log y) ^ (q+1) ≤ g / 8 * mm y
  soft : 1 - Real.log UVExtension.Camp.soft ≤ g / 8 * mm y
  one : 1 ≤ g / 8 * mm y

theorem largeBar (σ A₀ K₁ K₂ K₃ C₀ : ℝ) {g : ℝ} (hg : 0 < g) (hA : 0 ≤ A₀) (h2 : 0 ≤ K₂) (h3 : 0 ≤ K₃) (q : ℕ) :
    ∀ᶠ y : ℝ in atTop, LargeBar σ A₀ K₁ K₂ K₃ C₀ g q y := by
  have g8 : 0 < g / 8 := by positivity
  have e1 := power_small 0 1 (α := 1) (ε := (|σ| + 1)⁻¹) one_pos (by positivity)
  have e2 := power_small 3 0 (α := 1/2) (ε := (4 * A₀ + 2)⁻¹) (by norm_num) (by positivity)
  have e3 := power_small 0 0 (α := 1/10) (ε := 1/8) (by norm_num) (by norm_num)
  have e4 := power_small 2 1 (α := 8/100) (ε := (16 * (K₂ + 1))⁻¹) (by norm_num) (by positivity)
  have e5 := power_small 0 2 (α := 8/100) (ε := (32 * (4 * K₃ + 3))⁻¹) (by norm_num) (by positivity)
  have e6 := power_small 0 1 (α := 8/100) (ε := 1/2) (by norm_num) (by norm_num)
  have e7 := log_small (C₀ * K₁) (q+1) g8
  have e8 := log_small (1 - Real.log UVExtension.Camp.soft) 0 g8
  have e9 := log_small 1 0 g8
  filter_upwards [e1, e2, e3, e4, e5, e6, e7, e8, e9, eventually_ge_atTop 32] with y f1 f2 f3 f4 f5 f6 f7 f8 f9 hy
  have y0 : 0 < y := by linarith
  have l0 : 0 ≤ Real.log y := Real.log_nonneg (by linarith)
  simp only [pow_zero, one_mul, mul_one, pow_one] at f1 f2 f3 f4 f5 f6 f8 f9
  constructor
  · exact hy
  · rw [Real.rpow_neg_one] at f1
    have h1 : (|σ| + 1) * (1 + Real.log y) ≤ y := by
      have h2 := mul_le_mul_of_nonneg_left f1 (by positivity : 0 ≤ (|σ| + 1) * y)
      have h3 : (|σ| + 1) * y * ((1 + Real.log y) * y⁻¹) = (|σ| + 1) * (1 + Real.log y) := by field_simp
      have h4 : (|σ| + 1) * y * (|σ| + 1)⁻¹ = y := by field_simp
      rwa [h3, h4] at h2
    have h5 := mul_le_mul_of_nonneg_right (le_abs_self σ) l0
    have h6 := abs_nonneg σ
    nlinarith
  · have := mul_le_mul_of_nonneg_left f2 (by positivity : 0 ≤ 4 * A₀ + 2)
    rwa [mul_inv_cancel₀ (by positivity)] at this
  · linarith
  · have h0 : 0 ≤ mm (2*y) ^ 2 * (1 + Real.log y) * y ^ (-(8/100) : ℝ) := by
      have := Real.rpow_pos_of_pos y0 (-(8/100)); have := mm_one (2*y); positivity
    have h1 := mul_le_mul_of_nonneg_left f4 (by positivity : 0 ≤ 4 * (K₂ + 1))
    have h7 : 4 * (K₂ + 1) * (16 * (K₂ + 1))⁻¹ = 1/4 := by field_simp; norm_num
    rw [h7] at h1
    nlinarith
  · have h1 := mul_le_mul_of_nonneg_left f5 (by positivity : 0 ≤ 8 * (4 * K₃ + 3))
    have h7 : 8 * (4 * K₃ + 3) * (32 * (4 * K₃ + 3))⁻¹ = 1/4 := by field_simp; norm_num
    rwa [h7] at h1
  · linarith
  · exact f7
  · exact f8
  · exact f9

section estimates
variable {a : Levels G} {n m q : ℕ} {St : Stage} {κ C₀ g y : ℝ}

/-- The three constants made of the first stage. -/
def const1 (G : Gauge) (St : Stage) : ℝ :=
  6 + Fintype.card PlaqAxes * (St.clip.direct + St.paths^2) + 16 * Module.finrank ℝ G.Mat
def const2 (St : Stage) : ℝ := Fintype.card PlaqAxes * (St.clip.direct + St.paths^2) + 2 * St.paths
def const3 (G : Gauge) (κ : ℝ) : ℝ := κ + 3 * Module.finrank ℝ G.Mat

variable (hy : a.clock.bar = y) (hσ : 0 ≤ G.slopeConstant) (hS : ∀ i, i ≤ m → a.params i = St) (hκ : a.clock.kernel.penalty = κ)
  (hV : vol a n m ≤ y) (H : LargeBar G.slopeConstant St.paths (const1 G St) (const2 St) (const3 G κ) C₀ g q y)
include hy hσ hV H

theorem hat_range {i : ℕ} (hi : i ≤ m) : y ≤ a.clock.hatBeta i ∧ a.clock.hatBeta i ≤ 2 * y := by
  have h1 := scale_le a n i ((vol_mono a n hi).trans hV)
  have h2 := RG.Shoot.scale_nn a i
  have h3 := mul_le_mul_of_nonneg_left h1 hσ
  have h4 := mul_nonneg hσ h2
  have h5 := H.slope
  have e : a.clock.hatBeta i = a.clock.bar + G.slopeConstant * a.S.scale i := rfl
  rw [e, hy]
  constructor <;> linarith

theorem monitor_range {i : ℕ} (hi : i ≤ m) : mm y ≤ a.clock.monitor i ∧ a.clock.monitor i ≤ mm (2*y) := by
  obtain ⟨h1, h2⟩ := hat_range hy hσ hV H hi
  have h3 : Real.exp 1 ≤ y := by linarith [Real.exp_one_lt_d9, H.size]
  exact ⟨mm_mono h3 h1, mm_mono (h3.trans h1) h2⟩

/-- The size of the fluctuations at level `i`. -/
theorem coupling_range {i : ℕ} (hi : i ≤ m) : a.clock.hatBeta i * a.clock.hatCoupling i ^ 2 = 1 ∧
    a.clock.hatCoupling i ≤ y ^ (-(1/2) : ℝ) := by
  obtain ⟨h1, -⟩ := hat_range hy hσ hV H hi
  have y0 : 0 < y := by linarith [H.size]
  have b0 : 0 < a.clock.hatBeta i := by linarith
  constructor
  · unfold Calendar.hatCoupling; rw [inv_pow, Real.sq_sqrt b0.le, mul_inv_cancel₀ b0.ne']
  · unfold Calendar.hatCoupling
    rw [Real.rpow_neg y0.le, ← Real.sqrt_eq_rpow]
    exact inv_anti₀ (Real.sqrt_pos.2 y0) (Real.sqrt_le_sqrt h1)

theorem allowance_small {i : ℕ} (hi : i ≤ m) : a.clock.allowance i ≤ y ^ (-(11/10) : ℝ) := by
  have y0 : 0 < y := by linarith [H.size]
  obtain ⟨-, h2⟩ := coupling_range hy hσ hV H hi
  have h3 := (coupling_small a i).1
  unfold Calendar.allowance
  calc a.clock.hatCoupling i ^ ((11:ℝ)/5) ≤ (y ^ (-(1/2) : ℝ)) ^ ((11:ℝ)/5) := Real.rpow_le_rpow h3.le h2 (by norm_num)
    _ = y ^ (-(11/10) : ℝ) := by rw [← Real.rpow_mul y0.le]; norm_num

include hS in
theorem levelCost_small {i : ℕ} (hi : i ≤ m) : levelCost a i ≤ 3 := by
  have y0 : 0 < y := by linarith [H.size]
  obtain ⟨c1, c2⟩ := coupling_range hy hσ hV H hi
  obtain ⟨-, m2⟩ := monitor_range hy hσ hV H hi
  obtain ⟨s0, s1⟩ := coupling_small a i
  have M1 : 1 ≤ a.clock.monitor i := Real.one_le_exp (sq_nonneg _)
  have P0 : 0 ≤ St.paths := St.paths_pos.le
  have hs1 : a.clock.hatCoupling i ≤ 1 := s1.trans (a.fits.smallField i)
  have t1 : (a.budget i).threshold ≤ 1 := a.fits.smallField i
  have k1 : a.clock.allowance i ≤ 1 := by
    unfold Calendar.allowance; exact Real.rpow_le_one s0.le hs1 (by norm_num)
  have k2 : a.clock.forcedAllowance i ≤ 1 := by
    unfold Calendar.forcedAllowance
    rw [Real.exp_le_one_iff, neg_nonpos]; exact Real.rpow_nonneg (by linarith) _
  have k3 : a.clock.loopCap i ≤ 2 * a.clock.monitor i := by
    unfold Calendar.loopCap
    have th := a.fits.thetaRange i
    have ad : (4:ℝ) ≤ (a.clock.J i : ℝ) := by exact_mod_cast a.clock.adm i
    have t2 : a.clock.theta (a.clock.J i) ≤ 1 := th.2.trans (inv_le_one_of_one_le₀ (by linarith))
    have t3 : a.clock.monitor i ^ (a.clock.theta (a.clock.J i)) ≤ a.clock.monitor i ^ (1:ℝ) :=
      Real.rpow_le_rpow_of_exponent_le M1 t2
    rw [Real.rpow_one] at t3
    linarith
  obtain ⟨s, hs⟩ : ∃ s, s = a.clock.hatCoupling i := ⟨_, rfl⟩
  obtain ⟨M, hM⟩ : ∃ M, M = a.clock.monitor i := ⟨_, rfl⟩
  have et : (a.budget i).threshold = s * M := by rw [hs, hM]; rfl
  have k4 : PathData.loopsPrice (a.budget i) (2 * a.clock.hatBeta i) (a.params i).paths (a.clock.loopCap i) ≤ 1 := by
    rw [hS i hi]
    unfold PathData.loopsPrice
    rw [et] at t1 ⊢
    rw [← hs] at c1 c2 s0 hs1
    rw [← hM] at m2 M1 k3
    have M0 : 0 < M := by linarith
    have r1 : a.clock.hatBeta i * (s * M)^2 = M^2 := by rw [mul_pow]; linear_combination M^2 * c1
    have r2 : 2 * a.clock.hatBeta i * (St.paths * (s*M)^3 + St.paths * (s*M)^4) = 2 * St.paths * M^2 * ((s*M) + (s*M)^2) := by
      linear_combination 2 * St.paths * ((s*M) + (s*M)^2) * r1
    have r3 : (s*M)^2 ≤ s*M := by nlinarith [mul_pos s0 M0]
    have r4 : a.clock.loopCap i * (s*M)^2 ≤ 2 * M * (s*M) := by
      calc a.clock.loopCap i * (s*M)^2 ≤ 2 * M * (s*M)^2 := mul_le_mul_of_nonneg_right k3 (sq_nonneg _)
        _ ≤ _ := mul_le_mul_of_nonneg_left r3 (by positivity)
    have r5 : 2 * St.paths * M^2 * ((s*M) + (s*M)^2) ≤ 4 * St.paths * (M^3 * s) := by
      have := mul_le_mul_of_nonneg_left r3 (by positivity : 0 ≤ 2 * St.paths * M^2)
      nlinarith
    have r6 : 2 * M * (s*M) ≤ 2 * (M^3 * s) := by
      have : M^2 * s ≤ M^3 * s := mul_le_mul_of_nonneg_right (pow_le_pow_right₀ M1 (by norm_num)) s0.le
      nlinarith
    have r7 : M^3 * s ≤ mm (2*y)^3 * y ^ (-(1/2) : ℝ) :=
      mul_le_mul (pow_le_pow_left₀ M0.le m2 3) c2 s0.le (pow_nonneg (zero_le_one.trans (mm_one _)) 3)
    have r8 := mul_le_mul_of_nonneg_left r7 (by positivity : 0 ≤ 4 * St.paths + 2)
    rw [r2]
    linarith [H.loops]
  unfold levelCost
  linarith

include hS in
/-- The error at level `0`. -/
theorem startErr_small (hP : vol a n 0 ≤ C₀ * (1 + Real.log y) ^ q) (hC : 0 ≤ C₀) : startErr a n ≤ g / 8 * mm y := by
  have y1 : 1 ≤ y := by linarith [H.size]
  have y0 : 0 < y := by linarith
  have l0 : 0 ≤ Real.log y := Real.log_nonneg y1
  have hv := (vol_pos a n 0).le
  have c := levelCost_small hy hσ hS hV H (Nat.zero_le m)
  obtain ⟨c1, -⟩ := coupling_range hy hσ hV H (Nat.zero_le m)
  obtain ⟨s0, -⟩ := coupling_small a 0
  have d0 := St.clip.quadratic_pos.le
  have e1 : 2 * a.clock.hatBeta 0 * baseBudget (a.params 0).clip (a.params 0).paths (a.clock.hatCoupling 0) =
      Fintype.card PlaqAxes * (St.clip.direct + St.paths^2) := by
    rw [hS 0 (Nat.zero_le m)]
    unfold baseBudget
    linear_combination (Fintype.card PlaqAxes : ℝ) * (St.clip.direct + St.paths^2) * c1
  have e2 : Real.log (16 / a.clock.hatCoupling 0) ≤ 4 + Real.log y := by
    obtain ⟨-, u⟩ := hat_range hy hσ hV H (Nat.zero_le m)
    have b0 : 0 < a.clock.hatBeta 0 := zero_lt_one.trans (a.fits.delayed 0)
    have e3 : 16 / a.clock.hatCoupling 0 = 16 * √(a.clock.hatBeta 0) := by unfold Calendar.hatCoupling; rw [div_inv_eq_mul]
    have e4 : √(a.clock.hatBeta 0) ≤ 2 * y := by
      rw [Real.sqrt_le_left (by linarith)]
      nlinarith
    have e5 : (32:ℝ) ≤ Real.exp 4 := by
      have h := Real.add_one_le_exp (1:ℝ)
      have h2 : Real.exp 4 = Real.exp 1 ^ 4 := by rw [← Real.exp_nat_mul]; norm_num
      have h3 : (2.7:ℝ) ≤ Real.exp 1 := by linarith [Real.exp_one_gt_d9]
      rw [h2]
      calc (32:ℝ) ≤ 2.7^4 := by norm_num
        _ ≤ _ := pow_le_pow_left₀ (by norm_num) h3 4
    rw [e3, Real.log_le_iff_le_exp (by have := Real.sqrt_pos.2 b0; positivity), Real.exp_add, Real.exp_log y0]
    calc 16 * √(a.clock.hatBeta 0) ≤ 32 * y := by linarith
      _ ≤ _ := mul_le_mul_of_nonneg_right e5 y0.le
  have e6 : (bonds (a.S.side 0 n) : ℝ) = 4 * vol a n 0 := by
    unfold YM.Sectors.Coupling.bonds vol; simp [Edge, Axis, mul_comm]
  have d1 : (0:ℝ) ≤ Module.finrank ℝ G.Mat := Nat.cast_nonneg _
  have f1 : startErr a n ≤ vol a n 0 * (const1 G St * (1 + Real.log y)) := by
    unfold startErr
    rw [e1, e6]
    have h1 := mul_le_mul_of_nonneg_left c hv
    have h2 := mul_le_mul_of_nonneg_left e2 (mul_nonneg (mul_nonneg (by norm_num : (0:ℝ) ≤ 4) hv) d1)
    have h3 : 0 ≤ (Fintype.card PlaqAxes : ℝ) * (St.clip.direct + St.paths^2) := by positivity
    have h4 : 6 + (Fintype.card PlaqAxes : ℝ) * (St.clip.direct + St.paths^2) + 4 * Module.finrank ℝ G.Mat * (4 + Real.log y) ≤
        const1 G St * (1 + Real.log y) := by
      unfold const1
      nlinarith [mul_nonneg h3 l0, mul_nonneg d1 l0]
    have h5 := mul_le_mul_of_nonneg_left h4 hv
    linarith
  have c3 : 0 ≤ const1 G St * (1 + Real.log y) := by unfold const1; positivity
  calc startErr a n ≤ vol a n 0 * (const1 G St * (1 + Real.log y)) := f1
    _ ≤ C₀ * (1 + Real.log y) ^ q * (const1 G St * (1 + Real.log y)) := mul_le_mul_of_nonneg_right hP c3
    _ = C₀ * const1 G St * (1 + Real.log y) ^ (q+1) := by ring
    _ ≤ _ := H.start

/-- The sum of the errors of the couplings. -/
theorem driftSum_small : 0 ≤ driftSum a m ∧ driftSum a m ≤ 2 * ((1 + Real.log y) * y ^ (-(8/100) : ℝ)) := by
  have y1 : 1 ≤ y := by linarith [H.size]
  have y0 : 0 < y := by linarith
  have p0 := Real.rpow_pos_of_pos y0 (-(8/100))
  constructor
  · exact Finset.sum_nonneg fun k _ => mul_nonneg zero_le_two (UVExtension.Camp.worth_pos a (k+1)).le
  have h1 : ∀ k ∈ Finset.range m, 2 * UVExtension.Camp.worth a (k+1) ≤ 2 * y ^ (-(8/100) : ℝ) := by
    intro k hk
    obtain ⟨u, -⟩ := hat_range hy hσ hV H (Nat.succ_le_of_lt (Finset.mem_range.1 hk))
    have h2 : a.clock.hatBeta (k+1) ^ (-(8/100) : ℝ) ≤ y ^ (-(8/100) : ℝ) := Real.rpow_le_rpow_of_nonpos y0 u (by norm_num)
    exact mul_le_mul_of_nonneg_left h2 zero_le_two
  have h3 := Finset.sum_le_sum h1
  rw [Finset.sum_const, Finset.card_range, nsmul_eq_mul] at h3
  have h4 : (m:ℝ) ≤ 1 + Real.log y := by linarith [level_log a m, scale_le a n m hV]
  unfold driftSum
  calc _ ≤ (m:ℝ) * (2 * y ^ (-(8/100) : ℝ)) := h3
    _ ≤ (1 + Real.log y) * (2 * y ^ (-(8/100) : ℝ)) := mul_le_mul_of_nonneg_right h4 (by positivity)
    _ = _ := by ring

include hS hκ in
/-- All steps together. -/
theorem steps_small : ∑ i ∈ Finset.range m, stepErr a n m i ≤ 1 := by
  have y1 : 1 ≤ y := by linarith [H.size]
  have y0 : 0 < y := by linarith
  have l0 : 0 ≤ Real.log y := Real.log_nonneg y1
  have P0 : 0 ≤ St.paths := St.paths_pos.le
  have D0 := St.clip.quadratic_pos.le
  have N0 : (0:ℝ) ≤ Module.finrank ℝ G.Mat := Nat.cast_nonneg _
  have κ0 : 0 ≤ κ := by rw [← hκ]; exact a.clock.kernel.penalty_pos.le
  obtain ⟨d0, d1⟩ := driftSum_small hy hσ hV H
  obtain ⟨d, hd⟩ : ∃ d, d = driftSum a m := ⟨_, rfl⟩
  rw [← hd] at d0 d1
  obtain ⟨E, hE⟩ : ∃ E, E = y ^ (-(11/10) : ℝ) := ⟨_, rfl⟩
  obtain ⟨W, hW⟩ : ∃ W, W = mm (2*y) := ⟨_, rfl⟩
  have W1 : 1 ≤ W := by rw [hW]; exact mm_one _
  have E0 : 0 < E := by rw [hE]; exact Real.rpow_pos_of_pos y0 _
  have K2 : 0 ≤ const2 St := by unfold const2; positivity
  have K3 : 0 ≤ const3 G κ := by unfold const3; positivity
  obtain ⟨ρ, hρ⟩ : ∃ ρ, ρ = E + d * (const2 St * (W^2 / y)) + d / (y/2) * (4 * (const3 G κ * (1 + Real.log y)) + 3) := ⟨_, rfl⟩
  have key : ∀ i ∈ Finset.range m, stepErr a n m i ≤ vol a n (i+1) * ρ := by
    intro i hi
    have hi1 : i + 1 ≤ m := Nat.succ_le_of_lt (Finset.mem_range.1 hi)
    have hi0 : i ≤ m := (Finset.mem_range.1 hi).le
    have v0 := (vol_pos a n i).le
    have v1 := (vol_pos a n (i+1)).le
    have vv : vol a n i ≤ vol a n (i+1) := vol_mono a n (Nat.le_succ i)
    obtain ⟨b1, b2⟩ := hat_range hy hσ hV H hi1
    -- the regular terms
    have q1 : 4 * Time.forecastE a i ≤ E := by
      have w1 : Time.credit G (a.params i) ≤ 1/64 := by
        have hh := (Time.base_nonneg (G := G) (S := a.params i)).1
        unfold Time.credit
        have : (1 + Time.base G (a.params i))⁻¹ ≤ 1 := inv_le_one_of_one_le₀ (by linarith)
        linarith
      have w0 : 0 ≤ Time.credit G (a.params i) := by
        have hh := (Time.base_nonneg (G := G) (S := a.params i)).1
        unfold Time.credit; positivity
      have w2 := allowance_small hy hσ hV H hi0
      have w3 := (UVExtension.Dales.fundedP i a).1.le
      rw [← hE] at w2
      change 4 * (Time.credit G (a.params i) * a.clock.allowance i) ≤ E
      nlinarith [mul_le_mul w1 w2 w3 (by norm_num : (0:ℝ) ≤ 1/64)]
    -- the action
    have q2 : slopeBudget (a.params (i+1)).clip (a.params (i+1)).paths (a.budget (i+1)).threshold ≤ const2 St * (W^2 / y) := by
      rw [hS (i+1) hi1]
      obtain ⟨c1, -⟩ := coupling_range hy hσ hV H hi1
      obtain ⟨-, m2⟩ := monitor_range hy hσ hV H hi1
      rw [← hW] at m2
      have t0 := (a.budget (i+1)).threshold_pos
      have t1 : (a.budget (i+1)).threshold ≤ 1 := a.fits.smallField (i+1)
      obtain ⟨t, ht⟩ : ∃ t, t = (a.budget (i+1)).threshold := ⟨_, rfl⟩
      have M0 : 0 ≤ a.clock.monitor (i+1) := (Real.exp_pos _).le
      have e : a.clock.hatBeta (i+1) * t^2 = a.clock.monitor (i+1)^2 := by
        have : t = a.clock.hatCoupling (i+1) * a.clock.monitor (i+1) := ht
        rw [this, mul_pow]; linear_combination a.clock.monitor (i+1)^2 * c1
      rw [← ht] at t0 t1 ⊢
      have t2 : t^2 ≤ W^2 / y := by
        rw [le_div_iff₀ y0]
        calc t^2 * y ≤ t^2 * a.clock.hatBeta (i+1) := mul_le_mul_of_nonneg_left b1 (sq_nonneg t)
          _ = a.clock.monitor (i+1)^2 := by rw [mul_comm]; exact e
          _ ≤ W^2 := pow_le_pow_left₀ M0 m2 2
      refine le_trans ?_ (mul_le_mul_of_nonneg_left t2 K2)
      have t3 : t^3 ≤ t^2 := pow_le_pow_of_le_one t0.le t1 (by norm_num)
      have t4 : t^4 ≤ t^2 := pow_le_pow_of_le_one t0.le t1 (by norm_num)
      have c0 : (0:ℝ) ≤ Fintype.card PlaqAxes := Nat.cast_nonneg _
      unfold slopeBudget baseBudget const2
      have u1 := mul_le_mul_of_nonneg_left t3 P0
      have u2 := mul_le_mul_of_nonneg_left t4 P0
      have u3 : 0 ≤ (Fintype.card PlaqAxes : ℝ) * ((St.clip.direct + St.paths^2) * t^2) := by positivity
      nlinarith
    -- the kernel
    have q3 : SectorNext.Vacuum.shellBill G (a.clock.op i n) (2 * a.clock.hatBeta (i+1)) ≤ const3 G κ * (1 + Real.log y) := by
      have h1 : (a.clock.op i n).kernel.penalty = κ := hκ
      unfold SectorNext.Vacuum.shellBill const3
      rw [h1, abs_of_nonneg (by linarith : 0 ≤ 2 * a.clock.hatBeta (i+1))]
      have h2 : Real.log (4 * (1 + 2 * a.clock.hatBeta (i+1))) ≤ 3 + Real.log y := by
        have e5 : (17:ℝ) ≤ Real.exp 3 := by
          have h2 : Real.exp 3 = Real.exp 1 ^ 3 := by rw [← Real.exp_nat_mul]; norm_num
          have h3 : (2.7:ℝ) ≤ Real.exp 1 := by linarith [Real.exp_one_gt_d9]
          rw [h2]
          calc (17:ℝ) ≤ 2.7^3 := by norm_num
            _ ≤ _ := pow_le_pow_left₀ (by norm_num) h3 3
        rw [Real.log_le_iff_le_exp (by linarith), Real.exp_add, Real.exp_log y0]
        have h4 := mul_le_mul_of_nonneg_right e5 y0.le
        linarith [H.size]
      have h5 := mul_le_mul_of_nonneg_left h2 N0
      nlinarith [mul_nonneg κ0 l0, mul_nonneg N0 l0]
    have q4 := levelCost_small hy hσ hS hV H hi0
    have q5 : d / (a.clock.hatBeta (i+1) / 2) ≤ d / (y/2) := div_le_div_of_nonneg_left d0 (by linarith) (by linarith)
    have q6 : (bonds (a.S.side i n) : ℝ) = 4 * vol a n i := by unfold YM.Sectors.Coupling.bonds vol; simp [Edge, Axis, mul_comm]
    have q7 : 0 ≤ d / (y/2) := div_nonneg d0 (by linarith)
    have q8 : 0 ≤ 4 * (const3 G κ * (1 + Real.log y)) + 3 := by positivity
    unfold stepErr driftErr
    rw [← hd, q6]
    have r1 : vol a n i * (4 * Time.forecastE a i) ≤ vol a n (i+1) * E :=
      (mul_le_mul_of_nonneg_left q1 v0).trans (mul_le_mul_of_nonneg_right vv E0.le)
    have r2 : d * (vol a n (i+1) * slopeBudget (a.params (i+1)).clip (a.params (i+1)).paths (a.budget (i+1)).threshold) ≤
        d * (vol a n (i+1) * (const2 St * (W^2 / y))) :=
      mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left q2 v1) d0
    have r3 : 4 * vol a n i * SectorNext.Vacuum.shellBill G (a.clock.op i n) (2 * a.clock.hatBeta (i+1)) + vol a n i * levelCost a i ≤
        vol a n (i+1) * (4 * (const3 G κ * (1 + Real.log y)) + 3) := by
      have u1 := mul_le_mul_of_nonneg_left q3 (mul_nonneg (by norm_num : (0:ℝ) ≤ 4) v0)
      have u2 := mul_le_mul_of_nonneg_left q4 v0
      have u3 := mul_le_mul_of_nonneg_right vv q8
      linarith
    have r4 : d / (a.clock.hatBeta (i+1) / 2) * (4 * vol a n i * SectorNext.Vacuum.shellBill G (a.clock.op i n)
        (2 * a.clock.hatBeta (i+1)) + vol a n i * levelCost a i) ≤
        d / (y/2) * (vol a n (i+1) * (4 * (const3 G κ * (1 + Real.log y)) + 3)) := by
      refine (mul_le_mul_of_nonneg_left r3 (div_nonneg d0 (by linarith))).trans ?_
      exact mul_le_mul_of_nonneg_right q5 (mul_nonneg v1 q8)
    rw [hρ]
    linarith
  have ρ0 : 0 ≤ ρ := by rw [hρ]; positivity
  have s1 := Finset.sum_le_sum key
  rw [← Finset.sum_mul] at s1
  have s2 : (∑ i ∈ Finset.range m, vol a n (i+1)) * ρ ≤ 2 * y * ρ := mul_le_mul_of_nonneg_right ((vol_sum a n m).trans (by linarith)) ρ0
  refine s1.trans (s2.trans ?_)
  have e1 : 2 * y * E = 2 * y ^ (-(1/10) : ℝ) := by
    rw [hE, mul_assoc]; congr 1
    nth_rewrite 1 [← Real.rpow_one y]
    rw [← Real.rpow_add y0]; norm_num
  have e2 : 2 * y * ρ = 2 * y * E + 2 * d * const2 St * W^2 + 4 * d * (4 * (const3 G κ * (1 + Real.log y)) + 3) := by
    rw [hρ]; field_simp; ring
  rw [e2, e1]
  obtain ⟨Λ, hΛ⟩ : ∃ Λ, Λ = y ^ (-(8/100) : ℝ) := ⟨_, rfl⟩
  have Λ0 : 0 < Λ := by rw [hΛ]; exact Real.rpow_pos_of_pos y0 _
  rw [← hΛ] at d1
  have g1 : 2 * d * const2 St * W^2 ≤ 1/4 := by
    have h := H.drift1
    rw [← hW, ← hΛ] at h
    have h1 := mul_le_mul_of_nonneg_left d1 (by positivity : 0 ≤ 2 * const2 St * W^2)
    linarith
  have g2 : 4 * d * (4 * (const3 G κ * (1 + Real.log y)) + 3) ≤ 1/4 := by
    have h := H.drift2
    rw [← hΛ] at h
    have h1 := mul_le_mul_of_nonneg_left d1 (by positivity : 0 ≤ 4 * (4 * (const3 G κ * (1 + Real.log y)) + 3))
    have h2 : 4 * (const3 G κ * (1 + Real.log y)) + 3 ≤ (4 * const3 G κ + 3) * (1 + Real.log y) := by nlinarith
    have h3 := mul_le_mul_of_nonneg_left h2 (by positivity : 0 ≤ 8 * ((1 + Real.log y) * Λ))
    linarith
  linarith [H.rest]
end estimates

section final
variable {X:Metals G} {D:Rolls X.p} {A : Alloy X D} {R:Factor A} {hG:G.Simple}
variable (S:Uses R hG) (N n:ℕ) {b : ℝ} (hb : (b:ℂ) ∈ UVExtension.Camp.Broad A.B.a) {m q : ℕ} (hm : m < N)
  {St : Stage} {κ C₀ g y : ℝ}

include hb hm in
/-- **(M), uniform in the cutoff `N`.**  The conditions on the bar `y` are in `LargeBar`; by `largeBar` they hold for all large `y`. -/
theorem loud_small (hg : 0 < g) (hC : 0 ≤ C₀) (hy : A.B.a.clock.bar = y) (hS : ∀ i, i ≤ m → A.B.a.params i = St)
    (hκ : A.B.a.clock.kernel.penalty = κ) (hpost : A.post.g (A.B.a.clock.J (m+1)) = g)
    (hP : vol A.B.a n 0 ≤ C₀ * (1 + Real.log y) ^ q) (hV : vol A.B.a n m ≤ y)
    (H : LargeBar G.slopeConstant St.paths (const1 G St) (const2 St) (const3 G κ) C₀ g q y) :
    YMR110s.loud (S.realBeat b N n m) ≤ Real.exp (-(g/2) * A.B.a.clock.monitor (m+1) ^ 2) *
      ∫ U, (S.realBeat b N n m).eval U ∂(Wilson.prior G (A.B.a.S.side m n)) := by
  have hσ : 0 ≤ G.slopeConstant := (Gauge.slopeConstant_pos hG).le
  have y1 : 32 ≤ y := H.size
  obtain ⟨M, hM⟩ : ∃ M, M = A.B.a.clock.monitor (m+1) := ⟨_, rfl⟩
  obtain ⟨μ, hμ⟩ : ∃ μ, μ = mm y := ⟨_, rfl⟩
  have μ1 : 1 ≤ μ := by rw [hμ]; exact mm_one y
  obtain ⟨m1, -⟩ := monitor_range hy hσ hV H (le_refl m)
  have m2 : A.B.a.clock.monitor m ≤ M := by
    rw [hM]
    have h1 := (hat_range hy hσ hV H (le_refl m)).1
    have h2 : A.B.a.clock.hatBeta m ≤ A.B.a.clock.hatBeta (m+1) := by
      have h3 := mul_le_mul_of_nonneg_left (show A.B.a.S.scale m ≤ A.B.a.S.scale (m+1) by
        rw [Schedule.scale_succ]; linarith [UVExtension.Camp.logs_pos A.B.a m]) hσ
      change A.B.a.clock.bar + _ ≤ A.B.a.clock.bar + _
      linarith
    exact mm_mono (by linarith [Real.exp_one_lt_d9]) h2
  have hMμ : μ ≤ M := by rw [hμ]; exact m1.trans m2
  have M1 : 1 ≤ M := μ1.trans hMμ
  have s0 : 0 < UVExtension.Camp.soft := by norm_num [UVExtension.Camp.soft, UVExtension.Oriel.rim]
  obtain ⟨p, hp⟩ : ∃ p, p = A.B.a.clock.monitor m ^ ((1:ℝ)/5) := ⟨_, rfl⟩
  have p1 : p ≤ M := by
    have h1 : 1 ≤ A.B.a.clock.monitor m := Real.one_le_exp (sq_nonneg _)
    rw [hp]
    calc _ ≤ A.B.a.clock.monitor m ^ (1:ℝ) := Real.rpow_le_rpow_of_exponent_le h1 (by norm_num)
      _ = A.B.a.clock.monitor m := Real.rpow_one _
      _ ≤ M := m2
  have f1 : Return.forcing A.B m = Real.exp (-g * M^2) := by
    unfold Return.forcing; rw [hpost, hM]
  have f2 : UVExtension.Camp.soft * A.B.a.clock.forcedAllowance m = Real.exp (Real.log UVExtension.Camp.soft - p) := by
    rw [sub_eq_add_neg, Real.exp_add, Real.exp_log s0, hp]; rfl
  have a1 : 1 - Real.log UVExtension.Camp.soft ≤ g/8 * μ := by rw [hμ]; exact H.soft
  have a2 : 1 ≤ g/8 * μ := by rw [hμ]; exact H.one
  have g0 : 0 ≤ g/8 := by positivity
  have a3 : g/8 * μ ≤ g/8 * M^2 := mul_le_mul_of_nonneg_left (by nlinarith) g0
  have a4 : M ≤ g/8 * M^2 := by
    have h1 := mul_le_mul_of_nonneg_right a2 (by linarith : 0 ≤ M)
    have h2 := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right hMμ (by linarith : 0 ≤ M)) g0
    nlinarith
  have e1 := startErr_small hy hσ hS hV H hP hC
  have e2 := steps_small hy hσ hS hκ hV H
  have hW : driftSum A.B.a m ≤ A.B.a.clock.bar / 32 := by
    rw [hy]; linarith [(driftSum_small hy hσ hV H).2, H.drift0]
  have h1 : Return.forcing A.B m ≤ UVExtension.Camp.soft * A.B.a.clock.forcedAllowance m := by
    rw [f1, f2]; apply Real.exp_le_exp.2
    have a5 : 0 ≤ g * M^2 := by positivity
    have b1 : 1 - Real.log UVExtension.Camp.soft ≤ g/8 * M^2 := a1.trans a3
    have b2 : p ≤ g/8 * M^2 := p1.trans a4
    have b3 : -g * M^2 = -(g * M^2) := neg_mul _ _
    have b4 : g/8 * M^2 = (g * M^2)/8 := by ring
    rw [b4] at b1 b2
    rw [b3]
    -- the logarithm as a letter: a step of `linarith` rewrites the number `soft` in some of the inequalities only
    obtain ⟨L, hL⟩ : ∃ L, L = Real.log UVExtension.Camp.soft := ⟨_, rfl⟩
    rw [← hL] at b1 ⊢
    linarith only [b1, b2, a5]
  have key := loud_real S N n hb hm hW h1
  refine key.trans ?_
  rw [← mul_assoc]
  refine mul_le_mul_of_nonneg_right ?_ (integral_nonneg fun U => real_nonneg S N n hb hm.le U)
  rw [f1, f2, ← Real.exp_sub, ← Real.exp_add, ← hM]
  apply Real.exp_le_exp.2
  rw [← hμ] at e1
  have a5 : 0 ≤ g * M^2 := by positivity
  linarith
end final
end YM.RGComparison.Core16.Unmarked
#print axioms YM.RGComparison.Core16.Unmarked.largeBar
#print axioms YM.RGComparison.Core16.Unmarked.loud_small
