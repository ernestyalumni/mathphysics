import BridgeFinal
import ShortHistoryLoud
import WindowLevel
import SectorWeights
/-!
# YM-R110sd: the window of a level of a real history

**`window_history`**: a level `m` of the first stage of a selected history with `2 Pv √b ≤ n ^ 2 mm b ≤ B √b` satisfies `YM.Bridge.WindowAt`
(YM-R110yb) for every depth `N > m`, with `c₀ = exp (- 20 Pv ^ 2 b / κ)` and with the errors `δ` and `exp (- (log bar) ^ k)`, as soon as the bar is
large, depending on the constants of the first stage and on `δ`, `k`, `B`.
-/
set_option autoImplicit false
set_option maxHeartbeats 800000
set_option linter.unusedSectionVars false
noncomputable section
namespace YMR110sd
open YM YM.RG YM.Lattice YM.Wilson YM.Pairs YM.Sectors MeasureTheory Set Function Filter
open YM.Bridge (win rf cx WindowAt cNum)
open YM.Cells (Interior)
open YM.Sectors.TailNumbers
open YM.PhysicalNext.Repeat.Legato (LoudClause)
open YMR110s (loud)
open scoped BigOperators Classical

variable {C : Type} [AddCommGroup C] [Fintype C] [DecidableEq C]

/-- The threshold of the detector in the form of YM-R110yb. -/
theorem tst_eq {b : ℝ} (hb : 0 ≤ b) : Real.sqrt (mm b / b) = tst b := by
  unfold tst; rw [Real.sqrt_div' _ hb, div_eq_mul_inv]

/-- **The window of one level of a real history.** -/
theorem window_history [Nonempty C] (Cl : Clip) {σ c B δ g : ℝ} (Cq : ℝ) (first q k : ℕ) (hσ : 0 < σ) (hc : 0 < c) (B0 : 0 ≤ B) (δ0 : 0 < δ)
    (hg : 0 < g) : ∃ β₁ : ℝ, ∀ (A : History (pairGroup C)) (m : ℕ), A.Selected → LoudClause A Cq g q first → β₁ ≤ A.levels.clock.bar →
      A.levels.clock.J (m+1) = first → A.levels.clock.J m = first →
      (A.levels.params m).clip = Cl → (A.levels.params m).width = σ → (A.levels.params m).paths = c →
      ((A.S.period 0).val : ℝ) ≤ Cq * Real.log A.levels.clock.bar ^ q →
      2 * Pv * Real.sqrt (A.levels.clock.hatBeta m) ≤ ((A.S.side m 0).val : ℝ) ^ 2 * mm (A.levels.clock.hatBeta m) →
      ((A.S.side m 0).val : ℝ) ^ 2 * mm (A.levels.clock.hatBeta m) ≤ B * Real.sqrt (A.levels.clock.hatBeta m) →
      ((A.S.side m 0).val : ℝ) ^ 4 ≤ A.levels.clock.bar →
        ∀ N : ℕ, m < N → WindowAt A N 0 m (cNum A m (20 * Pv ^ 2) (Fintype.card C)) δ (Real.exp (-Real.log A.levels.clock.bar ^ k)) := by
  obtain ⟨b₁, hb₁⟩ := Filter.eventually_atTop.1 (window_level (C := C) (σ := σ) (A := c) (B := B) (δ := δ) Cl (w₀ := 30 * (first + 5) + 1)
    (by omega) hσ hc.le B0 δ0)
  obtain ⟨b₂, hb₂⟩ := Filter.eventually_atTop.1 (log_small 5 k (show 0 < g / 2 by positivity))
  refine ⟨max (max b₁ b₂) (Real.exp 1), fun A m hA hL hbar hJ1 hJ hcl hw hp hP n1 n2 hV N hN => ?_⟩
  have e1 : Real.exp 1 ≤ A.levels.clock.bar := (le_max_right _ _).trans hbar
  have l1 : b₁ ≤ A.levels.clock.bar := ((le_max_left _ _).trans (le_max_left _ _)).trans hbar
  have l2 : b₂ ≤ A.levels.clock.bar := ((le_max_right _ _).trans (le_max_left _ _)).trans hbar
  have hG : 0 ≤ (pairGroup C).slopeConstant := (Gauge.slopeConstant_pos YM.Pairs.pairGroup_simple).le
  have hbig : ∀ j, A.levels.clock.bar ≤ A.levels.clock.hatBeta j := fun j => by
    change A.levels.clock.bar ≤ A.levels.clock.bar + _ * A.S.scale j
    exact le_add_of_nonneg_right (mul_nonneg hG (RG.Shoot.scale_nn A.levels j))
  obtain ⟨b, hb⟩ : ∃ b, b = A.levels.clock.hatBeta m := ⟨_, rfl⟩
  have b0 : 0 < b := by rw [hb]; exact zero_lt_one.trans (A.levels.fits.delayed m)
  have hc' : A.Conv N 0 m := hA.represents N 0 m hN.le
  have hmon : A.levels.clock.monitor m = mm b := by rw [hb]; rfl
  have m1 : 1 ≤ mm b := mm_one b
  have hthr : (A.rep N 0 m).p.threshold = thr b := by
    rw [hc'.vac]
    change A.levels.clock.hatCoupling m * A.levels.clock.monitor m = _
    rw [hmon, mul_comm]
    unfold thr Calendar.hatCoupling
    rw [hb]
  have hall : A.levels.clock.allowance m = b ^ (-(11/10) : ℝ) := by
    unfold Calendar.allowance Calendar.hatCoupling
    rw [← hb, Real.sqrt_eq_rpow, ← Real.rpow_neg b0.le, ← Real.rpow_mul b0.le]
    norm_num
  have hcap : 0 ≤ A.levels.clock.loopCap m ∧ A.levels.clock.loopCap m ≤ 2 * mm b := by
    unfold Calendar.loopCap
    rw [hmon]
    have ht : A.levels.clock.theta (A.levels.clock.J m) ≤ 1 := (A.levels.fits.thetaRange m).2.trans (Nat.cast_inv_le_one _)
    refine ⟨by positivity, mul_le_mul_of_nonneg_left ?_ (by norm_num)⟩
    calc mm b ^ A.levels.clock.theta (A.levels.clock.J m) ≤ mm b ^ (1:ℝ) := Real.rpow_le_rpow_of_exponent_le m1 ht
      _ = mm b := Real.rpow_one _
  have hband := hc'.band
  rw [← hb] at hband
  have hgood := hc'.good
  rw [hw, hp] at hgood
  obtain ⟨Φ, T, i1, i2, f0, f1, t0, t1, tT, key⟩ := hb₁ b (l1.trans (hb ▸ hbig m)) (A.S.side m 0) (A.rep N 0 m) (A.levels.clock.loopCap m)
    (A.levels.clock.allowance m) (A.levels.clock.forcedAllowance m) (hb ▸ n1) (hb ▸ n2) hgood (hc'.clip.trans hcl) hthr
    ((by linarith : 0 ≤ b / 2).trans hband.1) hband.2 hcap.1 hcap.2 (by rw [hall]; exact Real.rpow_nonneg b0.le _) hall.le
    (fun i U V h => hL.tests N 0 m i h) (YM.Sectors.rep_nonneg hA hN.le)
  refine ⟨30 * (first + 5) + 1, Φ, T, by rw [hJ], i1, i2, f0, f1, t0, t1, fun V hV => tT V fun f => ?_, fun M hM => ?_⟩
  · have h1 := hV f
    rw [← hb] at h1
    exact h1.trans_eq (tst_eq b0.le)
  · have k1 := key M hM
    have k2 := hL.loud N 0 m hN hJ1 hP hV
    have hmass : ∫ U, (A.rep N 0 m).eval U ∂prior (pairGroup C) (A.S.side m 0) = partition (pairGroup C) (A.S.side N 0) (A.β N 0 N) :=
      (History.clauses_of_selected hA 0).mass N m hN.le
    rw [hmass] at k2
    have hZ : 0 ≤ partition (pairGroup C) (A.S.side N 0) (A.β N 0 N) := (partition_pos _).le
    have e2 : cNum A m (20 * Pv ^ 2) (Fintype.card C) = Real.exp (-(20 * Pv ^ 2 * b / Fintype.card C)) := by unfold cNum; rw [hb]
    rw [e2]
    refine k1.trans (mul_le_mul_of_nonneg_left ?_ (pow_nonneg (Real.exp_pos _).le 4))
    refine add_le_add le_rfl ?_
    have h3 := hb₂ _ l2
    have h4 : mm A.levels.clock.bar ≤ A.levels.clock.monitor (m+1) := mm_mono e1 (hbig (m+1))
    have h5 : 1 ≤ A.levels.clock.monitor (m+1) := Real.one_le_exp (sq_nonneg _)
    have h6 : 1 ≤ Real.log A.levels.clock.bar := by rw [Real.le_log_iff_exp_le (by linarith [Real.exp_pos 1])]; exact e1
    have h7 : 32 * Real.exp (-(g/2) * A.levels.clock.monitor (m+1) ^ 2) ≤ Real.exp (-Real.log A.levels.clock.bar ^ k) := by
      have h8 : (32:ℝ) ≤ Real.exp 4 := by
        have h9 : (2.7:ℝ) ≤ Real.exp 1 := by linarith [Real.exp_one_gt_d9]
        have h10 : Real.exp 4 = Real.exp 1 ^ 4 := by rw [← Real.exp_nat_mul]; norm_num
        rw [h10]
        calc (32:ℝ) ≤ 2.7 ^ 4 := by norm_num
          _ ≤ _ := pow_le_pow_left₀ (by norm_num) h9 4
      have h11 : (1:ℝ) ≤ (1 + Real.log A.levels.clock.bar) ^ k := one_le_pow₀ (by linarith)
      have h12 : Real.log A.levels.clock.bar ^ k ≤ (1 + Real.log A.levels.clock.bar) ^ k := pow_le_pow_left₀ (by linarith) (by linarith) k
      have h13 : g / 2 * mm A.levels.clock.bar ≤ g / 2 * A.levels.clock.monitor (m+1) ^ 2 := by
        refine mul_le_mul_of_nonneg_left ?_ (by positivity)
        nlinarith
      calc 32 * Real.exp (-(g/2) * A.levels.clock.monitor (m+1) ^ 2) ≤ Real.exp 4 * Real.exp (-(g/2) * A.levels.clock.monitor (m+1) ^ 2) :=
            mul_le_mul_of_nonneg_right h8 (Real.exp_pos _).le
        _ = Real.exp (4 + -(g/2) * A.levels.clock.monitor (m+1) ^ 2) := (Real.exp_add _ _).symm
        _ ≤ _ := Real.exp_le_exp.2 (by linarith)
    calc 32 * loud (A.rep N 0 m) ≤ 32 * (Real.exp (-(g/2) * A.levels.clock.monitor (m+1) ^ 2) * partition (pairGroup C) (A.S.side N 0) (A.β N 0 N)) :=
          mul_le_mul_of_nonneg_left k2 (by norm_num)
      _ = (32 * Real.exp (-(g/2) * A.levels.clock.monitor (m+1) ^ 2)) * partition (pairGroup C) (A.S.side N 0) (A.β N 0 N) := by ring
      _ ≤ _ := mul_le_mul_of_nonneg_right h7 hZ
end YMR110sd
#print axioms YMR110sd.window_history
