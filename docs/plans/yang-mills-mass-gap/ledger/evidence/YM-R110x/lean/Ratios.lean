import SectorWeights
import SheetBox
import SheetSimple
/-!
# YM-R110x, Lemma 5 and the ratio step of Section 8

The three weights of Proposition 4 have one common factor `KK n / partition`.  Proposition 8 says that these weights are
almost the same at the coarsest level.  So estimates for the coarsest lattice (`Coarse`, the task of Section 6) give
estimates for the SU(2) partition functions of the boxes on the finest lattice.

* `lemma5`: Lemma 5 as an inequality between real numbers.  `a`, `a'` stand for the partition functions of the two flux
  sectors on the box B (3ℓ, 6ℓ), `d`, `d'` for those on the box D (6ℓ, 6ℓ).
* `ratio_step`: from the coarsest to the finest level, for numbers.
* `box x y l`: the sides (x, y, l, l).  `finest`: the result for the boxes, for every selected history.
-/
set_option autoImplicit false
noncomputable section
namespace YM.Sheets
open MeasureTheory Set Lattice Wilson Sectors RG
open YMR110x (Box Field Z A)

/-! ### Real numbers -/

theorem exp41 : Real.exp (41/10000) ≤ 10041085/10000000 := by
  have h := Real.exp_bound' (x := 41/10000) (by norm_num) (by norm_num) (n := 3) (by norm_num)
  refine h.trans ?_
  norm_num [Finset.sum_range_succ, Nat.factorial]

theorem exp84 : 1008435/1000000 ≤ Real.exp (84/10000) := by
  have h := Real.quadratic_le_exp_of_nonneg (x := 84/10000) (by norm_num)
  refine le_trans ?_ h
  norm_num

/-- **Lemma 5.**  If the cost of the whole theory is at most `log 2 + .0041` and the class b is suppressed by 1/1000, then
the cost of each flux sector is at most .0084. -/
theorem lemma5 {a a' d d' : ℝ} (ha : 0 ≤ a) (ha' : 0 ≤ a') (hr : |a - a'| ≤ (a + a') / 1000)
    (hk : (a + a')^2 ≤ 2 * Real.exp (41/10000) * (d + d')) (hd : d' ≤ a'^2) : a^2 ≤ Real.exp (84/10000) * d := by
  obtain ⟨h1, h2⟩ := abs_le.1 hr
  have e1 := exp41
  have e2 := exp84
  have hS : 0 ≤ d + d' := by
    by_contra hn
    have h3 : 2 * Real.exp (41/10000) * (d + d') < 0 := mul_neg_of_pos_of_neg (by positivity) (not_le.1 hn)
    nlinarith [sq_nonneg (a + a')]
  have h4 : (a + a')^2 ≤ 2 * (10041085/10000000) * (d + d') := by
    refine hk.trans (mul_le_mul_of_nonneg_right ?_ hS)
    linarith
  have h5 : 0 ≤ (1001 * a - 999 * a') * (1001 * a' - 999 * a) := mul_nonneg (by linarith) (by linarith)
  have h6 : a^2 ≤ 1008435/1000000 * d := by nlinarith [mul_nonneg ha ha', sq_nonneg (a - a'), sq_nonneg a, sq_nonneg a']
  have h7 : 0 ≤ d := by nlinarith [sq_nonneg a]
  exact h6.trans (mul_le_mul_of_nonneg_right e2 h7)

/-- From the weights `qD qB qb` at the coarsest level to the partition functions at the finest one. -/
theorem ratio_step {y zD zB zb qD qB qb δ : ℝ} (hy : 0 < y) (hB0 : 0 ≤ zB)
    (h1 : |qD - y * zD| ≤ δ) (h2 : |qB - y * zB^2| ≤ δ) (h3 : |qb - y * zb^2| ≤ δ)
    (hB : qB ≤ 2 * Real.exp (405/100000) * qD) (hb : qb ≤ qD / 10^8) (hδ : δ ≤ qD / 10^8) (hm : zD ≤ zB^2) :
    zB^2 ≤ 2 * Real.exp (41/10000) * zD ∧ zb ≤ zB / 1000 := by
  have a1 := abs_le.1 h1
  have a2 := abs_le.1 h2
  have a3 := abs_le.1 h3
  have hδ0 : 0 ≤ δ := (abs_nonneg _).trans h1
  have hq : 0 ≤ qD := by
    have : (0:ℝ) ≤ qD / 10^8 := hδ0.trans hδ
    linarith [mul_nonneg this (by norm_num : (0:ℝ) ≤ 10^8), div_mul_cancel₀ qD (by norm_num : (10:ℝ)^8 ≠ 0)]
  have e0 : Real.exp (41/10000) = Real.exp (405/100000) * Real.exp (5/100000) := by
    rw [← Real.exp_add]; norm_num
  have e1 : 1 + 5/100000 ≤ Real.exp (5/100000) := by linarith [Real.add_one_le_exp (5/100000 : ℝ)]
  have e2 : 1 ≤ Real.exp (405/100000) := Real.one_le_exp (by norm_num)
  have hD : qD * (1 - 1/10^8) ≤ y * zD := by linarith [a1.1, a1.2]
  constructor
  · have k1 : y * zB^2 ≤ y * (2 * Real.exp (41/10000) * zD) := by
      calc y * zB^2 ≤ qB + δ := by linarith [a2.1]
        _ ≤ 2 * Real.exp (405/100000) * qD + qD / 10^8 := by linarith
        _ ≤ 2 * Real.exp (405/100000) * ((1 + 1/10^8) * qD) := by nlinarith
        _ ≤ 2 * Real.exp (405/100000) * ((1 + 5/100000) * (qD * (1 - 1/10^8))) := by
            apply mul_le_mul_of_nonneg_left _ (by positivity)
            nlinarith
        _ ≤ 2 * Real.exp (405/100000) * (Real.exp (5/100000) * (y * zD)) := by
            apply mul_le_mul_of_nonneg_left _ (by positivity)
            exact mul_le_mul e1 hD (by nlinarith) (Real.exp_pos _).le
        _ = y * (2 * Real.exp (41/10000) * zD) := by rw [e0]; ring
    exact le_of_mul_le_mul_left k1 hy
  · have k1 : y * zb^2 ≤ y * (zB / 1000)^2 := by
      calc y * zb^2 ≤ qb + δ := by linarith [a3.1]
        _ ≤ (1/10^6) * (qD * (1 - 1/10^8)) := by nlinarith
        _ ≤ (1/10^6) * (y * zD) := by linarith
        _ ≤ (1/10^6) * (y * zB^2) := by
            have := mul_le_mul_of_nonneg_left hm hy.le
            linarith
        _ = y * (zB / 1000)^2 := by ring
    exact le_of_sq_le_sq_nonneg (le_of_mul_le_mul_left k1 hy) (by positivity)
where
  le_of_sq_le_sq_nonneg {u v : ℝ} (h : u^2 ≤ v^2) (hv : 0 ≤ v) : u ≤ v := abs_le_of_sq_le_sq' h hv |>.2

/-! ### The boxes -/

/-- The sides (x, y, l, l). -/
def box (x y l : ℕ) : Fin 4 → ℕ := ![x, y, l, l]

instance box_ne (x y l : ℕ) [NeZero x] [NeZero y] [NeZero l] (i : Fin 4) : NeZero (box x y l i) := by
  fin_cases i
  · exact ‹NeZero x›
  · exact ‹NeZero y›
  · exact ‹NeZero l›
  · exact ‹NeZero l›

theorem Z_congr {L L' : Fin 4 → ℕ} [∀ i, NeZero (L i)] [∀ i, NeZero (L' i)] (h : L = L') (b : Bool) (β : ℝ) :
    Z L b β = Z L' b β := by
  subst h; rfl

theorem LL_D (n : Side) : LL n kD = box (6 * n.val) (6 * n.val) n.val := by
  funext i; fin_cases i <;> simp [LL, kD, box]
theorem LL_B (n : Side) : LL n kB = box (3 * n.val) (6 * n.val) n.val := by
  funext i; fin_cases i <;> simp [LL, kB, box]

/-- What Section 6 has to give for the coarsest lattice. -/
structure Coarse (A : History sheetGroup) (N p : ℕ) : Prop where
  B_le : P comp A N p 0 {hh hB} ≤ 2 * Real.exp (405/100000) * P comp A N p 0 {hh hD}
  b_le : P comp A N p 0 {hh hb} ≤ P comp A N p 0 {hh hD} / 10^8
  error : 14 * ((A.S.period p).val : ℝ)^4 * Real.exp (-(A.levels.clock.bar / 2)) ≤ P comp A N p 0 {hh hD} / 10^8

/-- The estimates for the coarsest lattice give the estimates for the boxes on the finest lattice, for every depth. -/
theorem finest : ∃ B : ℝ, ∀ A : History sheetGroup, A.Selected → A.levels.clock.kernel.penalty = 3 →
    A.levels.clock.kernel.frame_cut ≤ 1/5 → A.levels.clock.kernel.predictor_cut ≤ 1 → B ≤ A.levels.clock.bar →
    ∀ N p : ℕ, Coarse A N p → ∀ (l : ℕ) [NeZero l], l = (A.S.side N p).val →
      Z (box (6*l) (6*l) l) false (A.β N p N / 36) ≤ Z (box (3*l) (6*l) l) false (A.β N p N / 36)^2 →
      Z (box (3*l) (6*l) l) false (A.β N p N / 36)^2 ≤
          2 * Real.exp (41/10000) * Z (box (6*l) (6*l) l) false (A.β N p N / 36) ∧
        Z (box (3*l) (6*l) l) true (A.β N p N / 36) ≤ Z (box (3*l) (6*l) l) false (A.β N p N / 36) / 1000 := by
  obtain ⟨B, keep⟩ := sectors_keep (π := comp) comp_price slope_ge
  refine ⟨B, fun A hA k1 k2 k3 k4 N p hc l _ hl hm => ?_⟩
  subst hl
  have h := keep A hA k1 k2 k3 k4 N p
  set β := A.β N p N with hβ
  set n := A.S.side N p with hn
  have hW : 0 < partition sheetGroup n β := partition_pos _
  have e : ∀ H, P comp A N p N H = (∫ U in Good comp n H, bare β U ∂prior sheetGroup n) / partition sheetGroup n β := by
    intro H
    unfold P
    rw [(hA.starts N p).2]
  have eD : P comp A N p N {hh hD} = KK n / partition sheetGroup n β * Z (box (6*n.val) (6*n.val) n.val) false (β/36) := by
    rw [e, prop4_D, Z_congr (LL_D n)]; ring
  have eB : P comp A N p N {hh hB} = KK n / partition sheetGroup n β * Z (box (3*n.val) (6*n.val) n.val) false (β/36)^2 := by
    rw [e, prop4_B, Z_congr (LL_B n)]; ring
  have eb : P comp A N p N {hh hb} = KK n / partition sheetGroup n β * Z (box (3*n.val) (6*n.val) n.val) true (β/36)^2 := by
    rw [e, prop4_b, Z_congr (LL_B n)]; ring
  have h1 := h {hh hD}
  have h2 := h {hh hB}
  have h3 := h {hh hb}
  rw [eD] at h1; rw [eB] at h2; rw [eb] at h3
  exact ratio_step (div_pos KK_pos hW) (YMR110x.Z_pos _ _).le h1 h2 h3 hc.B_le hc.b_le hc.error hm
end YM.Sheets
#print axioms YM.Sheets.lemma5
#print axioms YM.Sheets.finest
