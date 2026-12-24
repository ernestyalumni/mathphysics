import Ratios
import Transfer
/-!
# YM-R110x: the gap in both flux sectors

* `gap_box`: two inequalities between the partition functions of the boxes (3ℓ, 6ℓ) and (6ℓ, 6ℓ) give, for both flux sectors
  and every circle `y ≥ 6ℓ`, the spectrum of the transfer matrix with a gap `≥ 1.3 / ℓ`.
* `finest_gap`: the same on the finest lattice of every selected history of `sheetGroup`, from the estimates `Coarse` on its
  coarsest lattice.  This is Theorem 1 without Section 6 (the coarsest lattice) and without the existence of the histories.
-/
set_option autoImplicit false
noncomputable section
namespace YM.Sheets
open MeasureTheory Set Lattice Wilson Sectors RG
open YMR110x (Z bx Abox Reads Strip Z_pos)

theorem gap_box {β : ℝ} (hβ : 0 ≤ β) (l : ℕ) [NeZero l]
    (h1 : Z (bx (3*l) (6*l) l) false β ^ 2 ≤ 2 * Real.exp (41/10000) * Z (bx (6*l) (6*l) l) false β)
    (h2 : Z (bx (3*l) (6*l) l) true β ≤ Z (bx (3*l) (6*l) l) false β / 1000)
    {ε : ℝ} (hε : ε = 1 ∨ ε = -1) {y : ℕ} (hy : 6*l ≤ y) :
    ∃ (ι : Type) (lam : ι → ℝ) (top : ι), Reads (Abox l ε β) y lam top ∧
      ∀ j, j ≠ top → lam j ≤ Real.exp (-(13/10) / l) * lam top := by
  have hl : 1 ≤ l := Nat.one_le_iff_ne_zero.2 (NeZero.ne l)
  have hx : 2 ≤ 3*l := by omega
  have ha := Z_pos (L := bx (3*l) (6*l) l) false β
  have hb := Z_pos (L := bx (3*l) (6*l) l) true β
  have hε' : -ε = 1 ∨ -ε = -1 := by rcases hε with rfl | rfl <;> norm_num
  have hd := YMR110x.Abox_double hβ hε' (3*l) (6*l) l hx
  have e6 : 2*(3*l) = 6*l := by ring
  rw [e6] at hd
  have eB := YMR110x.Abox_eq l ε β (3*l) (6*l)
  have eB' := YMR110x.Abox_eq l (-ε) β (3*l) (6*l)
  have eD := YMR110x.Abox_eq l ε β (6*l) (6*l)
  have eD' := YMR110x.Abox_eq l (-ε) β (6*l) (6*l)
  set a := Z (bx (3*l) (6*l) l) false β
  set b := Z (bx (3*l) (6*l) l) true β
  set d := Z (bx (6*l) (6*l) l) false β
  set c := Z (bx (6*l) (6*l) l) true β
  have hp : ∀ e : ℝ, (e = 1 ∨ e = -1) → 0 < (a + e * b) / 2 := by
    rintro e (rfl | rfl) <;> linarith
  have hB : 0 < Abox l ε β (3*l) (6*l) := by rw [eB]; exact hp ε hε
  have hB' : 0 < Abox l (-ε) β (3*l) (6*l) := by rw [eB']; exact hp (-ε) hε'
  have h3 : Abox l ε β (3*l) (6*l) ^ 2 ≤ Real.exp (84/10000) * Abox l ε β (6*l) (6*l) := by
    refine lemma5 hB.le hB'.le ?_ ?_ hd
    · rw [eB, eB']
      have h4 : (a + ε * b) / 2 - (a + -ε * b) / 2 = ε * b := by ring
      have h5 : (a + ε * b) / 2 + (a + -ε * b) / 2 = a := by ring
      rw [h4, h5]
      rcases hε with rfl | rfl
      · rw [one_mul, abs_of_pos hb]; exact h2
      · rw [neg_one_mul, abs_neg, abs_of_pos hb]; exact h2
    · rw [eB, eB', eD, eD']
      have h5 : (a + ε * b) / 2 + (a + -ε * b) / 2 = a := by ring
      have h6 : (d + ε * c) / 2 + (d + -ε * c) / 2 = d := by ring
      rw [h5, h6]; exact h1
  have hS : Strip (Abox l ε β) := YMR110x.strip hβ hε l hx (show 2 ≤ 6*l by omega) hB.ne'
  have hD : 0 < Abox l ε β (6*l) (6*l) := by
    by_contra hn
    have h4 := mul_nonpos_of_nonneg_of_nonpos (Real.exp_pos (84/10000)).le (not_lt.1 hn)
    nlinarith [pow_pos hB 2]
  have hk : YMR110x.cost (Abox l ε β) (3*l) (6*l) ≤ 84/10000 := by
    unfold YMR110x.cost
    rw [e6]
    have h4 := Real.log_le_log (pow_pos hB 2) h3
    rw [Real.log_mul (Real.exp_pos _).ne' hD.ne', Real.log_exp, Real.log_pow] at h4
    push_cast at h4
    linarith
  obtain ⟨ι, lam, top, hr⟩ := hS.spec y (by omega)
  exact ⟨ι, lam, top, hr, fun j hj => YMR110x.gap_of_cost hS hl hk hy hr hj⟩

/-- **Theorem 1 without Section 6**: estimates on the coarsest lattice of a selected history give the gap on its finest one. -/
theorem finest_gap : ∃ B : ℝ, ∀ A : History sheetGroup, A.Selected → A.levels.clock.kernel.penalty = 3 →
    A.levels.clock.kernel.frame_cut ≤ 1/5 → A.levels.clock.kernel.predictor_cut ≤ 1 → B ≤ A.levels.clock.bar →
    ∀ N p : ℕ, Coarse A N p → ∀ (l : ℕ), l = (A.S.side N p).val → ∀ ε : ℝ, (ε = 1 ∨ ε = -1) → ∀ y : ℕ, 6*l ≤ y →
      ∃ (ι : Type) (lam : ι → ℝ) (top : ι), Reads (Abox l ε (A.β N p N / 36)) y lam top ∧
        ∀ j, j ≠ top → lam j ≤ Real.exp (-(13/10) / l) * lam top := by
  obtain ⟨B, h⟩ := finest
  refine ⟨B, fun A hA k1 k2 k3 k4 N p hc l hl ε hε y hy => ?_⟩
  haveI : NeZero l := ⟨by rw [hl]; exact (A.S.side N p).ne_zero⟩
  have hβ : 0 ≤ A.β N p N / 36 := by
    have h1 := (hA.represents N p N le_rfl).band.1
    have h2 := A.levels.fits.delayed N
    have h3 : 0 ≤ A.β N p N := by linarith
    positivity
  have hl1 : 1 ≤ l := Nat.one_le_iff_ne_zero.2 (NeZero.ne l)
  have hm : Z (bx (6*l) (6*l) l) false (A.β N p N / 36) ≤ Z (bx (3*l) (6*l) l) false (A.β N p N / 36) ^ 2 := by
    refine le_trans (le_of_eq ?_) (YMR110x.Z_double hβ (3*l) (6*l) l (by omega))
    exact YMR110x.Z_congr (by congr 1; ring) false _
  obtain ⟨h1, h2⟩ := h A hA k1 k2 k3 k4 N p hc l hl hm
  exact gap_box hβ l h1 h2 hε hy
end YM.Sheets
#print axioms YM.Sheets.finest_gap
