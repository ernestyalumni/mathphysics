import InfiniteDecay
import GapAll
import CoarseAll
import SheetCasimir
import Clauses
/-!
# YM-R110x: the small-torus theorem on the infinite plane

* `finest_box`: the estimates on the finest lattice (`Ratios.finest`, `GapAll.strip_cost`) in the form `OneBox`.
* `theorem1box : CoarseAll → HypothesisS sheetGroup → OnePage.Theorem1box`: the small-torus theorem in the form of one
  inequality between partition functions for every lattice.  The proof is the one of `Main.theorem1`; only the last clause
  differs.
* `theorem1_of_box : Theorem1box → Theorem1`.
* **`theorem3slice_of : Theorem1box → Theorem3slice`** and `theorem3_of : Theorem1box → GapClusters → Theorem3`.

So `Theorem3slice` has the same hypotheses as `Theorem1`.
-/
set_option autoImplicit false
noncomputable section
namespace YM.Sheets
open MeasureTheory Set Lattice Wilson Sectors RG Filter Topology
open YMR110x (Z bx Abox Strip Z_pos)

/-- The strip and the cost give the inequality `OneBox`. -/
theorem onebox_of_strip {l : ℕ} (hl : 1 ≤ l) {ε β : ℝ} (hS : Strip (Abox l ε β))
    (hk : YMR110x.cost (Abox l ε β) (3*l) (6*l) ≤ 84/10000) : 0 < Abox l ε β (3*l) (6*l) ∧
      Abox l ε β (3*l) (6*l) ^ 2 ≤ Real.exp (84/10000) * Abox l ε β (6*l) (6*l) := by
  obtain ⟨ι, lam, top, hr⟩ := hS.spec (6*l) (by omega)
  have hpos : ∀ x, 2 ≤ x → 0 < Abox l ε β x (6*l) := fun x hx => by
    rw [hr.2 x hx, YMR110x.tr_eq hr.1 hx]
    exact mul_pos (pow_pos hr.1.top_pos x) (by linarith [YMR110x.exc_nonneg hr.1 x])
  have h1 := hpos (3*l) (by omega)
  have h2 := hpos (6*l) (by omega)
  refine ⟨h1, ?_⟩
  unfold YMR110x.cost at hk
  rw [show 2*(3*l) = 6*l by ring] at hk
  have h3 : Real.log (Abox l ε β (3*l) (6*l) ^ 2) ≤ Real.log (Real.exp (84/10000) * Abox l ε β (6*l) (6*l)) := by
    rw [Real.log_mul (Real.exp_pos _).ne' h2.ne', Real.log_exp, Real.log_pow]
    push_cast; linarith
  exact (Real.log_le_log_iff (pow_pos h1 2) (mul_pos (Real.exp_pos _) h2)).1 h3

/-- The inequality `OneBox` on the finest lattice of every history with a large bar. -/
theorem finest_box : ∃ B : ℝ, ∀ A : History sheetGroup, A.Selected → A.levels.clock.kernel.penalty = 3 →
    A.levels.clock.kernel.frame_cut ≤ 1/5 → A.levels.clock.kernel.predictor_cut ≤ 1 → B ≤ A.levels.clock.bar →
    ∀ N p : ℕ, Coarse A N p → ∀ (l : ℕ), l = (A.S.side N p).val → OnePage.OneBox l (A.β N p N / 36) := by
  obtain ⟨B, h⟩ := finest
  refine ⟨B, fun A hA k1 k2 k3 k4 N p hc l hl => ?_⟩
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
  intro ε hε
  obtain ⟨hS, hk⟩ := strip_cost hβ l h1 h2 hε
  exact onebox_of_strip hl1 hS hk

/-- The small-torus theorem in the form of one inequality on one box, from the estimates on the coarsest lattice and the
existence of the histories.  (Proof of `Main.theorem1` with another last clause.) -/
theorem theorem1box (hL : CoarseAll) (hS : HypothesisS sheetGroup) : OnePage.Theorem1box := by
  obtain ⟨K, k1, k2, k3, stage, first, θ, factor, C, q, -, H⟩ := hS
  have par : ∀ A : History sheetGroup, A.levels.clock.stage = stage → A.levels.clock.J 0 = first →
      A.levels.params 0 = stage first := by
    intro A e1 e2
    change A.levels.clock.stage (A.levels.clock.J 0) = _
    rw [e1, e2]
  -- the constants of the first stage
  obtain ⟨A₀, hA₀, -, a1, a2, -, a3, -, -, -, -⟩ := H 0
  have c0 := History.clauses_of_selected hA₀ 0
  have ht := c0.tail
  have hx := c0.exponent
  rw [par A₀ a1 a2] at ht
  rw [a2, a3] at hx
  obtain ⟨β₁, hβ₁⟩ := hL (stage first).clip (stage first).width (stage first).paths (θ first) C q
    (stage first).width_pos (stage first).paths_pos hx.1 hx.2 ht.1
  obtain ⟨B, hB⟩ := finest_box
  refine ⟨C, q, fun β₀ => ?_⟩
  obtain ⟨A, hA, e0, e1, e2, -, e3, -, hb, -, hP⟩ := H (max β₀ (max β₁ B))
  have cl := History.clauses_of_selected hA 0
  have hb0 : β₀ ≤ A.levels.clock.bar := (le_max_left _ _).trans hb
  have hb1 : β₁ ≤ A.levels.clock.bar := ((le_max_left _ _).trans (le_max_right _ _)).trans hb
  have hbB : B ≤ A.levels.clock.bar := ((le_max_right _ _).trans (le_max_right _ _)).trans hb
  have hco : ∀ N, Coarse A N 0 := fun N =>
    hβ₁ A hA (by rw [par A e1 e2]) (by rw [par A e1 e2]) (by rw [par A e1 e2]) (by rw [e2, e3]) hb1 0 hP N
  refine ⟨A.levels.clock.bar, (A.S.period 0).val, fun N => (A.S.denominator N).val, fun N => A.β N 0 N / 36,
    hb0, cl.period_large, hP, cl.den_zero, ?_, ?_, ?_, ?_, ?_⟩
  · intro N
    have h := den_ge A.S N
    exact_mod_cast h
  · change A.β 0 0 0 / 36 = A.levels.clock.bar / 36
    rw [cl.coarsest 0]
  · intro N
    have h1 := coupling_lower hA (N := N) (p := 0) (m := N) le_rfl
    have h2 := slope_13
    have h3 : 0 ≤ Real.log ((A.S.denominator N).val : ℝ) :=
      Real.log_nonneg (Nat.one_le_cast.2 (A.S.denominator N).pos)
    have h4 : A.levels.clock.bar + 13 * Real.log ((A.S.denominator N).val : ℝ) ≤ A.β N 0 N := by
      nlinarith [mul_nonneg (sub_nonneg.2 h2) h3]
    change (A.levels.clock.bar + 13 * Real.log ((A.S.denominator N).val : ℝ)) / 36 ≤ A.β N 0 N / 36
    linarith
  · have h := cl.asymptotic.div_const 36
    rw [slope_copy] at h
    refine h.congr fun N => ?_
    change A.β N 0 N / Real.log ((A.S.denominator N).val : ℝ) / 36 =
      A.β N 0 N / 36 / Real.log ((A.S.denominator N).val : ℝ)
    ring
  · intro N
    have hside : (A.S.period 0).val * (A.S.denominator N).val = (A.S.side N 0).val := (cl.side_eq N).symm
    exact hB A hA (by rw [e0]; exact k1) (by rw [e0]; exact k2) (by rw [e0]; exact k3) hbB N 0 (hco N) _ hside

end YM.Sheets

namespace OnePage
open MeasureTheory Filter Topology

/-- What all lattices of the theorem have: positive sides and a coupling that is not negative. -/
theorem lattice_ok {b : ℝ} {P : ℕ} {d : ℕ → ℕ} {β : ℕ → ℝ} (hb : 0 ≤ b) (h2 : 100 * (Real.log b ^ 2 + 1) ≤ (P : ℝ))
    (h5 : ∀ N, 3 ^ N ≤ d N) (h7 : ∀ N, (b + 13 * Real.log (d N)) / 36 ≤ β N) (N : ℕ) : P * d N ≠ 0 ∧ 0 ≤ β N := by
  have hP : P ≠ 0 := by
    rintro rfl
    have : (0 : ℝ) < 100 * (Real.log b ^ 2 + 1) := by positivity
    simp only [Nat.cast_zero] at h2
    linarith
  have hd : d N ≠ 0 := (Nat.lt_of_lt_of_le (pow_pos (by norm_num : 0 < 3) N) (h5 N)).ne'
  refine ⟨Nat.mul_ne_zero hP hd, ?_⟩
  have h10 : (1 : ℝ) ≤ (d N : ℝ) := Nat.one_le_cast.2 (Nat.pos_of_ne_zero hd)
  have h11 := Real.log_nonneg h10
  have h12 := h7 N
  have h13 : 0 ≤ (b + 13 * Real.log (d N)) / 36 := by positivity
  linarith

theorem theorem1_of_box (h : Theorem1box) : Theorem1 := by
  obtain ⟨C, q, H⟩ := h
  refine ⟨C, q, fun β₀ => ?_⟩
  obtain ⟨b, P, d, β, h1, h2, h3, h4, h5, h6, h7, h8, h9⟩ := H (max β₀ 0)
  have hb : 0 ≤ b := (le_max_right _ _).trans h1
  refine ⟨b, P, d, β, (le_max_left _ _).trans h1, h2, h3, h4, h5, h6, h7, h8, fun N ε hε y hy => ?_⟩
  obtain ⟨hl, hβ⟩ := lattice_ok hb h2 h5 h7 N
  obtain ⟨hS, -⟩ := strip_of_box hl hβ (h9 N) hε
  refine ⟨?_, fun ι lam top hr j hj => gap_of_box hl hβ (h9 N) hε hy hr hj⟩
  obtain ⟨ι, lam, top, hr⟩ := hS.spec y (by omega)
  exact ⟨ι, lam, top, (reads_iff _ _ _ _).2 hr⟩

/-- **The small-torus theorem on the infinite plane, with the decay for the functions of one slice.** -/
theorem theorem3slice_of (h : Theorem1box) : Theorem3slice := by
  obtain ⟨C, q, H⟩ := h
  refine ⟨C, q, fun β₀ => ?_⟩
  obtain ⟨b, P, d, β, h1, h2, h3, h4, h5, h6, h7, h8, h9⟩ := H (max β₀ 0)
  have hb : 0 ≤ b := (le_max_right _ _).trans h1
  refine ⟨b, P, d, β, (le_max_left _ _).trans h1, h2, h3, h4, h5, h6, h7, h8, fun N => ?_⟩
  obtain ⟨hl, hβ⟩ := lattice_ok hb h2 h5 h7 N
  exact box_plane_slice (P * d N) (β N) hl hβ (h9 N)

/-- **The small-torus theorem on the infinite plane**, if `GapClusters` holds. -/
theorem theorem3_of (h : Theorem1box) (hG : GapClusters) : Theorem3 := by
  obtain ⟨C, q, H⟩ := h
  refine ⟨C, q, fun β₀ => ?_⟩
  obtain ⟨b, P, d, β, h1, h2, h3, h4, h5, h6, h7, h8, h9⟩ := H (max β₀ 0)
  have hb : 0 ≤ b := (le_max_right _ _).trans h1
  refine ⟨b, P, d, β, (le_max_left _ _).trans h1, h2, h3, h4, h5, h6, h7, h8, fun N => ?_⟩
  obtain ⟨hl, hβ⟩ := lattice_ok hb h2 h5 h7 N
  exact box_plane_of hG (P * d N) (β N) hl hβ (h9 N)

end OnePage
#print axioms YM.Sheets.finest_box
#print axioms YM.Sheets.theorem1box
#print axioms OnePage.theorem1_of_box
#print axioms OnePage.theorem3slice_of
#print axioms OnePage.theorem3_of
