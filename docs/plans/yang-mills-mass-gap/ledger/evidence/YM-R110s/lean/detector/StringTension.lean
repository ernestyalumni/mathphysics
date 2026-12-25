import WindowHyp
import LevelChoice
/-!
# YM-R110sd: the string tension on the small twisted torus, without an open hypothesis

* **`window_holds`**: the hypothesis `YM.Bridge.HypothesisWindow m₀ m₁ C'` of YM-R110yb holds for all `m₀`, `m₁` with `C' = 20 Pv ^ 2`.
* **`string_tension_holds : OnePage.TheoremStringTension`** (the statement is on the page `TensionPage.lean` of YM-R110yb).

`Pv = 64 CV 8 + 1` is an absolute constant, about `4 * 10 ^ 41`.  The proof uses rectangles of `m₀ × m₁` cells of the small torus with
`m₀ m₁ > 80 Pv ^ 2`, about `10 ^ 85`; so the constants in the statement are finite, but of no practical size.

What the statement does not say is written on the page `TensionPage.lean`: the two short directions stay a torus with a twist, and nothing is
said about `ℝ⁴`.
-/
set_option autoImplicit false
set_option maxHeartbeats 800000
noncomputable section
namespace YMR110sd
open YM YM.RG YM.Lattice YM.Wilson YM.Pairs MeasureTheory Set Function Filter
open YM.PhysicalNext.Repeat.Legato (short_history_loud small_kernel LoudClause)
open YM.Rare (level_choice LevelAt)
open YM.Pairs (First)

/-- **The open hypothesis of YM-R110yb holds.** -/
theorem window_holds (m₀ m₁ : ℕ) [NeZero m₀] [NeZero m₁] : YM.Bridge.HypothesisWindow m₀ m₁ (20 * Pv ^ 2) := by
  obtain ⟨K, k1, k2, k3, k4⟩ := small_kernel (pairGroup (ZMod m₀ × ZMod m₁)) 3 (by norm_num)
  obtain ⟨stage, first, θ, factor, Cq, q, g, -, hg, H⟩ :=
    short_history_loud (G := pairGroup (ZMod m₀ × ZMod m₁)) YM.Pairs.pairGroup_simple k4 (fun x => 2 * Real.log x)
  obtain ⟨B, β₁, B0, hlev⟩ := level_choice (pairGroup (ZMod m₀ × ZMod m₁)) (Gauge.slopeConstant_pos YM.Pairs.pairGroup_simple).le
    (stage first).clip (stage first).width (stage first).paths (θ first) Cq q first (factor first) Pv_one
  have par : ∀ (A : History (pairGroup (ZMod m₀ × ZMod m₁))) (m : ℕ), A.levels.clock.stage = stage → A.levels.clock.J m = first →
      A.levels.params m = stage first := by
    intro A m e1 e2
    change A.levels.clock.stage (A.levels.clock.J m) = _
    rw [e1, e2]
  obtain ⟨A₀, hA₀, -, a1, a2, -, a3, -, -, -, -, -, -⟩ := H 0
  have c0 := History.clauses_of_selected hA₀ 0
  have ht := c0.tail
  have hx := c0.exponent
  rw [par A₀ 0 a1 a2] at ht
  rw [a2, a3] at hx
  refine ⟨(stage first).clip, (stage first).width, (stage first).paths, θ first, Cq, q, first, (factor first).val, (stage first).width_pos,
    (stage first).paths_pos, hx.2, ht.1, fun δ k β₀ hδ => ?_⟩
  obtain ⟨β₂, hβ₂⟩ := window_history (C := ZMod m₀ × ZMod m₁) (stage first).clip Cq first q k (stage first).width_pos
    (stage first).paths_pos B0 hδ hg
  obtain ⟨A, hA, e0, e1, e2, -, e3, e4, hb, -, hP, hs, hL⟩ := H (max β₀ (max β₁ β₂))
  have F : First A (stage first).clip (stage first).width (stage first).paths (θ first) Cq q 0 :=
    ⟨hA, by rw [e0]; exact k1, by rw [e0]; exact k2, by rw [e0]; exact k3, by rw [par A 0 e1 e2], by rw [par A 0 e1 e2],
      by rw [par A 0 e1 e2], by rw [e2, e3], hP⟩
  have hb0 : β₀ ≤ A.levels.clock.bar := (le_max_left _ _).trans hb
  have hb1 : β₁ ≤ A.levels.clock.bar := ((le_max_left _ _).trans (le_max_right _ _)).trans hb
  have hb2 : β₂ ≤ A.levels.clock.bar := ((le_max_right _ _).trans (le_max_right _ _)).trans hb
  obtain ⟨m, hm⟩ := hlev A F e2 (by rw [e4]) hs hb1
  refine ⟨A, m, F, hb0, hm.stage.trans e2.symm, e2.le, fun j hj => (by rw [hm.blocks j (by omega)]), hm.side_low, hm.side_high, fun N hN => ?_⟩
  have h := hβ₂ A m hA hL hb2 hm.stage_succ hm.stage (by rw [par A m e1 hm.stage]) (by rw [par A m e1 hm.stage])
    (by rw [par A m e1 hm.stage]) hP hm.low hm.high hm.side_four N hN
  have hκ : ((Fintype.card (ZMod m₀ × ZMod m₁) : ℕ) : ℝ) = (m₀:ℝ) * m₁ := by
    rw [Fintype.card_prod, ZMod.card, ZMod.card]; push_cast; rfl
  rw [hκ] at h
  exact h

/-- **The string tension of SU(2) on `R² ×` (a small twisted torus) is positive, uniformly in the lattice spacing**, in units of the side of
the small torus. -/
theorem string_tension_holds : OnePage.TheoremStringTension := by
  obtain ⟨q, hq⟩ := exists_nat_gt (2 * Pv)
  have P1 := Pv_one
  have q2 : (1:ℝ) ≤ q := by linarith
  have q1 : 1 ≤ q := by exact_mod_cast q2
  haveI : NeZero q := ⟨by omega⟩
  haveI : NeZero (6 * q) := ⟨by omega⟩
  refine YM.Bridge.string_tension (m₀ := 6 * q) (m₁ := 6 * q) (q₀ := q) (q₁ := q) rfl rfl (C' := 20 * Pv ^ 2) (by positivity) ?_
    (window_holds _ _)
  push_cast
  have h1 : (2 * Pv) ^ 2 < (q:ℝ) ^ 2 := pow_lt_pow_left₀ hq (by linarith) two_ne_zero
  linarith [h1, sq_nonneg Pv]
end YMR110sd
#print axioms YMR110sd.window_holds
#print axioms YMR110sd.string_tension_holds
