import ClusterPage
/-!
# YM-R110x: checks of the page `ClusterPage.lean`

* `state_one`: the expectation of the constant 1 is 1.
* `state_den`: the denominator of `state` is twice `Abox l 1 β x y`.
* `slice_onlyOn`: a function of one link of the time slice 0 that is not changed by the center symmetry depends only on the
  window with `w = 0`.
* `theorem2_of`: `Theorem1` and `GapClusters` give `Theorem2`.  So `GapClusters` is all that is left to prove.
* `theorem1_of_theorem2`: `Theorem2` contains `Theorem1`.
-/
set_option autoImplicit false
noncomputable section
namespace OnePage
open MeasureTheory Filter Topology

theorem Z_pos' (L : Fin 4 → ℕ) [∀ i, NeZero (L i)] (b : Bool) (β : ℝ) : 0 < Z L b β := YMR110x.Z_pos (L := L) b β

theorem state_one (l : ℕ) (β : ℝ) (x y : ℕ) (hx : x ≠ 0) (hy : y ≠ 0) (hl : l ≠ 0) :
    state l β x y (fun _ => 1) = 1 := by
  haveI : NeZero x := ⟨hx⟩
  haveI : NeZero y := ⟨hy⟩
  haveI : NeZero l := ⟨hl⟩
  unfold state
  rw [dif_pos ⟨hx, hy, hl⟩]
  simp only [one_mul]
  have h1 := Z_pos' (bx x y l) false β
  have h2 := Z_pos' (bx x y l) true β
  have h3 : 0 < Z (bx x y l) false β + Z (bx x y l) true β := by linarith
  change (Z (bx x y l) false β + Z (bx x y l) true β) / (Z (bx x y l) false β + Z (bx x y l) true β) = 1
  exact div_self h3.ne'

theorem state_den (l : ℕ) (β : ℝ) (x y : ℕ) [hx : NeZero x] [hy : NeZero y] [hl : NeZero l] :
    Z (bx x y l) false β + Z (bx x y l) true β = 2 * Abox l 1 β x y := by
  unfold Abox
  rw [dif_pos ⟨hx.out, hy.out, hl.out⟩]
  ring

theorem slice_onlyOn {y l : ℕ} (f : SU2 → ℝ) (s : Place y l) (i : Fin 4) (hi : i ≠ 0) (hs : ¬ (i = 1 ∧ s 0 = -1)) :
    OnlyOn (fun U : StripField y l => f (U ((0, s), i))) (window y l 0) := by
  intro U U' h
  have hm : (((0 : ℤ), s), i) ∈ window y l 0 := by
    refine ⟨le_rfl, ?_, hs⟩
    rw [if_neg hi]; rfl
  change f (U ((0, s), i)) = f (U' ((0, s), i))
  rw [h _ hm]

theorem theorem1_of_theorem2 (h : Theorem2) : Theorem1 := by
  obtain ⟨C, q, H⟩ := h
  refine ⟨C, q, fun β₀ => ?_⟩
  obtain ⟨b, P, d, β, h1, h2, h3, h4, h5, h6, h7, h8, h9⟩ := H β₀
  exact ⟨b, P, d, β, h1, h2, h3, h4, h5, h6, h7, h8, fun N ε hε y hy => (h9 N y hy).1 ε hε⟩

theorem theorem2_of (h : Theorem1) (hg : GapClusters) : Theorem2 := by
  obtain ⟨C, q, H⟩ := h
  refine ⟨C, q, fun β₀ => ?_⟩
  obtain ⟨b, P, d, β, h1, h2, h3, h4, h5, h6, h7, h8, h9⟩ := H (max β₀ 0)
  have hb : 0 ≤ b := (le_max_right _ _).trans h1
  have hP : P ≠ 0 := by
    rintro rfl
    have : (0 : ℝ) < 100 * (Real.log b ^ 2 + 1) := by positivity
    simp only [Nat.cast_zero] at h2
    linarith
  have hd : ∀ N, d N ≠ 0 := fun N => (Nat.lt_of_lt_of_le (pow_pos (by norm_num : 0 < 3) N) (h5 N)).ne'
  refine ⟨b, P, d, β, (le_max_left _ _).trans h1, h2, h3, h4, h5, h6, h7, h8, fun N y hy => ⟨fun ε hε => h9 N ε hε y hy, ?_⟩⟩
  have hl : P * d N ≠ 0 := Nat.mul_ne_zero hP (hd N)
  have hlpos : (0 : ℝ) < ((P * d N : ℕ) : ℝ) := Nat.cast_pos.2 (Nat.pos_of_ne_zero hl)
  have hy0 : y ≠ 0 := by
    have := Nat.pos_of_ne_zero hl
    omega
  have hβ : 0 ≤ β N := by
    have h10 : (1 : ℝ) ≤ (d N : ℝ) := Nat.one_le_cast.2 (Nat.pos_of_ne_zero (hd N))
    have h11 := Real.log_nonneg h10
    have h12 := h7 N
    have h13 : 0 ≤ (b + 13 * Real.log (d N)) / 36 := by positivity
    linarith
  refine hg (P * d N) y (β N) _ hl hy0 hβ (Real.exp_pos _).le ?_ ((h9 N 1 (Or.inl rfl) y hy).2)
  have h14 : (0 : ℝ) < 13 / 10 / ((P * d N : ℕ) : ℝ) := by positivity
  have h15 : -(13 / 10) / ((P * d N : ℕ) : ℝ) < 0 := by rw [neg_div]; linarith
  calc Real.exp (-(13 / 10) / ((P * d N : ℕ) : ℝ)) < Real.exp 0 := Real.exp_lt_exp.2 h15
    _ = 1 := Real.exp_zero

end OnePage
#print axioms OnePage.state_one
#print axioms OnePage.slice_onlyOn
#print axioms OnePage.theorem1_of_theorem2
#print axioms OnePage.theorem2_of
