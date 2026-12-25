import Mathlib
/-!
# YM-R110s: the induction behind the bound (M), without any field theory

Level `i` has a set `X i` of pairs.  A pair `x`, a coupling `β` and a vacuum energy `s` give a density with integral `T i x β s`.
One step of the flow takes level `i+1` to level `i`:

  `(x, β, s) ↦ (course i x β, β + surge i x β, rate i x β s)`,

and does not change the integral.  `x₀, β₀, s₀` is a reference trajectory.  If at every level the vacuum energies of the two
trajectories differ by at most `D i` (per volume `V i`), and at level `0` the integral is at most
`exp (V₀ (s - s₀) + err) Z`, then at every level `i`

  `T i x β s ≤ exp (V_i (s - s₀ i) + err + ∑ j < i, D j) Z`.
-/
set_option autoImplicit false
noncomputable section
namespace YM.Sectors.Descent
open Finset

theorem descend {m : ℕ} {X : ℕ → Type*} (good : ∀ i, X i → Prop) (T : ∀ i, X i → ℝ → ℝ → ℝ)
    (course : ∀ i, i < m → X (i+1) → ℝ → X i) (surge : ∀ i, i < m → X (i+1) → ℝ → ℝ)
    (rate : ∀ i, i < m → X (i+1) → ℝ → ℝ → ℝ) (V β₀ s₀ δ D : ℕ → ℝ) (Z err : ℝ)
    (hδ : ∀ i (h : i < m) (x : X (i+1)) (β : ℝ), good (i+1) x → |β - β₀ (i+1)| ≤ δ (i+1) →
      |β + surge i h x β - β₀ i| ≤ δ i)
    (hgood : ∀ i (h : i < m) (x : X (i+1)) (β : ℝ), good (i+1) x → |β - β₀ (i+1)| ≤ δ (i+1) → good i (course i h x β))
    (hT : ∀ i (h : i < m) (x : X (i+1)) (β s : ℝ), good (i+1) x → |β - β₀ (i+1)| ≤ δ (i+1) →
      T (i+1) x β s = T i (course i h x β) (β + surge i h x β) (rate i h x β s))
    (hrate : ∀ i (h : i < m) (x : X (i+1)) (β s : ℝ), good (i+1) x → |β - β₀ (i+1)| ≤ δ (i+1) →
      V i * (rate i h x β s - s₀ i) ≤ V (i+1) * (s - s₀ (i+1)) + D i)
    (hZ : 0 ≤ Z)
    (hbase : ∀ (x : X 0) (β s : ℝ), good 0 x → |β - β₀ 0| ≤ δ 0 → T 0 x β s ≤ Real.exp (V 0 * (s - s₀ 0) + err) * Z) :
    ∀ i, i ≤ m → ∀ (x : X i) (β s : ℝ), good i x → |β - β₀ i| ≤ δ i →
      T i x β s ≤ Real.exp (V i * (s - s₀ i) + err + ∑ j ∈ range i, D j) * Z := by
  intro i
  induction i with
  | zero =>
    intro _ x β s hx hβ
    simpa using hbase x β s hx hβ
  | succ i ih =>
    intro hi x β s hx hβ
    have h1 := ih (by omega) (course i hi x β) (β + surge i hi x β) (rate i hi x β s) (hgood i hi x β hx hβ) (hδ i hi x β hx hβ)
    rw [hT i hi x β s hx hβ]
    refine h1.trans (mul_le_mul_of_nonneg_right (Real.exp_le_exp.2 ?_) hZ)
    have h2 := hrate i hi x β s hx hβ
    rw [sum_range_succ]
    linarith

/-- The room that is left for the couplings at level `i`, if the errors of the levels `i+1, …, m` are still to come. -/
def room (w : ℕ → ℝ) (m i : ℕ) : ℝ := (∑ k ∈ range m, 2 * w (k+1)) - ∑ k ∈ range i, 2 * w (k+1)

theorem room_top (w : ℕ → ℝ) (m : ℕ) : room w m m = 0 := sub_self _

theorem room_succ (w : ℕ → ℝ) (m i : ℕ) : room w m i = room w m (i+1) + 2 * w (i+1) := by
  unfold room; rw [sum_range_succ (n := i)]; ring

theorem room_nonneg {w : ℕ → ℝ} (hw : ∀ k, 0 ≤ w k) {m i : ℕ} (h : i ≤ m) : 0 ≤ room w m i := by
  unfold room
  exact sub_nonneg.2 (sum_le_sum_of_subset_of_nonneg (range_mono h) fun k _ _ => mul_nonneg zero_le_two (hw _))

theorem room_le {w : ℕ → ℝ} (hw : ∀ k, 0 ≤ w k) (m i : ℕ) : room w m i ≤ ∑ k ∈ range m, 2 * w (k+1) := by
  unfold room
  exact sub_le_self _ (sum_nonneg fun k _ => mul_nonneg zero_le_two (hw _))

/-- Two couplings that are moved by almost the same amount. -/
theorem room_step {w : ℕ → ℝ} {m i : ℕ} {β β' σ σ' h : ℝ} (hβ : |β - β'| ≤ room w m (i+1)) (h1 : |σ - h| ≤ w (i+1))
    (h2 : |σ' - h| ≤ w (i+1)) : |β + σ - (β' + σ')| ≤ room w m i := by
  rw [room_succ]
  have a1 := abs_le.1 hβ
  have a2 := abs_le.1 h1
  have a3 := abs_le.1 h2
  rw [abs_le]
  constructor <;> linarith [a1.1, a1.2, a2.1, a2.2, a3.1, a3.2]

end YM.Sectors.Descent
#print axioms YM.Sectors.Descent.descend
#print axioms YM.Sectors.Descent.room_step
