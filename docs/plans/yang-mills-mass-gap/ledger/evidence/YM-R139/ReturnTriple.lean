import HaarTriple

/-! Pass from three matched delays on returning boxes to adjacent differences. -/
set_option autoImplicit false
set_option maxHeartbeats 2200000
noncomputable section
namespace YMR139
open Filter YM YM.GraphWilson YMR134S
open scoped Topology BigOperators Classical

variable {Γ : Type*} {F : Filter Γ} {H : Gauge} {β : Γ → ℝ}
    {n M P : Γ → ℕ} {L j : ℕ} {x y : ℝ}

/-- The same pulse on a fixed box represents the two one-sided comparison values. Width,
reflection distances and fourth-word bound can depend on j. A margin above
a weak fourth-word bound gives the strict bound in this definition. -/
def Triple (F : Filter Γ) (H : Gauge) (β : Γ → ℝ) (n M P : Γ → ℕ)
    (L j : ℕ) (x y : ℝ) : Prop :=
  ∃ a k : ℕ, a < k ∧ ∃ J : ℝ, 0 < J ∧
    ∀ ε : ℝ, 0 < ε → ∀ᶠ r in F, ∃ A : Pulse H (n r),
      pair (β r) a L (M r) j A - pair (β r) a L (M r) (j+1) A < x + ε ∧
      y - ε < pair (β r) a L (M r) (j+1) A - pair (β r) a L (M r) (j+2) A ∧
      fourth (β r) a k L (M r) (P r) j A < J ∧
      fourth (β r) a k L (M r) (P r) (j+1) A < J ∧
      fourth (β r) a k L (M r) (P r) (j+2) A < J

theorem return_margin (hL : 0 < L) (hM : Tendsto M F atTop) (hP : Tendsto P F atTop)
    (period : ∀ᶠ r in F, 2 * n r = P r * M r)
    (seed : RawSeed F H β (fun r => L*M r)) :
    FrequentMargin (graphFamily H β (fun r => L*M r) n) F (99/100) := by
  have scale : SeparatedScales F (fun r => L*M r) n :=
    separated_returning hL hM hP (Eventually.of_forall fun _ => rfl) period
  have h := frequent_wilson_wide (by norm_num) (by norm_num) scale
    (seed_of_raw scale.1 seed)
  rwa [show (1699/100:ℝ) * (99/1699) = 99/100 by norm_num] at h

theorem return_step (hL : 0 < L) (hM : Tendsto M F atTop) (hP : Tendsto P F atTop)
    (period : ∀ᶠ r in F, 2 * n r = P r * M r)
    (seed : RawSeed F H β (fun r => L*M r))
    (data : Triple F H β n M P L j x y) : y ≤ (99/100:ℝ)^2*x := by
  obtain ⟨a,k,hk,J,hJ,trip⟩ := data
  by_contra! bad
  let ε := (y-(99/100:ℝ)^2*x)/8
  have hp : 0 < ε := div_pos (sub_pos.mpr bad) (by norm_num)
  have edge := return_margin hL hM hP period seed (ε^2/J) (by positivity)
  obtain ⟨r, ⟨z,tail,margin⟩, ⟨A,first,second,f₀,f₁,f₂⟩, h₀,h₁,h₂⟩ :=
    (edge.and_eventually ((trip ε hp).and
      ((fits_eventually (L := j*L) hk hM hP period).and
      ((fits_eventually (L := (j+1)*L) hk hM hP period).and
        (fits_eventually (L := (j+2)*L) hk hM hP period))))).exists
  have bound := haar_step A h₀ h₁ h₂ margin tail hp hJ f₀ f₁ f₂
  unfold ε at first second bound
  linarith only [bad, first, second, bound]

#print axioms return_margin
#print axioms return_step
end YMR139
end
