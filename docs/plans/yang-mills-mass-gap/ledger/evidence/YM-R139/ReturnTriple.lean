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

/-- Two one-sided bounds at a common pulse. Its width counts elementary
time units, with M steps per unit. Matching to a fixed physical word is
a separate hypothesis, including any interpretation of this time scale. -/
def Window (H : Gauge) (β : ℝ) (n M P L j a k₀ k₁ k₂ : ℕ) (J x y ε : ℝ) : Prop :=
  ∃ A : Pulse H n,
    pair β a L M j A - pair β a L M (j+1) A < x + ε ∧
    y - ε < pair β a L M (j+1) A - pair β a L M (j+2) A ∧
    fourth β a k₀ L M P j A < J ∧
    fourth β a k₁ L M P (j+1) A < J ∧
    fourth β a k₂ L M P (j+2) A < J

/-- One convenient sufficient hypothesis. No accuracy-independent fourth
bound is assumed. The three reflected tours need not use the same offset. -/
def BoundedTriple (F : Filter Γ) (H : Gauge) (β : Γ → ℝ) (n M P : Γ → ℕ)
    (L j : ℕ) (x y : ℝ) : Prop :=
  ∀ ε : ℝ, 0 < ε → ∃ a k₀ k₁ k₂ : ℕ, a < k₀ ∧ a < k₁ ∧ a < k₂ ∧
    ∃ J : ℝ, 0 < J ∧ ∀ᶠ r in F,
      Window H (β r) (n r) (M r) (P r) L j a k₀ k₁ k₂ J x y ε

/-- Only the product of the tail bound and the fourth bound is charged.
All slab choices may now depend on the regulator as well as the accuracy. -/
def Triple (F : Filter Γ) (H : Gauge) (β : Γ → ℝ) (n M P : Γ → ℕ)
    (L j : ℕ) (x y : ℝ) : Prop :=
  ∀ ε : ℝ, 0 < ε → ∀ᶠ r in F,
    ∃ (a k₀ k₁ k₂ : ℕ) (J : ℝ), 0 < J ∧
      9 * ((99/100:ℝ) ^ ((n r : ℝ) / ((L*M r : ℕ) : ℝ))) ^ 2 /16 ≤ ε^2/J ∧
      Fits a k₀ (j*L) (M r) (P r) (n r) ∧
      Fits a k₁ ((j+1)*L) (M r) (P r) (n r) ∧
      Fits a k₂ ((j+2)*L) (M r) (P r) (n r) ∧
      Window H (β r) (n r) (M r) (P r) L j a k₀ k₁ k₂ J x y ε

theorem triple_of_bounded (hL : 0 < L) (hM : Tendsto M F atTop) (hP : Tendsto P F atTop)
    (period : ∀ᶠ r in F, 2*n r = P r*M r)
    (data : BoundedTriple F H β n M P L j x y) : Triple F H β n M P L j x y := by
  intro ε hp
  obtain ⟨a,k₀,k₁,k₂,b₀,b₁,b₂,J,hJ,obs⟩ := data ε hp
  have scale : SeparatedScales F (fun r => L*M r) n :=
    separated_returning hL hM hP (Eventually.of_forall fun _ => rfl) period
  have decay := vanishing_tail (q := 99/100) (by norm_num) (by norm_num) scale
  filter_upwards [decay.eventually (gt_mem_nhds (show 0 < ε^2/J by positivity)),
    fits_eventually (L := j*L) b₀ hM hP period,
    fits_eventually (L := (j+1)*L) b₁ hM hP period,
    fits_eventually (L := (j+2)*L) b₂ hM hP period, obs] with r t f₀ f₁ f₂ o
  exact ⟨a,k₀,k₁,k₂,J,hJ,t.le,f₀,f₁,f₂,o⟩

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
  by_contra! bad
  let ε := (y-(99/100:ℝ)^2*x)/8
  have hp : 0 < ε := div_pos (sub_pos.mpr bad) (by norm_num)
  have scale : SeparatedScales F (fun r => L*M r) n :=
    separated_returning hL hM hP (Eventually.of_forall fun _ => rfl) period
  obtain ⟨r, ⟨hb,sc⟩, ⟨hm,hn⟩, ⟨a,k₀,k₁,k₂,J,hJ,tail,h₀,h₁,h₂,
    ⟨A,first,second,f₀,f₁,f₂⟩⟩⟩ :=
    ((seed_of_raw scale.1 seed).and_eventually
      ((eventual_room scale 512).and (data ε hp))).exists
  have margin := YMR134.wilson_graph_margin_wide H hb hm hn
    (by norm_num) (by norm_num) sc
  rw [show (1699/100:ℝ)*(99/1699) = 99/100 by norm_num] at margin
  have bound := haar_step A h₀ h₁ h₂ margin tail hp hJ f₀ f₁ f₂
  unfold ε at first second bound
  linarith only [bad, first, second, bound]

#print axioms triple_of_bounded
#print axioms return_margin
#print axioms return_step
end YMR139
end
