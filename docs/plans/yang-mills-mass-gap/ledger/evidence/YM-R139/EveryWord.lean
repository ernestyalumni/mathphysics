import ReturnTriple

/-! Scalar conclusions for every word. The target correlations and their
connection to physical words are data, not constructions in this module. -/
set_option autoImplicit false
set_option maxHeartbeats 1100000
noncomputable section
namespace YMR139
open Filter YM YMR134S
open scoped Topology NNReal

variable {Γ W : Type*} {F : Filter Γ} {H : Gauge} {β : Γ → ℝ}
    {n M P : Γ → ℕ} {L : ℕ}

def Matches (F : Filter Γ) (H : Gauge) (β : Γ → ℝ) (n M P : Γ → ℕ)
    (L : ℕ) (C : W → ℕ → ℝ) : Prop :=
  ∀ w j, Triple F H β n M P L j (C w j - C w (j+1)) (C w (j+1) - C w (j+2))

/-- Raw differences decay with one common rate. The prefactor may depend
on the word and no limiting mean is specified. -/
theorem raw_difference_decay (hL : 0 < L) (hM : Tendsto M F atTop) (hP : Tendsto P F atTop)
    (period : ∀ᶠ r in F, 2 * n r = P r * M r)
    (seed : RawSeed F H β (fun r => L*M r)) {C : W → ℕ → ℝ}
    (data : Matches F H β n M P L C) (w : W) (j : ℕ) :
    C w j - C w (j+1) ≤ (C w 0 - C w 1) * ((99/100:ℝ)^2)^j :=
  iterate_differences (C w) (99/100) (fun i =>
    return_step hL hM hP period seed (data w i)) j

/-- Matches the scalar decay premise with a positive delay step 2L and
any fixed nonnegative offset. It is still necessary to instantiate corr. -/
theorem delayed_decay (hL : 0 < L) (hM : Tendsto M F atTop) (hP : Tendsto P F atTop)
    (period : ∀ᶠ r in F, 2 * n r = P r * M r)
    (seed : RawSeed F H β (fun r => L*M r))
    (corr : W → ℝ≥0 → ℝ) (d : ℝ≥0)
    (data : Matches F H β n M P L
      (fun w j => corr w (d + j • ((L:ℝ≥0) + L)))) :
    ∀ w, ∃ K : ℝ, ∀ j : ℕ,
      corr w (d + j • ((L:ℝ≥0) + L)) -
        corr w (d + j • ((L:ℝ≥0) + L) + ((L:ℝ≥0) + L)) ≤
      K * ((99/100:ℝ)^2)^j := by
  intro w
  let t := (L:ℝ≥0) + L
  refine ⟨corr w d - corr w (d+t), fun j => ?_⟩
  have h := raw_difference_decay hL hM hP period seed data w j
  simpa only [t, zero_smul, add_zero, one_smul, succ_nsmul, ← add_assoc] using h

#print axioms raw_difference_decay
#print axioms delayed_decay
end YMR139
end
