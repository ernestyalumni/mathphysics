import UnitControls

/-!
Use one ultrafilter for all fields and both shifts. A frequent seed
persists as an eventual property on this finer filter. No assertion
of convergence on the initial filter is made.
-/
set_option autoImplicit false
set_option maxHeartbeats 650000
noncomputable section
namespace YMR134B

open Filter Matrix YMR134S
open scoped Topology BigOperators Classical ComplexOrder

variable {Γ : Type*} {F : Filter Γ}

theorem refine_frequent {p : Γ → Prop} (freq : ∃ᶠ r in F, p r) :
    ∃ U : Ultrafilter Γ, (U : Filter Γ) ≤ F ∧ ∀ᶠ r in (U : Filter Γ), p r := by
  have : (F ⊓ principal {r | p r}).NeBot := frequently_iff_neBot.mp freq
  obtain ⟨U,le⟩ := Ultrafilter.exists_le (F ⊓ principal {r | p r})
  exact ⟨U,le.trans inf_le_left,le_principal_iff.mp (le.trans inf_le_right)⟩

theorem bounded_limit (U : Ultrafilter Γ) {v : Γ → ℂ} {c : ℝ}
    (bound : ∀ᶠ r in (U : Filter Γ), ‖v r‖ ≤ c) :
    ∃ z : ℂ, Tendsto v (U : Filter Γ) (𝓝 z) ∧ ‖z‖ ≤ c := by
  have h : (Ultrafilter.map v U : Filter ℂ) ≤ principal (Metric.closedBall 0 c) := by
    rw [Ultrafilter.coe_map, le_principal_iff, mem_map]
    exact bound.mono fun r hr => Metric.mem_closedBall.mpr (by simpa only [dist_zero_right] using hr)
  obtain ⟨z,hz,lim⟩ := (isCompact_closedBall (0 : ℂ) c).ultrafilter_le_nhds _ h
  rw [Ultrafilter.coe_map] at lim
  exact ⟨z,lim,by simpa only [Metric.mem_closedBall,dist_zero_right] using hz⟩

#print axioms refine_frequent
#print axioms bounded_limit
end YMR134B
end
