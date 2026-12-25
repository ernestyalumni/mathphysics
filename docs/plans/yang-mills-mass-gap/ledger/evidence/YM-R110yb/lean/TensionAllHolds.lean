import TensionAll
import StringTension
/-!
# YM-R110yb: the string tension on all lattices of a sequence, without an open hypothesis

`window_holds` (YM-R110sd by `claude-mac-b`, `StringTension.lean`) is the open hypothesis of `BridgeFinal.lean`.  With it `string_tension_all`
gives `TheoremStringTensionAll`: for every `β₀` there is a sequence of lattices, with `β 0 ≥ β₀` on the coarsest one, and one number `s > 0` so
that `s / l² ≤ σ ≤ 1 / (2000 l²)` on **every** lattice of the sequence.
-/
set_option autoImplicit false
noncomputable section
namespace YMR110sd

/-- **The string tension of SU(2) on (two long directions) × (a small twisted torus) is positive on all lattices of the sequences, uniformly in
the cutoff**, in units of the side of the small torus. -/
theorem string_tension_all_holds : OnePage.TheoremStringTensionAll := by
  obtain ⟨q, hq⟩ := exists_nat_gt (2 * Pv)
  have P1 := Pv_one
  have q2 : (1:ℝ) ≤ q := by linarith
  have q1 : 1 ≤ q := by exact_mod_cast q2
  haveI : NeZero q := ⟨by omega⟩
  haveI : NeZero (6 * q) := ⟨by omega⟩
  refine YM.Bridge.string_tension_all (m₀ := 6 * q) (m₁ := 6 * q) (q₀ := q) (q₁ := q) rfl rfl (C' := 20 * Pv ^ 2) (by positivity) ?_
    (window_holds _ _)
  push_cast
  have h1 : (2 * Pv) ^ 2 < (q:ℝ) ^ 2 := pow_lt_pow_left₀ hq (by linarith) two_ne_zero
  linarith [h1, sq_nonneg Pv]
end YMR110sd
#print axioms YMR110sd.string_tension_all_holds
