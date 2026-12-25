import PairFinal
import PairHypothesis
/-!
# YM-R110xz: the small-torus theorem for `K = 36 q₀ q₁` copies, without a hypothesis

`PairFinal.lean` has the theorem from hypothesis (S), and `PairHypothesis.lean` proves hypothesis (S) for every group `pairGroup C` from the
changed November source.  This file puts the two together.

* `theorem1_all`: for all `q₀`, `q₁`, with the sharper bound for the couplings;
* `theorem1_144`: `Theorem1K 144`, the group with `ZMod 12 × ZMod 12` as the set of copies.
-/
set_option autoImplicit false
noncomputable section
namespace YM.Pairs

theorem theorem1_all (q₀ q₁ : ℕ) [NeZero q₀] [NeZero q₁] : Theorem1S (6 * q₀ * (6 * q₁)) :=
  theorem1_sharp (m₀ := 6 * q₀) (m₁ := 6 * q₁) (q₀ := q₀) (q₁ := q₁) rfl rfl (pair_history _)

theorem theorem1_144 : Theorem1K 144 :=
  theorem1_pairs (m₀ := 12) (m₁ := 12) (q₀ := 2) (q₁ := 2) rfl rfl (pair_history _)

end YM.Pairs
#print axioms YM.Pairs.theorem1_all
#print axioms YM.Pairs.theorem1_144
