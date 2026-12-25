import JointPage
import LoopMain
import InfiniteOne
/-!
# YM-R110ye: everything on one lattice, from three facts

**`onLattice_of`**: on a lattice with `l ≠ 0` and `β ≥ 0`, the inequality `OneBox`, the lowest mass on the circles of 1, 2, 3, … units and the string
tension on the circles (`TensionBox`) give all clauses of `OnePage.OnLattice`: the gap on every circle `y ≥ 6 l` (`gap_of_box`, YM-R110x), the state
on the infinite long plane with the decay of its correlations (`box_plane`, YM-R110x), and the area law for its Wilson loops (`area_law`, YM-R110yc).
There is no renormalization group in this file.
-/
set_option autoImplicit false
noncomputable section
namespace OnePage
open MeasureTheory

theorem onLattice_of {a b : ℝ} {l : ℕ} {β σ : ℝ} (hl : l ≠ 0) (hβ : 0 ≤ β) (hbox : OneBox l β)
    (hm : ∀ j : ℕ, 1 ≤ j → MassBetween l β (j * l) a b) (hσ : TensionBox l β σ) : ∃ μ : Measure ZField, OnLattice a b l β σ μ := by
  obtain ⟨μ, hμ, hD⟩ := box_plane l β hl hβ hbox
  refine ⟨μ, hbox, fun ε hε y hy => ⟨?_, fun ι lam top hr j hj => gap_of_box hl hβ hbox hε hy hr hj⟩, hm, hσ, hμ, hD,
    area_law hl hβ hbox hσ hμ⟩
  obtain ⟨hS, -⟩ := strip_of_box hl hβ hbox hε
  obtain ⟨ι, lam, top, hr⟩ := hS.spec y (by omega)
  exact ⟨ι, lam, top, (reads_iff _ _ _ _).2 hr⟩

end OnePage
#print axioms OnePage.onLattice_of
