import TensionPage
/-!
# YM-R110yc: the area law for Wilson loops in the long plane — the statement

This file only contains definitions and statements; it can be read alone together with `OnePage.lean`, `InfinitePage.lean` (`ZField`,
`PlaneState`, `OneBox`) and `TensionPage.lean` (`TensionBox`).  The proof is in `LoopMain.lean`.

The lattice is `ℤ² × (ZMod l)²` with the twist in the plane of the two small directions, the group is SU(2).  `μ` is the state on the infinite
long plane.  The loops are the rectangles in the long plane (directions 0 and 1), at any position.

What the statement does **not** say:

* The two small directions stay a torus of side `l` with a twist.  Nothing is said about `ℝ⁴`.
* It is not confinement.  An area law in this geometry is not special to a group that is not abelian: free photons on the same torus have one
  too, with `σ l² = g² / 2`, because the flux cannot spread.  (Known, not proved here.)
* **For loops of a fixed size in units of `l` the bound says nothing new when the lattice spacing is small.**  The integral over the links of
  the loop alone, with all other links fixed, gives for large `β` the bound `exp (-(R + T - 2) / (2 β))` for the absolute value of the
  expectation (a standard estimate, not proved here).  Because `σ ≤ 1 / (2000 l²)`, this is the stronger bound as long as
  `2 ≤ min R T ≤ 1000 l² / β`.  In the sequences of the theorem `l / β` grows without a bound, so every loop of a fixed size in units of `l`
  is of this kind from some cutoff on.  The content of the area law is the bound for the larger loops: loops of unbounded size on each
  lattice, with one number `s` for all cutoffs (`TheoremAreaLaw`).
* It is an upper bound for the expectation.  No lower bound is claimed, so it is not said that `σ` is the exact rate of the decay.
* Only the fundamental representation (`a0` is half the trace) and only flat rectangles.
-/
set_option autoImplicit false
noncomputable section
namespace OnePage
open MeasureTheory

/-- The site `n` steps from `z` in the direction `i`. -/
def go (z : Fin 4 → ℤ) (i : Fin 4) (n : ℕ) : Fin 4 → ℤ := fun j => if j = i then z j + n else z j

/-- The product of the matrices of `n` links in the direction `i`, starting at the site `z`, in this order. -/
def segment (U : ZField) (z : Fin 4 → ℤ) (i : Fin 4) : ℕ → SU2
  | 0 => 1
  | n+1 => segment U z i n * U (go z i n, i)

/-- **The Wilson loop**: half the trace of the product of the matrices around the rectangle with the corner `z`, with `R` links in the
direction 0 and `T` links in the direction 1. -/
def wloop (z : Fin 4 → ℤ) (R T : ℕ) (U : ZField) : ℝ :=
  a0 (segment U z 0 R * segment U (go z 0 R) 1 T * (segment U (go z 1 T) 0 R)⁻¹ * (segment U z 1 T)⁻¹)

/-- **Area law** with the number `σ`: for every rectangle of the long plane, with the constant 1 and without a term for the perimeter. -/
def AreaLaw (μ : Measure ZField) (σ : ℝ) : Prop :=
  ∀ (z : Fin 4 → ℤ) (R T : ℕ), |∫ U, wloop z R T U ∂μ| ≤ Real.exp (-(σ * (R * T)))

/-- **From the energy of the electric flux to the Wilson loops**, for one lattice: if the energy of a unit of electric flux on the circles
`y ≥ 6 l` is `σ y` up to an exponentially small error (`TensionBox`), the Wilson loops of the infinite long plane have the area law with the
same `σ`. -/
def BoxLoops : Prop :=
  ∀ (l : ℕ) (β σ : ℝ) (μ : Measure ZField), l ≠ 0 → 0 ≤ β → OneBox l β → TensionBox l β σ → PlaneState l β μ → AreaLaw μ σ

/-- **The area law, uniformly in the cutoff**, in units of the side `l = P * d N` of the small torus: for one sequence of lattices whose
couplings `β N` go to infinity there is one number `s > 0`, such that on every lattice of the sequence the state on the infinite long plane
exists and has the area law with a `σ` between `s / l²` and `1 / (2000 l²)`.  (`σ` and `l` are in lattice units.) -/
def TheoremAreaLaw : Prop :=
  ∃ (C : ℝ) (k : ℕ), ∀ β₀ : ℝ, ∃ (P : ℕ) (d : ℕ → ℕ) (β : ℕ → ℝ),
    (β₀ ≤ β 0 ∧ 100 * (Real.log (β 0) ^ 2 + 1) ≤ (P : ℝ) ∧ (P : ℝ) ≤ C * Real.log (β 0) ^ k ∧
      d 0 = 1 ∧ (∀ N, 3 ^ N ≤ d N) ∧ (∀ N, β 0 + 13 / 36 * Real.log (d N) ≤ β N) ∧
      Filter.Tendsto (fun N => β N / Real.log (d N)) Filter.atTop (nhds (11 / (3 * Real.pi ^ 2)))) ∧
    (∀ N : ℕ, OneBox (P * d N) (β N)) ∧
    ∃ s : ℝ, 0 < s ∧ ∀ N : ℕ, ∃ (σ : ℝ) (μ : Measure ZField),
      s / ((P * d N : ℕ) : ℝ) ^ 2 ≤ σ ∧ σ ≤ 1 / (2000 * ((P * d N : ℕ) : ℝ) ^ 2) ∧ TensionBox (P * d N) (β N) σ ∧
        PlaneState (P * d N) (β N) μ ∧ AreaLaw μ σ

end OnePage
