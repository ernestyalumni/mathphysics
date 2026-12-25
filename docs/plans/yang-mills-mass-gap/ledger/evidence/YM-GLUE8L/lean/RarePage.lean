import Mathlib
/-!
# YM-GLUE8L: a one-box criterion that excuses rare boundary values, the statement on one page

The theorem is Theorem 3 of the note YM-GLUE8s (`claude-fable52-g8`).  It is about any field on a finite set of cells whose law has a density that is
a product of positive bounded factors, each of which reads cells at distance at most 1 of each other.  A lattice gauge theory on a torus, cut into
cells of side `L`, is an example (one cell = all links that start in the cell).

* `Cells V`: a finite set `V` of cells with a distance in whole numbers; `ball Q r`: the cells at distance at most `r` from `Q`;  `shell Q r`: the
  cells at distance exactly `r`.
* `Field D X`: a probability space `X v` for each cell and the factors `φ i` of the density;  `law`: the law of the field;
  `cond Λ G x`: the mean of `G` when the values of `x` off `Λ` are held.
* `Criterion F good δ z`: the hypothesis.  For a cell `Q` and a part `K` of its box `ball Q 1` with `Q ∈ K`, the field on `K` is drawn with the values
  on the rest of the box and around it held.  `good Q K` is the set of the held values that are called good.
  - `influence`: two good sets of held values that agree on the rest of the box give laws of the cell `Q` that differ by at most `δ` (in total
    variation);
  - `rare`: the probability that all cells of `N` are bad is at most `z ^ |N|`, for cells at mutual distance at least 5.  A cell is bad if the
    values around it are not good for some `K`.
* `Decays F ρ`: covariances of bounded functions of the cells in `A` and in `A'` are at most `12 · 2 ^ |A| · ρ ^ M`, if the distance is at least `2 M`.
* `RareCriterion`: for `δ < 1 / a`, where `a` bounds the number of cells at distance exactly 2 from a cell, there are `z > 0` and `ρ < 1` that depend on
  `a`, `δ` and the size `b` of the balls of radius 4 only, so that the criterion implies the decay.

**What the statement does not say.**
* It says nothing about SU(2): neither `influence` nor `rare` is shown for a gauge theory at weak coupling.
* `z` is extremely small.  It does not depend on the size of the cells.
* For cells of side `L` in dimension 4 the numbers are `a = 5 ^ 4 - 3 ^ 4 = 544` and `b = 9 ^ 4 = 6561`.
-/
set_option autoImplicit false
noncomputable section
open MeasureTheory Finset
open scoped ENNReal

namespace Rare

/-- A finite set of cells with a distance in whole numbers. -/
structure Cells (V : Type) where
  d : V → V → ℕ
  self : ∀ v, d v v = 0
  symm : ∀ u v, d u v = d v u
  tri : ∀ u v w, d u w ≤ d u v + d v w

variable {V : Type} [Fintype V] [DecidableEq V]

/-- The cells at distance at most `r` from `v`. -/
def Cells.ball (D : Cells V) (v : V) (r : ℕ) : Finset V := univ.filter fun u => D.d v u ≤ r

/-- The cells at distance exactly `r` from `v`. -/
def Cells.shell (D : Cells V) (v : V) (r : ℕ) : Finset V := univ.filter fun u => D.d v u = r

/-- A field: a probability space for each cell, and the factors of the density. -/
structure Field (D : Cells V) (X : V → Type) [∀ v, MeasurableSpace (X v)] where
  μ : ∀ v, Measure (X v)
  prob : ∀ v, IsProbabilityMeasure (μ v)
  ι : Finset ℕ
  supp : ℕ → Finset V
  φ : ℕ → (∀ v, X v) → ℝ≥0∞
  meas : ∀ i, Measurable (φ i)
  pos : ∀ i x, φ i x ≠ 0
  bdd : ∀ i, ∃ c : ℝ≥0∞, c ≠ ∞ ∧ ∀ x, φ i x ≤ c
  loc : ∀ i x y, (∀ v ∈ supp i, x v = y v) → φ i x = φ i y
  small : ∀ i, ∀ u ∈ supp i, ∀ v ∈ supp i, D.d u v ≤ 1

variable {D : Cells V} {X : V → Type} [∀ v, MeasurableSpace (X v)]

/-- The density, not normalized. -/
def Field.h (F : Field D X) (x : ∀ v, X v) : ℝ≥0∞ := ∏ i ∈ F.ι, F.φ i x

/-- The law of the field. -/
def Field.law (F : Field D X) : Measure (∀ v, X v) :=
  (∫⁻ x, F.h x ∂Measure.pi F.μ)⁻¹ • (Measure.pi F.μ).withDensity F.h

/-- The mean of `G` when the values of `x` off `Λ` are held. -/
def Field.cond (F : Field D X) (Λ : Finset V) (G : (∀ v, X v) → ℝ≥0∞) (x : ∀ v, X v) : ℝ≥0∞ :=
  (∫⋯∫⁻_Λ, (fun y => G y * F.h y) ∂F.μ) x / (∫⋯∫⁻_Λ, F.h ∂F.μ) x

/-- The cell `Q` is bad: for some part `K` of its box the held values are not good. -/
def bad (D : Cells V) (good : V → Finset V → Set (∀ v, X v)) (Q : V) : Set (∀ v, X v) :=
  {x | ∃ K : Finset V, Q ∈ K ∧ K ⊆ D.ball Q 1 ∧ x ∉ good Q K}

/-- **The hypothesis for one box**: small influence of good held values, and bad cells are rare. -/
structure Criterion (F : Field D X) (good : V → Finset V → Set (∀ v, X v)) (δ z : ℝ≥0∞) : Prop where
  meas : ∀ Q K, MeasurableSet (good Q K)
  loc : ∀ Q K x y, (∀ v ∈ D.ball Q 2, v ∉ K → x v = y v) → x ∈ good Q K → y ∈ good Q K
  influence : ∀ Q K, Q ∈ K → K ⊆ D.ball Q 1 → ∀ x ∈ good Q K, ∀ y ∈ good Q K, (∀ v ∈ D.ball Q 1, v ∉ K → x v = y v) →
    ∀ B : Set (X Q), MeasurableSet B →
      F.cond K (fun w => B.indicator 1 (w Q)) x ≤ F.cond K (fun w => B.indicator 1 (w Q)) y + δ
  rare : ∀ N : Finset V, (∀ u ∈ N, ∀ v ∈ N, u ≠ v → 5 ≤ D.d u v) → F.law {x | ∀ Q ∈ N, x ∈ bad D good Q} ≤ z ^ N.card

/-- **Exponential decay of covariances**, uniformly in the size of the system. -/
def Decays (F : Field D X) (ρ : ℝ) : Prop :=
  ∀ (A A' : Finset V) (M : ℕ) (f g : (∀ v, X v) → ℝ), Measurable f → Measurable g → (∀ x, |f x| ≤ 1) → (∀ x, |g x| ≤ 1) →
    (∀ x y, (∀ v ∈ A, x v = y v) → f x = f y) → (∀ x y, (∀ v ∈ A', x v = y v) → g x = g y) →
    (∀ u ∈ A, ∀ w ∈ A', 2 * M ≤ D.d u w) →
      |∫ x, f x * g x ∂F.law - (∫ x, f x ∂F.law) * ∫ x, g x ∂F.law| ≤ 12 * 2 ^ A.card * ρ ^ M

/-- **The one-box criterion with rare bad boundary values.** -/
def RareCriterion : Prop :=
  ∀ (a b : ℕ) (δ : ℝ), 0 ≤ δ → a * δ < 1 → ∃ (z ρ : ℝ), 0 < z ∧ 0 < ρ ∧ ρ < 1 ∧
    ∀ (V : Type) [Fintype V] [DecidableEq V] (D : Cells V) (X : V → Type) [∀ v, MeasurableSpace (X v)] (F : Field D X)
      (good : V → Finset V → Set (∀ v, X v)), (∀ v, (D.shell v 2).card ≤ a) → (∀ v, (D.ball v 4).card ≤ b) →
        Criterion F good (ENNReal.ofReal δ) (ENNReal.ofReal z) → Decays F ρ

end Rare
