import ClusterPage
/-!
# YM-R110x: the state on `ℤ² × (ZMod l)²`, the statement on one page

This page continues `OnePage.lean` and `ClusterPage.lean` and uses their definitions.  In `ClusterPage.lean` the second long
direction is a circle of length `y` and only the limit `x → ∞` is taken.  Here both long sides go to infinity, independently
of each other, and the limit is a probability measure on the gauge fields of `ℤ² × (ZMod l)²`.

* `ZField`, `unwrap`: a field on a box is read as a field on `ℤ⁴` that is periodic in all four directions.  So one function `F`
  of a field on `ℤ⁴` is a function on every box.
* `move t s`: the translations of the long plane.  `On u v F`: `F` depends only on the links with both ends in the rectangle
  `0 ≤ z 0 ≤ u`, `0 ≤ z 1 ≤ v` of the long plane (at any place of the small torus).
* `OneBox l β`: one inequality between the partition functions of the two boxes `(3l, 6l, l, l)` and `(6l, 6l, l, l)`, for each of
  the two sectors of electric flux.  It is what the proof of the small-torus theorem gives on each of its lattices, and it
  implies the gap on every circle (`theorem1_of_box` in `InfiniteMain.lean`).
* `PlaneState l β μ`: the probability measure `μ` is invariant under the translations of the long plane, and it is the limit of
  the states on the boxes `(x, y, l, l)`, with the error `3 a exp (-(13/40) min (x, y) / l)` for a function with the bound `a`.
* `Decorrelates l μ w`: two functions that depend on rectangles, separated by `r` steps in one of the two long directions, are
  correlated by at most `exp (-(13/10) r / l)` times the product of their bounds, if the rectangles have at most the thickness
  `w` in this direction.
* `Theorem3`: the small-torus theorem on the infinite plane;  `Theorem3slice`: the same with the decay for functions of one
  slice (`w = 0`).

**What the statement does not say.**  The two small directions stay a torus of side `l` with a twist; the gap is the one of
`OnePage.Theorem1` and comes from this twist.  It is not a statement about `ℝ⁴` or `ℤ⁴`.  The two classes of twist of the long
plane are added in `state` for the reason that is given in `ClusterPage.lean`.
-/
set_option autoImplicit false
noncomputable section
namespace OnePage
open MeasureTheory Filter Topology

/-- A field on `ℤ⁴`: a matrix for every link `(z, i)`, the link from the site `z` in the direction `i`. -/
abbrev ZField := (Fin 4 → ℤ) × Fin 4 → SU2

/-- A field on a box, read as a field on `ℤ⁴` that is periodic in all four directions. -/
def unwrap {L : Fin 4 → ℕ} (U : Field L) : ZField := fun q => U (fun i => ((q.1 i : ℤ) : ZMod (L i)), q.2)

/-- The translation of a field by `t` steps in the direction 0 and `s` steps in the direction 1. -/
def move (t s : ℤ) (U : ZField) : ZField := fun q => U (q.1 + ![t, s, 0, 0], q.2)

/-- The links with both ends in the rectangle `0 ≤ z 0 ≤ u`, `0 ≤ z 1 ≤ v` of the long plane. -/
def rect (u v : ℕ) : Set ((Fin 4 → ℤ) × Fin 4) :=
  {q | 0 ≤ q.1 0 ∧ (if q.2 = 0 then q.1 0 + 1 else q.1 0) ≤ (u : ℤ) ∧
    0 ≤ q.1 1 ∧ (if q.2 = 1 then q.1 1 + 1 else q.1 1) ≤ (v : ℤ)}

/-- `F` depends only on the links in `rect u v`. -/
def On (u v : ℕ) (F : ZField → ℝ) : Prop := ∀ U U' : ZField, (∀ q ∈ rect u v, U q = U' q) → F U = F U'

/-- One inequality on one box, in both sectors `ε` of electric flux: the partition function of the box `(3l, 6l, l, l)` is
positive, and its square is at most `exp .0084` times the one of the box `(6l, 6l, l, l)`. -/
def OneBox (l : ℕ) (β : ℝ) : Prop :=
  ∀ ε : ℝ, (ε = 1 ∨ ε = -1) → 0 < Abox l ε β (3*l) (6*l) ∧
    Abox l ε β (3*l) (6*l) ^ 2 ≤ Real.exp (84/10000) * Abox l ε β (6*l) (6*l)

/-- **`μ` is the state of the theory on `ℤ² × (ZMod l)²`.** -/
structure PlaneState (l : ℕ) (β : ℝ) (μ : Measure ZField) : Prop where
  /-- The total mass is 1. -/
  prob : IsProbabilityMeasure μ
  /-- `μ` does not change under the translations of the long plane. -/
  inv : ∀ t s : ℤ, μ.map (move t s) = μ
  /-- `μ` is the limit of the states on the boxes `(x, y, l, l)`, when `x` and `y` go to infinity independently of each other. -/
  limit : ∀ (u v : ℕ) (F : ZField → ℝ) (a : ℝ), Measurable F → (∀ U, |F U| ≤ a) → On u v F →
    ∀ x y : ℕ, 6 * l ≤ min x y → 4 * max u v ≤ min x y →
      |state l β x y (fun U => F (unwrap U)) - ∫ U, F U ∂μ| ≤ 3 * a * Real.exp (-(13/40) * ((min x y : ℕ) : ℝ) / l)

/-- **Decay of correlations in the long plane.**  `F` and `G` depend on the links of a rectangle; `G` is moved by `(t, s)`.  If
there are `r` steps between the two rectangles in one of the two directions, and the rectangles have at most the thickness
`w` in this direction, the correlation is at most the product of the bounds times `exp (-(13/10) r / l)`. -/
def Decorrelates (l : ℕ) (μ : Measure ZField) (w : ℕ) : Prop :=
  ∀ (u v : ℕ) (F G : ZField → ℝ) (a b : ℝ), Measurable F → Measurable G → (∀ U, |F U| ≤ a) → (∀ U, |G U| ≤ b) →
    On u v F → On u v G → ∀ (t s : ℤ) (r : ℕ), (u ≤ w ∧ (u : ℤ) + r ≤ |t|) ∨ (v ≤ w ∧ (v : ℤ) + r ≤ |s|) →
      |∫ U, F U * G (move t s U) ∂μ - (∫ U, F U ∂μ) * ∫ U, G U ∂μ| ≤ a * b * Real.exp (-(13/10) * (r : ℝ) / l)

/-- One box is enough: a statement about one lattice. -/
def BoxPlane : Prop :=
  ∀ (l : ℕ) (β : ℝ), l ≠ 0 → 0 ≤ β → OneBox l β → ∃ μ : Measure ZField, PlaneState l β μ ∧ ∀ w : ℕ, Decorrelates l μ w

/-- The small-torus theorem in the form of one inequality on one box, for every lattice of the theorem. -/
def Theorem1box : Prop :=
  ∃ (C : ℝ) (q : ℕ), ∀ β₀ : ℝ, ∃ (b : ℝ) (P : ℕ) (d : ℕ → ℕ) (β : ℕ → ℝ),
    β₀ ≤ b ∧ 100 * (Real.log b ^ 2 + 1) ≤ (P : ℝ) ∧ (P : ℝ) ≤ C * Real.log b ^ q ∧
    d 0 = 1 ∧ (∀ N, 3 ^ N ≤ d N) ∧ β 0 = b / 36 ∧
    (∀ N, (b + 13 * Real.log (d N)) / 36 ≤ β N) ∧
    Tendsto (fun N => β N / Real.log (d N)) atTop (𝓝 (11 / (3 * Real.pi ^ 2))) ∧
    ∀ N : ℕ, OneBox (P * d N) (β N)

/-- **The small-torus theorem on the infinite plane.**  With the data of `Theorem1`: on every one of its lattices the states on
the boxes `(x, y, l, l)`, `l = P * d N`, have a limit for `x, y → ∞`, a probability measure on the fields on `ℤ² × (ZMod l)²`
that is invariant under translations, and the correlations decay in the long plane like `exp (-1.3 r / l)`. -/
def Theorem3 : Prop :=
  ∃ (C : ℝ) (q : ℕ), ∀ β₀ : ℝ, ∃ (b : ℝ) (P : ℕ) (d : ℕ → ℕ) (β : ℕ → ℝ),
    β₀ ≤ b ∧ 100 * (Real.log b ^ 2 + 1) ≤ (P : ℝ) ∧ (P : ℝ) ≤ C * Real.log b ^ q ∧
    d 0 = 1 ∧ (∀ N, 3 ^ N ≤ d N) ∧ β 0 = b / 36 ∧
    (∀ N, (b + 13 * Real.log (d N)) / 36 ≤ β N) ∧
    Tendsto (fun N => β N / Real.log (d N)) atTop (𝓝 (11 / (3 * Real.pi ^ 2))) ∧
    ∀ N : ℕ, ∃ μ : Measure ZField, PlaneState (P * d N) (β N) μ ∧ ∀ w : ℕ, Decorrelates (P * d N) μ w

/-- `Theorem3` with the decay of correlations for the functions of one slice only (`w = 0`: the rectangles are one line of the
long plane, orthogonal to the direction in which they are separated). -/
def Theorem3slice : Prop :=
  ∃ (C : ℝ) (q : ℕ), ∀ β₀ : ℝ, ∃ (b : ℝ) (P : ℕ) (d : ℕ → ℕ) (β : ℕ → ℝ),
    β₀ ≤ b ∧ 100 * (Real.log b ^ 2 + 1) ≤ (P : ℝ) ∧ (P : ℝ) ≤ C * Real.log b ^ q ∧
    d 0 = 1 ∧ (∀ N, 3 ^ N ≤ d N) ∧ β 0 = b / 36 ∧
    (∀ N, (b + 13 * Real.log (d N)) / 36 ≤ β N) ∧
    Tendsto (fun N => β N / Real.log (d N)) atTop (𝓝 (11 / (3 * Real.pi ^ 2))) ∧
    ∀ N : ℕ, ∃ μ : Measure ZField, PlaneState (P * d N) (β N) μ ∧ Decorrelates (P * d N) μ 0

end OnePage
