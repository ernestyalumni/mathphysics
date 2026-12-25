import JointPage
/-!
# YM-R110yi: correlations on the infinite plane decay with the rate of the lowest mass, the statement on one page

This page continues `InfinitePage.lean` and `JointPage.lean` and uses their definitions.  `InfinitePage.lean` has the decay of correlations on the
infinite long plane with the rate `1.3 / l` (`Decorrelates`).  The lowest mass is close to `π / l` (`MassBetween`), so `1.3 / l` is not the true
rate.  Here the rate is the lower bound of the lowest mass.

* `DecorrelatesAt l μ w m`: the statement `Decorrelates l μ w` with `m` in the place of `13/10`.  Two bounded functions of the links of
  rectangles, separated by `r` steps in one of the two long directions, are correlated by at most `exp (-m r / l)` times the product of their
  bounds, if the rectangles have at most the thickness `w` in this direction.
* `BoxPlaneRate`: one lattice.  If on arbitrarily long circles every eigenvalue of the transfer matrix of the sector without electric flux, except
  the largest, is at most `exp (-m / l)` times the largest, then the correlations of the state on the plane decay with the rate `m / l`.
* `JointPlaneRate`: a lattice with the properties `OnLattice a b …` of the joint theorem has the decay with the rate `a / l`; `a / l` is the lower
  bound of its lowest mass.  In `TheoremJointPi` this is `a = π - η`.

**What the statement does not say.**
* It is a bound from above for the correlations.  That some correlation decays as slowly as `exp (-(π + η) r / l)` is not claimed: the bound of
  the lowest mass from above is a statement about the circles, and no function of finitely many links is shown to see this mass.
* The functions are functions of the links of a rectangle `0 ≤ z 0 ≤ u`, `0 ≤ z 1 ≤ v` of the long plane, and the distance is counted along one
  of the two axes.  Nothing is said about a rate in the Euclidean distance of the plane.
* The state is the one of `InfinitePage.lean`: the sum of the two classes of twist of the long plane, in which no electric flux runs.
* The two short directions stay a torus of side `l` with a twist, and the mass comes from the twist.  It is not a statement about `ℝ⁴`.
-/
set_option autoImplicit false
noncomputable section
namespace OnePage
open MeasureTheory

/-- **Decay of correlations in the long plane with the rate `m / l`.**  `F` and `G` depend on the links of a rectangle; `G` is moved by `(t, s)`.
If there are `r` steps between the two rectangles in one of the two directions, and the rectangles have at most the thickness `w` in this
direction, the correlation is at most the product of the bounds times `exp (-m r / l)`. -/
def DecorrelatesAt (l : ℕ) (μ : Measure ZField) (w : ℕ) (m : ℝ) : Prop :=
  ∀ (u v : ℕ) (F G : ZField → ℝ) (a b : ℝ), Measurable F → Measurable G → (∀ U, |F U| ≤ a) → (∀ U, |G U| ≤ b) →
    On u v F → On u v G → ∀ (t s : ℤ) (r : ℕ), (u ≤ w ∧ (u : ℤ) + r ≤ |t|) ∨ (v ≤ w ∧ (v : ℤ) + r ≤ |s|) →
      |∫ U, F U * G (move t s U) ∂μ - (∫ U, F U ∂μ) * ∫ U, G U ∂μ| ≤ a * b * Real.exp (-m * (r : ℝ) / l)

/-- **One lattice: the rate of the decay on the plane is the gap of the long circles.**  `μ` is the state on the plane.  The hypothesis is about
the sector `ε = 1` (no electric flux along the circle) on circles `y` as long as one likes. -/
def BoxPlaneRate : Prop :=
  ∀ (l : ℕ) (β m : ℝ) (μ : Measure ZField), l ≠ 0 → 0 ≤ β → 0 < m → OneBox l β → PlaneState l β μ →
    (∀ k : ℕ, ∃ y : ℕ, k ≤ y ∧ ∀ (ι : Type) (lam : ι → ℝ) (top : ι), Reads (Abox l 1 β) y lam top →
      ∀ j, j ≠ top → lam j ≤ Real.exp (-m / l) * lam top) →
    ∀ w : ℕ, DecorrelatesAt l μ w m

/-- **The lattices of the joint theorem**: the correlations on the infinite plane decay with the rate `a / l`, the lower bound of the lowest
mass. -/
def JointPlaneRate : Prop :=
  ∀ (a b : ℝ) (l : ℕ) (β σ : ℝ) (μ : Measure ZField), l ≠ 0 → 0 ≤ β → 0 < a → OnLattice a b l β σ μ →
    ∀ w : ℕ, DecorrelatesAt l μ w a

end OnePage
