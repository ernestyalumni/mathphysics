import InfinitePage
/-!
# YM-R110xu: the lowest mass from both sides, the statement on one page

This page continues `OnePage.lean` and `InfinitePage.lean` and uses their definitions.  `OnePage.Theorem1` bounds the lowest mass from
below: `m l ≥ 1.3`.  It does not bound it from above; a mass of order 1 in lattice units is not excluded.  Here the mass is bounded from
both sides, on one circle, by numbers that do not depend on the cutoff `N`.

* `MassBetween l β y a b`: on the circle of length `y`, in both sectors `ε` of electric flux, the spectrum of the transfer matrix exists,
  every eigenvalue except the largest one is at most `exp (-a / l)` times the largest one, and one of them is at least `exp (-b / l)` times
  the largest one.  So the lowest mass `m` of the sector satisfies `a ≤ m l ≤ b`.
* `TheoremMass K p a b`: the small-torus theorem with these two bounds, `6 p l` being the length of the circle.  The coupling at the
  coarsest lattice is `b₀ / K`, and `b₀` can be as large as one likes.  `K` is the number of copies of SU(2) in the proof; in the statement
  it only sets the scale of `b₀` in the conditions on `P`.
* `TheoremPi`: for every length `p` and every `η > 0` there is a `K` for which the lowest mass is between `(π - η) / l` and `(π + η) / l`
  on every lattice of the sequences.

**What the statement does not say.**
* The two small directions stay a torus of side `l` with a twist.  The number `π` is the momentum that this twist forces on the lightest
  gluon, `(π / l)` for the lattice units used here; it is not a dynamical mass.  It is not a statement about `ℝ⁴`.
* In the proof `K` and the smallest possible `b₀` depend on `η`.  Nothing is claimed for `η → 0` at a fixed coupling.
* The mass in the sector `ε = -1` is measured from the largest eigenvalue of that sector.
* Both bounds are for one circle, `6 p l`, at a time: another `p` has another sequence of lattices.
-/
set_option autoImplicit false
noncomputable section
namespace OnePage
open Filter Topology

/-- On the circle of length `y`, in both sectors of electric flux, the lowest mass is between `a / l` and `b / l`. -/
def MassBetween (l : ℕ) (β : ℝ) (y : ℕ) (a b : ℝ) : Prop :=
  ∀ ε : ℝ, (ε = 1 ∨ ε = -1) →
    (∃ (ι : Type) (lam : ι → ℝ) (top : ι), Reads (Abox l ε β) y lam top) ∧
      ∀ (ι : Type) (lam : ι → ℝ) (top : ι), Reads (Abox l ε β) y lam top →
        (∀ j, j ≠ top → lam j ≤ Real.exp (-a / l) * lam top) ∧ ∃ j, j ≠ top ∧ Real.exp (-b / l) * lam top ≤ lam j

/-- **The small-torus theorem with the lowest mass from both sides**: on every one of its lattices, with the side `l = P * d N` of the small
torus, the inequality `OneBox` holds (so everything that `InfinitePage.lean` says), and on the circle of length `6 p l` the lowest mass is
between `a / l` and `b / l` in both sectors. -/
def TheoremMass (K p : ℕ) (a b : ℝ) : Prop :=
  ∃ (C : ℝ) (k : ℕ), ∀ β₀ : ℝ, ∃ (b₀ : ℝ) (P : ℕ) (d : ℕ → ℕ) (β : ℕ → ℝ),
    β₀ ≤ b₀ ∧ 100 * (Real.log b₀ ^ 2 + 1) ≤ (P : ℝ) ∧ (P : ℝ) ≤ C * Real.log b₀ ^ k ∧
    d 0 = 1 ∧ (∀ N, 3 ^ N ≤ d N) ∧ β 0 = b₀ / K ∧
    (∀ N, b₀ / K + 13 / 36 * Real.log (d N) ≤ β N) ∧
    Tendsto (fun N => β N / Real.log (d N)) atTop (𝓝 (11 / (3 * Real.pi ^ 2))) ∧
    ∀ N : ℕ, OneBox (P * d N) (β N) ∧ MassBetween (P * d N) (β N) (6 * p * (P * d N)) a b

/-- **The lowest mass is as close to `π / l` as one likes, on every lattice of the sequences.** -/
def TheoremPi : Prop :=
  ∀ p : ℕ, 0 < p → ∀ η : ℝ, 0 < η → ∃ K : ℕ, 72 ≤ K ∧ TheoremMass K p (Real.pi - η) (Real.pi + η)

end OnePage
