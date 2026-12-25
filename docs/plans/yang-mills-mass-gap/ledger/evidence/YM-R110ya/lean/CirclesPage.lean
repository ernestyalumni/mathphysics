import PiPage
/-!
# YM-R110ya: the lowest mass from both sides on all long circles, the statement on one page

This page continues `OnePage.lean`, `InfinitePage.lean` and `PiPage.lean` and uses their definitions.

* `Lattices Good`: there are sequences of lattices, numbered by the cutoff `N`, on each of which `Good l β` holds.  The side of the small
  torus is `l = P * d N` lattice units.  The coupling `β 0` of the coarsest lattice can be as large as one likes, `P` is between
  `100 (log² β 0 + 1)` and a power of `log β 0`, `d N ≥ 3 ^ N`, and `β N` grows like `(11 / 3π²) log (d N)`, as asymptotic freedom says.
  (`β` is the coefficient of the Wilson action `β Σ (1 - ½ tr U)` of SU(2).)
* `TheoremCircles c a b`: such sequences exist, so that on each of their lattices the inequality `OneBox` holds and on **every** circle of
  length `y ≥ c l`, in both sectors `ε` of electric flux, the lowest mass `m` satisfies `a ≤ m l ≤ b`.
* `TheoremCirclesPi`: for every `η > 0` there is a `c` for which this holds with `a = π - η` and `b = π + η`.

**What the statement does not say.**
* The two small directions stay a torus of side `l` with a twist.  The number `π` is the momentum that this twist forces on the lightest
  gluon; it is not a dynamical mass.  It is not a statement about `ℝ⁴`.
* `c` grows when `η` goes to 0, and then also the least coupling `β 0` for which the sequences are constructed.
* It is about the sequences that are constructed, not about every sequence of lattices.
* The mass in the sector `ε = -1` is measured from the largest eigenvalue of that sector.
-/
set_option autoImplicit false
noncomputable section
namespace OnePage
open Filter Topology

/-- There are sequences of lattices, with arbitrarily large coupling at the coarsest one, on each of which `Good l β` holds: `l` is the side
of the small torus, `β` the coupling. -/
def Lattices (Good : ℕ → ℝ → Prop) : Prop :=
  ∃ (C : ℝ) (k : ℕ), ∀ β₀ : ℝ, ∃ (P : ℕ) (d : ℕ → ℕ) (β : ℕ → ℝ),
    β₀ ≤ β 0 ∧ 100 * (Real.log (β 0) ^ 2 + 1) ≤ (P : ℝ) ∧ (P : ℝ) ≤ C * Real.log (β 0) ^ k ∧
    d 0 = 1 ∧ (∀ N, 3 ^ N ≤ d N) ∧
    (∀ N, β 0 + 13 / 36 * Real.log (d N) ≤ β N) ∧
    Tendsto (fun N => β N / Real.log (d N)) atTop (𝓝 (11 / (3 * Real.pi ^ 2))) ∧
    ∀ N : ℕ, Good (P * d N) (β N)

/-- **The lowest mass from both sides on every circle of length at least `c l`.** -/
def TheoremCircles (c : ℕ) (a b : ℝ) : Prop :=
  Lattices fun l β => OneBox l β ∧ ∀ y : ℕ, c * l ≤ y → MassBetween l β y a b

/-- **The lowest mass is as close to `π / l` as one likes, on all long circles at once.** -/
def TheoremCirclesPi : Prop :=
  ∀ η : ℝ, 0 < η → ∃ c : ℕ, TheoremCircles c (Real.pi - η) (Real.pi + η)

end OnePage
