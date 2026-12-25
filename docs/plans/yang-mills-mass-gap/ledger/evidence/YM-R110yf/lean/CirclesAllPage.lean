import CirclesPage
/-!
# YM-R110yf: the lowest mass from both sides on all circles of whole length, the statement on one page

This page continues `OnePage.lean`, `InfinitePage.lean`, `PiPage.lean` and `CirclesPage.lean` and uses their definitions.

* `TheoremCirclesAll a b`: there are sequences of lattices with arbitrarily weak coupling at the coarsest one (`Lattices`), so that on each of
  their lattices the inequality `OneBox` holds and on **every** circle of `j = 1, 2, 3, …` units, that is of length `j l`, in both sectors `ε`
  of electric flux, the lowest mass `m` satisfies `a ≤ m l ≤ b`.
* `TheoremCirclesAllPi`: for every `η > 0` this holds with `a = π - η` and `b = π + η`.

In `TheoremCirclesPi` (YM-R110ya) the circles have at least `c` units, with a number `c` that grows when `η` goes to 0, but every length
`y ≥ c l` in lattice units is allowed there.

**What the statement does not say.**
* The two small directions stay a torus of side `l` with a twist.  The number `π` is the momentum that this twist forces on the lightest
  gluon; it is not a dynamical mass.  It is not a statement about `ℝ⁴`.
* Nothing about circles whose length is not a multiple of `l`.  For `y ≥ 6 l` the inequality `OneBox` gives `m l ≥ 1.3` there.
* The least coupling `β 0` for which the sequences are constructed grows when `η` goes to 0.
* It is about the sequences that are constructed, not about every sequence of lattices.
* The mass in the sector `ε = -1` is measured from the largest eigenvalue of that sector.
-/
set_option autoImplicit false
noncomputable section
namespace OnePage

/-- **The lowest mass from both sides on every circle of `j = 1, 2, 3, …` units.** -/
def TheoremCirclesAll (a b : ℝ) : Prop :=
  Lattices fun l β => OneBox l β ∧ ∀ j : ℕ, 1 ≤ j → MassBetween l β (j * l) a b

/-- **The lowest mass is as close to `π / l` as one likes, on all these circles at once.** -/
def TheoremCirclesAllPi : Prop :=
  ∀ η : ℝ, 0 < η → TheoremCirclesAll (Real.pi - η) (Real.pi + η)

end OnePage
