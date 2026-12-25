import PiPage
import LimitPage
/-!
# YM-R110xo: the lowest mass from both sides, on every lattice and in the limit of zero spacing, the statement on one page

This page joins `PiPage.lean` (YM-R110xu: on every lattice of the theorem the lowest mass on the circle of length `6 p l` is between `a / l`
and `b / l`) and `LimitPage.lean` (along a subsequence the spectrum has a limit on every circle).

`TheoremPiLimit`: for every `p ≥ 1` and every `η > 0` there is a number `K` such that the small-torus theorem holds with the couplings
`b₀ / K` on the coarsest lattice, `b₀` as large as one likes; on every lattice the lowest mass on the circle of `6 p` units is within `η`
of `π`, in units of `1 / l`; and along one subsequence of the lattices the spectra have a limit on every circle, whose first level on the
circle of `6 p` units, `-log (r 0)`, is also within `η` of `π`.  So the limit is not empty.

**What the statement does not say.**
* `π / l` is the momentum that the twist forces on the lightest gluon.  It is not a dynamical mass, and nothing here is about `ℝ⁴`.
* `K` is chosen after `η`, and the smallest possible `b₀` after `K`.  Nothing is claimed for `η → 0` at a fixed coupling.
* Each sector `ε` is measured from its own largest eigenvalue.
* The limit is a limit of spectra along a subsequence, not of fields.
-/
set_option autoImplicit false
noncomputable section
namespace OnePage
open Filter Topology

/-- `TheoremMass` with the limit of zero lattice spacing. -/
def TheoremMassLimit (K p : ℕ) (a b : ℝ) : Prop :=
  ∃ (C : ℝ) (k : ℕ), ∀ β₀ : ℝ, ∃ (b₀ : ℝ) (P : ℕ) (d : ℕ → ℕ) (β : ℕ → ℝ),
    β₀ ≤ b₀ ∧ 100 * (Real.log b₀ ^ 2 + 1) ≤ (P : ℝ) ∧ (P : ℝ) ≤ C * Real.log b₀ ^ k ∧
    d 0 = 1 ∧ (∀ N, 3 ^ N ≤ d N) ∧ β 0 = b₀ / K ∧
    (∀ N, b₀ / K + 13 / 36 * Real.log (d N) ≤ β N) ∧
    Tendsto (fun N => β N / Real.log (d N)) atTop (𝓝 (11 / (3 * Real.pi ^ 2))) ∧
    (∀ N : ℕ, OneBox (P * d N) (β N) ∧ MassBetween (P * d N) (β N) (6 * p * (P * d N)) a b) ∧
    ∃ φ : ℕ → ℕ, StrictMono φ ∧ SpectrumLimit (fun n => P * d (φ n)) (fun n => β (φ n)) ∧
      ∀ ε : ℝ, (ε = 1 ∨ ε = -1) → ∀ r : ℕ → ℝ, LimitAt (fun n => P * d (φ n)) (fun n => β (φ n)) ε (6 * p) r →
        Real.exp (-b) ≤ r 0 ∧ r 0 ≤ Real.exp (-a)

/-- **The lowest mass is as close to `π / l` as one likes, on every lattice and in the limit of zero spacing.** -/
def TheoremPiLimit : Prop :=
  ∀ p : ℕ, 0 < p → ∀ η : ℝ, 0 < η → ∃ K : ℕ, 72 ≤ K ∧ TheoremMassLimit K p (Real.pi - η) (Real.pi + η)

end OnePage
