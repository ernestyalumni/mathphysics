import CirclesPage
/-!
# YM-R110yb: the string tension on the small twisted torus, the statements on one page

This page continues `OnePage.lean` and `CirclesPage.lean` and uses their definitions.  The box has the sides `(x, y, l, l)`; the direction `x`
is the time.  A unit of electric flux runs along the circle `y`.  Its energy, in lattice units, is `ΔE(y) = log (a₀ / a₁)`, where `a₀` and
`a₁` are the largest eigenvalues of the transfer matrix in the sectors `ε = 1` (without flux) and `ε = -1` (with flux).

* `TensionBox l β σ`: the string tension of the lattice `(l, β)` is `σ`: for every integer `y ≥ 6 l`

    `|ΔE(y) - σ y| ≤ (11/8) exp (-y/l) / y`.

* `TheoremTension`: there are sequences of lattices as in `Lattices`, with arbitrarily large coupling at the coarsest one, on each of which
  `OneBox` holds and there is such a number `σ` with `0 ≤ σ ≤ 1 / (2000 l²)`.
* `TheoremStringTension`: there are such sequences and for each of them a number `s > 0` with `s / l² ≤ σ` on all lattices from some cutoff
  `m` on.  So in units of the side `l` of the small torus the string tension stays between two positive numbers when the lattice spacing goes
  to zero.

**What is proved.**  `TheoremTension` is proved without an open hypothesis (`BridgeNumber.lean`).  `TheoremStringTension` is proved **only from
an open hypothesis** on the fields of one level (`HypothesisWindow` in `BridgeFinal.lean`).

**What the statements do not say.**
* `TheoremTension` does not say that `σ` is positive.
* The two small directions stay a torus of side `l` with a twist.  Nothing is said about `ℝ⁴`.
* A linear growth of the energy of the flux in this geometry is not special to a group that is not abelian: the gauge group U(1) has it on
  every single lattice too.
* `s` depends on the sequence, and it is exponentially small in the coupling `β 0` in the proof.
-/
set_option autoImplicit false
noncomputable section
namespace OnePage
open Filter Topology

/-- **The string tension of the lattice is `σ`**: the energy of a unit of electric flux on the circle `y` is `σ y`, up to an exponentially
small error. -/
def TensionBox (l : ℕ) (β σ : ℝ) : Prop :=
  ∀ (y : ℕ) (ι₀ ι₁ : Type) (a₀ : ι₀ → ℝ) (t₀ : ι₀) (a₁ : ι₁ → ℝ) (t₁ : ι₁), 6 * l ≤ y →
    Reads (Abox l 1 β) y a₀ t₀ → Reads (Abox l (-1) β) y a₁ t₁ →
      |Real.log (a₀ t₀ / a₁ t₁) - σ * y| ≤ 11 / 8 * Real.exp (-((y : ℝ) / l)) / y

/-- **The string tension exists on every lattice** and is at most `1 / (2000 l²)`.  (It is not said that it is positive.) -/
def TheoremTension : Prop :=
  Lattices fun l β => OneBox l β ∧ ∃ σ : ℝ, 0 ≤ σ ∧ σ ≤ 1 / (2000 * (l : ℝ) ^ 2) ∧ TensionBox l β σ

/-- **The string tension is positive, uniformly in the cutoff**, in units of the side `l = P * d N` of the small torus.  The first four lines
are those of `Lattices`. -/
def TheoremStringTension : Prop :=
  ∃ (C : ℝ) (k : ℕ), ∀ β₀ : ℝ, ∃ (P : ℕ) (d : ℕ → ℕ) (β : ℕ → ℝ),
    (β₀ ≤ β 0 ∧ 100 * (Real.log (β 0) ^ 2 + 1) ≤ (P : ℝ) ∧ (P : ℝ) ≤ C * Real.log (β 0) ^ k ∧
      d 0 = 1 ∧ (∀ N, 3 ^ N ≤ d N) ∧ (∀ N, β 0 + 13 / 36 * Real.log (d N) ≤ β N) ∧
      Tendsto (fun N => β N / Real.log (d N)) atTop (𝓝 (11 / (3 * Real.pi ^ 2)))) ∧
    (∀ N : ℕ, OneBox (P * d N) (β N)) ∧
    ∃ (m : ℕ) (s : ℝ), 0 < s ∧ ∀ N : ℕ, m ≤ N →
      ∃ σ : ℝ, s / ((P * d N : ℕ) : ℝ) ^ 2 ≤ σ ∧ σ ≤ 1 / (2000 * ((P * d N : ℕ) : ℝ) ^ 2) ∧ TensionBox (P * d N) (β N) σ

end OnePage
