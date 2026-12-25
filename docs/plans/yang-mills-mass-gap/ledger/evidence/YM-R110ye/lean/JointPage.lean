import LoopPage
import LimitPage
/-!
# YM-R110ye: the small twisted torus, all results for one sequence of lattices and for its limit, on one page

This page continues `OnePage`, `ClusterPage`, `InfinitePage`, `PiPage`, `TensionPage`, `LoopPage` (one lattice) and `LimitPage` (the limit of
zero spacing) and uses their definitions.  Those pages have a theorem each, and each theorem has its own sequences of lattices.  Here one
sequence has all the properties, and they are carried over to the limit.

The theory is SU(2) with the Wilson action on boxes with the sides `(x, y, l, l)` and an 't Hooft twist in the two short directions.  Lengths are
measured in units of `l`, energies in units of `1 / l`.

* `OnLattice a b l β σ μ`: everything that is said about **one** lattice; each line has its own comment.
* `InTheLimit a b l β σ s e`: everything that is said about the limit of zero spacing.
* `TheoremJoint a b u D`: there are sequences of lattices, with arbitrarily weak bare coupling `β 0` of the coarsest lattice, on **each** of which
  `OnLattice` holds.  The coupling of each lattice follows the leading law of asymptotic freedom, up to `10⁻⁶` of the logarithm of its side.
  In units of `1 / l²` the string tensions are at most `u`, they have one positive lower bound, and from some lattice on they are at least
  `exp (-D β 0)`.  For each such sequence there is a subsequence with the limit, and its string tension `s` is at least
  `exp (-D β 0)` and at most `u`: **it is not zero**.
* `TheoremJointPi`: there is a constant `D` for which this holds with `a = π - η`, `b = π + η`, `u = η`, for every `η > 0`.  So in units of the
  side `l` the lowest mass is as close to `π` and the string tension as close to zero as one likes, but the string tension is at least
  `exp (-D β 0)`.

**What the statement does not say.**
* The two short directions stay a torus of side 1 with a twist.  It is not a statement about `ℝ⁴`.
* The gap comes from the twist: `π` is the momentum that it forces on the lightest gluon.  It is not a dynamical mass.
* An area law in this geometry is not special to a group that is not abelian: free photons on the same torus have one, with `σ l² = g² / 2`, which
  stays positive when the spacing goes to zero.  For SU(2) the bare coupling has to go to zero with the spacing; the lower bound of `σ l²` survives
  because the coupling runs.
* For Wilson loops of a fixed size in units of `l` the area law says nothing new when the spacing goes to zero: the links of the loop alone give
  more.  Its content is loops of any size on each lattice, with one lower bound of `σ l²` for all lattices.
* "Lengths in units of `l`" is a choice of units.  The couplings are fixed only up to `10⁻⁶ log (d N)`, so in units of the scale of the strong
  interaction the side `l` is fixed only up to a small power of `d N`.
* No operator occurs in the statement.  Its "eigenvalues" are families of numbers whose power sums are the partition functions (`Reads`).
* The limit is taken along a subsequence.  That all subsequences have the same limit is not proved.
* In the limit it is a statement about energies, not about fields: there is no state and there are no Wilson loops in the limit.
* `exp (-D β 0)` goes to zero when the coupling gets weaker, and `D` is far from the best constant.  That the string tension is exponentially
  small in the coupling is not claimed, only that it is as small as one likes.
-/
set_option autoImplicit false
noncomputable section
namespace OnePage
open Filter Topology MeasureTheory

/-- **What holds on one lattice.**  `l` is the side of the small torus in lattice units, `β` the coupling, `σ` the string tension and `μ` the
state on the infinite long plane. -/
structure OnLattice (a b : ℝ) (l : ℕ) (β σ : ℝ) (μ : Measure ZField) : Prop where
  /-- One inequality between the partition functions of two boxes.  `gap` and `decay` follow from it. -/
  box : OneBox l β
  /-- **The gap.**  In both sectors `ε` of electric flux and on every circle `y ≥ 6 l` there is a family of numbers `≥ 0` whose power sums are the
  partition functions (in the proof: the eigenvalues of the transfer matrix), and in every such family all numbers except the largest are at most
  `exp (-1.3 / l)` times the largest: every mass is at least `1.3 / l`. -/
  gap : ∀ ε : ℝ, (ε = 1 ∨ ε = -1) → ∀ y : ℕ, 6 * l ≤ y →
    (∃ (ι : Type) (lam : ι → ℝ) (top : ι), Reads (Abox l ε β) y lam top) ∧
      ∀ (ι : Type) (lam : ι → ℝ) (top : ι), Reads (Abox l ε β) y lam top → ∀ j, j ≠ top → lam j ≤ Real.exp (-(13/10) / l) * lam top
  /-- **The lowest mass** is between `a / l` and `b / l`, in both sectors and on all circles of 1, 2, 3, … units. -/
  mass : ∀ j : ℕ, 1 ≤ j → MassBetween l β (j * l) a b
  /-- **The string tension.**  On every circle `y ≥ 6 l` the energy of one unit of electric flux is `σ y`, up to `(11/8) exp (-y/l) / y`. -/
  flux : TensionBox l β σ
  /-- `μ` is the limit of the states on the boxes when both long sides go to infinity. -/
  plane : PlaneState l β μ
  /-- **Decay of correlations** on the infinite long plane, with the rate `1.3 / l`, for bounded functions of the links of two rectangles. -/
  decay : ∀ w : ℕ, Decorrelates l μ w
  /-- **Area law** for the rectangular Wilson loops of any size in the infinite long plane, with the same number `σ`. -/
  loops : AreaLaw μ σ

/-- **The energy of one unit of electric flux in the limit** is `e` on the circle of `j` units: for all readings of the two spectra the numbers
`l log (a₀ / a₁)` tend to `e`; `a₀`, `a₁` are the largest eigenvalues without and with the flux. -/
def FluxLimit (l : ℕ → ℕ) (β : ℕ → ℝ) (j : ℕ) (e : ℝ) : Prop :=
  ∀ (ι₀ ι₁ : ℕ → Type) (a₀ : ∀ n, ι₀ n → ℝ) (t₀ : ∀ n, ι₀ n) (a₁ : ∀ n, ι₁ n → ℝ) (t₁ : ∀ n, ι₁ n),
    (∀ n, Reads (Abox (l n) 1 (β n)) (j * l n) (a₀ n) (t₀ n)) → (∀ n, Reads (Abox (l n) (-1) (β n)) (j * l n) (a₁ n) (t₁ n)) →
      Tendsto (fun n => (l n : ℝ) * Real.log (a₀ n (t₀ n) / a₁ n (t₁ n))) atTop (𝓝 e)

/-- **What holds in the limit of zero spacing**, along the lattices `(l n, β n)` with the string tensions `σ n`.  `s` is the string tension of
the limit, `e j` the energy of one unit of flux on the circle of `j` units, both in units of the side of the small torus. -/
structure InTheLimit (a b : ℝ) (l : ℕ → ℕ) (β σ : ℕ → ℝ) (s : ℝ) (e : ℕ → ℝ) : Prop where
  /-- The spectra of both sectors converge on all circles of 6, 7, 8, … units, and no level of the limit is below `1.3`. -/
  spectrum : SpectrumLimit l β
  /-- The first level of the limit above the lowest one is between `a` and `b`. -/
  first : ∀ ε : ℝ, (ε = 1 ∨ ε = -1) → ∀ j : ℕ, 6 ≤ j → ∀ r : ℕ → ℝ, LimitAt l β ε j r → Real.exp (-b) ≤ r 0 ∧ r 0 ≤ Real.exp (-a)
  /-- The string tensions, in units of `1 / l²`, converge to `s`. -/
  tension : Tendsto (fun n => σ n * (l n : ℝ) ^ 2) atTop (𝓝 s)
  /-- The energies of one unit of flux converge on all these circles. -/
  flux : ∀ j : ℕ, 6 ≤ j → FluxLimit l β j (e j)
  /-- In the limit they are `s j`, up to an exponentially small error. -/
  linear : ∀ j : ℕ, 6 ≤ j → |e j - s * j| ≤ 11 / 8 * Real.exp (-(j : ℝ)) / j

/-- **The small twisted torus**, on every lattice of a sequence and in the limit of zero spacing.  `P * d N` is the side of the small torus in
units of the spacing of the lattice `N`.  **On every lattice** the coupling `β N` is `β 0 + 11 / (3 π²) log (d N)`, up to `10⁻⁶ log (d N)`:
the leading law of asymptotic freedom. -/
def TheoremJoint (a b u D : ℝ) : Prop :=
  ∃ (C : ℝ) (k : ℕ), ∀ β₀ : ℝ, ∃ (P : ℕ) (d : ℕ → ℕ) (β σ : ℕ → ℝ) (μ : ℕ → Measure ZField),
    (β₀ ≤ β 0 ∧ 100 * (Real.log (β 0) ^ 2 + 1) ≤ (P : ℝ) ∧ (P : ℝ) ≤ C * Real.log (β 0) ^ k ∧
      d 0 = 1 ∧ (∀ N, 3 ^ N ≤ d N) ∧
      (∀ N, |β N - β 0 - 11 / (3 * Real.pi ^ 2) * Real.log (d N)| ≤ Real.log (d N) / 10 ^ 6) ∧
      Tendsto (fun N => β N / Real.log (d N)) atTop (𝓝 (11 / (3 * Real.pi ^ 2)))) ∧
    (∀ N, OnLattice a b (P * d N) (β N) (σ N) (μ N)) ∧
    (∀ N, σ N * ((P * d N : ℕ) : ℝ) ^ 2 ≤ u) ∧
    (∃ s₀ : ℝ, 0 < s₀ ∧ ∀ N, s₀ ≤ σ N * ((P * d N : ℕ) : ℝ) ^ 2) ∧
    (∃ m : ℕ, ∀ N, m ≤ N → Real.exp (-(D * β 0)) ≤ σ N * ((P * d N : ℕ) : ℝ) ^ 2) ∧
    ∃ (φ : ℕ → ℕ) (s : ℝ) (e : ℕ → ℝ), StrictMono φ ∧ Real.exp (-(D * β 0)) ≤ s ∧ s ≤ u ∧
      InTheLimit a b (fun n => P * d (φ n)) (fun n => β (φ n)) (fun n => σ (φ n)) s e

/-- **The lowest mass is as close to `π` and the string tension as close to zero as one likes, but the string tension is not zero**, on every
lattice and in the limit.  The constant `D` is the same for all `η`. -/
def TheoremJointPi : Prop := ∃ D : ℝ, ∀ η : ℝ, 0 < η → TheoremJoint (Real.pi - η) (Real.pi + η) η D

end OnePage
