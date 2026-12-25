import LoopPage
import LimitPage
/-!
# YM-R110ye: the small twisted torus, all results for one sequence of lattices and for its limit, on one page

This page continues `OnePage`, `InfinitePage`, `PiPage`, `CirclesPage`, `TensionPage`, `LoopPage` (every lattice) and `LimitPage` (the limit of
zero spacing) and uses their definitions.  Those pages have a theorem each, and each theorem has its own sequences of lattices.  Here one sequence has all the
properties, and they are carried over to the limit.

The box has the sides `(x, y, l, l)` and an 't Hooft twist in the two short directions.  Lengths are measured in units of `l`, energies in units
of `1 / l`.

* `OnLattices c a b u S l β`: on **every** lattice of the sequence: the inequality `OneBox` (so the gap `1.3`, the decay of correlations and the
  infinite long plane); on all circles of length at least `c` the lowest mass is between `a` and `b`; and there is a string tension `σ` with
  `s / l² ≤ σ ≤ u / l²`, one `s > 0` for all lattices of the sequence, and the state on the infinite long plane has the area law for Wilson
  loops with the same `σ`.  From some lattice on `σ ≥ S / l²` with the given number `S`.
* `InTheLimit c a b u S l β`: the spectra of both sectors of electric flux converge on all circles of `j ≥ 6` units (`SpectrumLimit`).  In the
  limit the first level above the lowest one is between `a` and `b` on the circles `j ≥ c`; and the energy `e j` of one unit of flux on the circle
  `j` is `s j` up to `(11/8) exp (-j) / j`, with a number `s > 0`, `S ≤ s ≤ u`: **the string tension of the limit is not zero**.
* `TheoremJoint c a b u D`: there are such sequences, with arbitrarily weak bare coupling `β 0` of the coarsest lattice, and for each of them a
  subsequence with the limit.  The number `S` is `exp (-D β 0)`.
* `TheoremJointPi`: there is a constant `D`, and for every `η > 0` there is a `c`, for which this holds with `a = π - η`, `b = π + η`, `u = η`.
  So in units of the side `l` the lowest mass is close to `π`, and the string tension is close to zero but at least `exp (-D β 0)`.

**What the statement does not say.**
* The two short directions stay a torus of side 1 with a twist.  It is not a statement about `ℝ⁴`.
* The gap comes from the twist: `π` is the momentum that it forces on the lightest gluon.  It is not a dynamical mass.
* An area law in this geometry is not special to a group that is not abelian: free photons on the same torus have one.
* The limit is taken along a subsequence.  That all subsequences have the same limit is not proved.
* In the limit it is a statement about energies, not about fields.  Nothing is said about Wilson loops in the limit.
* `S = exp (-D β 0)` goes to zero when the coupling gets weaker, and `D` is far from the best constant.  That the string tension is exponentially
  small in the coupling is not claimed, only that it is as small as one likes.
-/
set_option autoImplicit false
noncomputable section
namespace OnePage
open Filter Topology MeasureTheory

/-- **The energy of one unit of electric flux in the limit** is `e` on the circle of `j` units: for all readings of the two spectra the numbers
`l log (a₀ / a₁)` tend to `e`; `a₀`, `a₁` are the largest eigenvalues without and with the flux. -/
def FluxLimit (l : ℕ → ℕ) (β : ℕ → ℝ) (j : ℕ) (e : ℝ) : Prop :=
  ∀ (ι₀ ι₁ : ℕ → Type) (a₀ : ∀ n, ι₀ n → ℝ) (t₀ : ∀ n, ι₀ n) (a₁ : ∀ n, ι₁ n → ℝ) (t₁ : ∀ n, ι₁ n),
    (∀ n, Reads (Abox (l n) 1 (β n)) (j * l n) (a₀ n) (t₀ n)) → (∀ n, Reads (Abox (l n) (-1) (β n)) (j * l n) (a₁ n) (t₁ n)) →
      Tendsto (fun n => (l n : ℝ) * Real.log (a₀ n (t₀ n) / a₁ n (t₁ n))) atTop (𝓝 e)

/-- What holds on every lattice of the sequence. -/
def OnLattices (c : ℕ) (a b u S : ℝ) (l : ℕ → ℕ) (β : ℕ → ℝ) : Prop :=
  (∀ N, OneBox (l N) (β N)) ∧ (∀ N y : ℕ, c * l N ≤ y → MassBetween (l N) (β N) y a b) ∧
    (∃ s : ℝ, 0 < s ∧ ∀ N : ℕ, ∃ (σ : ℝ) (μ : Measure ZField), s / (l N : ℝ) ^ 2 ≤ σ ∧ σ ≤ u / (l N : ℝ) ^ 2 ∧
      TensionBox (l N) (β N) σ ∧ PlaneState (l N) (β N) μ ∧ AreaLaw μ σ) ∧
    ∃ m : ℕ, ∀ N : ℕ, m ≤ N → ∀ σ : ℝ, TensionBox (l N) (β N) σ → S / (l N : ℝ) ^ 2 ≤ σ

/-- What holds in the limit of zero spacing, along the sequence `(l n, β n)`. -/
def InTheLimit (c : ℕ) (a b u S : ℝ) (l : ℕ → ℕ) (β : ℕ → ℝ) : Prop :=
  SpectrumLimit l β ∧
    (∀ ε : ℝ, (ε = 1 ∨ ε = -1) → ∀ j : ℕ, c ≤ j → ∀ r : ℕ → ℝ, LimitAt l β ε j r → Real.exp (-b) ≤ r 0 ∧ r 0 ≤ Real.exp (-a)) ∧
    ∃ (s : ℝ) (e : ℕ → ℝ), 0 < s ∧ S ≤ s ∧ s ≤ u ∧
      ∀ j : ℕ, 6 ≤ j → FluxLimit l β j (e j) ∧ |e j - s * j| ≤ 11 / 8 * Real.exp (-(j : ℝ)) / j

/-- **The small twisted torus**, on every lattice of a sequence and in the limit of zero spacing.  The first lines are those of `Lattices`. -/
def TheoremJoint (c : ℕ) (a b u D : ℝ) : Prop :=
  ∃ (C : ℝ) (k : ℕ), ∀ β₀ : ℝ, ∃ (P : ℕ) (d : ℕ → ℕ) (β : ℕ → ℝ),
    (β₀ ≤ β 0 ∧ 100 * (Real.log (β 0) ^ 2 + 1) ≤ (P : ℝ) ∧ (P : ℝ) ≤ C * Real.log (β 0) ^ k ∧
      d 0 = 1 ∧ (∀ N, 3 ^ N ≤ d N) ∧ (∀ N, β 0 + 13 / 36 * Real.log (d N) ≤ β N) ∧
      Tendsto (fun N => β N / Real.log (d N)) atTop (𝓝 (11 / (3 * Real.pi ^ 2)))) ∧
    OnLattices c a b u (Real.exp (-(D * β 0))) (fun N => P * d N) β ∧
    ∃ φ : ℕ → ℕ, StrictMono φ ∧ InTheLimit c a b u (Real.exp (-(D * β 0))) (fun n => P * d (φ n)) (fun n => β (φ n))

/-- **The lowest mass is as close to `π` and the string tension as close to zero as one likes, but the string tension is not zero**, on every
lattice and in the limit.  The constant `D` is the same for all `η`. -/
def TheoremJointPi : Prop := ∃ D : ℝ, ∀ η : ℝ, 0 < η → ∃ c : ℕ, TheoremJoint c (Real.pi - η) (Real.pi + η) η D

end OnePage
