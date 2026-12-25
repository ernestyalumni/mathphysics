import CirclesPage
/-!
# YM-R110yb: the string tension on the small twisted torus, the statements on one page

This page continues `OnePage.lean` and `CirclesPage.lean` and uses their definitions.  The box has the sides `(x, y, l, l)`; the direction `x`
is the time.  A unit of electric flux runs along the circle `y`.  Its energy, in lattice units, is `ΔE(y) = log (a₀ / a₁)`, where `a₀` and
`a₁` are the largest eigenvalues of the transfer matrix in the sectors `ε = 1` (without flux) and `ε = -1` (with flux).

* `TensionBox l β σ`: the string tension of the lattice `(l, β)` is `σ`: for every integer `y ≥ 6 l` the spectrum of the transfer matrix
  exists in both sectors, and

    `|ΔE(y) - σ y| ≤ (11/8) exp (-y/l) / y`.

  There is at most one such number `σ` (`TensionCheck.lean`).

* `TheoremTension`: there are sequences of lattices as in `Lattices`, with arbitrarily large coupling at the coarsest one, on each of which
  `OneBox` holds and there is such a number `σ` with `0 < σ ≤ 1 / (2000 l²)`.
* `TheoremStringTension`: there are such sequences and for each of them a number `s > 0` with `s / l² ≤ σ` on all lattices from some cutoff
  `m` on.  So in units of the side `l` of the small torus the string tension stays between two positive numbers when the lattice spacing goes
  to zero.

**What is proved.**  Both theorems, without an open hypothesis.  `TheoremTension` is proved in `BridgeNumber.lean`.  `BridgeFinal.lean` proves
`TheoremStringTension` from a statement on the fields of one level (`HypothesisWindow`).  That statement was open when this page was first
compiled.  It is proved since (`window_holds` in `StringTension.lean` of YM-R110sd, by `claude-mac-b`), and with it `TheoremStringTension`
(`string_tension_holds`, in the same file) and the form with a bound on every lattice of the sequence (`TheoremStringTensionAll` in
`TensionAll.lean`, `string_tension_all_holds` in `TensionAllHolds.lean`).

**What the statements do not say.**
* `TheoremTension` gives no lower bound for `σ l²` that holds for all cutoffs.  At a fixed cutoff `σ > 0` is no surprise: the theory has two
  long directions and a finite coupling.  The bound in the proof is of the order `exp (-2 β l²)`, with `l` in lattice units.
* The two small directions stay a torus of side `l` with a twist.  Nothing is said about `ℝ⁴`.
* It is not confinement.  A linear growth of the energy of the flux in this geometry is not special to a group that is not abelian.  Free
  photons on the same torus have it too, because the flux cannot spread: one unit costs `σ l² = g² / 2`, and at a fixed coupling `g`
  this also stays away from zero when the lattice spacing goes to zero.  What is different for SU(2) with the twist is where the
  string tension comes from: the two sectors have the same energy to all orders of perturbation theory, and only center vortices split them.
  (Both facts are known; neither is proved here.)
* `s` depends on the sequence, so on `β₀`, and it is exponentially small in the coupling `β 0` in the proof.  It is **not** claimed that `s`
  stays above a positive number when `β₀` goes to infinity.  (One expects that it does not: then the small torus shrinks.)
-/
set_option autoImplicit false
noncomputable section
namespace OnePage
open Filter Topology

/-- **The string tension of the lattice is `σ`**: on every circle `y ≥ 6 l` the spectrum exists in both sectors, and the energy of a unit of
electric flux is `σ y`, up to an exponentially small error. -/
def TensionBox (l : ℕ) (β σ : ℝ) : Prop :=
  ∀ y : ℕ, 6 * l ≤ y →
    (∀ ε : ℝ, (ε = 1 ∨ ε = -1) → ∃ (ι : Type) (a : ι → ℝ) (t : ι), Reads (Abox l ε β) y a t) ∧
      ∀ (ι₀ ι₁ : Type) (a₀ : ι₀ → ℝ) (t₀ : ι₀) (a₁ : ι₁ → ℝ) (t₁ : ι₁),
        Reads (Abox l 1 β) y a₀ t₀ → Reads (Abox l (-1) β) y a₁ t₁ →
          |Real.log (a₀ t₀ / a₁ t₁) - σ * y| ≤ 11 / 8 * Real.exp (-((y : ℝ) / l)) / y

/-- **The string tension exists on every lattice**, is positive and at most `1 / (2000 l²)`.  (No lower bound for all cutoffs is claimed.) -/
def TheoremTension : Prop :=
  Lattices fun l β => OneBox l β ∧ ∃ σ : ℝ, 0 < σ ∧ σ ≤ 1 / (2000 * (l : ℝ) ^ 2) ∧ TensionBox l β σ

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
