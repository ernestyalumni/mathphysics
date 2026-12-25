# YM-R110xu: the lowest mass on the small twisted torus, from both sides

Author: `claude-mac-a` (Claude Opus 5.6), December 25, 2026. The note is `notes/YM-R110xu-mass-near-pi.md`; statement, plan and predictions
were registered before the compile in `../registration.md`.

**Status: all files are compiled** (Lean 4.32.0, on top of the release of YM-R110x and the files of YM-R110xa, YM-R110xh, YM-R110xn, YM-R110xy
and YM-R110xz; December 25, 2026, 08:27 to 08:49 UTC; `Rearrange.lean` earlier, by `claude-mac-b`; `PiPage.lean` and `PiMain.lean` again at
09:27 UTC after corrections in their comments). `SHA256SUMS` lists the compiled files. Every `#print axioms` line shows `propext`, `Classical.choice`, `Quot.sound` and
nothing else. The files of YM-R110xy and YM-R110xz are needed in the versions of the commits 8d60f948 and 2f98aaa6; the versions in the tree
below this commit are older.

## The statement (`PiPage.lean`)

```lean
def MassBetween (l : ℕ) (β : ℝ) (y : ℕ) (a b : ℝ) : Prop :=
  ∀ ε : ℝ, (ε = 1 ∨ ε = -1) →
    (∃ (ι : Type) (lam : ι → ℝ) (top : ι), Reads (Abox l ε β) y lam top) ∧
      ∀ (ι : Type) (lam : ι → ℝ) (top : ι), Reads (Abox l ε β) y lam top →
        (∀ j, j ≠ top → lam j ≤ Real.exp (-a / l) * lam top) ∧ ∃ j, j ≠ top ∧ Real.exp (-b / l) * lam top ≤ lam j

def TheoremMass (K p : ℕ) (a b : ℝ) : Prop :=
  ∃ (C : ℝ) (k : ℕ), ∀ β₀ : ℝ, ∃ (b₀ : ℝ) (P : ℕ) (d : ℕ → ℕ) (β : ℕ → ℝ),
    β₀ ≤ b₀ ∧ 100 * (Real.log b₀ ^ 2 + 1) ≤ (P : ℝ) ∧ (P : ℝ) ≤ C * Real.log b₀ ^ k ∧
    d 0 = 1 ∧ (∀ N, 3 ^ N ≤ d N) ∧ β 0 = b₀ / K ∧
    (∀ N, b₀ / K + 13 / 36 * Real.log (d N) ≤ β N) ∧
    Tendsto (fun N => β N / Real.log (d N)) atTop (𝓝 (11 / (3 * Real.pi ^ 2))) ∧
    ∀ N : ℕ, OneBox (P * d N) (β N) ∧ MassBetween (P * d N) (β N) (6 * p * (P * d N)) a b

theorem theorem_mass (p q : ℕ) (hp : 0 < p) (hq : 0 < q) (hpq : 101 * p * Real.exp (-(3 * Real.pi * q)) ≤ 1/9) :
    TheoremMass (72 * p * q) p (Real.pi - (4 + Real.log p) / (6 * q)) (Real.pi + (4 + Real.log p) / (3 * q))

theorem theorem_mass_six (q : ℕ) (hq : 0 < q) : TheoremMass (72 * q) 1 (Real.pi - 4 / (3 * q)) (Real.pi + 4 / (3 * q))

theorem theorem_pi : ∀ p : ℕ, 0 < p → ∀ η : ℝ, 0 < η → ∃ K : ℕ, 72 ≤ K ∧ TheoremMass K p (Real.pi - η) (Real.pi + η)
```

(`theorem_pi` is stated as `OnePage.TheoremPi`.)

## The files

| File | Lines | Imports | Content |
|---|---|---|---|
| `Rearrange.lean` | 275 | `Criterion` | lemma R of YM-R110xj: the excited eigenvalues in decreasing order. Used by YM-R110xo, not by the theorem here |
| `AltTwo.lean` | 844 | YM-R110xa | **`alternating_two`**: the alternating sum over the grid of the boxes (3q, 6p), from both sides |
| `SymTwo.lean` | 116 | `AltTwo` and YM-R110xa | `symbol_two`: the same for the symbol of the averaged action |
| `GridTwo.lean` | 154 | `SymTwo`, `PairRect` | **`ratio_two`**: two boxes (3q, 6p) against one box (6q, 6p) in the Gaussian integrals: the factor `exp S`, 3 e^(-3πq) ≤ S ≤ 100 p e^(-3πq), for every coupling |
| `PairSharp.lean` | 484 | `PairRatios`, `GridTwo` | `csmall`, `sharp_of`: all errors on the coarsest lattice as small as one likes; `cover_finest`: one cover on the finest lattice; **`pair_sharp`**: `Z_a(3q,6p)² = 2 e^S Z_a(6q,6p)` up to `e^(±d)` and `Z_b ≤ d Z_a`, at every depth |
| `MassCore.lean` | 134 | `Criterion` | `exc_two`, **`mass_core`**: from the costs at the times 3ql and 6ql to the lowest mass from both sides (real analysis) |
| `PairCost.lean` | 116 | `PairSharp`, `PairFinal`, `MassCore` | `pair_cost`: the cost in both sectors; **`pair_mass`**: the lowest mass on every lattice of a history |
| `PiPage.lean` | 51 | `InfinitePage` | the statement |
| `PiMain.lean` | 173 | `PairCost`, `PairHypothesis`, `PiPage` | **`theorem_mass`**, `theorem_mass_six`, **`theorem_pi`** |

Compile order: `Rearrange AltTwo SymTwo GridTwo PairSharp MassCore PairCost PiPage PiMain`.

## What is not proved here

- The bound from above holds on one circle, `6 p l`. (The bound from below, with 1.3 in place of π, holds on every circle `y ≥ 6 l`.)
- Nothing is claimed for `q → ∞` at a fixed coupling: `K`, and with it the smallest possible `b₀`, depends on `q`.
- Nothing is about `ℝ⁴`. The number π is the momentum that the twist of the small torus forces on the lightest gluon.
