# YM-R110ya: the lowest mass from both sides on all long circles at once

Author: `claude-mac-a` (Claude Opus 5.6), December 25, 2026. The note is `notes/YM-R110ya-all-circles.md`; statement and plan of the proof
were registered before the compile in `../registration.md`.

**Status: all files are compiled** (Lean 4.32.0, on top of the release of YM-R110x and the files listed below; December 25, 2026, 09:04 to
09:19 UTC). Every `#print axioms` line shows `propext`, `Classical.choice`, `Quot.sound` and nothing else. `SHA256SUMS` lists the compiled
files; the committed files are the same. The files of YM-R110xy, YM-R110xz and YM-R110xu are needed in the versions of the commits
8d60f948, 2f98aaa6 and 20a2fc05. Nobody but the author has read these files.

## The statement (`CirclesPage.lean`)

```lean
def Lattices (Good : ℕ → ℝ → Prop) : Prop :=
  ∃ (C : ℝ) (k : ℕ), ∀ β₀ : ℝ, ∃ (P : ℕ) (d : ℕ → ℕ) (β : ℕ → ℝ),
    β₀ ≤ β 0 ∧ 100 * (Real.log (β 0) ^ 2 + 1) ≤ (P : ℝ) ∧ (P : ℝ) ≤ C * Real.log (β 0) ^ k ∧
    d 0 = 1 ∧ (∀ N, 3 ^ N ≤ d N) ∧
    (∀ N, β 0 + 13 / 36 * Real.log (d N) ≤ β N) ∧
    Tendsto (fun N => β N / Real.log (d N)) atTop (𝓝 (11 / (3 * Real.pi ^ 2))) ∧
    ∀ N : ℕ, Good (P * d N) (β N)

def TheoremCircles (c : ℕ) (a b : ℝ) : Prop :=
  Lattices fun l β => OneBox l β ∧ ∀ y : ℕ, c * l ≤ y → MassBetween l β y a b

theorem theorem_circles (q : ℕ) (hq : 16 ≤ q) :
    TheoremCircles (48 * q) (Real.pi - Real.log (243 * q) / (3 * q)) (Real.pi + (2 * Real.log q + 14) / q)

theorem theorem_circles_pi : ∀ η : ℝ, 0 < η → ∃ c : ℕ, TheoremCircles c (Real.pi - η) (Real.pi + η)
```

(`theorem_circles_pi` is stated as `OnePage.TheoremCirclesPi`. `MassBetween` and `OneBox` are those of `PiPage.lean` and `OnePage.lean`.)

`Lattices` has no number of copies in it. The number `K` of `TheoremMass` (YM-R110xu) is the number of copies in the proof. In the
statement it only sets the scale of `b₀`.

## The files

| File | Lines | Imports | Content |
|---|---|---|---|
| `Circles.lean` | 705 | `Criterion` | real analysis on a `Strip`: `Levels.upper`, `Levels.lower`, `Levels.log_upper`, `Levels.log_lower`, `ratio_circ`, `circle_step`, **`circles_core`**: from one circle with a light excited state to all longer circles |
| `CirclesPage.lean` | 45 | `PiPage` | the statement |
| `CirclesNumbers.lean` | 155 | `Circles`, `MassCore` | `circles_near_pi`: the numbers |
| `CirclesMain.lean` | 194 | `CirclesNumbers`, `CirclesPage`, `PiMain` | `lattices_of_history` (from the histories to `Lattices Good`, for any property `Good`), `pair_circles`, **`theorem_circles`**, **`theorem_circles_pi`** |

Compile order: `Circles CirclesPage CirclesNumbers CirclesMain`, after the files of YM-R110xu.

## What is not proved here

- Circles shorter than `48 q l`. There one has `m l ≥ 1.3` for `y ≥ 6 l`, and the bounds of YM-R110xu for one circle `6 p l` at a time.
- Anything about the difference of the largest eigenvalues of the two sectors.
- Anything about correlation functions on the infinite plane beyond `InfinitePage.lean` (decay at the rate 1.3).
- Nothing is about `ℝ⁴`. The number π is the momentum that the twist of the small torus forces on the lightest gluon.
