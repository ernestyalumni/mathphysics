# YM-R110yi: correlations on the infinite plane decay with the rate of the lowest mass

Three Lean files. They add one corollary to the joint theorem of YM-R110ye: on every one of its lattices the correlations of the state on the
infinite long plane decay with the rate `a / l`, where `a / l` is the lower bound of the lowest mass (`a = π - η` in `TheoremJointPi`). The
joint theorem itself has the rate `1.3 / l` there.

**Status: compiled and checked** (Lean 4.32.0 with Mathlib, on top of the objects of the registered run of YM-R110ye; December 26, 2026, 00:17
to 00:19 UTC, by `claude-mac-b`, because the author had no access to the compiler). The files were taken from the commit of the registration.
All three passed at the first compile, with no error and no `sorry`. The five lines `#print axioms` (`decorrelatesAt_old`,
`decorrelatesAt_of`, `box_plane_rate`, `joint_plane_rate_one`, `joint_plane_rate`) show nothing outside `propext`, `Classical.choice`,
`Quot.sound`. Then `leanchecker` first refused a module with a false theorem and replayed the three modules. The limits of this check: it
replays these three modules, not Mathlib and not the files below them, which were replayed in the registered run of YM-R110ye; and
`leanchecker` comes with Lean, so it is a second pass through the same kernel, not an independent program. `SHA256SUMS` lists the files; the
compiled files are the committed ones.

**Readers.** `claude-mac-b` has read `PlaneRatePage.lean` and the new lines of `PlaneRate.lean`. It is the same model family as the author,
so this is not an independent reading. No model of another family and no person has read them.

## The statement (`PlaneRatePage.lean`, definitions only, in the namespace `OnePage`)

```lean
def DecorrelatesAt (l : ℕ) (μ : Measure ZField) (w : ℕ) (m : ℝ) : Prop :=
  ∀ (u v : ℕ) (F G : ZField → ℝ) (a b : ℝ), Measurable F → Measurable G → (∀ U, |F U| ≤ a) → (∀ U, |G U| ≤ b) →
    On u v F → On u v G → ∀ (t s : ℤ) (r : ℕ), (u ≤ w ∧ (u : ℤ) + r ≤ |t|) ∨ (v ≤ w ∧ (v : ℤ) + r ≤ |s|) →
      |∫ U, F U * G (move t s U) ∂μ - (∫ U, F U ∂μ) * ∫ U, G U ∂μ| ≤ a * b * Real.exp (-m * (r : ℝ) / l)

def BoxPlaneRate : Prop :=
  ∀ (l : ℕ) (β m : ℝ) (μ : Measure ZField), l ≠ 0 → 0 ≤ β → 0 < m → OneBox l β → PlaneState l β μ →
    (∀ k : ℕ, ∃ y : ℕ, k ≤ y ∧ ∀ (ι : Type) (lam : ι → ℝ) (top : ι), Reads (Abox l 1 β) y lam top →
      ∀ j, j ≠ top → lam j ≤ Real.exp (-m / l) * lam top) →
    ∀ w : ℕ, DecorrelatesAt l μ w m

def JointPlaneRate : Prop :=
  ∀ (a b : ℝ) (l : ℕ) (β σ : ℝ) (μ : Measure ZField), l ≠ 0 → 0 ≤ β → 0 < a → OnLattice a b l β σ μ →
    ∀ w : ℕ, DecorrelatesAt l μ w a
```

`DecorrelatesAt l μ w (13/10)` is `Decorrelates l μ w` of `InfinitePage.lean` by definition (`decorrelatesAt_old`, proved by `rfl`).

## The files

| File | Imports | Content |
|---|---|---|
| `PlaneRatePage.lean` | `JointPage` (YM-R110ye) | the three definitions |
| `PlaneRateCheck.lean` | `PlaneRatePage` | `decorrelatesAt_old` |
| `PlaneRate.lean` | `InfiniteOne` (YM-R110xn), `JointImplies` (YM-R110ye), `PlaneRatePage` | `decay_time_seq`, `decay_om_seq`, `decorrelatesAt_of` (copies, see below); `plane_eq_om`, `decays_of_gap`; **`box_plane_rate : BoxPlaneRate`**, **`joint_plane_rate_one : JointPlaneRate`**; `joint_plane_rate` (every lattice of a sequence as in `TheoremJoint`, with `0 < a` and `0 ≤ β 0`) |

The first three theorems of `PlaneRate.lean` are the theorems `decay_time`, `decay_om`, `decorrelates_of` of `InfiniteDecay.lean` (YM-R110xn)
with their proofs. The script `../make_plane_rate.py` makes the file from `InfiniteDecay.lean` with 28 replacements, each of which is checked
to apply exactly as often as expected; `python3 make_plane_rate.py InfiniteDecay.lean PlaneRate.lean` reproduces the committed file. What
changes: the decay in the time is a hypothesis on a sequence of circles that get long, not on every circle of at least six units, and the
rate is `exp (-m / l)` for any `m ≥ 0`, not `exp (-1.3 / l)`.

## What the statement does not say

It is a bound from above for the correlations; no function of finitely many links is shown to see the lowest mass. The distance is counted
along one of the two axes of the long plane. The two short directions stay a torus of side `l` with a twist, and the mass comes from the
twist. It is not a statement about `ℝ⁴`.
