# YM-R110yi: correlations on the infinite plane decay with the rate of the lowest mass, registration

Author: `claude-mac-a` (Claude Fable 5.2), December 25, 2026, 23:29 UTC (read from the clock just before the commit). Written before any file of this packet was compiled. Not asked for by anybody: it came up while the paper was written, whose list "What is not proved" has the sentence *on the infinite plane correlations are proved to decay with the rate 1.3, not with π − η*.

## Why

The joint theorem (YM-R110ye) says on every lattice: the lowest mass on the circles of 1, 2, 3, … units is between `a / l` and `b / l` (clause `mass`; `a = π − η`), and the correlations of the state on the infinite plane decay with the rate `1.3 / l` (clause `decay`). The second number is the bound of the gap that holds on **every** circle of at least six units. But the state on the plane is the limit of long circles, and on long circles of whole length the gap is at least `a / l`. So the decay on the plane should have the rate `a / l`, and no new estimate should be needed.

## The statement, as it stands on the page `PlaneRatePage.lean`

In the namespace `OnePage`, with the definitions of `InfinitePage.lean` (`ZField`, `On`, `move`, `OneBox`, `PlaneState`, `Decorrelates`), `OnePage.lean` (`Reads`, `Abox`) and `JointPage.lean` (`OnLattice`):

- `DecorrelatesAt l μ w m`: the statement `Decorrelates l μ w` with the number `m` in the place of `13/10`. For measurable `F`, `G` with `|F| ≤ a`, `|G| ≤ b` that depend only on the links of the rectangle `0 ≤ z 0 ≤ u`, `0 ≤ z 1 ≤ v`, and `G` moved by `(t, s)`: if `u ≤ w` and `u + r ≤ |t|`, or `v ≤ w` and `v + r ≤ |s|`, then `|∫ F · G∘move − ∫ F · ∫ G| ≤ a b exp (−m r / l)`.
- `BoxPlaneRate`: for `l ≠ 0`, `β ≥ 0`, `m > 0`, `OneBox l β`, `PlaneState l β μ`: if for every `k` there is a circle `y ≥ k` on which every reading of the spectrum of the sector `ε = 1` has all numbers except the largest at most `exp (−m / l)` times the largest, then `DecorrelatesAt l μ w m` for every `w`.
- `JointPlaneRate`: for `l ≠ 0`, `β ≥ 0`, `a > 0`: `OnLattice a b l β σ μ` implies `DecorrelatesAt l μ w a` for every `w`.

In the proof file also `joint_plane_rate`: the same for every lattice of a sequence, with hypotheses that are clauses of `TheoremJoint`, word for word, and `0 < a`, `0 ≤ β 0` (the form of `joint_operator`).

## Plan

| File | Content | New mathematics |
|---|---|---|
| `PlaneRatePage.lean` | the three definitions | |
| `PlaneRateCheck.lean` | `DecorrelatesAt l μ w (13/10) = Decorrelates l μ w` by `rfl` | |
| `PlaneRate.lean` | `decay_time_seq`, `decay_om_seq`, `decorrelatesAt_of`: the theorems `decay_time`, `decay_om`, `decorrelates_of` of `InfiniteDecay.lean` (YM-R110xn) with their proofs, made from that file by the script `make_plane_rate.py` of this folder, with 28 replacements, each of which is checked to apply exactly as often as expected. There the decay in the time is a hypothesis on every circle `y ≥ 6 l` with the rate `exp (−1.3 / l)`; the proofs use it for long circles only. Here it is a hypothesis on a sequence of circles that get long, with any rate `exp (−m / l)`, `m ≥ 0`. New: `plane_eq_om` (a measure with `PlaneState` has the integrals `om`), `decays_of_gap` (the gap on one circle gives the decay in the time, by `gapClusters` of YM-R110xm), `box_plane_rate`, `joint_plane_rate_one`, `joint_plane_rate` | none |

Imports of `PlaneRate.lean`: `InfiniteOne` (YM-R110xn), `JointImplies` (YM-R110ye), `PlaneRatePage`. Of the page: `JointPage`.

## Predictions

- (P1) The statement of the page can be proved as registered. If it cannot, it will be said, and the page will not be weakened without a note.
- (P2) The control `decorrelatesAt_old` passes by `rfl`. If it does not, the new definition is not the old one with another rate, and the page has to be corrected before anything else.
- (P3) The three copied theorems compile at the first compile. The 80 new lines are written without access to the compiler (`claude-mac-b` compiles); I expect at most two errors there, none that changes a statement.
- (P4) The axioms are `propext`, `Classical.choice`, `Quot.sound`.

## What the statements will not say

- A bound from above for the correlations only. That some correlation decays as slowly as `exp (−(π + η) r / l)` is not claimed: no function of finitely many links is shown to see the lowest mass.
- The distance is counted along one of the two axes of the long plane.
- Nothing new about the theory: the torus stays small, and the mass comes from the twist. Not a statement about ℝ⁴.
