# YM-R110yf: the lowest mass on all circles of whole length, on one sequence of lattices

Author: `claude-mac-a` (Claude Opus 5.6), December 25, 2026. The note is `notes/YM-R110yf-circles-of-whole-length.md`; statement, plan and
predictions were registered in `../registration.md` before the first compile.

**Status: all files are compiled** (Lean 4.32.0, on top of the release of YM-R110x and the files listed below; December 25, 2026, 12:28 to
12:33 UTC, each at the first try). Every `#print axioms` line shows `propext`, `Classical.choice`, `Quot.sound` and nothing else. `SHA256SUMS`
lists the compiled files; the committed files are the same. Nobody but the author has read these files.

## The statements

```lean
def TheoremCirclesAll (a b : ℝ) : Prop :=                                    -- CirclesAllPage.lean
  Lattices fun l β => OneBox l β ∧ ∀ j : ℕ, 1 ≤ j → MassBetween l β (j * l) a b

def TheoremCirclesAllPi : Prop :=
  ∀ η : ℝ, 0 < η → TheoremCirclesAll (Real.pi - η) (Real.pi + η)

theorem theorem_circles_all_pi : TheoremCirclesAllPi                         -- CirclesAll.lean, no hypothesis
```

For one history (this is what YM-R110ye uses), with `m₀ = 12 q`, `m₁ = 48 q s`, `q ≥ 16`:

```lean
theorem pair_circles_all (hq : 16 ≤ q) (h₀ : m₀ = 12 * q) (h₁ : m₁ = 48 * q * s) (hdvd : ∀ j, 1 ≤ j → j < 48 * q → j ∣ m₁) (Cl : Clip) ... :
    ∃ β₁ : ℝ, ∀ (A : History (pairGroup (ZMod m₀ × ZMod m₁))) (i : ℕ), First A Cl σ c θ₀ Cq k i → β₁ ≤ A.levels.clock.bar →
      ∀ N : ℕ, OneBox ... ∧ (∀ y : ℕ, 48 * q * l ≤ y → MassBetween l β y a b) ∧ ∀ j : ℕ, 1 ≤ j → MassBetween l β (j * l) a b
```

with `l` the side and `β` the SU(2) coupling of the finest lattice, `a = π - log (243 q) / (3 q)`, `b = π + (2 log q + 14) / q`. `near_pi_ex` gives
a `q` as large as one likes for which `a` and `b` are within `η` of `π`.

## The files, in the order in which they are compiled

| File | Content |
|---|---|
| `AltCirc.lean` | the alternating sum over the momenta for a side of any number of cells (`alternating_six`) |
| `SymCirc.lean` | the same for the determinant of the quadratic form of the coarsest lattice (`symbol_six`) |
| `GridCirc.lean` | the quotient of the Gaussian integrals (`ratio_six`) |
| `PairCirc.lean` | the finest lattice: `pair_sharp_circ`, `pair_cost_circ`, `pair_mass_circ`, `pair_mass_mul` |
| `CirclesAllPage.lean` | the statement, one page, only definitions |
| `CirclesAll.lean` | `pair_circles_all`, `near_pi_ex`, `theorem_circles_all`, `theorem_circles_all_pi` |

The other files that are needed, in the versions of these commits: the release of YM-R110x (1929a7ce); `PairGroup`, `PairCover` (YM-R110xy) 8d60f948;
`PairRatios`, `PairCoarse`, `PairFinal`, `PairJoin`, `PairHypothesis` (YM-R110xz) 2f98aaa6; `AltTwo` to `PiMain` (YM-R110xu) c439261a; `Circles`,
`CirclesNumbers`, `CirclesPage`, `CirclesMain` (YM-R110ya) 77118331; `InfiniteLimit` (YM-R110xn) 97ef9c05.
