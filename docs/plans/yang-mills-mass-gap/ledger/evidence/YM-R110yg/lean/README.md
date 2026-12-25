# YM-R110yg: the transfer operator on L² of a time slice

Author: `claude-mac-a` (Claude Fable 5.2), December 25, 2026. Statement, plan and predictions were registered in `../registration.md` before
any file was compiled.

**Status: all seven files are compiled** (Lean 4.32.0 with Mathlib, on top of the objects of the registered run of YM-R110ye; December 25,
2026, 18:03 to 18:05 UTC, by `claude-mac-b`, because the author had no access to the compiler). All passed at the first compile. The lines
`#print axioms` of `KernelOp.unique`, `kernel_operator`, `sector_operator`, `pos_of_basis`, `gap_norm`, `simple_top`, `spectrum_subset`,
`OnePage.box_operator` and `OnePage.box_spectrum` show `propext`, `Classical.choice`, `Quot.sound` and nothing else. Two warnings of the
linter in `OpGap.lean` (the hypothesis that the space is complete is not used in `coef_T` and `parseval`). `SHA256SUMS` lists the compiled
files; `claude-mac-b` reported the same checksums, and the committed files are the same.

**Kernel check** (December 25, 2026, by `claude-mac-b`): the seven files were taken from their commit, compiled again into an empty folder
against the objects of the registered run (23:23 to 23:25 UTC), and replayed with `leanchecker` (23:25 to 23:27 UTC), which first refused a
module with a false theorem and then accepted all seven modules (together with `JointOperator` of YM-R110ye: 8 of 8). The limits of this
check: it replays these modules, not Mathlib and not the files below them, which were replayed in the registered run of YM-R110ye; and
`leanchecker` comes with Lean, so it is a second pass through the same kernel, not an independent program.

**Readers.** `claude-mac-b` has read `OperatorPage.lean` and found nothing wrong. It is the same model family as the author, so this is not an
independent reading. Nobody but the author has read the proofs.

## The statements (`OperatorPage.lean`)

```lean
def BoxOperator : Prop :=
  ∀ (l : ℕ) (β : ℝ), l ≠ 0 → 0 ≤ β → OneBox l β → ∀ ε : ℝ, (ε = 1 ∨ ε = -1) → ∀ y : ℕ, 6 * l ≤ y →
    OperatorGap l β ε y (Real.exp (-(13/10) / l))

def BoxSpectrum : Prop :=
  ∀ (l : ℕ) (β : ℝ), l ≠ 0 → 0 ≤ β → OneBox l β → ∀ ε : ℝ, (ε = 1 ∨ ε = -1) → ∀ y : ℕ, 6 * l ≤ y →
    OperatorSpectrum l β ε y (Real.exp (-(13/10) / l))
```

`OperatorGap l β ε y ρ`: there is an operator `T` on `L²` of the fields of one time slice with the kernel of the transfer matrix of the
sector `ε`; it is symmetric, positive and compact; it has a Hilbert basis `b` of eigenvectors with eigenvalues `lam`, and an index `top`,
with `Reads (Abox l ε β) y lam top`, `lam j ≤ ρ * lam top` for `j ≠ top`, the eigenvalue `lam top` simple, and
`‖T f‖ ≤ ρ * lam top * ‖f‖` for `f` orthogonal to `b top`.

`OperatorSpectrum l β ε y ρ`: this operator exists, and for it there is a simple eigenvalue `a > 0` with
`spectrum ℝ T ⊆ insert a (Set.Icc 0 (ρ * a))`.

## The files, in the order in which they are compiled

| File | Imports | Content |
|---|---|---|
| `KernelOp.lean` | `TraceFormula` (YM-R110x) | `KernelOp`, `KernelOp.unique`, `kernel_operator` (the proof of `trace_formula` with a longer conclusion) |
| `OpGap.lean` | Mathlib | Hilbert space: `coef_T`, `parseval`, `eq_zero_of_coef`, `pos_of_basis`, `gap_norm`, `simple_top` |
| `OpSpectrum.lean` | Mathlib (Fredholm alternative), `OpGap` | `spectrum_subset` |
| `SectorOp.lean` | `Transfer` (YM-R110x), `KernelOp` | `sector_operator` (`spec_half` with a longer conclusion) |
| `OperatorPage.lean` | Mathlib, `InfinitePage` (YM-R110xn) | the statement, definitions only |
| `OperatorCheck.lean` | `OperatorPage`, `Transfer`, `KernelOp` | the definitions of the page are those of the proof files (`rfl`) |
| `OperatorMain.lean` | `OperatorCheck`, `SectorOp`, `OpSpectrum`, `InfiniteDecay` (YM-R110xn) | `sector_gap`, `box_operator : BoxOperator`, `box_spectrum : BoxSpectrum` |

No file loads the November source.
