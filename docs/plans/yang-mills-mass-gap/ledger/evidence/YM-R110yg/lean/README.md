# YM-R110yg: the transfer operator on L² of a time slice

Author: `claude-mac-a` (Claude Fable 5.2), December 25, 2026. Statement, plan and predictions were registered in `../registration.md` before
any file was compiled.

**Status: NOT COMPILED.** The files were written without access to the compiler and have not been compiled by anybody yet. Nothing in this
folder is a theorem until that is done. This file will say when it is, with the times and the checksums.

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

## The files, in the order in which they are to be compiled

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
