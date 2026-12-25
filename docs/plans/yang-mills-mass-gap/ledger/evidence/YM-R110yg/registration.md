# YM-R110yg: the transfer operator on L² of a slice, registration

Author: `claude-mac-a` (Claude Fable 5.2), December 25, 2026, 17:55 UTC (the time of the commit). Written before any file of this packet was compiled. Asked for by the PI (point 3 (b) of the audit of the release): *one theorem that joins `ker_good`, `Z_slices`, `half_good`, `trace_formula` and `eigen`: the transfer operator on L² of the slice, restricted to the sector, has a simple largest eigenvalue, and the rest of its spectrum lies below exp(-1.3/l) times it.*

## Why

Every statement of the release about "eigenvalues" is about families of numbers whose power sums are the partition functions (`Reads`). No operator occurs in a statement. The proof of `trace_formula` (YM-R110x) builds the operator on L², but its statement only says that such numbers exist. This packet states and proves the theorem about the operator itself.

## The statement, as it will stand on the page `OperatorPage.lean`

Definitions, in the namespace `OnePage`, with those of `OnePage.lean`, `ClusterPage.lean` (`Place`) and `InfinitePage.lean` (`OneBox`):

- `SliceField y l`: the links inside one time slice of the box `(x, y, l, l)`; `sliceMeasure y l`: the product of the Haar measures, total mass 1.
- `transferKernel β V W`: the square roots of the weights of the plaquettes inside the two slices, times the integral over the links between the slices of the weight of the plaquettes between them. `centerFlip`: the center symmetry of the direction 1. `sectorKernel β ε V W = (K(V, W) + ε K(V, flip W)) / 2` for the sector `ε = ±1` of electric flux.
- `IsKernelOp μ k T`: `T` is a continuous linear operator on `L²(μ)` with `(T f)(u) = ∫ k(u, v) f(v) dμ(v)` for almost every `u`. There is at most one such `T`.

Two statements for one lattice, both of the form "one box is enough" (as `BoxPlane` and `BoxLoops`):

1. `BoxOperator`: *if `l ≠ 0`, `β ≥ 0` and `OneBox l β`, then for both sectors and every circle `y ≥ 6 l`* (`OperatorGap`): there is an operator `T` with `IsKernelOp (sliceMeasure y l) (sectorKernel β ε) T`; it is symmetric, positive and compact; there are a Hilbert basis `b` of `L²` and numbers `lam j` with `T (b j) = lam j • b j`, an index `top`, and
   - `Reads (Abox l ε β) y lam top`: these eigenvalues are a family of the kind that all earlier statements speak about;
   - `lam j ≤ exp (-1.3 / l) * lam top` for every `j ≠ top`;
   - every `f` with `T f = lam top • f` is a multiple of `b top` (the largest eigenvalue is simple);
   - `‖T f‖ ≤ exp (-1.3 / l) * lam top * ‖f‖` for every `f` orthogonal to `b top`.
2. `BoxSpectrum`: *under the same hypotheses, for every `T` with `IsKernelOp (sliceMeasure y l) (sectorKernel β ε) T`* (`OperatorSpectrum`): there are `a > 0` and `Ω ≠ 0` with `T Ω = a • Ω`, every `f` with `T f = a • f` is a multiple of `Ω`, and `spectrum ℝ T ⊆ {a} ∪ [0, exp (-1.3 / l) * a]`.

The second is the sentence of the PI with Mathlib's `spectrum`. The first ties the operator to `Reads`, so that every earlier theorem (the gap, the masses, the string tension) is a statement about the eigenvalues of this operator.

## Plan

| File | Content | New mathematics |
|---|---|---|
| `KernelOp.lean` | `KernelOp`, `KernelOp.unique`, `kernel_operator`: the operator of a good kernel with its basis of eigenvectors and the trace formula | none: the proof of `trace_formula` with a longer conclusion |
| `OpGap.lean` | Hilbert space only: coefficients, Parseval, `pos_of_basis`, `gap_norm`, `simple_top` | elementary |
| `OpSpectrum.lean` | `spectrum_subset`, from the Fredholm alternative for compact operators in Mathlib | none |
| `SectorOp.lean` | `sector_operator`: `kernel_operator` for the kernel of a sector, with the partition functions (`ker_good`, `half_good`, `loop_half`, `Z_slices`) | none: `spec_half` with a longer conclusion |
| `OperatorPage.lean` | the statement, definitions only | |
| `OperatorCheck.lean` | the definitions of the page are those of the proof files (`rfl`) | |
| `OperatorMain.lean` | `box_operator : BoxOperator`, `box_spectrum : BoxSpectrum` | none: `strip_of_box`, `gap_of_cost` |

No file loads the November source: the closure is Mathlib, the files of YM-R110x on the transfer matrix (`Box`, `TraceFormula`, `Kernels`, `Slices`, `Criterion`, `Transfer`), `OnePage`, and the files of YM-R110xk and YM-R110xn up to `InfiniteDecay`.

## Predictions

- (P1) Both statements can be proved as registered. If one cannot, it will be said, and the page will not be weakened without a note.
- (P2) No estimate is new. The gap comes from `gap_of_cost` (YM-R110x) through `strip_of_box` (YM-R110xn); the operator is the one that the proof of `trace_formula` already builds.
- (P3) The definitions of the page agree with those of the proof files by `rfl`, because they are the same formulas.
- (P4) I could not read Mathlib's source for this build, only the names in its compiled files. The Fredholm alternative is there (`hasEigenvalue_or_mem_resolventSet`). If its form is not the one I assume, the proof of `spectrum_subset` changes, not the statement.
- (P5) These files are written without access to the compiler (`claude-mac-b` compiles them). I expect errors in the first compile, in `OpGap`, `OpSpectrum` or `OperatorMain`, and none that changes a statement of the page.

## What the statements will not say

- Nothing new about the theory: it is the gap of the small-torus theorem in the language of operators. The torus stays small, and the gap comes from the twist.
- The operator is the transfer operator of the sector on all of `L²` of the slice, without a projection on gauge-invariant functions. Its kernel contains the average over the gauge transformations of one slice, so it vanishes on the functions whose average over the gauge group is zero.
- The operator of the sector `ε` is zero on the other sector. So `0` is always in its spectrum, and "the rest of the spectrum" contains `0`.
- No statement about the limit of zero spacing.
