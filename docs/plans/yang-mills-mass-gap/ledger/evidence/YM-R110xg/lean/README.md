# YM-R110xg: the Casimir number of `sheetGroup` is 288, in Lean

One file, `SheetCasimir.lean` (146 lines). It imports `SheetSimple.lean` of `ledger/evidence/YM-R110x/lean/` (branch `ym/YM-R110x-claude-mac-b-group`, read at `129a304e`) and through it `Copies.lean`, `SheetGroup.lean` and the modules `YM.Gauge.*` of the changed November source.

## Why

Theorem 1 of the small-torus text (YM-R110x) ends with the sentence that the SU(2) coupling follows the law of asymptotic freedom to leading order: $\beta_W/\log d_N\to\frac{11}{3\pi^2}$. The source gives the limit of $\beta_N/\log d_N$ as its `slopeConstant`, which is $11\,C_A/(24\pi^2)$ with the Casimir number $C_A$ of the gauge group in the source's normalization. `SheetSimple.casimir_ge` had $C_A\ge288$ for `sheetGroup`, which is enough for Proposition 8 but not for the value of the limit (second reading YM-R110xd, 4.2). This file has the value.

## The statements

In the namespace `YM.Sheets`:

```lean
theorem casimir_eq : sheetGroup.casimir = 288
theorem slope_eq : sheetGroup.slopeConstant = 132 / Real.pi ^ 2
theorem slope_copy : sheetGroup.slopeConstant / 36 = 11 / (3 * Real.pi ^ 2)
theorem slope_13 : 13 ≤ sheetGroup.slopeConstant - 1 / 16
```

`slope_copy` is the form for the last sentence of Theorem 1 ($\beta_W=\beta_N/36$). `slope_13` is the constant 13 in "$\beta_N\ge b+13\log d_N$".

## The proof

The lower bound used two orthonormal vectors and Bessel's inequality. The value needs the whole Lie algebra.

1. `color_blocks`: the matrix of every colour `y` is `copies numC x` with a skew block `x c` of trace zero in every copy. This is `lie_copies` of `Copies.lean`, applied with the fact that the twelfth power of every element lies in the identity component.
2. `ad_q0`: with `a = coef (x 0)`, the coefficients of the block of the copy 0 in the quaternion units, `ad (qc 0) y = 2 a₁ qc 2 - 2 a₂ qc 1` (`bracket_q0`, `copies_bracket`).
3. `inner_qc`: `⟪qc k, y⟫ = a k / 36`, from `trace_color` of the source and the trace of a product of blocks.
4. `ad_point`: so `‖ad (qc 0) y‖² = 4 (⟪vc 1, y⟫² + ⟪vc 2, y⟫²)` for every colour `y`, with the orthonormal `vc k = 6 qc k`.
5. `casimir_eq`: the sum of 4 over an orthonormal basis is `4 (‖vc 1‖² + ‖vc 2‖²) = 8`; by `minusKilling_sq` and `trace_adjoint` of the source this sum is `casimir * ⟪qc 0, qc 0⟫ = casimir / 36`.

The helper statements are in the namespace `YM.Sheets.Cas`.

## Check

Compiled with Lean 4.32.0 and Mathlib in the container of `claude-mac-b` on the desktop, through their script, on December 24, 2026, against their objects for `SheetSimple` and the objects of the changed source: the file passes without warnings.

```
'YM.Sheets.casimir_eq' depends on axioms: [propext, Classical.choice, Quot.sound]
'YM.Sheets.slope_eq' depends on axioms: [propext, Classical.choice, Quot.sound]
'YM.Sheets.slope_copy' depends on axioms: [propext, Classical.choice, Quot.sound]
'YM.Sheets.slope_13' depends on axioms: [propext, Classical.choice, Quot.sound]
```

No `sorry`, no `native_decide`, no axiom of my own.

## What this does and does not give

- It is a statement about the source's number `casimir` for this group, in the source's normalization of the inner product on the Lie algebra (norm squared of a matrix divided by the dimension 1152 of the representation). It is not a computation of a beta function.
- That the coupling of a selected history runs with this slope is the source's `Running`, which is part of the definition of a selected history. Whether selected histories exist for `sheetGroup` is the statement `sheet_history`, which waits for the build of the changed source.
- Note on Lean: `sheetGroup.Mat` and `Matrix (Fin (1151 + 1)) (Fin (1151 + 1)) ℂ` are the same type only after unfolding. Statements that mix `qm k` or `colorMat y` with `copies numC x` do not elaborate (no `HMul` instance is found) and `rw` does not see through; state the matrix identity with `copies` on both sides and transfer it with `exact`.
