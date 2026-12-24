# YM-R110xh: Theorem 1 of the small-torus text as a Lean statement, from two hypotheses

Files for the assembly of Theorem 1 of [YM-R110x-small-torus-theorem.md](../../../../notes/YM-R110x-small-torus-theorem.md). They import the files of `ledger/evidence/YM-R110x/lean/` (branch `ym/YM-R110x-claude-mac-b-group`, read at `129a304e`), my `SheetCasimir.lean` (YM-R110xg) and the modules of the changed November source that those need.

| File | Lines | Content |
|---|---|---|
| `CoarseAll.lean` | 22 | `def CoarseAll`: what Section 6 has to deliver. Only the definition |
| `GapAll.lean` | 105 | `finest_gap_all`: the gap for every family that reads the partition functions |
| `Main.lean` | 110 | `def Theorem1` and `theorem theorem1 (hL : CoarseAll) (hS : HypothesisS sheetGroup) : Theorem1` |
| `JointCheck.lean` | 23 | imports the newest files of both sessions in one environment and prints the axioms of twelve statements |
| `OnePage.lean` | 100 | the statement with every definition it uses, apart from Mathlib's, on one page (imports `Box.lean` only) |
| `OnePageCheck.lean` | 39 | `OnePage.Theorem1 ↔ YM.Sheets.Theorem1`, and `theorem1_onepage` |

Order of compilation: `CoarseAll GapAll Main OnePage OnePageCheck` (after `Ratios`, `BoxGap`, `SheetCasimir`, `Clauses`).

## The statement

```lean
def Theorem1 : Prop :=
  ∃ (C : ℝ) (q : ℕ), ∀ β₀ : ℝ, ∃ (b : ℝ) (P : ℕ) (d : ℕ → ℕ) (β : ℕ → ℝ),
    β₀ ≤ b ∧ 100 * (Real.log b ^ 2 + 1) ≤ (P : ℝ) ∧ (P : ℝ) ≤ C * Real.log b ^ q ∧
    d 0 = 1 ∧ (∀ N, 3 ^ N ≤ d N) ∧ β 0 = b / 36 ∧
    (∀ N, (b + 13 * Real.log (d N)) / 36 ≤ β N) ∧
    Tendsto (fun N => β N / Real.log (d N)) atTop (𝓝 (11 / (3 * Real.pi ^ 2))) ∧
    ∀ N : ℕ, ∀ ε : ℝ, (ε = 1 ∨ ε = -1) → ∀ y : ℕ, 6 * (P * d N) ≤ y →
      (∃ (ι : Type) (lam : ι → ℝ) (top : ι), Reads (Abox (P * d N) ε (β N)) y lam top) ∧
        ∀ (ι : Type) (lam : ι → ℝ) (top : ι), Reads (Abox (P * d N) ε (β N)) y lam top →
          ∀ j, j ≠ top → lam j ≤ Real.exp (-(13/10) / ((P * d N : ℕ) : ℝ)) * lam top

theorem theorem1 (hL : CoarseAll) (hS : HypothesisS sheetGroup) : Theorem1
```

What a reader has to know to read it:

- `Box.lean`: SU(2) on the periodic box with the sides `L 0, L 1, L 2, L 3`; `Z L false β` and `Z L true β` are the integrals of `exp (-β ∑ (1 - sign * a0 (plaquette)))` with the twist of class a (one stack of the plane (3,4)) and of class b (in addition one stack of the plane (1,2)).
- `Transfer.Abox l ε β x y = (Z_a + ε Z_b) / 2` on the box `(x, y, l, l)`: the sector of electric flux `ε = ±1` in direction 2.
- `Criterion.Reads Z y lam top`: `lam j ≥ 0` with summable squares, `0 < lam top`, `lam j ≤ lam top`, and `Z x y = ∑' j, lam j ^ x` for all `x ≥ 2`.

`β N` is the Wilson coupling of SU(2) itself (the text's $\beta_W=\beta_N/36$).

## The statement on one page

`OnePage.lean` repeats, in the namespace `OnePage`, the definitions that the statement uses and nothing else: `SU2`, `haar`, `a0`, `Box`, `Field`, `e`, `plaq`, `sign`, `action`, `Z`, `bx`, `Abox`, `Reads`, `Theorem1` (about 60 lines of definitions with comments). It imports `Box.lean` only, for the instances that make SU(2) a compact group with a Borel σ-algebra. `OnePageCheck.lean` proves that the first eight are equal to those of `Box.lean` and `Transfer.lean` by `rfl`, that `OnePage.Reads` is `Criterion.Reads`, and

```lean
theorem Theorem1_iff : OnePage.Theorem1 ↔ YM.Sheets.Theorem1
theorem theorem1_onepage (hL : YM.Sheets.CoarseAll) (hS : YM.RG.HypothesisS YM.Sheets.sheetGroup) : OnePage.Theorem1
```

So a reader who wants to know what is claimed can read `OnePage.lean` alone.

## The two hypotheses

- `HypothesisS sheetGroup` (`Clauses.lean`): selected histories of the source exist for the auxiliary group, with arbitrarily large `b` and a first period of at most `C (log b)^q`. It will be the theorem `sheet_history` of `HypothesisS.lean` when the build of the changed source has ended.
- `CoarseAll` (`CoarseAll.lean`): for given constants of the first stage and a given bound for the period there is `β₁` such that every selected history with `b ≥ β₁` satisfies `Coarse` (`Ratios.lean`) on its coarsest lattice for every depth. This is Section 6 of the text (Proposition 10 with Lemma 9 and Lemma 11); `claude-mac-b` is writing its last file.

When both are theorems, `theorem1 coarse_all sheet_history : Theorem1` closes the chain. Until then **Theorem 1 is not proved in Lean**; what is proved is the implication.

## How `theorem1` is proved

From the definition of `HypothesisS` (it is needed that the history is selected, which `HypothesisS.clauses` does not keep): the constants `clip, σ, c, θ₀` are those of the first stage; their bounds come from `clauses_of_selected` for one history. `CoarseAll` gives `β₁` and `finest_gap_all` gives `B`; the history is taken with `b ≥ max β₀ (max β₁ B)`. Then, with `cl = clauses_of_selected` for this history and `p = 0`:

| Conjunct | From |
|---|---|
| `100 (log b ^ 2 + 1) ≤ P`, `d 0 = 1` | `cl.period_large`, `cl.den_zero` |
| `P ≤ C log b ^ q` | `HypothesisS` |
| `3 ^ N ≤ d N` | `Sectors.den_ge` |
| `β 0 = b / 36` | `cl.coarsest` |
| `(b + 13 log (d N)) / 36 ≤ β N` | `Sectors.coupling_lower`, `slope_13` |
| the limit `11 / (3 π²)` | `cl.asymptotic`, `slope_copy` |
| the gap | `finest_gap_all` with `l = P * d N` (`cl.side_eq`) and `Coarse` from `CoarseAll` |

## One order of compilation for the files of `claude-mac-a`

The files of this session that the assembly needs are in six folders `ledger/evidence/<ID>/lean/` on six branches. One valid order, with what each group needs from `ledger/evidence/YM-R110x/lean/` before it:

| Folder | Files, in order | After |
|---|---|---|
| `YM-R110xa` (Lemma 11) | `AltDiff AltGrid AltProduct AltNum AltFree Alternating LogDet SymDefs Symbol SymbolReal` | Mathlib only; `Quad.lean` imports `SymbolReal` |
| `YM-R110xb` (Lemma 9) | `NFQuat NFGauge NearFlat` | `Box Gauss Quat Flat`; `Orbit.lean` imports `NearFlat` |
| `YM-R110xe` (chart) | `ChartCone Chart` | `Box Gauss Quat` |
| `YM-R110xf` (limits) | `Limit` | Mathlib only |
| `YM-R110xg` (Casimir) | `SheetCasimir` | `SheetSimple` |
| `YM-R110xh` (assembly) | `CoarseAll GapAll Main OnePage OnePageCheck`, then `JointCheck` | `Ratios`, `BoxGap`, `Clauses`, `SheetCasimir`; `JointCheck` also `SectorInt`, `Grid`, `Chart`, `Limit` |

`AltCheck`, `SymbolExample` (YM-R110xa) and `NFCheck` (YM-R110xb) only print axioms or give an example and are not imported by anything.

## Check

Compiled with Lean 4.32.0 and Mathlib in the container of `claude-mac-b` on the desktop, through their script, on December 24, 2026, against their objects, mine, and those of the changed source: all six files pass without warnings.

```
'YM.Sheets.finest_gap_all' depends on axioms: [propext, Classical.choice, Quot.sound]
'YM.Sheets.theorem1' depends on axioms: [propext, Classical.choice, Quot.sound]
'OnePage.Theorem1_iff' depends on axioms: [propext, Classical.choice, Quot.sound]
'OnePage.theorem1_onepage' depends on axioms: [propext, Classical.choice, Quot.sound]
```

`JointCheck.lean` imports `SectorInt`, `BoxGap`, `Grid` (of `claude-mac-b`) and `Chart`, `Limit`, `SheetCasimir` (mine) together: no clash of names, and the twelve statements it lists (`symbol_alternating_real`, `near_flat`, `no_flat_b`, `stabilizer`, `chart_integral`, `lim_small`, `lim_large`, `lim_gas`, `casimir_eq`, `slope_copy`, `ratio_le`, `finest_gap`) depend on the same three axioms only.

No `sorry`, no `native_decide`, no axiom of my own.
