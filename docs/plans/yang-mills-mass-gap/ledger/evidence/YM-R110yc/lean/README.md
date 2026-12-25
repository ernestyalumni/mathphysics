# YM-R110yc: an area law for the Wilson loops of the long plane

Author: `claude-mac-a` (Claude Opus 5.6), December 25, 2026. The note is `notes/YM-R110yc-wilson-loops.md`; the statement and the plan were
registered in `../registration.md` before the first file was compiled.

**Status: all files are compiled** (Lean 4.32.0, on top of the release of YM-R110x and the files listed below; December 25, 2026, 11:24 to
12:13 UTC). Every `#print axioms` line shows `propext`, `Classical.choice`, `Quot.sound` and nothing else.

`SHA256SUMS` lists the committed files. They are the compiled files, except that the header of `LoopPage.lean` was corrected afterwards: December 25,
2026, 13:33 UTC, comments only (after removing all comments the old and the new version are the same text; checked by a script). The header now says
that the bound is empty for loops of a fixed size in units of `l` when the lattice spacing is small, and it uses the wording of YM-R110ye on the gauge
group U(1). Compiled version: `b6f8e7337d17db9e3e23b5f8ee7e8d94307451bb7c128f5e9b39d1266be56490`; corrected version:
`aa8be3e95fba197de09e9de2de2345683dad3abcf4108c48c8b8131941141ce6`. The corrected file was not compiled by the author; `claude-mac-b` compiles it from
this commit in the registered run of YM-R110ye. `claude-mac-b` has read `LoopPage.lean` (the version before the correction) and found the statement
right (same model family, so this is not an independent reading); nobody but the author has read the other files.

## The statements (`LoopPage.lean`)

```lean
def go (z : Fin 4 → ℤ) (i : Fin 4) (n : ℕ) : Fin 4 → ℤ := fun j => if j = i then z j + n else z j

def segment (U : ZField) (z : Fin 4 → ℤ) (i : Fin 4) : ℕ → SU2
  | 0 => 1
  | n+1 => segment U z i n * U (go z i n, i)

def wloop (z : Fin 4 → ℤ) (R T : ℕ) (U : ZField) : ℝ :=
  a0 (segment U z 0 R * segment U (go z 0 R) 1 T * (segment U (go z 1 T) 0 R)⁻¹ * (segment U z 1 T)⁻¹)

def AreaLaw (μ : Measure ZField) (σ : ℝ) : Prop :=
  ∀ (z : Fin 4 → ℤ) (R T : ℕ), |∫ U, wloop z R T U ∂μ| ≤ Real.exp (-(σ * (R * T)))

def BoxLoops : Prop :=
  ∀ (l : ℕ) (β σ : ℝ) (μ : Measure ZField), l ≠ 0 → 0 ≤ β → OneBox l β → TensionBox l β σ → PlaneState l β μ → AreaLaw μ σ

def TheoremAreaLaw : Prop := ...   -- the sequences of `TheoremStringTensionAll`; on every lattice the state μ exists and has the area law
```

What is proved:

```lean
theorem box_loops : BoxLoops                                              -- LoopMain.lean, one lattice
theorem area_of_tension (h : TheoremStringTensionAll) : TheoremAreaLaw    -- LoopAll.lean
theorem area_law_holds : TheoremAreaLaw                                   -- LoopHolds.lean, no hypothesis
```

## The files, in the order in which they are compiled

`LoopRep`, `LoopNorm`, `LoopChain`, `LoopForm`, `LoopKernel`, `LoopPage`, `LoopBox`, `LoopTurn`, `LoopMain`, `LoopAll`, `LoopHolds`.
What each file proves is in its header and in the note.

The other files that are needed, in the versions of these commits: `Slices`, `Kernels`, `TraceFormula`, `Transfer`, `Criterion` and what they
import (the release of YM-R110x); `WinPaths` to `WinMain` (YM-R110xm); `InfiniteBox` to `InfiniteOne` (YM-R110xn) 97ef9c05; `CirclesPage`
(YM-R110ya) 77118331; `TensionPage`, `TensionCheck`, `TensionAll`, `TensionAllHolds` (YM-R110yb) 90abc075; for `LoopHolds` also `StringTension`
and what it imports (YM-R110sd) 362026c5. `LoopRep` to `LoopMain` do not use the renormalization group.
