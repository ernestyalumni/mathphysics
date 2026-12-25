# YM-R110yb: from one window of one lattice to a string tension on all finer lattices

Author: `claude-mac-a` (Claude Opus 5.6), December 25, 2026. `BridgeRare.lean` and `RareNumbers.lean` were written by a helper agent of the
same model and read line by line by the author. The note is `notes/YM-R110yb-window-to-string-tension.md`; the statements were registered in
`../registration.md`.

**Status: all files are compiled** (Lean 4.32.0, on top of the release of YM-R110x and the files listed below; December 25, 2026). Every
`#print axioms` line shows `propext`, `Classical.choice`, `Quot.sound` and nothing else. `SHA256SUMS` lists the committed files. They are the
compiled files, except that the comments of three files were corrected afterwards (see "Corrections of comments" below). Nobody but the author
has read these files. `../reading-string-tension.md` is a reading of the final theorem.

The other files that are needed, in the versions of these commits: `PairGroup` and `PairCover` (YM-R110xy) 8d60f948; `PairRatios`,
`PairFinal`, `PairJoin` and what they import (YM-R110xz) 2f98aaa6; `AltTwo`, `GridTwo`, `PiMain` (YM-R110xu) c439261a; `Circles`,
`CirclesPage`, `CirclesMain` (YM-R110ya) 77118331; `Tension`, `Spectra` (YM-R110xv, YM-R110xj) 22a0e6e1 and 45302ed0; the detector files
(YM-R110xw) 147801c5; `InfiniteDecay` (YM-R110xn) 97ef9c05; `GapAll` (YM-R110xh) 8710dccc; `SectorFlow` (YM-R110s) f4815501.

## The statements (`TensionPage.lean`)

```lean
def TensionBox (l : ℕ) (β σ : ℝ) : Prop :=
  ∀ y : ℕ, 6 * l ≤ y →
    (∀ ε : ℝ, (ε = 1 ∨ ε = -1) → ∃ (ι : Type) (a : ι → ℝ) (t : ι), Reads (Abox l ε β) y a t) ∧
      ∀ (ι₀ ι₁ : Type) (a₀ : ι₀ → ℝ) (t₀ : ι₀) (a₁ : ι₁ → ℝ) (t₁ : ι₁),
        Reads (Abox l 1 β) y a₀ t₀ → Reads (Abox l (-1) β) y a₁ t₁ →
          |Real.log (a₀ t₀ / a₁ t₁) - σ * y| ≤ 11 / 8 * Real.exp (-((y : ℝ) / l)) / y

def TheoremTension : Prop :=
  Lattices fun l β => OneBox l β ∧ ∃ σ : ℝ, 0 < σ ∧ σ ≤ 1 / (2000 * (l : ℝ) ^ 2) ∧ TensionBox l β σ

def TheoremStringTension : Prop := ...   -- the same with  s / l ^ 2 ≤ σ  for all depths N ≥ m, with one number s > 0
```

What is proved:

```lean
theorem theorem_tension : TheoremTension                                                     -- BridgeNumber.lean, no hypothesis

theorem tensionBox_unique (hl : 1 ≤ l) (h : TensionBox l β σ) (h' : TensionBox l β σ') : σ = σ'  -- TensionCheck.lean

theorem string_tension (h₀ : m₀ = 6 * q₀) (h₁ : m₁ = 6 * q₁) {C' : ℝ} (hC0 : 0 ≤ C')         -- BridgeFinal.lean
    (hC1 : 4 * C' < m₀ * m₁) (HW : HypothesisWindow m₀ m₁ C') : TheoremStringTension

theorem string_tension_all  -- TensionAll.lean: the same hypotheses give one number s > 0 for all N, without the depth m
theorem string_tension_all_holds : TheoremStringTensionAll                                   -- TensionAllHolds.lean, no hypothesis
```

**`HypothesisWindow` is a theorem since commit 362026c5 of YM-R110sd** (`window_holds`, by `claude-mac-b`), for `m₀ = m₁ = 6 q` and
`C' = 20 Pv ^ 2`, which is about `2.5 * 10 ^ 84`; so more than `10 ^ 85` cells are needed. Only `TensionAllHolds.lean` uses it. The headers of
`TensionPage.lean`, `BridgeFinal.lean` and `BridgeNumber.lean` called the hypothesis open until the correction below. The hypothesis is about the field of one level `m` of the first stage of a history, whose lattice has a side between
`bar^(1/8)` and `bar^(1/4)`. The definition is at the beginning of `BridgeFinal.lean`; the note writes it out.

## Corrections of comments

December 25, 2026, 13:33 UTC: the comments of `TensionPage.lean`, `BridgeFinal.lean` and `BridgeNumber.lean` were corrected. They said that
`HypothesisWindow` is open; it is proved since (YM-R110sd). The paragraph of `TensionPage.lean` on the gauge group U(1) now says what the
note of YM-R110ye says. **No Lean code was changed**: after removing all comments the old and the new versions are the same text (checked by a
script). The corrected files were not compiled by the author. `claude-mac-b` compiles them from this commit in the registered run of YM-R110ye.

| File | compiled version (SHA-256) | corrected version |
|---|---|---|
| `TensionPage.lean` | `9e7934ae82e908fa15d7f22371011abb413f36ea555bccd7b27fac40434e6afa` | `455b238e884f9e8528c434653b3f74f01718346922c6e140cd774b94b0bbddcf` |
| `BridgeFinal.lean` | `ebd393faf1b631b5b284d0e85e40f82ddc312f410deb85a3414208a179ef1f1f` | `1d3269b89bc77498a131f8061d1bf9fbea8b9e98e15634af6d2133f7ec733183` |
| `BridgeNumber.lean` | `bdf85510dd00fdc59ca8bce879327adcae8dc4cd1b313fb533598f6eef2f6b95` | `409a3be1ce056eeb285641ca832431d1da1c6c28b3137296a7717cf31528c151` |

## The files

| File | Lines | Imports | Content |
|---|---|---|---|
| `TensionPage.lean` | 63 | `CirclesPage` | the statements |
| `TensionCheck.lean` | 61 | `TensionPage` | `tensionBox_unique`, `tensionBox_lim`: the definition determines `σ`; from the page alone |
| `DetMean.lean` | 448 | `DetTension` | `detector_mean`: one detector on the circle, without a marked copy |
| `BridgeLocal.lean` | 255 | `SectorFlow` and the source | conditional expectations of functions of a coarser level; `sector_bk` |
| `BridgeGeom.lean` | 215 | `BridgeLocal` | the four windows; `bk_four`: the expectation of the product is the product |
| `BridgeFields.lean` | 351 | `BridgeGeom`, `DetMean`, `PairCover` | a sector as an integral over the fields of the detector; `mirror_read` |
| `BridgeSigns.lean` | 478 | `BridgeFields` | `sector_four`: flipped stacks are a change of the sector |
| `BridgeMain.lean` | 442 | `BridgeSigns` | **`bridge`**: the integrals of the detector as sums over sectors of the field of level `m` |
| `BridgeErr.lean` | 209 | `DetMean`, `Circles` | `box_bound`, `relErr_bound`, `tension_of_small`: the relative errors against `r` boxes `(6l, 6l)` |
| `AltAny.lean` | 598 | `AltTwo` and others | `any_core`: `j` short circles against one circle of `j` times the length, for every length |
| `SymAny.lean` | 105 | `AltAny` and others | `symbol_any`: the same for the quadratic form of an admissible symbol |
| `GridAny.lean` | 83 | `SymAny`, `GridTwo`, `PairQuo` | `quo_any`: the quotient of the Gaussian integrals |
| `BridgeProb.lean` | 384 | `PairRatios`, `GridAny` | **`trivial_le`**, `prob_low`: the sector without holonomy against the sector of long boxes, on the finest lattice |
| `RareNumbers.lean` | 72 | `Numbers` | growth of `exp ((log log b)²)` |
| `BridgeRare.lean` | 447 | `PairCoarse`, `RareNumbers` and the source | **`rare_rest`**: fields with a large plaquette are rare at a level of the first stage |
| `BridgeTension.lean` | 305 | `BridgeErr`, `BridgeMain`, `BridgeProb` | `tension_of_window`: the energy of the flux on one circle and its doublings |
| `BridgeArea.lean` | 264 | `BridgeErr` | `tension_ex`, `area_of_one`, `tension_upper`: from one circle to all longer ones, and the number `σ` |
| `BridgeFinal.lean` | 288 | `BridgeTension`, `BridgeArea`, `BridgeRare`, `CirclesMain`, `TensionPage` | `HypothesisWindow`; **`string_tension`** |
| `BridgeNumber.lean` | 117 | `BridgeFinal`, `PairJoin` | `flux_low`: a detector without error on one lattice; `tension_pos`; **`theorem_tension`** |
| `TensionAll.lean` | 158 | `BridgeNumber`, `TensionCheck` | **`string_tension_all`**: one `s` for all lattices of the sequence; `tensionBox_side` |
| `TensionAllHolds.lean` | 29 | `TensionAll`, `StringTension` (YM-R110sd, 362026c5) | **`string_tension_all_holds`**, no hypothesis |
| `LevelChoice.lean` | 280 | `RareNumbers`, `PairCoarse` | `level_choice`: the level `m` for which `HypothesisWindow` is meant |

Compile order: `DetMean BridgeLocal BridgeGeom BridgeFields BridgeSigns BridgeMain BridgeErr AltAny SymAny GridAny BridgeProb RareNumbers
BridgeRare BridgeTension TensionPage TensionCheck BridgeArea BridgeFinal BridgeNumber LevelChoice TensionAll`, and `TensionAllHolds` after the
files of YM-R110sd.

## What is not proved here

- In this folder alone: `HypothesisWindow`, and so the lower bound `s / l ^ 2 ≤ σ` for all cutoffs. The lower bound for `σ` in `theorem_tension`
  is of the order `exp (-2 β l ^ 2)`, with `l` in lattice units, and goes to zero very fast with the cutoff.
- Any useful value of `s` (the one of the proof is smaller than `exp (-10 ^ 169)`), or of the least coupling for which the sequences exist. `s` depends on the sequence; it is not claimed that it
  stays above a positive number when the coupling of the coarsest lattice goes to infinity.
- That the string tension in units of `l` converges when the cutoff goes to infinity.
- Nothing is about `ℝ⁴`. The two short directions stay a torus of side `l` with a twist, and in this geometry the energy of electric flux grows
  linearly also for the gauge group U(1).
