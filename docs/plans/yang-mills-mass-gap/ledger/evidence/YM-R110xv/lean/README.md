# YM-R110xv: the energy of electric flux on the lattices of the small-torus theorem (Section 6 of the note)

Two Lean files, compiled in the container of YM-R110x (Lean 4.32.0 with Mathlib). Every statement below is on the three
standard axioms (`propext`, `Classical.choice`, `Quot.sound`). Nobody but the author has read them.

| File | Lines | Imports | Content |
|---|---|---|---|
| `Tension.lean` | 216 | `Spectra` (YM-R110xj), so `Criterion` | for two strips: `double_identity` (the box (y, 2y) read in both directions), `Strip.topv_double_le` (λ(2y) ≤ λ(y)²), `flux_double` (2 ΔE(y) − exc₀(y; 2y)/y ≤ ΔE(2y)), **`flux_linear`** |
| `TensionBox.lean` | 97 | `GapAll` (YM-R110xh), `Tension` | `flux_box`, **`finest_flux_all`** (every finest lattice of a selected history, same hypotheses as `finest_gap_all`), **`flux_alternative`** |

Compile order, after the files of YM-R110x: `Spectra Tension GapAll TensionBox`.

**What is proved.** Let ΔE(y) = log(λ₀(y)/λ₁(y)) be the energy of one unit of electric flux, and y = 2^i · 3l. Then for all j

    2^j ( ΔE(y) − (11/36) (.02016)^(2^i) / y )  ≤  ΔE(2^j y).

So on such a lattice either ΔE(y) is at most this explicit small number on **every** circle y = 2^i · 3l, or there is a string
tension σ > 0.

**What is not proved.** Which of the two cases holds; any dependence of σ on the cutoff; anything about ℝ⁴ or about the mass gap.
A lower bound for ΔE on one circle, uniform in the cutoff, is the conditional theorem of the note (a paper proof). The
existence of the selected histories is not yet a Lean theorem.
