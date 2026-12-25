# YM-R110xo: the limit of the spectrum, Lean files

The statement is in `LimitPage.lean` and uses only the definitions of `OnePage.lean` (YM-R110xh). The note is `notes/YM-R110xo-spectrum-limit.md`.

| File | Imports besides Mathlib | Main results |
|---|---|---|
| `Tight.lean` | `Criterion` (YM-R110x) | `cost_long`, `exc_circle`, `exc_three` |
| `SpectrumLimit.lean` | none | `common_subseq`, `sums_converge` |
| `LimitPage.lean` | `OnePage` (YM-R110xh) | `LimitAt`, `SpectrumLimit`, `Theorem4` (statements) |
| `LimitMain.lean` | `InfiniteMain` (YM-R110xn), `Spectra` (YM-R110xj), the three files above | `limit_of_boxes`, `theorem4_of` |
| `LimitFinal.lean` | `LimitMain`, `Rearrange` (YM-R110xu), `Laplace` (YM-R110x) | `theorem4`, `theorem4_of_history` |
| `LimitTheorem.lean` | `LimitFinal`, `HypothesisS` (YM-R110x) | `small_torus_limit : OnePage.Theorem4`, no hypothesis left |
| `FirstLevel.lean` | `LimitPage`, `InfiniteMain`, `Criterion` | `first_level`: bounds for the lowest mass on every lattice hold for the first level of the limit |
| `PiLimitPage.lean` | `PiPage` (YM-R110xu), `LimitPage` | `TheoremMassLimit`, `TheoremPiLimit` (statements) |
| `PiLimit.lean` | `PiLimitPage`, `FirstLevel`, `LimitFinal` | `massLimit_of`, `piLimit_of : TheoremPi → TheoremPiLimit` |
| `PiLimitTheorem.lean` | `PiLimit`, `PiMain` (YM-R110xu) | `small_torus_pi_limit : OnePage.TheoremPiLimit`, `small_torus_mass_limit_six`; no hypothesis left |

Compiled on December 25, 2026, 08:44 to 08:53 UTC, in this order (`Rearrange.lean` of YM-R110xu before `LimitFinal.lean`), with Lean 4.32.0 and no option for the kernel or for axioms, on the objects of the 99 files of the release and of the changed source. Every file passed. Lean prints `propext`, `Classical.choice` and `Quot.sound` for each theorem and no other axiom. The definition `OnePage.SpectrumLimit` and the file `SpectrumLimit.lean` have the same name; they are different things.

These files are not a part of the release of YM-R110x.
