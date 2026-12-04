# YM-O09: the seed-to-band theorem on the original construction

Five Lean files that discharge the regularity, order and attachment hypotheses of the R48 and R56 band theorems from the original development's own record `Spec.Final`. The note is [YM-O09-seed-on-original-construction](../../../notes/YM-O09-seed-on-original-construction.md).

| File | Declarations | Imports beyond the original development |
|---|---|---|
| `FinalBand.lean` | `almanac_band_from_rectangles`, `final_band_from_rectangles` | `RectangleBand` (R48) |
| `FinalSeed.lean` | `final_band_from_wilson_seed` | `FinalBand`, `WilsonSeedBand` (R56) |
| `DyadicOrder.lean` | `DyadicPeriods.refine`, `dyadic_order_of_shape` | `WilsonSeedBand` (R56), `PeriodArithmetic` (R25) |
| `SeedOnFamily.lean` | `seed_band_on_period_family` | `FinalSeed`, `DyadicOrder`, and `PeriodAudit`, the companion written by `YM-R25/generate.py` |
| `FundedBand.lean` | `funded_band_from_wilson_seed` | `FinalSeed` |

The packet dependencies now live in this same evidence tree. The original review used packet snapshot `59a24b4`; the external Wilson development is pinned at `3456e5e`.

## Replay

    ledger/evidence/YM-O09/replay.sh <built-pinned-checkout> ledger/evidence <empty-output-folder>

The script checks the pin and that no tracked file of the checkout is modified, writes the two generated sources (`Portable.lean` from `YM-R42/portable.py`, `PeriodAudit.lean` from `YM-R25/generate.py`), and compiles them, 51 packet modules and the five files of this folder in an offline container (`ym-lean:4.32.0`, no network, read-only root, two processors, 12 GB). It fails on any error, warning or `sorryAx`, on any axiom outside `propext`, `Classical.choice`, `Quot.sound`, and if one of the seven declarations above is missing from the report. The receipt of the run made for this review is `lean-audit.txt`.

The first compile of each session is slow when the compiled libraries are not in the page cache, because every file loads several gigabytes of imports.
