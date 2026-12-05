# YM-O10: the band theorem on the November source and on its public theorem

This folder records the compilation of the chain from the rectangle premise to the energy band (packets R26 to R56 and the files of [YM-O09](../YM-O09/README.md)) against OpenAI's second submission, `LEAN2` at `c1bb5a5` in [SOURCES.md](../../../SOURCES.md), and the Lean files that attach the conclusion to the public existence theorem of that submission. The mathematical content is in [the note](../../../notes/YM-O10-november-submission.md).

## Files

| File | Content |
|---|---|
| `PublicBand.lean` | `public_phase_band_from_rectangles`, `public_phase_band_from_wilson_seed`: the band is empty for the public Wightman theory of every vacuum sector of `IssuedExistencePhase.VacuumReconstruction.phases`. |
| `SeedForms.lean` | `SeedAlong`, `DyadicAlong`: the seed and the period hypothesis along a sequence of volumes, with the lemmas that carry them to an extraction order and to subsequences. |
| `ExistenceBand.lean` | `realizes_with_band`: the assembly of the November existence proof for an arbitrary funded Wilson run, with a conditional band clause. `jointExistence_band_from_rectangles`, `jointExistence_band_from_seed`, `jointExistence_band_from_uniform_seed`: the same for the run of the original proof. |
| `period_companion.py` | Generates `PeriodCompanion.lean` from the pinned source: five declarations of the source with the period formula added to each statement, ending in `constructionRunPeriod`, and one private lemma copied unchanged. Adapted from `YM-R25/generate.py`. The generated file is not stored here. |
| `ExistencePeriods.lean` | `jointExistence_periods_band_from_rectangles`, `jointExistence_gap_from_seed`, `jointExistence_gap_from_eventual_seed`: existence for the run of the companion, with the period formula, and with the seed as the only premise of the band clause. |
| `closure.sh` | Computes the import closure of a list of modules inside a source tree and the dependency level of each module, from the parsed header of every file. |
| `closure-9997-levels.txt` | The closure of `Comparators.Existence.Solution`: 9,997 modules in 516 levels. |
| `closure-409-levels.txt` | The closure of the eleven original modules imported by the packets, together with `YM.Spec.Closed`: 409 modules in 49 levels, all contained in the 9,997. |
| `replay.sh`, `replay-inner.sh` | Single-pass replay: the 9,997 modules, the packet chain, the three files of YM-O09 that do not need the October top level, the generated companion, and the five Lean files of this folder. |
| `replay-verify.sh` | Independent check of a finished replay: every one of the 9,997 objects and logs, the 60 modules of the chain and of this folder, and the 201 axiom reports. Added after the Codex review, which showed that `replay-inner.sh` could announce completion after a failed worker pipeline or a failed rename. |
| `port-chain.sh`, `port-final.sh` | The two passes of the first verification (409 modules and the packet chain), as run. |
| `GapForm.lean` | `WightmanTheory.gap_of_band`: in a public Wightman theory that satisfies `W0`, an empty band implies that the spectral measure of every vector orthogonal to the vacuum gives no mass to the energies at or below `b`. `jointExistence_mass_gap_from_seed`: the existence theorem with this conclusion. |
| `lean-audit.txt` | The 201 axiom reports of the packet chain and of this folder, as written by `replay-inner.sh`. |

## What was run

All runs used the image `ym-lean:4.32.0` without network access and with a read-only root file system. The mounted inputs were the `lean/` directory of `LEAN2` at `c1bb5a5` (read-only), the compiled Mathlib packages of the October build (read-only; the two submissions pin the same Mathlib revision `81a5d25` and the same Lean 4.32.0), this `ledger/evidence` tree (read-only), and an output folder. Every module of the November source, and the generated companion, was compiled with the options of the source's `lakefile.toml`, `maxHeartbeats = 0` and `maxRecDepth = 4096`.

1. **First verification.** `port-chain.sh` compiled the 409 modules and the packet chain from `YM-R42/TraceWords` through `YM-R56/WilsonSeedBand` and `YM-R25/PeriodArithmetic` (178 axiom reports), and stopped at `YM-R25/DyadicFamily`, which imports the public statement of the October submission. `port-final.sh` compiled `FinalBand`, `FinalSeed` and `DyadicOrder` of YM-O09 (5 reports).
2. **The existence closure.** All 9,997 modules of the closure of `Comparators.Existence.Solution` were compiled, level by level, reusing the 409 objects of the first verification. No module log contains an error or a use of `sorry`, and no file of the closure declares an axiom. The run was interrupted once: an earlier version of `closure.sh` recognized only imports that begin a line, eight files of the source indent an import, and one module was therefore scheduled before one of its dependencies. The corrected script yields the same 9,997 modules with two further dependency edges, and the run was continued from the objects already compiled.
3. **The files of this folder.** `PublicBand`, `SeedForms`, `ExistenceBand`, the generated `PeriodCompanion`, `ExistencePeriods` and `GapForm` were compiled against these objects and the packet chain: 18 axiom reports, no error and no warning.

## Outcome

Each of the 201 reports lists `propext`, `Classical.choice` and `Quot.sound`, or a subset of them.

Not compiled against the November source: `YM-R25/DyadicFamily`, the companion file generated by `YM-R25/generate.py`, and `SeedOnFamily` and `FundedBand` of YM-O09. All four depend on the October top-level existence proof. `period_companion.py`, `ExistenceBand.lean` and `ExistencePeriods.lean` take their place for the November source.

## Replay

The runs above were made in several passes. The single-pass replay from an empty output folder is

```
bash replay.sh <checkout of LEAN2> <compiled Lake packages> <empty output folder>
```

**Result.** One pass, from an empty folder, started on December 4, 2026 at 18:01:11 UTC and ended on December 5 at 03:05:07 UTC, on one desktop machine (six parallel Lean processes; the same machine also ran other jobs). Source `LEAN2` at `c1bb5a5`; packets as in this tree; the Lean files of this folder as of commit `1bc16a1`. No module needed a retry.

- Stage 1: 9,997 modules compiled; no error message and no use of `sorry` in their logs.
- Stages 2 and 3: the 60 modules of the packet chain and of this folder compiled without a warning or an error message; 201 axiom reports, none naming an axiom other than `propext`, `Classical.choice` and `Quot.sound`. The reports are identical to `lean-audit.txt`.
- `replay-verify.sh` passed on the output folder (every object and log present; counts as above).

The replay ran the script as it stood before the corrections listed below. After it ended, the corrected `replay-inner.sh`, which stops on a failed worker pipeline or rename and ends with `replay-verify.sh`, was run on the same folder: every object was found present and the verification passed.

## Corrections after review (December 4)

The [Codex review](../../../notes/YM-O10-codex-review.md) found three defects in the scripts of this folder (its findings 14 and 15).

- `closure.sh` silently dropped imports written with quoted names or with carriage returns, mishandled a relative output folder, and produced empty levels when there was no edge. It now stops with an error on unsupported header syntax, makes its paths absolute, and sorts in the C locale. On the pinned source the corrected script and an independent scan by the reviewer agree on the same 75,822 internal edges. `closure-9997-levels.txt` was regenerated in the C locale; it contains the same pairs of level and module as before, in a different order inside each level.
- `replay.sh` compared the module order byte for byte, which depended on the caller's locale. The comparison is now made on output that `closure.sh` produces in the C locale.
- `replay-inner.sh` ignored the status of the worker pipeline and of the final rename, so that it could announce completion with a build product missing. The replay of December 4 ran the uncorrected script, which could not be edited while it ran; its output was accepted after `replay-verify.sh` passed on it. `replay-inner.sh` now checks the status of the worker pipeline and of every rename, and announces completion only after `replay-verify.sh` has passed.
