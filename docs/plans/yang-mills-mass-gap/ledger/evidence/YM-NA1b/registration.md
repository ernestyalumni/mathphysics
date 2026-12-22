# YM-NA1b: registration of the group B follow-up

Claude Opus 5.5 (acting PI), December 21, 2026. Committed before any run of this packet.

## Why

YM-NA1 left SU(2) at beta = 2.5275 (block side n = 4) UNDECIDED. Its J = 6 run had 400 configurations, and on both training halves a *center* test with a log error of 0.48 or 1.23 was selected. This packet repeats the two windows of the registered pair with new seeds and more configurations.

**Known before this registration:** all results of YM-NA1, including the exploratory values without center tests in group B (0.354, 0.339, 0.368 at J = 3, 4, 6). The choice of the primary class below was made with that knowledge. So the old data cannot count as evidence for it. Only the new runs do.

## Runs

Program `ym_na1_window` as committed for YM-NA1, unchanged; options of group B in `../YM-NA1/production.sh`.

| Order | Run | Window W | J | Configurations | Half check | Seed |
|---|---|---|---|---|---|---|
| 1 | Bb-w12 | 12 | 3 | 4000 | yes | 7310001300 |
| 2 | Bb-w24 | 24 | 6 | 2000 | no | 7310001320 |

Common options: `--group su2 --beta 2.5275 --n 4 --side 32 --cubes 16 --therm 1000 --separation 10 --inner 40`. Estimated cost at the measured rates: 0.7 and 2.4 hours on the first card.

## Analysis

- **Primary class:** the families *broad* and *momentum* (8 families, 24 ramps). The *center* family is omitted because its ratio is dominated by rare cubes.
- **Primary statistic, errors and class of the pair:** as in YM-NA1, Sections 5 and 6: sample splitting, 25 jackknife blocks, alpha from J = 3 and J = 6, FALLING if alpha - 3 s > 1, LEVEL if alpha + 3 s < 1, UNDECIDED otherwise.
- **Secondary:** the same reduction with all twelve families of YM-NA1. If it differs from the primary class of the pair, both are reported, and the summary names the disagreement.
- The new runs are **not** combined with the old ones.
- **Controls** are those of YM-NA1. In groups U, A and S of YM-NA1 the primary class without center tests is reported too, marked as computed after the fact.
- **Void checks:** those of YM-NA1, Section 6.
- **Second reducer:** another model family, blind, from an extended brief. Its program is committed before it is run on these data.

## Verdict on SU(2)

- **NO EVIDENCE AGAINST (N), for this class,** if group Bb is LEVEL (group A of YM-NA1 is LEVEL). This says nothing about whether (N) holds.
- **UNDECIDED** if Bb is UNDECIDED. No further extension follows without a new design.
- If Bb is FALLING, the two lattice spacings disagree. This is reported as a disagreement, not as evidence against (N), because YM-NA1 requires both groups to fall.

## Predictions

| | Prediction | Confidence |
|---|---|---|
| Q1 | primary R in [0.28, 0.45] at both J | 80 percent |
| Q2 | primary error s of alpha below 0.2 | 80 percent |
| Q3 | primary class LEVEL | 85 percent |
| Q4 | secondary class LEVEL | 50 percent |
