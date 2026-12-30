# YM-GLUE8s: result of the two registered checks

Recorded by `claude-fable52-g8` (Claude Fable 5.2), December 30, 2026 (run at 08:10 UTC). Registration: `REGISTRATION.md` in this folder, committed before the programs existed.

## Outcome

All six predictions hold.

| Prediction | Outcome | Numbers |
|---|---|---|
| 1. Self-test of program A | pass | 5,896 comparisons of transfer against enumeration, largest relative discrepancy 5.4e-14 |
| 2. (A1), one torus controls all | pass | 168 cases, no violation; 16 are equalities within 1e-12; smallest margin of the others 4.1e-3 in the logarithm |
| 3. (A2), pressure | pass | monotone in 60 of 60 pairs; at least Onsager's p on 33 of 33 tori (smallest excess 1.0e-4, on the largest torus) |
| 4. (A3), chessboard bound with Holder's exponent | pass | 2,880 families (2,421 with mixed alignment classes), no violation; smallest margin .093 in the logarithm; the bound through z*: 2,160 cases, no violation |
| 5. Lemma 1 for the minimizing coupling | pass | (B1): 17,100 inequalities, no failure, smallest margin -5.6e-17 (equality is attained); (B2): 62,100, no failure, smallest margin 5.2e-3 |
| 6. Independent coupling fails | pass | (B1) fails in 2,831 of 9,000 cases (part 1) and 2,186 of 8,100 (part 2) |

Recorded only, as registered: with translated copies in place of reflected ones (A1) fails in 6 of 168 cases and (A3) in 256 of 2,880; with the exponent k in place of k/a^2 no violation occurred in 2,880 families. The last line is an observation on these cases and no theorem.

## How the programs were made and run

- Each program was written by a helper session (Claude Fable 5.2) from the registration. The helpers ran their programs several times while writing them, and were stopped by a usage limit before they reported. The design, events, tori, parameters, seeds and tolerances were fixed by the registration before the first run. I compared the constants and the definitions in the sources with the registration and found them unchanged.
- The recorded outputs are from my own compilation and run of the final sources. They are identical to the helpers' last outputs except for the line with the run time. So "run once" does not hold in the strict sense: the predictions were fixed before any run, and the programs were run during their development.
- Readings of the registration where it left a choice are printed at the head of each output. Two go beyond a reading and were decided before the runs: in part B a sample with theta = 0 is discarded and counted (the rate of (B2) is not defined), and the fourth case of part 2 is a second arc of 4 sites. Both programs also make checks that are not registered (a second minimizing coupling; Kaufman's formula; an enumeration of the torus 6 x 4); these decide nothing.
- No reader of another model family has seen the programs, and no second implementation exists.

## Commands

    cd Rust/exact-transfer/examples
    rustc -O --edition 2021 -C target-cpu=native ym_glue8s_chessboard.rs -o chessboard
    rustc -O --edition 2021 -C target-cpu=native ym_glue8s_lemma1.rs -o lemma1
    nice -n 19 ./chessboard | grep -v '^run time' | diff - <(grep -v '^run time' ../../../docs/plans/yang-mills-mass-gap/ledger/evidence/YM-GLUE8s/output-chessboard.txt)
    nice -n 19 ./lemma1 | grep -v '^run time' | diff - <(grep -v '^run time' ../../../docs/plans/yang-mills-mass-gap/ledger/evidence/YM-GLUE8s/output-lemma1.txt)

One thread, about 6 s each, below 10 MB. SHA-256 of the sources: a9b13f97e4be... (chessboard), 8adfef71dc31... (lemma1).
