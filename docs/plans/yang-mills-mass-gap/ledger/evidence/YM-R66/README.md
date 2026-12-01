# YM-R66 evidence: staged seam replacement on an interacting ladder

| File | What it is |
|---|---|
| `design.md` | Model, cases and predictions, committed before any output was computed |
| `stage1.tsv` | R58 reference recomputed; one-site stages; precision of the product reference |
| `stage2.tsv` | Interacting cases B0–B7 by three contraction orders, with wrong-estimator controls |
| `stage3.tsv` | Registered budget cases C2–C5 |
| `stage3_supplement.tsv` | Cases S1–S3, added after the registered outputs were read |
| `verify.sh` | Regenerates the four tables and compares them with the stored ones |
| `python/` | The first implementation, standard-library Python, kept as a validator in a second language |

The checker of record is the Rust program `Rust/exact-transfer/examples/ym_r66.rs` on the library crate `Rust/exact-transfer`. From this directory:

    ./verify.sh            # Rust: crate tests, then the four tables, about two minutes
    ./verify.sh --python   # also the Python validator, about three more minutes

Both implementations print the four tables byte for byte the same. The registered outputs were first produced by the Python version; the Rust port came afterward and changed no number.

## Dependency outside master

The R58 reference (`ledger/evidence/YM-R58/controls.py`, `controls.tsv`) is on the PI branch at revision `377091b` and not on master. Nothing here imports it. The nine fractions and five product rows that `stage1` compares against are copied into the checker from that revision, and `controls.py` at `377091b` was replayed once to a byte-identical `controls.tsv`.

## Deviations from the design

1. **Language.** The design names no language. The registered runs used Python; Ernest then asked for Rust, and the checker was ported. The tables did not change.
2. **Prediction 6 failed.** The observer variance in interacting stages ranges over [0.0093, 0.227], below the predicted [0.15, 0.6]: with strong in-slice coupling the replaced value usually equals the old one, so the stage ratio is one with high probability.
3. **Prediction 7, last clause.** The two-factor bound in the form registered in the design, `(sup r / inf r - 1) τ`, reaches 18 times `D_j` at `w = 0`. The sharper form `(sup r - inf r) τ / q_j(T)`, which follows from the same argument, rounds to `2 D_j` in the printed boundary-law column for every tested `w`; the scalar pushforward column is about `1 D_j`. Both are printed.
4. **Prediction 8.** It holds for the sharper form (largest ratio 3.4 at `c ≤ 3/2`, `w ≥ 1`) and fails for the registered form (25.2). The expected degradation at `c = 4` did not occur (largest ratio 2.5).
5. **A third form of the two-factor bound** was added after C2 and C3 were read: `τ` taken between the laws of the scalar `r_j` (column "two-factor pushforward"). It is never weaker than the other two.
6. **Supplementary cases S1–S3** were chosen with the registered outputs in view; the reason for each is in the header of `python/stage3_supplement.py`. In particular every interacting case of the registered C3 violates the seed, because the in-slice coupling orders slices built from the `Pref` site.
7. **An assertion of mine was wrong.** The first C5 run stopped at an assertion that the good-set bound never exceeds the Jensen bound. That is false (the good-set bound is first order in the spread of `r`, the Jensen bound second order); each is a valid upper bound on `D_j` by itself. The assertion was replaced by the two valid ones and C5 rerun; no registered number was affected.
