# YM-R552star addendum 2 (December 21, 2026)

Written after development runs of E1, E2, E3 and N3, before the final recorded runs and before E4.

## Outcomes so far (development builds)

- E1 as predicted: 59 shapes, largest side 15, only 6 x 5 x 5 x 5 has gamma_I < 1.
- E3 succeeds, but with powers 13 to 39 of (1 + e_1), not at most 10: prediction 3 of addendum 1 failed in its number.
- N3: class threshold 1.0097 up to 840 blocks and 0.99984 at 864 blocks (range-2 adversaries, angle grid pi/12), inside the predicted interval.
- E2 at r = 6: valid with the first rounded weights, threshold 0.866020. At r = 7 the first rounding (cosines 1/2, 3/5, 4/9) was **invalid**: far slack -1.1e-3 at (2, 0, 0, 0). A second set of weights gave the same slack. Changing the atom 4/9 to 3/7 makes it valid with threshold 0.719474. This was a search over nine pairs of small-denominator atoms; the verification of the chosen one is exact and does not depend on the search.
- E2 for the box 6 x 6 x 5 x 5 (900 blocks, all orientations): valid, threshold 0.965450.
- The mode `--atoms` of the floating-point program stalls at r = 7, 8 (few constraints, badly conditioned start). It is used only at r = 6.
- The mode `--n1` at r = 9 did not finish in 590 s. It is replaced by `--curve`, which uses offsets of max-norm at most 2.

## Final runs registered now

- **E2 at r = 8** with weights from `--refine 0.008 8` and small-denominator atoms. Prediction: valid with threshold at most 0.63.
- **E4 (exact).** For every nonempty subset F of {0,1}^4, gamma_F(G^ax) >= 1/2. This covers the uncovered families inside {0,1}^4 at their continuum cap of 1/2. Prediction: true.
- All floating-point tables and all exact runs repeated with the final builds and recorded.
