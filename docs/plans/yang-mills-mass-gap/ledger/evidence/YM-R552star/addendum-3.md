# YM-R552star addendum 3 (December 21, 2026)

Written after the recorded runs of addendum 2 and before the runs below.

- **Purpose.** A dyadic cube of side 16 has 16 split levels. A lower threshold there relaxes the uniform split angle that the split form needs (0.041 at side 8).
- **Run.** Weights from `--refine2 0.008 16` (offsets of max-norm at most 2, floating point), rounded to integers; then the exact verification E2 over all offsets, unchanged except that autocorrelations are summed lag by lag instead of over pairs. The new loop reproduces the exact output of the earlier build on the four recorded certificates.
- **Predictions.** Valid with cosines 1/2, 3/5 and 3/7 or a nearby small-denominator choice; threshold in [0.20, 0.23]; admissible uniform angle in [0.085, 0.10].
- **If the rounding is invalid** for every atom choice tried, the row is dropped and the attempt is recorded.
