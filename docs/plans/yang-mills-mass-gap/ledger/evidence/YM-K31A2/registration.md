# YM-K31A2 evidence registration

- **Date:** 2026-12-23
- **Lane:** native SU(2) single-link minorant and its volume-scaling obstruction
- **Type:** exact analytic Wilson calculation; no numerical run
- **Branch:** `ym/YM-K31A-kimi-uniform-escape`
- **Research note:** `notes/YM-K31A2-native-su2-minorant.md`

## Acceptance rules and predictions

Use six incident plaquettes in four dimensions and normalized Haar measure. Require the staple
norm to satisfy `0<=lambda<=6`, the conditional law to reduce to
`exp(kappa cos theta)/(2 I_1(kappa)/kappa)` with `kappa=beta lambda`, and `K=6 beta`.
Require `c_0=c_*=1` by continuous limit at beta zero and the large-beta asymptotic
`c_* ~ sqrt(pi/2) K^(3/2) exp(-2K)`.

For coupling, require `(1-c)^T` only for the isolated one-defect frozen schedule, and
`(1-c^N)^T` only for complete sequential all-link sweeps with absorbing identical coupling.
Reject any claim that one late local success removes disjoint gauge-invariant disagreements or
that fixed-`T` full-sweep bounds are volume-uniform.

## Reduction status

The coordinator checked the quaternionic staple reduction, Bessel normalization and expansion,
monotonicity proof, exact rational values `K=35847/2500` and `2K=35847/1250`, and evaluated the
exact exponential as `c_0=3.511369768976303e-13`. No simulation or statistical artifact was
produced.

## Adversarial review of frozen commit `d3752543b`

Lane D returned **ACCEPT** with no replacements. It independently checked the six-staple
quaternion reduction, Bessel normalization and expansion, monotonicity and aligned-staple
sharpness, both minorants, all exact constants, both coupling schedules, the modulo-gauge
obstruction, and the fixed-time volume loss. This closes the native single-link minorant
question only; thick-block propagation remains open. Cross-family review remains pending.
