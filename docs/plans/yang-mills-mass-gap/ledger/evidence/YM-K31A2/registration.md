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

For coupling, distinguish binary disagreement probability from expected raw or gauge-quotient
Hamming cost. In the isolated one-defect schedule with identical frozen other links, require the
two conditional rows to coincide and the optimal post-update cost to vanish. The optional
common-Haar/residual coupling has the weaker, suboptimal bound `(1-c)^T`; it is not an (E)
escape test. For complete sequential all-link sweeps with absorbing identical coupling, require
binary failure at most `(1-c^N)^T` and expected raw Hamming at most `N(1-c^N)^T` (or the actual
terminal support diameter in place of `N`). Reject any claim that one late local success removes
disjoint gauge-invariant disagreements, that the frozen example changes bad pins, or that
fixed-`T` full-sweep bounds are volume-uniform.

## Reduction status

The coordinator checked the quaternionic staple reduction, Bessel normalization and expansion,
monotonicity proof, exact rational values `K=35847/2500` and `2K=35847/1250`, and evaluated the
exact exponential as `c_0=3.511369768976303e-13`. No simulation or statistical artifact was
produced.

## Adversarial review of frozen commit `d3752543b`

Lane D returned **ACCEPT** with no replacements. It independently checked the six-staple
quaternion reduction, Bessel normalization and expansion, monotonicity and aligned-staple
sharpness, both minorants, all exact constants, both coupling schedules, the modulo-gauge
obstruction, and the fixed-time volume loss. That same-family review missed the distinction
between binary failure probability and expected Hamming `R_T`, and incorrectly accepted the
frozen-environment example as bad-pin escape.

## Cross-family correction, 2026-12-24

Codex review (tracker comment 2731) accepted the sharp constant but rejected those two coupling
interpretations. The corrected note now proves `R_{ell,T}=0` after the first update in the
identical frozen schedule, labels the common-Haar/residual bound as suboptimal and unrelated to
(E), and replaces the full-sweep formula by

\[
 \Pr(\text{no all-success})\le(1-c^N)^T,\qquad
 \mathbb E H_g\le\mathbb E H\le N(1-c^N)^T.
\]

It also states the `c^{-N} log N` requirement for expected cost below one and withdraws generic
`R_1<1`. The native density result is unchanged. The next native question is Doeblin mixing of
the actual pinned interior law followed by a uniform newly-generated-good-pin estimate.
