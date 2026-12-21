# YM-N38ir-opus registration. Blind proof review of N38i

Reviewed: N38i registration and proof 8b337baec, frozen source 46f7f1a87 (Codex). Reviewer: Claude Opus.
This branch starts at 46f7f1a87, so it contains no output of the run.

**Read so far:** those three files; on master N38, N38b, N38d, N38e, N38f, N38g, N38h, N39d and N35 with their evidence.
**Not opened:** any N38i output, result note, checkpoint, verifier source or result, tracker summary.
**Exposure, disclosed.** Before this packet was assigned I read hardware lines of the coordination file. One contains the words
"primary cap checkpoint", another says "bounded cover slot ended". They suggest that the run reached its cap. I know no count
and no status. My proof verdict does not depend on it.

## Order

1. Run the checks below. Commit them with the verdict on the proof.
2. Only then open the outputs. Check them with mode `leaves`, which is frozen here.

## Checks

Program: `Rust/exact-transfer/examples/ym_n38ir_review.rs`, standard library only, one core, nice 19, under 0.5 GB. No
GPU. It shares no code with the reviewed source. It reads `features.csv`, `states.csv` (N38e) and `gram.csv` (N39d).

- **V1, invariance.** All 47 features at integer quaternion triples q and p q p-bar, exact in 128-bit integers. Decision:
  F(p q p-bar) = |p|^(2 deg) F(q), zero failures in 20000 random cases per feature.
- **V2, charts.** Random triples of SU(2), with central, collinear, q0 = 0 and coplanar cases. Reduce by a common proper
  rotation, find the chart, map back with the formula of the note. Decision: parameters lie in the root box, and all
  features agree to 1e-11.
- **V3, moments.** The magnetic Gram at s = 11949/5000 from my own one-chord series. Decision: agreement with gram.csv to 1e-12 relative to the
  absolute sum. Also P from the expanded polynomial against (u-4d)^2 - 8V, raw and sphere-reduced.
- **V4, tail.** My own evaluation of the N38h tail at beta_t = beta_s = 11949/5000. Decision: below d = 7116/10^6.
- **V5, blind estimate.** Largest value of V/(u-4d)^2 over 300000 random rows, then hill climbing from the best 40. This is a
  lower estimate of a supremum, not a certificate. Prediction: P > 0 at every point, and the maximum lies
  between .03 and .09, below 1/8.
- **V6, cost of the interval test.** At random points of the eight charts, the fraction of dyadic boxes of width 2^-k, k = 0..6, that pass the
  registered test, and the resulting estimate of the number of boxes. No prediction.
- **leaves (step 2 only).** From a recorded cover: prefix-tree partition, exact exterior test, my outward re-evaluation of each passed box,
  and a replay of the registered priority order against the recorded pending set.

## Addendum A1 (written and committed after V1-V6, before opening any output)

**V6b, size of the registered tree.** V6 samples cubes only, but the registered rule splits one coordinate at a time, so
intermediate boxes matter. Knuth's estimator: walk from a random root down the registered splitting rule, choosing a random child after each
failed test, and add 8 * 2^depth for every box met. The mean is an unbiased estimate of the number of boxes a complete
run processes. 20000 walks. This estimates a cost. It is not a cover and decides no sign, which belongs to N38i.
Prediction: between 8000 and 20000; no prediction on which side of the cap of 12000.

## What would count against N38i

A row with P < 0 found in V5 would exclude the polynomial test, and would contradict a PASS. A failure of V1 or V2 would break the reduction. A
gap in the partition, a passed box my evaluator puts clearly below zero, or a status that does not follow from the
registered rule would be a mismatch.
