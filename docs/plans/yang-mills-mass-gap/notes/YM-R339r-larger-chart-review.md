# YM-R339r | Seams and scale losses in the dyadic periodic chart

## Result

The two readings support the deterministic coverage argument with the stated period range. Its probabilistic use requires the unconditional rectangle list in YM-R338.

## Labels

**conjectured**. Paper audit. Independent readings of YM-R339 at `8c3564fb`. The local follow-up at `8e7a80c2` was checked separately here. No measurement or formal replay.

## Evidence

Identified corners are handled on a lift, with one common periodic initial frame. A face of positive interpolation weights uses only runs in that face. Removing repeated grid nodes preserves the refinement relation and every remaining child interval has length comparable to the current scale. Pair the old corners along the child direction. The change of interpolation weights is the child-to-parent length ratio times the transverse weight. Multiplying by the old error proportional to the parent length therefore gives coefficient one on the old discrepancy per unit length.

The normalizing factor has a quadratic loss in the diameter of the corner values. Summing these losses with their scale squares prevents a constant loss being raised to the number of refinement levels. The error from exchanging runs is charged separately. The resulting circulation bound holds for every plane prefix in the comparison, including prefixes through a seam.

In the continuation, summation by parts against the product heat kernel moves differences onto the kernel and estimates the rectangular prefix sums on the relevant length scale. The estimates are for the ordinary divergence-free slice. The early-time integral and the remaining heat term use different bounds. The late term is made small first by choosing the fraction of the period, then the allowed circulation error is decreased. This avoids a dependence of the chosen fraction on the random field.

The table records SHA-256 digests of the mathematical inputs and replies.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R339 | Kimi K3.1 Pro | f5ef6fb5e2d3746e230e9052ce33a2993cf52c0f2e1bddf3c88dfcac27fb254e | 0def33ab6171a4a4bf092f0eac8a171940ac7fe75631009dba2d9fbc5565bbd6 |
| R339 | Opus 5.5 | f5ef6fb5e2d3746e230e9052ce33a2993cf52c0f2e1bddf3c88dfcac27fb254e | d04bf3bb2ad340bb831ed721c1ab123008e2752620963de67d81442fad23eb2a |

## Not done / not checked

GAP: The fixed angular cap, first-order symbol control and ordinary slice continuation are retained inputs. This gives no conditional concentrations at a prescribed exterior and no pressure estimate on its own.

## Resume here

For less restrictive periods check summability of the exchange errors with the bent-path family, or average before taking a maximum.
