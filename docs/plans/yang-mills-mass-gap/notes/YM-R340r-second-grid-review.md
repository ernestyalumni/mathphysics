# YM-R340r | The second-order comparison of the first bulk coefficient

## Result

Both reviews support the uniform comparison after the grid-cutoff domain was specified precisely. The integrated bound is stronger than the supremum estimate in its stated range.

## Labels

**conjectured**. Paper audit. Independent readings of YM-R340 at `5c15f910`. The local follow-up at `cebe210e` was checked separately here. No measurement or formal replay.

## Evidence

In the cubic graph the contraction of two legs at one vertex is translation invariant and has zero projection onto the nonconstant slice. The remaining contractions tie the three frequencies by a single relation. The Wilson curl makes the numerator vanish to first order at each vertex. The soft bound on the product of the three inverses thus loses one inverse square, leaving sums of two inverse squares on independent frequency coordinates. Differentiating twice in the constant tuple can restore two powers on a soft line, giving a single logarithm in four dimensions.

The grid issue is different. A continuous cutoff must vanish before a soft line reaches the possible nonuniform part of a symbol. It need not agree with the grid there. The amended proof charges the **continuous** discarded small sets and the **discrete** exceptional rows separately. For any two distinct line variables their linear transformation on the two frequency slots is unimodular on the torus and on the product grid. This includes coincident soft regions. Taylor comparison of cell averages removes the second-order term by periodic integration of the Hessian and charges the third derivatives with one additional mesh factor. The resulting zero-background error is \(O(b^{-2})\).

The reflection parity gives zero first derivative. The factor \(|a|^2\) from the second derivative converts to \(C b^{-2}|y|^2\) in angular variables. Its integral lacks the logarithmic radial divergence of the unweighted integral. Multiplying by \(W/t\) therefore yields relative \(O(b^2/t)\) in the regime of the stated exponential comparison.

The table records SHA-256 digests of the mathematical inputs and replies.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R340 | Kimi K3.1 Pro | 1aeca7567f798165762a55dc028ca1145d588bbe8234fdd687edb7158a421c8d | 35e210e186d9ff10286868cc66520c54f1e7cd8120f335a961870c2fc0677ada |
| R340 | Opus 5.5 | 1aeca7567f798165762a55dc028ca1145d588bbe8234fdd687edb7158a421c8d | 0ba962199fe9b13e85489165774a12be2a7513c435fa0308638629b6c8491738 |

## Not done / not checked

GAP: The exponential comparison needs control of its exponent. The pointwise error may grow at widths comparable to the square root of the coupling. The nonlinear remainder is a separate input.

## Resume here

Mark a single soft covariance and test whether the limiting two-leg coefficient vanishes at zero by the flat determinant identity.
