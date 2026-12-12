# YM-R314r | Ordinary Wilson pressure and spatial density

## Result

Both reports support (1)–(3) given the geometric part of YM-R315, the slice estimate of YM-R316 and the stated YM-R165 comparison. This covers all time and spatial indices in (3).

## Labels

**conjectured**. Paper audit. Opus and Kimi independently read 21d4bc75. The subsequent clarifications at 8fc7e13c and the scope of YM-R165 (1) at 08528b3a were checked against their reports. No measurement or formal replay.

## Evidence

In the four-axis comparison the slab is a positive projected kernel with identical multipliers on both sides. Schatten Hölder needs no even period. The probability of the small-face set suffices for an upper estimate by the chart area formula. The path from YM-R315 remains in the chart because the action controls the gradient and the constant commutators, and at least one parallel line has error bounded by the averaged fourth norm. The closed angle cap retains uniform Fourier transversality.

On the slice, removing the pinned constant tangent costs \(W^{-3/2}\) and contributes a shear of determinant one. The linear log-Jacobian variation in the slice vanishes by translations. Squared row estimates for the preconditioned derivative give the quadratic correction. For changes in constant parameters, summing \(O(|z|^{-2})\) over all nonzero frequencies costs \(O(W)\). The first variation perpendicular to the minimizing common line vanishes by axial symmetry. The residual \(C\sqrt{WS_0}\) can be absorbed into \(tS_0/2+O(W/t)\). No simultaneous diagonalization of a noncommuting tuple is used.

The lower integral requires a separate uniqueness argument. Average (15) before taking principal logarithms. The error per direction is bounded by \(2a_*/\sqrt W\), which gives the correct metric in (16). Each direction separately bounds the ordinary gauge gradient, and normalization by the mean yields a mean-zero imaginary part in the positive quaternion hemisphere. Constant conjugation preserves the slice. The local derivative bound along chords then proves injectivity on the lower domain.

The angular price is \(t^{-3}\log t\). The powers \(W^{6-3/2-3}\) and \(t^{9/2-3}\) agree with the normalization. The zero spatial term is \(4/b^2\) in the scalar determinant ratio. The pressure cost is large. Opus asked whether the comparison in YM-R165 includes time reduction. Its statement and Section 1 explicitly cover \(h\ge m\) and \(n\ge m\). The bulk factor cancels, so this applies with \(m=b(t)\) and the same bare coupling.

The table records SHA-256 digests of the mathematical inputs and replies.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R314 | Kimi K3.1 Pro | df3fc887e60f0add9eda2583fefba44cc6913c329bc333a5216105bfcf1d71c9 | 15ef0008cccedc3010dbcad4e68800c97ed84c873ca020a0a7838796b4ad6df0 |
| R314 | Opus 5.5 | df3fc887e60f0add9eda2583fefba44cc6913c329bc333a5216105bfcf1d71c9 | 8c2581ae69f53a6883fd56f778efc473b8038779395453ca2efb8b90859caa69 |

## Not done / not checked

GAP: The result is a bounded log error. It supplies neither a differentiated insertion nor small total cost at physical scaling. No continuum limit or mass gap follows.

## Resume here

Use YM-R317 and YM-R319 to test the larger scale and keep the sign partition in the leading constant.
