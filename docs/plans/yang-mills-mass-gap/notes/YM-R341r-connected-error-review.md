# YM-R341r | Connected transverse terms and signed averaging

## Result

The restricted transverse comparison survives two independent readings with explicit additional hypotheses from YM-R327 and YM-R333. It is uniform in the stated angular domain.

## Labels

**conjectured**. Paper audit. Independent readings of YM-R341 at `0ab01db5`. The local follow-up at `210dbd60` was checked separately here. No measurement or formal replay.

## Evidence

The gauge inverse has a row majorant of order \((1+d)^{-3}\). Its convolution square has order \((1+d)^{-2}\), so weighted closed walks are bounded at a fixed initial site through three steps and cost one logarithm at four. Factoring the actual inverse by the zero-field one is justified on the stated maximum norm chart. This yields the required fourth-order determinant estimates before taking absolute sums of the remaining terms.

For the cubic, the field \(u=G\nabla C_3\) has zero divergence by translation invariance and \(\langle Qx,u\rangle=3 C_3\). The sign from integrating \(fu\) by parts against the tilted density gives the directional mean **minus** the covariance with the derivative of the tilt. First apply it to odd tests with zero starting mean, then to the two even tests. The two integrations are needed for a remainder with the fourth power of the coupling scale. The gradient bounds and the restriction tails apply to the same domains.

The signed action is evaluated by its radial identity. Translating the bounded handle cutoff before taking the gradient preserves both its mean and its covariance with a translation-invariant insertion. Counting the translated handles lowers the error without dividing by a handle probability. The bridge to the actual angular integral still needs coverage.

The table records SHA-256 digests of the mathematical inputs and replies.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R341 | Kimi K3.1 Pro | 3f68b7cad5ebf37168fdeb88d6818544005f08ffdcd854014a808d071c0ef36e | 4583442d73531c3bae6b548fb5a310d8c80e08e23b4d994b013c6f3882d9086e |
| R341 | Opus 5.5 | 3f68b7cad5ebf37168fdeb88d6818544005f08ffdcd854014a808d071c0ef36e | 50b28ddd469b7df619055414d054945674fe543d2852983a07880815ffdb90f2 |

## Not done / not checked

GAP: The standing inputs include the convex variance inequality, local sixth derivatives, the radial formula and cutoff bounds. Neither the angular coefficient replacement nor full probability coverage follows from the restricted calculation.

## Resume here

Track the derivative factor of the actual Wilson vertex in the Fourier trace estimates to test the logarithm loss.
