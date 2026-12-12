# YM-R350r | A single marked step and conditional doubling

## Result

Both reviews support the fifth moment for a deterministic straight rectangle, including two winding sides. The one-step estimate has no rotation-restoration cost.

## Labels

**conjectured**. Paper audit. Independent readings of YM-R350 at `61155567`. The local follow-up at `d93f6438` was checked separately here. No measurement or formal replay.

## Evidence

With a single marked factor \(K_s=K^{1/2}C_s K^{1/2}\), cycling all unshifted kernels past the projection gives \({\rm Tr}(C_s K^n P)\). As \([K,P]=0\) and \(K^n P\) is positive, its trace bounds the absolute trace with the contraction \(C_s\). There is no need to commute \(C_s\) with \(P\). At the last step the actual kernel is \(K_sP\), which retains the closing transport.

For the ordered interpolation one only needs \(\Delta D_*\le2\) and \(\sum_i|D_i|^2\le1\) at large \(t\). They hold even when \(D_*\) grows, since \(R^{3/2}\log(t)/t\to0\) in this range. On the exceptional set bound the actual component increment by two, keeping the shifted random variable estimated on the whole space. This costs \(2t^{-10}\) in fifth norm.

The complementary path of length \(m>0\) factors through a layer for even \(m\) and an ambient Gaussian for odd \(m\). At \(m=0\) two independent Haar rotations of a common layer give the joint orbit measure even for nontrivial stabilizers. Conditional on the midpoint and the auxiliary variable the two outer laws are independent copies. The conditional minimizer of the fifth-power cost cancels the cross terms in the vector inequality. Thus the dyadic exponent is \(4/5\). Adding \(1/6\) from the smoothed shift gives \(29/30\), with the endpoint replacement costing only \(1/2+4/15=23/30\).

The table records SHA-256 digests of the mathematical inputs and replies.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R350 | Kimi K3.1 Pro | ee9c12875f68806f38bea537b7474b10ed30473f2813546cc9d8f0eff5a273a8 | eccc944357e37c066e6f87ee6fd91aed06613bcf5deb4a59687415fe751418ab |
| R350 | Opus 5.5 | ee9c12875f68806f38bea537b7474b10ed30473f2813546cc9d8f0eff5a273a8 | 299399a77998a7e26ae08802692aacf945d93ad32d837b868fbef6013ae69ce2 |

## Not done / not checked

GAP: A moment at each placement cannot be substituted into a maximum over the full box at no cost. Multiple marked crossings need a fresh projection argument.

## Resume here

Pass from the individual fifth moments to a normalized weighted average at each mesh, retaining all corner weights.
