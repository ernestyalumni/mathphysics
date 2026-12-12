# YM-R292r | The sixth-power endpoint and its coordinate projection

## Result

The two determinant estimates, the individual-layer moment bound, and the signed endpoint estimate survive these checks. The argument at fixed small intensity in this note still includes an extensive Taylor remainder.

## Labels

**conjectured**. Paper audit. Opus and Kimi each read YM-R292 at 0a556e26, with separate detailed audits of the later sections. Corrections at 9a91dc29 and the plane proof YM-R303 (4) were checked against their questions. No measurement or formal replay.

## Evidence

1. The Gaussian trial loses at most half the variable count from its action after the mass term is dropped. The time wrap and the missing magnetic halves increase the determinant. Its longitudinal contribution and the transverse increment are \(O(1/\ell)\) per site and step. The extra open slice costs \(O(\log t/r)\), explaining the length hypothesis.
2. The starting gauge is chosen before integrating the walks. For the swapped \(ij\) face the free target coordinates above \(j\) cancel the inverse counts for the root. Choose \(A\) first, then the deleted-column cutoff \(A'\), then the large coupling. On every retained walk the chart is inverted only in a unit chord ball. The padded time difference has determinant one. Keeping every column of a deleted magnetic row in \(D\) bounds its log determinant loss by \(Ck|D|\), dominated by the exceptional probabilities. The affine shift can only raise the least-squares minimum.
3. The positive symmetric kernel at half coupling gives the one-layer comparison by first taking the preceding prefix in supremum norm. Its estimate is needed uniformly for every length through \(\ell\). The repeated pattern softens one step including both magnetic halves, exactly as in YM-R303. This gives the bounded face moments rather than just a bound for the entire layer.
4. In the finite reflection calculation the generic multiplicity is 32, with 16 for bottom tangential faces. Test curls vanish on top tangential faces. The ordered tree costs \(O(\ell)\) swaps and a frame change acts by a commutator with the deviation from the identity. The inverse columns and the projection columns contribute \(O(\ell)\) and \(O(\log(2\ell))\) respectively in absolute sum. The variation errors are \(O(\ell^2/\sqrt t)\) per coordinate. No uniform unit-direction claim is used.
5. Summing the covariance and fourth moments gives projected squared-norm variance about the rank bounded by \(C\ell^7\). The same bound applies to the positive part of the total excess in second moment. The harmonic estimate gives the central fourth-moment bound after adding the pointwise correction using the projection column sum. Both deterministic trace contributions cancel in the signed product. The identity \(2tp_f=|X_f|^2+t p_f^2\) has correction \(O(1/t)\) in second norm. The degree-twelve square gives the factor four after substitution, and the differentiated analytic remainder, integrated over length \(h\), costs \(O(Vh^{5/4})\).

The table records SHA-256 digests of the mathematical inputs and replies.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R292 | Kimi K3.1 Pro | 243a0727c537321c0cea6940493672aa363a68c8928af3324eee1f43855c08a9 | 01ef0b29fdfe27a0415ffe577ab9d6f8b475d23bd352936d8b9e012beeac1f36 |
| R292 | Opus 5.5 | 243a0727c537321c0cea6940493672aa363a68c8928af3324eee1f43855c08a9 | e8ff12153c3b646d6e4e7d656aedce47335989673e788f82c461614db6a81d76 |
| R292detail | Kimi K3.1 Pro | 64b1ec1505db119c88de789d896cd48fc4b2526c9a859efd502beb08d81a3773 | d517f13b484fb90f2aedc5e611ec2841510f9eb252d8ae48ea36e8cfd425038c |
| R292detail | Opus 5.5 | 64b1ec1505db119c88de789d896cd48fc4b2526c9a859efd502beb08d81a3773 | 829386cc3a25347b76d6e8ca59521b325facd422cfa94a1309ed8c2d599661f8 |

## Not done / not checked

GAP: These are paper estimates. The absolute cost still requires a growing heat time on the physical family. The leading local term and the remainder alone do not control the physical seed.

## Resume here

Check all short connected supports before discarding their signs. A gain in the projected residual may also be possible by retaining the Gaussian volume change in the pressure comparison.
