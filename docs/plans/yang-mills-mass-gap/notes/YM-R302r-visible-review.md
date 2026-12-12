# YM-R302r | Counting energies in the observed field

## Result

Both reviews support the sufficient growth and vanishing conditions. The converse in Section 2 holds for the supremum of the stated trace envelope only.

## Labels

**conjectured**. Paper audit. Kimi read YM-R302 at a34ab00a. Opus also read it together with YM-R301. The extra constants and projection convention at 7583af92 were checked. No measurement or formal replay.

## Evidence

1. The mean of the log is at most the log of the mean. The latter uses the compression of one full heat, with each eigenspace weighted by its projection. A semigroup on the observed variables is unnecessary. On the tail beyond \(2^j\), integration by parts drops a nonpositive term and gives \(2\exp(-x^2 2^j/2)\) when \(w_j\le x/\sqrt2\). At fixed \(x\) take the iterated limits before sending the fixed \(j\) to infinity.
2. The least such index has integral bounded by \(\sqrt2\sum_jw_j\). Conversely for \(w_j\ge 2^{-j/4}\), a count within a factor two in its logarithmic rate gives envelope at least \(j\log2/4\) below \(w_j/2\) for all large \(j\). At each point the number of such intervals is at most four times the envelope divided by \(\log2\). This controls their total length, hence the sum after multiplication by two.
3. For the scalar comparison use the full trace including the constant to bound \(1+N\). The choice \(u=R^{-1/3}\) gives exponent \(2/3\). Mass \(1/m\) retains a fixed weight on energy one. In the finite refresh control the extra ratio \((\log(2+R_m)/\log R_m)^p\) is bounded. With the moving lower cutoff included, the profile is bounded below by a positive constant times \((\log R_m)^{1-p/2}\). This checks the border \(p=2\) for this sufficient-envelope approach.

The table records SHA-256 digests of the mathematical inputs and replies.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R301joint | Opus 5.5 | e82012dcfc3450d87771ad75ffd60571c5a66234c76477a8fdff77bf47f93d6e | dd7300bc944f729587f7bdfa2803f7e60613d61afd0c2202a0bff839f7dfbc42 |
| R302 | Kimi K3.1 Pro | fde093f962fdaa992c0408ca744ad03dd3f94336b3df25b3515a10186379ed35 | 1192dacf95ae667bc5ba9859dac258f6cab258765a0901c9ed5a8258f47b89b7 |

## Not done / not checked

GAP: There is no sharp necessity result for a Wilson transfer, and the visible growth and decay estimates remain open. The finite refresh example checks a return functional only.

## Resume here

Seek bounds that keep the logarithm inside the stationary average, or prove both projected-count conditions uniformly on the required family.
