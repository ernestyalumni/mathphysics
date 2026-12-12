# YM-R294r | A conditional check of the quarter slice bound

## Result

All three readings support (1)–(3) given YM-R280 (3). The threshold uses the original conditional average on one ring and the stochastic evolution on a full unpinned copy.

## Labels

**conjectured**. Paper audit. Opus, Kimi and Grok each received YM-R294 at cc0304b2 and the heat and observation statements. The clarifications at 13faa09b have been checked against those readings. No measurement or formal replay.

## Evidence

* With probability Gaussian reference the two factors in (4) cost \(-tn\) in total before integrating. The Gaussian square restores \(tn\) and leaves the cross term. One reading flagged the scalar. The amended convention writes \(c=e^{-tn}\) explicitly outside the gauge average for the Wilson price. A constant rescaling cancels in the spatial and information statistics. In the odd case condition on \(U\), then pass through \(X_d\). The other arc contributes \(T^r(w,u)\) and the factors before \(X_d\) are independent of \(W\) given \(U,X_d\). Conditioning on \(W\) requires the reflected index instead.
* Orbit maps are sufficient in those spatial marginals by the projected density. No quotient of the pinned Gaussian auxiliary variable is needed. The two factors paired across the endpoints in Cauchy give \(CC^* T^r\) and \(T^r CC^*\), each \(T^m\). The two posterior divergences therefore bound \(-2\log G\) from above. They each average to at most \(B\).
* The tensor of a **single** row with itself gives independent mean inner product \(Z_{2m}/Z_m^2\). The opposite mean is at least \(e^{-2B}\). At heat time \(\tau m^2/t\) the coefficient in YM-R280 is \(126\tau/25\) with no factor one half on the Dirichlet energy. The feature is invariant and even, and the pairing is the same by time translation. The mean loss is at most \((4+252\tau/25)(1-e^{-2B})\).
* Conditional projection in the observed stochastic pair gives the squared correlation over the variance. The Bernoulli comparison gives its independent bound with failure probability \(p\le L\). Its relative entropy is \((1-p)K_m+p\log(1/v)-h_2(p)\) when \(v>0\). At the proposed thresholds \(I_{\rm slice}+2L\le19/400<1/21\). The heat estimate is an input from the earlier calculation. Its full derivation was outside this packet.

The table records SHA-256 digests of the mathematical inputs and replies.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R294 | Grok 4.7 | 9b7715c121d613da937c80b844c1dc00e142353c01f7b563ec5c588d10f8a632 | d4fcf460846f58dcb3b55b2e562b88cde7ce2edcace09172cf55af74f7d0b198 |
| R294 | Kimi K3.1 Pro | 9b7715c121d613da937c80b844c1dc00e142353c01f7b563ec5c588d10f8a632 | 110714754d3302271220c315aa37234993f3730e2ea7d25073be4ca7730c49a7 |
| R294 | Opus 5.5 | 9b7715c121d613da937c80b844c1dc00e142353c01f7b563ec5c588d10f8a632 | 7f88743b2b3de85aa4ca5a758606c72793c116c715376f98bfcf1dd90a662ca8 |

## Not done / not checked

GAP: Neither required smallness estimate follows from that calculation. A convenient frozen configuration does not represent the conditional average. No seed, continuum result or physical gap is verified.

## Resume here

Try the pinned restart and separately estimate slice information under the stationary dynamics. Keep the two heat generators distinct.
