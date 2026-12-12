# YM-R295r | One frozen spatial slice and the free link heat

## Result

The step at equality, the translated lengths and the adaptive integral survive. A proposed factor increase in the first information bound counted quaternion components as whole unit vectors.

## Labels

**conjectured**. Paper audit. Opus and Kimi rederived YM-R295 at 4d92a13c. The clarifications at d93a3032 include the count queried in the second reading. No measurement or formal replay.

## Evidence

* The observation in Section 1 consists of two lists superposed in one space. Each has \(3V\) unit quaternions and squared norm \(3V\) in dimension \(n=12V\). Thus \(|\sqrt t(X+Y)|^2\le 4t(3V)=nt\), as also checked by the first referee. The mean relative entropy to \(N(0,(1+t)I_n)\) is at most \(n\log(1+t)/2\). The contrary calculation assigns norm squared \(n\) to each list and is incorrect. The displayed \(6V\log(1+t)\) remains.
* The frozen slice removes \(3V\) links. Time links touching it remain free. The artificial rotation of the first list is used in the gauge adjustment only. The conditional observation bound uses the full projected heat on free coordinates at that pin. Gauge multipliers commute with this projection, and the operator log is taken in the invariant sector. The averaging uses the equilibrium pin.
* Summing the individual block deficits before the entropy penalty gives an energy cost \(tQ_0/(2q^2k^2M_\ell)\) per unit summed deficit. The available coefficient on this sum is \(1/k\), even at \(q=1/k\), where the coefficient on the residual full divergence vanishes. This gives the time in (1). The chain rule in the pinned path uses only the shared spatial level for each succeeding block.
* At \(k=16,\ q=1/16\) the lower time coefficient on \(\ell^2/t\) is \(1/378\). There are at least \(b/2\) common shifts. In the adaptive form the length total costs at most \(m/32+5m/256\), and \(2(1-q)/(1-4q)=5/2\). This verifies the \(10/(h\log 2)\) factor. The massless Dirichlet covariance gives squared correlation \(a/(m-a)\ge1/3\), so merely fixing the pin need not make the bridge information small.

The table records SHA-256 digests of the mathematical inputs and replies.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R295 | Kimi K3.1 Pro | 9ed8f77624121ab90e8fb20c4bf41ea339705f0e5db3f0e9e2e7ac98c4b9da35 | 6dcb8cee2c0dc930c51bc045cfdeb3de9d86d1634243c543f40d954f09163624 |
| R295 | Opus 5.5 | 9ed8f77624121ab90e8fb20c4bf41ea339705f0e5db3f0e9e2e7ac98c4b9da35 | f7c1b0bc1b07b1685a614e5c389b9b6a11886d3b1e1dbb9c34f542eb74f76d75 |

## Not done / not checked

GAP: The physical return estimate on the free links under the pinned law is missing. These are paper comparisons under the fixed finite Wilson heat conventions. No absolute seed or mass gap is certified.

## Resume here

Use the integrated return test only with a bound over the correct range of positive times. Compare separately with the ordinary unpinned calculation.
