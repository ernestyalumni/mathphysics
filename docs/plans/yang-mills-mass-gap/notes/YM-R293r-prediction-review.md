# YM-R293r | Checking the observed static spectrum

## Result

The two static terms and the Gaussian and hidden-space examples pass at fixed size. The sufficient small trace in the Gaussian application requires a large enough multiplier.

## Labels

**conjectured**. Paper audit. Independent Opus and Kimi readings of YM-R293 at 223ac5f4. The counting and Gaussian clarifications at 6f95c82b were also inspected. No measurement or formal replay.

## Evidence

* For a hidden component at \(D>2\Lambda\) the resolvent costs at most two. Below this cutoff, completing the square in \(x=Q^{1/2}u/\sqrt2\) yields the positive contraction \(R(I+R)^{-1}\) with coefficient \(1/4\). Summing against the hidden projections of orthonormal eigenfunctions costs at most \(2\Lambda B(\Lambda)\) before the factor \(1/4\).
* In the intermediate mass the synthesis norm is at most \(1+1/2\). The correction first multiplies coefficients by \(\lambda_j\), projects, then applies \(D_h^{-1}\). Thus \(4\Lambda[W-(9/4)N_{\mathcal A}(8\Lambda)]\le2\Lambda W+\Lambda B/2\). This gives the claimed \(9/2\) and \(1/4\). The heat integration uses full spectral projections, with one compression. The compressed heat itself need not be a semigroup.
* The Gaussian computation uses one observed direction per spatial Hermite occupation vector. For \(M\ge1\), \(C=2\sqrt5\) compares the two counts. The small trace in (6) fails at small \(L\). The revised sufficient \(L\ge10\) follows from \(x_k\ge10+5|k|_1/11\), the three geometric sums and \((101/100)125/20000<1/151\). Exponentiating this last log bound gives a centered trace below \(1/150\), sufficient since \(9/2+C/4<6\).
* The circle example cancels the Jacobian at each site in the periodic product. The error event costs \(O(m\varepsilon)+4^{-m}\), and the smoothed indicator has vanishing energy times \(m^2\). In the independent pairs the weak component has weight of order \(R^{-2}\), hence a nonvanishing total at \(R^4\) copies. The inverse-moment expression for the minimizing energy in its own mass is at least \(kR/24\), even though the true observed information stays positive.

The table records SHA-256 digests of the mathematical inputs and replies.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R293 | Kimi K3.1 Pro | 7e4ee0ff2190dd45c5f76e4f4fda137e71ca2c9a468c8ec6e8009ebbcd428660 | 300c6c20bd1b2c33633f62753da6593f2847e0c671d015a97b1a0055dd94705f |
| R293 | Opus 5.5 | 7e4ee0ff2190dd45c5f76e4f4fda137e71ca2c9a468c8ec6e8009ebbcd428660 | aa7b8bf76d4cd81c5c3d5ad6125bd2a0a2ea54b837a98373fcfb7ac08825cf50 |

## Not done / not checked

GAP: Wilson estimates on the two static quantities at the required scales remain open. Neither example is a Wilson field. A small static minimizing count alone has no certified implication for the physical gap.

## Resume here

Estimate the capped low-energy coupling together with the minimizing count. Retain the distinction between a large fixed multiplier and a general positive one.
