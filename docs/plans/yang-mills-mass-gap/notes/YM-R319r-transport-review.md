# YM-R319r | Transport direction and cubic gradient

## Result

The upper log cost without the logarithm in the side length passes both reviews. The relative entropy bound has the conditioned Gaussian as first argument.

## Labels

**conjectured**. Paper audit. Kimi and Opus read 340c1b61. The additional details at f6618229 were compared with both reports. No measurement or formal replay.

## Evidence

The coordinate quantiles send the restricted Gaussian to the density with the smooth lower potential. Only positive diagonal entries of a triangular matrix enter the log determinant. On an inner homothetic boundary the outward flux of \(T-w\) is bounded above by \(r^{-1}-1\) times the Gaussian flux of \(w\), bounded by the dimension at each fixed volume. Passing to the limit uses positivity of the diagonal entries. The remaining maximization uses curvature at every point of the ellipsoid. An arbitrary measurable log correction can be bounded before forming the map.

In the cubic estimate the total absolute coefficient after averaging over translations is \(O(1)\). The projection removes frequency zero. At all other frequencies the internal Gaussian contraction vanishes and the two cross contractions give a convolution with denominator \(Wt^2\) by unitarity. Off-diagonal entries obey the covariance Cauchy bound. The counting sum of the three inverse multipliers is bounded by the square of the \(3/2\)-power sum, of order \(W^2\). These factors give \(W/t^2\) before multiplication by \(t\). The gradient remainder incurs at most \(C b^2W/t^2\) in the final log cost.

The upper integral is bounded on the larger domain and the Gaussian integral there is at most the full Gaussian integral. Jensen on the requested domain gives the other direction. This is also why an arbitrary large-field extension or a reverse entropy estimate is unnecessary.

The table records SHA-256 digests of the mathematical inputs and replies.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R319 | Kimi K3.1 Pro | 3e82079c6946583eacb4f175bc6f8c50dbcb740111bb8280697f3f8891b65ef4 | 42860ced3fd0706d1b0df38fe20b8fd904fd6a1369aa040fa13b59b7671ff03b |
| R319 | Opus 5.5 | 3e82079c6946583eacb4f175bc6f8c50dbcb740111bb8280697f3f8891b65ef4 | 37d69d4e8af34938937229f562ba8db8601edb07ff9f8a994a7e3f7778636bed |

## Not done / not checked

GAP: The action and chart bounds in a Wilson application must first be established uniformly on the full region. The derivative of a log error is uncontrolled.

## Resume here

Combine with YM-R314 (9) and (13), retaining a separate analysis of the constant and signed sectors.
