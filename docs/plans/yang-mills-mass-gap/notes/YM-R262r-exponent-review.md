# YM-R262r | The optimal limiting sign-quotient rate

## Result

The coefficient 20 fails for general positive transfers. In the specified sign-quotient regime the limiting exponent is sharp. The result leaves open an interval for general transfers.

## Labels

**conjectured**. Paper audit. Opus 5.5 and Kimi K3.1 Pro read 015e5111. The checks here include the clarifications and endpoint calculation at 03287fdd. No measurement or formal replay.

## Evidence

Use \(D=m\log(S_m/S_{m+1})\), \(u_*=1/40,\ c_*=\operatorname{arcosh}(e^{u_*})\), and \(\beta_*=1/(c_*\tanh c_*)\). For the simultaneous sign quotient the even Walsh partition is \(H_N(a)\). Lifting invariant functions to the cube preserves their expectations. Using the entire cube trace would change the covariance. At \(a=c/N\), the nonconstant even term in \(H_N(2a^{3/2}/(1+a))\) is \(2c^3/N+O(N^{-2})\), with the remaining degrees \(O(N^{-2})\). This gives \(M_m\sim e^c c^3/(N\cosh^2 c)\) with \(K_m=2\log\cosh c+O(1/N)\). The error in \(D=c\tanh c\log(N/c)+o(1)\) is bounded by a constant times \(\log N/N+(\log N)^2/m\) uniformly on each compact positive interval of \(c\). Thus \(m\) even and \((\log N)^2=o(m)\) suffice also for moving \(c_N\downarrow c_*\).

Every fixed \(\beta<\beta_*\) admits a fixed \(c>c_*\) sufficiently close to force \(M_m e^{\beta D}\to0\) with cost eventually above the target. The state space grows. A uniform constant is essential. Opus also proposed \(c_N=c_*+N^{-1/2}\). The cost increment above the target is \(2\tanh(c_*)N^{-1/2}+O(N^{-1})\), and the excess exponent times \(\log N\) tends to zero. The limiting product \(e^{c_*}c_*^2/\cosh^2 c_*\) therefore excludes constants strictly above it at equality, with no conclusion for smaller constants.

In the inhomogeneous setting the subtraction of the independent marginal contribution removes exactly the terms \(U=V\) in (4). Both orders with one empty set remain positive. Consequently \(L=-\log M_m\) bounds the probability of a nonempty retained set with energy below \(L\) by \(Ze^{-L/2}/2\). The lower bound on the cost gives nonempty sets a positive limiting lower mass. This implies \(L/m\to0\) only after using \(D/m\to0\). The error in the truncated first moment is controlled by the second moment of the **number** of retained indices, without an upper bound on their energies.

A singleton with trivial character and two equal nontrivial characters yield the two exceptional estimates in Section 3.1. The nontrivial contribution uses the squared norm of the character sum, including the diagonal \(\sum_i a_i^2\le C_0\max_i a_i\). These errors vanish under the specified activity bound. For the centered character variable \(X\), odd moments are nonnegative. The first moment vanishes, so \(E[X\cosh X]\ge3E[\sinh X]\). Convexity of \(f(v)=\operatorname{arcosh}(v)\sqrt{v^2-1}\) and \(f'(v)\le1+v\) for \(1\le v\le3/2\) give the Jensen step in (6). Above \(3/2\) the elementary mean bound exceeds \(2/3\). Adding the free-coordinate term uses \(g'\le2\), giving the required lower rate for \(D/L\). The two-valued example saturates the even Jensen bound.

The exact hypotheses are vanishing maximum activity, bounded sum, \(M_m\to0,\ D/m\to0\) and \(\liminf K_m\ge1/20\). The upper rate is a limsup, without a common finite-size error across all such sequences. The simple exponential form of the universal YM-R258 price further uses \(D^2/m\to0\) to drop the error in the exponent.

The table records SHA-256 digests of the mathematical inputs and replies.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R262 | Kimi K3.1 Pro | fb4b204825f173fa90c8c8e248c6fe4b6b0b2fa5dcbc9d5926d9ededcda23741 | 63b980465e08801605b4480d116ef3da025e2a9763a1276b2c83119f90fe9f3c |
| R262 | Opus 5.5 | fb4b204825f173fa90c8c8e248c6fe4b6b0b2fa5dcbc9d5926d9ededcda23741 | a72a347e7505a591851c329b471f63f8c19790ca78e6640c1b32ca3b64551dee |

## Not done / not checked

GAP: No assertion outside the specified sign quotients follows from the Jensen argument. In particular there is no Wilson realization, uniform endpoint constant or physical slope estimate.

## Resume here

Compare a candidate sharper general exponent with both the simultaneous sign quotient and the independent product before applying it to a Wilson transfer.
