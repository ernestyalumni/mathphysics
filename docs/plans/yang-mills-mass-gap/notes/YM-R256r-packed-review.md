# YM-R256r | Checks on the two chain families and the exterior forest

## Result

The Opus and Kimi checks of YM-R256 and a fresh count agree on the packing, finite cycle criterion and retained dimensions. The 32-site construction improves the retained count on cycles and singly opened cycles. The arrays with \(k=2\) improve it even for the cut into at most three consecutive centers. The bounds on the conditional dynamics still require the open-chain results of YM-R252. A smaller exterior is no estimate of its entropy cost.

## Labels

**conjectured**. Paper checks. The readings addressed fb6757fa. The edits through c1ec5a6f spell out the circumference, entropy constant, tree and slope details below. The inputs from YM-R190, YM-R238, YM-R240, YM-R245 and YM-R252 retain their own hypotheses.

## Evidence

### 1. Parities and seams

For the first family the even triple of coordinates and odd last coordinate give \(m^3/2\) cycles, each with \(m\) centers. For the second, the odd triple gives \(m^3\) cycles. A change of the first coordinate by one or either middle coordinate by two reverses the sign in (4), even at the seam. The period shift adds \(m\) to the corresponding integer exponent, which is even. At an even middle coordinate the two neighboring candidates for a selected fourth-direction link have opposite signs, so precisely one uses it. At the common first-direction link the neighboring second-family centers approach from opposite fourth directions. Thus the two faces there are different. The sets of selected types used by the two families are disjoint.

There are \(T=3m^3/2\) cycles. A cycle with \(N=m\) centers uses \(5m\) selected links. With \(V=8m^4\) this leaves \(V/16\) unused. Each isolated deletion releases four more to singleton blocks, while the two neighboring shared links become unshared. An open component of \(N\) centers uses \(5N+1\) selected links and \(30N+6\) distinct faces. Counting by the selected link assigns each face exactly once. Only a two-center bond needs four exterior routes. The five-route factors contribute one-site weights and the six-route factors constants after integration.

The incidence check counts links meeting endpoints and parallel translates. For example a first-family direction-4 exterior link can see two at one end and one at the other. In the second family a link from \(T_s\) in direction 1 can see two at its endpoint and the one parallel translate \(I_s I_{s+1}\). A residual link from \(I_s\) in direction \(F_s\) sees two and one. In the layers with two parallel translates of a direction-\(F_s\) link the endpoint contributions vanish. Both readings checked all the cases in Section 4, including wraps. Splitting the assignment cannot increase a former count. A new exterior link sees four singletons and two formerly shared spins. Thus \(n_{be}\le3\), with \(\sum_b n_{be}=6\).

### 2. Closing the cycles

Fix two opposite centers. The normalized transitions through the \(m/2-1\) interior sites of either arc minorize their next-site comparison probabilities by \(e^{-2t}\). The remaining terminal bond has max/min at most \(e^{2t}\). Integrating it against the two propagated distributions and dividing by the smaller integral gives at most \(1+\delta_m\). Cross ratios thus cost \((1+\delta_m)^2\) for each arc. At \(\delta_m\le1/100\) the product and its reciprocal lie in \([1-1/16,1+1/16]\). Integrating the cross-ratio comparison over the other two variables gives the same bounds on the ratio of the anchor joint density to the product of its marginals.

The centered two-projection estimate gives the variance coefficient \(2C/(1-1/16)\le3C\). YM-R252 (11)–(12) then gives \(2\Lambda_X+3C/2\le3\Lambda_X\), since its Section 8 defines \(\Lambda_X=2(L_0+C)\). Restoring the selected spins uses the original incidence bounds, so no further factor depending on \(m\) enters (6). This calculation takes the estimates in YM-R252 as inputs, including the entropy comparison. At finite parameters retain the explicit test (1).

For the running criterion \(31/10<\pi<22/7\) gives \(11/(3\pi^2)<77/190\) and \(\beta<72/77\), respectively. Consequently \(2/(4+\beta)>77/190\). For \(t\sim a\log M,\ m=LM,\ 0<a<2/(4+\beta)\) the cycle condition holds eventually since \(a<1/2\). The exponent \(r=a(4+\beta)\) is strictly below two. For cuts \(J=\lceil M^\gamma\rceil\), (10) gives exponent at most \(r+\min(r,\gamma)\), hence the stated sufficient condition \(\gamma<\min(1,2-r)\). The required oscillation on the variance route is separate and uses \(\gamma<1\). None of these powers gives a uniform positive exterior coefficient.

### 3. Roots, chords and cuts

With one tree per 16 sites the cycle count is \(2V-3V/16+V/16=15V/8\), and a deletion increases this count. With 32 sites the saving over \(15V/8\) is \(V/32\) on cycles and \((1/32-3/(16m))V\) after one deletion per cycle. For \(m=8\) the latter is \(V/128>0\). The local tree depths and maximum downstream sizes give \(1+2(4)(4\cdot8+1)=265\) and \(1+2(6)(4\cdot16+1)=781\). The direct columns survive by isometries and \(0<B_e\le1\), yielding the two form orders. A bounded upper derivative estimate supplies no lower bound on the interacting measure.

In arrays with \(k=2\), the elementary counts are \(m/2,m,m,m\). Thus \(N_2=\lceil m/4\rceil(m/2)^3\). For \(J=3\) put \(d=\lceil m/4\rceil\). The cyclic distances between the deleted centers differ by at most one and lie in \([2,4]\), including the last gap. The worst \(d/m=3/10\) occurs at \(m=10\). Therefore \(29/16+13d/(64m)\le1199/640<15/8\). The bounded tree depth estimate is loose for \(k=1\). Even on arrays spanning a full circumference the chosen tree needs no wrap edges. A spanning tree joining the \(R\) root components uses \(R-1\) remaining links, leaving \(2V-P+1\) independent Haar chord coordinates. Almost surely two have nonparallel nonzero imaginary parts. The common stabilizer is the discrete center. Full positive density preserves this generic statement and the dimension \(3(2V-P)\), without justifying a global smooth chart.

The table pins the two source packets and mathematical replies.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R256 | Kimi K3.1 Pro | 2cc09e88e95bc2ab2c437c260e5f240b79f320537e6c2aeb25c0979497f9a96e | f302da5d77e2f3085ed7f645b3491c5df5249aa22b30a8cb9ab3b63d1c93a34f |
| R256 | Opus 5.5 | 2cc09e88e95bc2ab2c437c260e5f240b79f320537e6c2aeb25c0979497f9a96e | 0ca36e218335425c36298a0e5d3e0ef43a5f5fc6e6be0506f5ce033b1a784d06 |

## Not done / not checked

GAP: no bound on the exterior variational supremum, no optimal packing result and no physical gap. Neither incidence nor dimension controls the required interaction in the remaining field.

## Resume here

For the three-center cuts check the joint inverse moments in YM-R261. For long paths try to localize the score variance near the centers where the effective fields fail to align.
