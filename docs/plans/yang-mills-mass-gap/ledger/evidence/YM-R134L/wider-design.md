# YM-R134L | Check the larger physical allowance

## Target

Retain the verified \(m\ge128\), \(K_m\le1/18\), scale 17 case. Parameterize the one-axis estimates and the mixed-box argument so a second exact set of constants can be checked in the same proof. No sampled observations enter this extension.

| Parameter | First case | Further case to check |
|---|---:|---:|
| Smallest \(m\) | 128 | 512 |
| Upper bound on \(K_m\) | \(1/18\) | \(1/17\) |
| Maximum residual mass \(a\) | \(1/34\) | \(2/65\) |
| Entropy coefficient \(b\) | \(1/8\) | \(253/2000\) |
| Logarithmic derivative slack \(E\) | \(138/1000\) | \(57/400\) |
| Scale \(C\) | 17 | \(1699/100\) |

Predict that for both rows the hypotheses suffice for
\[
 C K_n\le (C K_m)^{n/m},\qquad n\ge m.
\]
In the second row, this would keep \(C K_m\le1699/1700<1\) even at equality in the initial cost. The expected checks include the lower logarithmic constant \(\log(2C)=\log 34-\log(1700/1699)>35263/10000-1/1699\), the upper estimate \(-\log a<3.482\), the cap \(2a/(1+a+a^2)\), and the native margin and tail with \(q=Cd\) when \(0<d\le1/17\).

## Decision

Require a fresh offline replay and the same axiom checks as the initial verification, plus preservation of the stated original case. If the tighter constants fail, identify the offending inequality. A weaker candidate is \(m\ge1024\) with \(b=127/1000\), \(E=143/1000\), \(C=17\) and \(d<1/17\). Label only the exact theorem accepted by the kernel. A new bound on the physical trajectory is outside scope.
