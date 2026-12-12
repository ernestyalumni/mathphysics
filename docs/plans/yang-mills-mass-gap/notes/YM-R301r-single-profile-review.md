# YM-R301r | A single profile and the integer step budget

## Result

The sufficient estimate and the fixed-multiplier consequence pass given YM-R300. Two proposed objections to the conclusion do not hold.

## Labels

**conjectured**. Paper audit. Opus read YM-R301 at c60751f6 together with YM-R302. Grok read the profile separately. The clarifications at ce2a906b were checked against the reports. No measurement or formal replay.

## Evidence

* At \(q=1/2\) it is \(I+z\) that contracts by \(2/3\). Both incident interactions use the weight \(\exp(tX\cdot Y)\) up to a constant, and the auxiliary mean has squared norm at most \(24Vt\). Subtracting the output divergence from the mean divergence to the comparison normal gives the correct initial bound. There is no uncharged return or volume normalization.
* The schedule has \(J\ge2\) and \(J\le m/128\). The first threshold is attained by continuity. A missing first threshold would force \(A_m\ge\log(1+\delta)/2>A_m\). Counting violated thresholds gives total length at most \(3h/2\). The two extra integer units per step still leave room to start at one. The geometric price is \(6\delta=24 A_m/a\), and the start costs at most \(192\log(1+t)/m\). At zero integral use continuity and equal lengths.
* One reader objected to passage from \(20/19\) to \(53/50\). For positive \(Z_{2m}\) transitivity suffices since \(1000<1007\). The suggested objection to a majorant only above the moving lower endpoint also fails. For each fixed \(\epsilon>0\) the actual lower part contributes at most \(h^{-1}\int_0^\epsilon g\), and the upper part at most \(\log(1+F(\epsilon))\). Only the integrable majorant is integrated outside the moving range. The latter term vanishes in the prescribed iterated limit, then the former can be sent to zero. These comparisons are now explicit.
* Fix a multiplier where the upper limit falls below \(a/1200\). This even makes the second price strictly below \(1/50\) in upper limit. The scalar and persistent-bit controls respectively meet and violate the stated heat condition. Neither is an estimate for the Wilson measure.

The table records SHA-256 digests of the mathematical inputs and replies.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R301 | Grok 4.7 | 0a70ed22db460b47d2347e95f576c9a046ab80eb5c2bb91b0f52dc5f10730e21 | 402f33da55669eebcb01272b561f69713b9a6d58fa82b3d7d48253d31a3ddd79 |
| R301joint | Opus 5.5 | e82012dcfc3450d87771ad75ffd60571c5a66234c76477a8fdff77bf47f93d6e | dd7300bc944f729587f7bdfa2803f7e60613d61afd0c2202a0bff839f7dfbc42 |

## Not done / not checked

GAP: No acceptable envelope or pointwise decay has been proved for the Wilson field in the physical family. Finite verification on a selection of meshes does not establish the iterated condition.

## Resume here

Retain the profile window down to order inverse log in the length variable. A fixed heat time test alone needs further reasoning.
