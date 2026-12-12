# YM-R290r | A local mark at each of two different joins

## Result

The response identity passes, including the endpoint limit at original coupling. The quantitative small-intensity estimate passes conditionally on the local estimates imported from YM-R286.

## Labels

**conjectured**. Paper audit. Opus and Kimi read YM-R290 at 1e7918a7. The clarifications at a24269be and the plane construction in YM-R303 at d737b7d4 answer the scope and positivity questions. No measurement or formal replay.

## Evidence

* The two direct and the two switched joins each give \(Z_2^2\) for equal arm lengths. Exactly one switch gives \(Z_4\). Hence the mixed rectangle of log partition functions is \(2K\), and the one-site expression has prefactor \(V/2\). The two unequal-length rectangles have cancelling terms from the longer trace.
* Keep each temporal link raw. Two transferred derivatives for a strong heat factor act on incident weights at its two different endpoints. After removal no single other factor depends on both, even when the two arms lead to a common intermediate slice. The raw scores from the two joins have zero mixed pointwise derivative. Differentiation of the normalizer subtracts their product of means. The two integrations by parts preserve this covariance because the marked factors use disjoint endpoint links and different incident steps. There is no single-join variance to add. The powers \(p^{-3/4}\) and \((h-p)^{-3/4}\) are integrable, and a zero-time matching has independent disappearing link constraints.
* For the quantitative part the multiple couplings per endpoint use the same plane rotation, as in YM-R303 (4). The \(O(\gamma\ell^3)\) pressure boundary is absorbed by \(O(\ell^4 b_\ell)\). With the stated floor, \(d^2e_\ell\le C\ell^7\). The integrated tail and projected second moment together cost \(O(\ell^8 b_\ell)\). The residual derivative estimate allows the second subtraction with a bounded-moment quadratic in the other patch. The signed product has the stated \(b_\ell/t^2\) price. A suggested sharpening using the next cycle length is unnecessary for these conclusions.

The table records SHA-256 digests of the mathematical inputs and replies.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R290 | Kimi K3.1 Pro | 062b09556562e3daf8ee795dcabc9a21c829330e5eee7561e244eced923d4591 | b85167547c18dc2424d8d1b3ad385ea8225a89f6b1dc774512316fcd8c70dd5c |
| R290 | Opus 5.5 | 100b2e507b4e143a0f7f3e9c29601504e586a417fe22ed447343315ab7531906 | 034137dc7c9cf60174ee4ebcc7ce1e1e4f4213d353628dd560f8d23177677b1c |

## Not done / not checked

GAP: The integrated response at intensity one still needs an absolute upper bound less than (1/(10V)) per site. The bound uniform in displacement given in the amended note would be stronger. No such upper bound follows from the local envelope.

## Resume here

Check signed cancellation in the spatial sum and the dependence on separation. An absolute bound on one local derivative alone will not pay the spatial volume.
