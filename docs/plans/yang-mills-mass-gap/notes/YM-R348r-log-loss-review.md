# YM-R348r | Logarithms in the Wilson pressure expansion

## Result

Both independent readings support the reduced logarithm loss with the listed finite-box inputs. A missing derivation of the Wilson vertex has been supplied in the follow-up.

## Labels

**conjectured**. Paper audit. Independent readings of YM-R348 at `a853c5c5`. The local follow-up at `1bd43762` was checked separately here. No measurement or formal replay.

## Evidence

For an oriented face product \(P\), use \(|P-1|^2/2\) before taking third derivatives. The resulting terms pair the linear part with the quadratic, and the constant shift with the cubic. At zero background the first pair contains the oriented discrete curl, and the second pair vanishes. The angle cap changes the linear symbol by \(O(1/b)\). Polarization and unitary Fourier normalization thus give the claimed factor \(W^{-1/2}(d(k)+d(l)+d(l-k)+b^{-1})\). Keeping the sum together before taking absolute values matters.

In the Hilbert–Schmidt estimate the two external inverse squares leave a sum of single inverse squares. For the variance matrix use the triangle inequality with the *other* two sides fixed as the summed pair. The two applications are different. Weighted matrix Hölder then gives the trace bounds for the fourth and sixth powers without independence assumptions. In the local derivatives one can extend the matrix entries to ambient variables near any nonsingular point, bound closed walks with one input marked, then project back to the slice. The estimate is uniform along the Taylor segment.

At the upper width \(e_a=O(c_0^2)\), so the integrated background bound can be applied after exponentiation. The scalar shape product stays uniformly positive by the centered momentum bound. The correction to the pressure amplitude can be of order one at the endpoint and the derivative error of order \(1/L\). Thus the subleading amplitude and derivative coefficients are unresolved there.

The table records SHA-256 digests of the mathematical inputs and replies.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R348 | Kimi K3.1 Pro | 6ea3f0a7f31117cfff043e3caf6034402947f6ef8feecee0f27ab900ef7b1c8d | 938decd30442bc512183683ee564d3f342cf4d9d826e8b20d7f44a60047f5b30 |
| R348 | Opus 5.5 | 6ea3f0a7f31117cfff043e3caf6034402947f6ef8feecee0f27ab900ef7b1c8d | d6f2fcd54c90004d9fe4b42e5f993fcaef4db9d2c3dbd6fb3a94accc5be3204b |

## Not done / not checked

GAP: The earlier fixed-slice estimates, convex variance argument and coverage are assumptions. A density estimate at physical lengths does not control the absolute trace defect.

## Resume here

For larger widths replace the maximum norm domain and the estimate of the last row of the variance table together.
