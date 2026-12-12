# Independent rational replay of the finite Wilson seed endpoints

**Reproduced.** An independent Kimi K3.1 implementation, frozen at `fc16fae5`, received the graph, the two rational functions of the coupling, and the eight rational test points. It received neither the author's numbers nor the author's program. The Rust executable independently enumerates the 64 momenta and computes the Bass determinant with exact rational arithmetic. The displayed intervals enclose the sufficient cost \(C=2(D^{-2}-1)^2\) in units of \(10^{-12}\). The archived executable source and output are in `ledger/evidence/YM-R131r/`.

| Bound for \(t\) | Target | Last passing \(\beta_W\) | Ceiling of \(10^{12}C\) | Adjacent failing \(\beta_W\) | Floor of \(10^{12}C\) |
|---|---:|---:|---:|---:|---:|
| \(\beta_W/4\) | \(1/80\) | .367 | 12230919567 | .368 | 12526865819 |
| Continued fraction | \(1/80\) | .370 | 12499176021 | .371 | 12795922000 |
| \(\beta_W/4\) | \(1/45\) | .392 | 21953693737 | .393 | 22461964526 |
| Continued fraction | \(1/45\) | .395 | 22184573039 | .396 | 22687838139 |

All eight directed values equal the author's original exact outputs. In the blind implementation the Boolean labeled `gt_1/80` tests whether the cost *exceeds* that threshold. Consequently its printed FAIL is the favorable inequality at the two 1/80 passing endpoints. The exact enclosures give the decision directly and the \(1/45\) column tests the favorable strict inequality. Together with the independent proof review, the result is a bound for the full \(n=2\), \(2\times4^3\), periodic Wilson purity throughout each stated fixed-coupling interval. Failure of the sufficient bound at the adjacent grid point gives no converse. No physical continuum seed is inferred.
