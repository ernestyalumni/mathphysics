# YM-R526a. Prospective L128 Maxwell holdout

Keep the 25-row R526a result through \(L=64\) unchanged at da132cb1.
Add a single finite size \(L=128\), \(N=512\), with the same five
binary laws, normalization, CUDA kernel, and direct probability DFT
heat reduction. The two RTX devices produce the held rows, with
one niced desktop CPU checking the separate heat expression.

Use the positive heat quadratures at orders 20 and 24, since the
larger time window increases the order-16 ideal error floor. Keep
the geometric intervals, analytical tail bounds, and error argument
of the main design. The ideal error bound of each rule again must be
smaller than \(10^{-11}\). The device rows retain
`DIGIT L N LAW V`. The extended CPU rows use
`HEAT20 L N LAW V20 V24 BOUND20 BOUND24`.
The original pilot, core and held output formats stay fixed.

## Decisions

- Require five ordered finite, strictly positive rows per producer.
  Keep the same registered device and CPU agreement tolerances,
  and the exact endpoint \(255/512\) within \(5\cdot10^{-12}\).
  The original R496 archive has no \(L=128\) line endpoint.
- All five larger variances strictly decrease across the prescribed
  \(p\) values. The line variance at \(L=128\) exceeds \(L/4\).
  Its dyadic ratio lies in \([2,2.10]\).
- Let \(\Delta_{L,p}=V_{2L,p}-V_{L,p}\). For the four nonuniform laws
  the \(\Delta_{64,p}\)'s are positive. Predict
  \(|\Delta_{64,p}/\Delta_{32,p}-u_p|\le0.02\), with
  \(u_p=2,625/512,1,25/32\) respectively. For the critical law,
  strengthen the margin to 0.008. The comparison uses the previously
  held \(L=32,64\) rows as a fixed reference and anticipates increasing
  increments for line and bias and decreasing increments for mild.
- Preserve numerical discrepancies and finite-size forecast failures
  separately. This additional size extends only the finite Gaussian
  controls, with no new different-family calculation at \(L=128\).

The largest extended array allocation remains under 8 MiB.
Register these predictions and freeze the two executable checksums
and reconciliation source before opening any new output.
