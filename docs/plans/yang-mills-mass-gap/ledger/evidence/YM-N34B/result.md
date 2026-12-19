# YM-N34B — Registered conditional-variance cube pilot result

The nine registered beta values and all nine cutoff/order pairs were completed on
both RTX devices. The independent Opus reader, frozen in 5685d2b12 before
acquisition, uses rational coefficient series, adaptive Haar integration, and
independent cutoff and quadrature diagnostics. Only the code inside the returned
Python fence was extracted. Its source SHA-256 is
cdf967ab3609321fa18666536868c148a8aabfa3c5d70833a15e420369e25c65.
Both GPU CSVs are byte identical.

All nine registered decisions passed. Across the 81 GPU rows there were no
registered lower-cutoff or quadrature-order misses. The largest high-resolution
relative disagreement with the CPU or lower controls was 1.947e-12; maximum
normalization defect was 4.441e-16. The three small-beta coefficients were
0.125003646, 0.125091050, and 0.125363050. The independent CPU reported zero
warnings and no failed gates.

| beta | face-sum Rayleigh quotient |
| --- | ---: |
| 0 | 3 |
| .01 | 2.9999874996 |
| .05 | 2.9996872724 |
| .1 | 2.9987463695 |
| .5 | 2.9667025306 |
| 1 | 2.8516817503 |
| 2.3898 | 2.2988336977 |
| 3 | 2.1615213085 |
| 4 | 2.0972452313 |

The benchmark is an auxiliary outgoing-vertex heat-bath Rayleigh quotient on
one open spatial cube, so these values are upper-test values for that generator.
The analytic high-index tail in the registration and the independent floating
quadrature agree; no directed quadrature/rounding certificate is supplied.
The observed quotient dips below the separate large-beta limit 11/5. The
minimum over all test functions and all volumes, the ordinary Wilson temporal
transfer spectrum, and the continuum mass remain open.

## Evidence

- design cb24b07af; GPU source ba5df2453; comparator 9bbdc28fb; independent source 5685d2b12.
- CUDA executable SHA-256 12b1ef153c7be9d26cec63c3dbba421a46b5715b1c49797a8043f3dee5b0048f.
- Both GPU CSV SHA-256 8a6630ae8dac2d5cd9d0d56c69e8bfdb27471f43c4a01fed5caf4d5d236efc8c.
- CPU CSV SHA-256 2909cd38806ea1dd7ff762fb2c2e08e5144b56c45fadfcb6037d08d8bcab49b8.
- CPU diagnostic SHA-256 ad11567481c762e923a2689086f9aaad97ba42fb12dee48ccd67401a28de2070.
- Both devices and the CPU were released after the short registered slots.
- N34t derives the full six-face span from the same scalar integrals plus one
  global character derivative. It provides the next finite, independently
  checkable target.
