# N41F3 — exact simplex control kernel preregistration

Prospective synthetic check following the paper 80690015b, separate from any physical signed cover. The implementation transforms each monomial into a homogeneous polynomial in barycentric coordinates directly, with scale (m!)^3 and the input rational denominator. It transforms groups sequentially, retaining only the product-simplex shape. Edge bisection scales all coefficients by 2^m and associates the first child with replacement of vertex j, the second with replacement of vertex i.

Frozen fixtures: degree m=4, six indicated rational and integer terms, all 12 roots, two rational barycentric probes per root (one on shared boundaries), all 10 possible singleton-group midpoint edges per root, both children at an interior probe. Exact evaluation by basis polynomials must equal evaluation of the original power polynomial at the mapped coordinates. Three prescribed product sizes m=4,8,12; degree-8 constant control; nonconstant orientation control.

Run on one niced desktop CPU, within 180 seconds and 512 MiB. Record exit, elapsed, peak RSS; preserve any failure. No physical coefficients, signed tests, measured values, or GPU used. The tests are internal regressions only. A second independently written conversion using the falling-factorial formula (1) on affine simplices, together with independent direct reconstruction of subdivided vertices, is required before this kernel is used to certify a new physical sign.

