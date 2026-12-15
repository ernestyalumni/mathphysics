# YM-R481a Kimi fourth-response reader

Kimi K3.1 supplied this independent C++ reader from the registered
design and the public R481 angular identities. The raw response
SHA-256 is
`8cf8b55e55eaa5d10d53cb6125fc418e7babf40f0de5409f132a3717936b720a`.
The frozen C++ source SHA-256 is
`eb3d6708c27ce3e9561783a06092c85d95d40ac4fa9f210063d23b37ddb41bc7`.
Extraction removed the Markdown fence and replaced the first four
decimal coupling labels with the registered fractions. The
quadrature and character arithmetic are unchanged.

The `Q4` path uses radial quadrature and a positive even or odd
angular series for each feature. The odd series has one factor
of the Gaussian tilt outside it. The conditional square-flux
moments then enter the signed derivative formula (2). Computing
the outer Gaussian weight after subtraction of its maximum log
weight is equivalent to using the registered centered Gaussian
up to a constant that cancels. This reader takes the upper limit
30 beyond the shifted center.

The separate `C4` path uses the exact closed square and the
fourth derivative of its character sum. The loop angle is four
times the source angle, giving the factor 256 in its fourth
cumulant. For large representation index the positive Bessel
series gives an adjacent-order ratio at most
`beta / (2 * (m + 1))`. At the implemented cutoff the remaining
weights, including their fourth-order polynomial factors, are
bounded by a rapidly decreasing geometric series.

Build with a C++17 compiler and without fast-math. After the
common source and binary seal, run with no arguments or input.
It emits 32 `Q4 d beta order value` rows in dimension, coupling,
and order sequence, followed by eight `C4 2 beta value` rows
in coupling sequence. The source audit did not execute either
numerical path.
