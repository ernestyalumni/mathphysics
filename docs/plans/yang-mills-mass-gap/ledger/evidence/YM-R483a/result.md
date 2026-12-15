# R483a result

The primary Walsh-character solver and the independent
real-space Kimi solver emitted identical complete
42-row streams. The stream includes 9 determinants
and 33 Hessian rows across three primes and dimensions
2, 3, and 4. Both implementations passed the exact
pure-gradient and dimension-two disk controls. The
dimension-two transverse alternating mark has
classical response 4 and total one-loop response
-13/2 at each prime.

The initial ARM program failed its exact inverse
identity before emitting any row. The blind correction
and reseal were recorded at ecf9ab1e and 181f796c,
respectively. The invariants and primary stream were
preserved. The compared stream SHA-256 is
fea57ed7c871b3ecbfd4f16ff1a8475a8df03286d84f95ec206d170a3b4ded40.

These checks validate finite-field Hessian arithmetic
at side four. They do not by themselves determine
the signs of rational responses in dimensions 3 and 4
or the small-momentum thermodynamic coefficient.
