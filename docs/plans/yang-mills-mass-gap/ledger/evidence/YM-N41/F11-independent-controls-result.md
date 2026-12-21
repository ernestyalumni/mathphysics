# YM-N41F11 independent exact synthetic control result

The prospective native FLINT direct-affine checker (source freeze
6f3edbf9b, adapter abd62ec4d, extended controls 5ddf6ebef) and
the separate primary homogeneous converter 545963a22 were frozen
before either shared control output was disclosed. The independent
first run passed the four exact large signed integer dot products,
three direct affine evaluations, constant signed controls, seven
orientation checks, and the negative companion-upper witness. Its
two normalized full degree-eight Bernstein arrays were identical
to the primary arrays, with 66,825 exact rational entries each:

- Root 0: SHA-256
  be8fd51bd847b9c0cf976c99c70be62190f292ab4f0bcecfdac860fded336864
- Root 7: SHA-256
  ad10f59bcb9c15b527c07170686aa23e9caa6cfa347028118bb011a678ba5b22

The first run exited 1 at the last test, requiring strictly positive
coarse-root Bernstein coefficients of an un-cleared positive constant
signed rational function. Positive denominator clearing does not
imply positivity of each Bernstein coefficient before subdivision.
This synthetic prediction was too strong. Preserve this failure
(6.26 s wall, 44,676 KiB peak RSS).

The separately preregistered constant-numerator correction 251f01b6a
uses a signed lower whose cleared numerator is exactly 1 on chart
+++. The unchanged verifier passed its explicit power-polynomial
identity and exact all-control equality to 1, repeated both identical
shared array hashes and passed all other controls. Exit 0, 7.07 s
wall, 61,148 KiB peak RSS, one low-priority CPU released on both
runs. The private result and failure logs are retained locally.

This closes the pure algebra cross-check for the two independent
root converters at the higher degree. It establishes no physical
moment, signed finite ratio, full-spin comparison or continuum
statement. The independent physical certificate verifier has not
yet read a physical Fourier or invariant coefficient table.
