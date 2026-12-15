# YM-R483a Kimi real-space determinant reader

Kimi K3.1 supplied this independent C++ reader from the registered
design at `7af53fa5` and the public R483 equations. The raw
response SHA-256 is
`0f50dc35dad370ce82df4ccfe0d1988610d6c7f1e8992e4722ef907f402d1cbd`.
The first sealed C++ source SHA-256 is
`3e6c78a79b70439d5200e01590e9506267dd4a324cafb82c303862680a29c9f8`.

Extraction kept the fenced C++ source and preserved the original
response. The two source corrections sort the primes by integer
key and return failure if any determinant arm is singular.
A singular arm keeps its zero determinant receipt and diagnostic.
The finite-field arithmetic is unchanged.

The reader independently constructs the forest and real-space
plaquettes. It uses coarse Walsh orbits to invert the scalar
matrix, checks the reconstructed inverse against the original
real-space matrix, and computes the harmonic continuation.
The three traces are formed in real-space link coordinates.
The phase contribution uses the sparse skew matrix and the
trace of the square of its product with the inverse. The
reader checks both the pure coarse gradient and the two
dimension-two disk fixtures.

Build with a C++17 compiler and record the deployed binary
digest. After the common seal, run with no arguments or
input. On success it emits nine `DET` rows and 33
`HESS` rows, grouped by increasing prime and dimension.
Within each group the distinct integer character and direction
keys are sorted. The source audit performed no numerical run.

## Correction after the first seal

The initial run of source commit `90e7ed1d` and ARM64 binary
SHA-256 `53e4dee8688af5050b27a1082d4569ce823a7d1bc56edcbf2e07ec33d04bc7f9`
stopped with `error: D0 orbit inverse check failed` before emitting
any rows. The orbit matrix had a zero-filled right half. Row
operations on that half preserve zero, so it could never contain
the block inverse.

The correction sets the right-half diagonal to one before
elimination. No geometry, field operations, trace formulas, or
checks changed. The full real-space `D0G=I` check remains in
place. The corrected source SHA-256 is
`e7de56dae5a09689d40f6ee936c234fce6f8141e865e099ff174f561a54a80be`. The correction
was reviewed from source and staged for a new seal.
