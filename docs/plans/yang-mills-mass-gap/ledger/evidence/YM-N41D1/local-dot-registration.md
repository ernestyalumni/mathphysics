# Local-family-assisted third arithmetic replay

The offline Qwen 9B first attempted a full matrix and sparse reference
and produced erroneous transpose/conjugation and sparse indexing.
That draft is retained privately and is not used. A narrower independent
prompt specified only exact Gaussian integer summation. The returned
dot_gaussian function is preserved verbatim in qwen_dot.py. The Codex
driver supplies transformations, fixture matrices, CSR indexing and
output schema without reusing the primary harness. The common agreement
is a model-assisted reduction, not an unmodified independent full reader.

The agreed fixed fixture table is N41D1 section 5.1, with both primes,
all flags, dense_hand and dense_tile, csr_hand3, csr_zero, csr_tile.
The all-zero CSR map uses zero input here; the output is identically
zero for arbitrary input and the common expected rows do not depend
on this choice. Output 14942 valid modular rows plus 4 signed CRT
expected rows. Compare by exact keys/values, excluding primary invalid
ABI tests; the signed expected values here are obtained directly by
the exact product and are not an independent CRT implementation.
All primary valid rows must agree. One niced CPU, 60 s / 128 MiB.
No acquisition until primary/independent freezes. Retain failures.
