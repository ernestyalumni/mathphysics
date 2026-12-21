# N41F9 complete modular and rational reconstruction agreement

The complete CUDA and independent CPU modular inventories passed
direct bytewise comparison, all 54 primes. The independent CPU
decoder first reconstructed signed reduced rational entries and
then applied the exact rational F7b map. The separately implemented
modular-before-CRT decoder applied the map modulo each prime before
its signed Fourier reconstruction. It completed exit zero in
32.56 seconds.

The coordinating PI independently compared the three completed
rational CSV files by direct byte comparison. All three are
identical, and the two sealed reconstruction receipts carry
the same SHA-256 for each. I checked these receipt metadata
independently. Both routes cover all 480,439 reduced scalar fields
and 8,154 Fourier fields. The independent reduced and Fourier
range checks, exact samples and key-specific Haar bounds have
already been recorded.

| Artifact | Matching SHA-256 |
|---|---|
| Reduced mean | bf620534b3c0e09a0138feff2f0cee96a55d411c273f7b0d370ff9a9f4972846 |
| Reduced pairs | 39295a934a3c0b9e31927cdf89aaab3497abef57d65fb27bdcec087e2cd9a582 |
| Fourier | 0b0d0540d84d72fc3e9ab6de9a8bd4d2ed16f9eb67e7a64293793301e17dfbd4 |

The independent exact-then-map receipt SHA-256 is
0cc9f6d768ad680199d40af035bb52348859a893b0fc44c3a1e237b4ea1a56ef.
The modular-before-CRT receipt SHA-256 is
e0fa27353898260e15ef205047cba4874e37ff379dc5a35f6d1dd8c462cb9d5a.
The raw CPU/GPU comparison receipt SHA-256 is
46f0c06c33c150dc1519e3a58097871f21d87b6cf995c0dea3253d6bb0ce7aca.

This completes the local same-family independent arithmetic
reconstruction check at the fixed cap-two physical coefficient
grid. It supplies the sealed input for separately registered
finite sign tests and outstanding cross-family checks. This
receipt contains no values of individual physical coefficients.
The full all-ancestor signs, omitted-spin use of a successful
finite bound, gluing and continuum limit still require separate
evidence.
