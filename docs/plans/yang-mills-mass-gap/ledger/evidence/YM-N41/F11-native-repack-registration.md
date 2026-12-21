# YM-N41F11 independent direct-affine native repacking optimization

The reference exact independent chart replay 1f841dbef recomputed every
accepted leaf of chart +++ (98 leaves, 6,548,850 controls) in 274.86 s.
Its input, code and receipt remain pinned. This separate dependent
source changes only the tensor-axis copies and the final integer
minimum scan. Both old intermediate copies transferred each exact
integer through Python, potentially via large decimal strings. The
new helper uses the same installed exact FLINT's fmpz_set and fmpz_cmp
directly and checks matrix dimensions. No chart, polynomial, degree,
falling-factorial formula, threshold, leaf, spectral claim, or input
schema is changed.

For first tensor matrix A of shape (n1,n2*n3), copy

    B[j,i*n3+k] = A[i,j*n3+k].

After the second matrix multiplication, matrix C has shape
(n2,n1*n3). Copy

    D[k,i*n2+j] = C[j,i*n3+k].

These are exactly the reference Python index permutations. Minimum
uses fmpz_cmp over every final coefficient, then exports only the
selected integer at its exact index. The direct leaf affine expansion
and positive scale are both unchanged.

Compile a local shared object (outside the repository) with the
existing toolchain:

    g++ -std=c++17 -O2 -fPIC -shared f11_native_repack.cpp -lflint -o NEW.so

Use one low-priority CPU, 60 s/512 MiB, and record the binary digest.
The Python adapter loads the exact compiled path through the local
YM_F11_REPACK_LIBRARY environment variable. Run the unchanged full
synthetic affine controls (source 251f01b6a) with this adapter,
plus exhaustive 2x3x4 signed big-integer tensor permutations and
native minimum against literal Python expectations. Must reproduce
both full normalized root hashes exactly (root0 be8fd51bd847b9c0cf976c99c70be62190f292ab4f0bcecfdac860fded336864
and root7 ad10f59bcb9c15b527c07170686aa23e9caa6cfa347028118bb011a678ba5b22),
all old controls and every new tensor coefficient. Use one CPU
120 s/512 MiB.

Only after passing this pure control and independent source review
may a physical chart be replayed with the new adapter. Repeating
the already sealed chart +++ is a prospective full-size reference
regression: exact replay JSON digest must match
997256eca183821b406e2233060bff69a1bf3c9999ee80e1e13ecd6aa7883987.
Use the same one-CPU 900 s/1 GiB limit, fresh claim and no primary
changes; failure preserves reference and logs. This is a control of
native exact implementation, not new evidence of a physical sign.
Record actual time and RSS. No speed claim is guaranteed.

No new execution or physical input was opened on this dependent
optimization branch before its source freeze.
