# F11 prospective exact native FLINT root transform acceleration

No physical Fourier or moment values read. The existing independently
tested F3 root conversion first homogenizes each source Cartesian
group monomial to degree 8, obtaining integer controls scaled by 8!
per group. Arrange these same coefficients as square integer matrices
of widths 9,45,165 (source monomials indexed by degree-eight
compositions with first entry as slack; targets the F3 barycentric
control compositions). Tensor-product multiplication can then be
reordered into three separate integer matrix multiplications, each
bringing the current group axis to the leading index and restoring
the product order. Exact FLINT fmpz_mat multiplication changes
neither the polynomial, scale nor Bernstein index order. All
subdivision and checkpoint logic stays in the prior F3 kernel.

No Python FLINT installation is needed. Use the existing native
libflint2.8.4 headers/library and the separately authored C++ helper.
The helper accepts bounded dimensions m=k<=165, n<=7425 and
each source/result size <=66825. It parses canonical decimal
integers into FLINT fmpz, multiplies exactly, and writes all result
entries in normal row order. Python wrapper supplies integers only
and requires complete shape and success. FLINT uses one thread.
No network, GPU, new data, physical coefficient input.

Prospective synthetic controls before physical dispatch:
* two full 66825 coefficient arrays, shared sparse asymmetric m=8
  fixture at lex roots 0 and 7, compare both integer scales/values
  to the old F3 group transform and normalized-array hashes to the
  independently authored direct affine reader (which uses its own
  FLINT C-ABI adapter);
* a full dense deterministic m=8 fixture at root 0 and constant
  control root 0, exact whole-array equality to F3;
* two exact mixed-edge child evaluations after accelerated root;
* positive synthetic signed raw table (M=1 and constructed Z making
  the directed numerator exactly one in chart +++) must certify.
  Negative synthetic M=1,Z=2, combined u=.074, must find exact
  rational strict companion upper witness. Neither synthetic raw
  table models a physical corner.

Shared sparse fixture from the coordinated independent setup:
(0,0,0,0,0,0)=5/7; (8,0,0,0,0,0)=-3/5;
(1,3,5,2,1,5)=2/11; (4,2,1,4,2,2)=13/17;
(0,0,8,0,8,0)=-2; (2,0,0,1,1,2)=3;
(7,0,4,0,0,7)=-19/23.
Normalized array digest is SHA-256 of each exact coefficient
str(F(value,scale)) plus a newline in F3 product order. All four
complete arrays must compare to F3 exactly; both shared hashes must
independently agree before selecting this optimization as default.

Compile locally to private output only, preserve compiler logs,
source and binary hash:
    g++ -O3 -std=c++17 -Wall -Wextra F11-fmpz-matmul.cpp -lflint -lgmp -o NEW_HELPER
Then run synthetic:
    /usr/bin/python3 -B F11-flint-synthetic.py --helper ABSOLUTE_HELPER --output-dir NEW_DIRECTORY
One niced CPU, 300 s wall and 512 MiB virtual memory each for the
bounded compile/synthetic execution, fresh monitor/claim/release.
Record reference and optimized wall times per fixture, external
peak RSS, support/count and hashes. Preserve any partial output
or failure; no unregistered retry. Independent shared synthetic
verification is separate.

Physical F11 CLI follows previous registration plus
--root-kernel flint (default after synthetic and independent pass)
--flint-helper ABSOLUTE_HELPER --flint-helper-sha256 SEALED_HELPER_SHA.
An explicit --root-kernel reference uses the older F3 transform
without helper. No silent fallback. The native path verifies
the binary seal and leaves the certificate schema unchanged.
Do not execute physical inputs until the full cap-two image/CRT
and both witness/certificate source gates pass and PI dispatches.
