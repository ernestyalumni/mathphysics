# Independent full physical cap-two Cartesian oracle receipt

The complete source and two-stage design froze at 1376d0c73.
An interpreter-compatibility-only amendment 28780193c replaced two
unavailable Python 3.10 zip options with equal-length assertions
before the Mac source was staged. The initial launcher failed before
source execution because Darwin rejected RLIMIT_AS at 2 GiB.
The resource-only amended guard aeb4da862 replaced that limit with
a 600-second process-group timeout and monitored 2 GiB RSS limit,
including post-exit peak rejection. The first guarded child stopped
at the parse stage due to an unclosed generator parenthesis. The
parse-only correction 6fe89f1a4 and Python 3.9 grammar parse were frozen
before recovery. Both failure logs, source variants and resource
receipts are preserved. No physics code ran on the failed attempts.

The independent parse-corrected generation completed with exit 0.
Its three direct fixed-frame two-radial-integration controls and
whole-H output-Haar normalization identity passed. It produced
245446 nonzero exact Cartesian H coefficients from 74 scalar-invariant
terms. The elapsed resource receipt was 11.087 s, peak RSS
113049600 bytes.

The independent second stage verified its own H seal, performed the
four exact Cartesian Gram axis contractions and independently formed
the 99-dimensional invariant Haar Gram projection. It completed with
exit 0. The elementary common proper-rotation controls, positive
invariant Gram pivots and all exact projection normal equations passed.
The elapsed resource receipt was 11.514 s, peak RSS 244449280 bytes.
Both completed stages used one niced Mac CPU and met their bounded
resource rules. All claims were released and no GPU used.

The complete private archive has been copied back and rehashed against
the independent Mac files. The sealed file hashes are:

- H-stage/manifest.json SHA-256
  03fc3f69e2602a6f4f2a299774a215b1dc7653b2a93b28ee4dbc48e72e3175ec.
- H-stage/H.csv SHA-256
  11e56ccdf7e01810494af8d1742cf7add849e984a6f24ddc9f9a35677aa8d536.
- moment-stage/moments.csv SHA-256
  6120ac80092a7462a62ba0ac5529d01f305d3bac53b07d0a8510fd82a9ae05c4.
- moment-stage/receipt.json SHA-256
  e1a01d8954b6cdf4926399cd4540a40b8f18300d41d3948129f2a1407e247843.

The six raw exact comparison fields have the registered physical-grid20
fixture and schema. No primary spin-exported H/PH, primary contraction
source or primary physical cap-two result was read by this independent
oracle. The PI comparison to the separately frozen spin/CUDA output
remains the next check. Even exact agreement certifies one fixed
rounded-rational cap-two corner, not its uniform ancestor domain,
a complete full-spin target certificate, or a continuum estimate.
