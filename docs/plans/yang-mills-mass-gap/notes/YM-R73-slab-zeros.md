# YM-R73. Complex zeros of the short and doubled temporal-slab polynomials

Request R-17 of the PI. Base: `notes/YM-R71-temporal-slabs.md` at `6b50f33` (both copies of a slab carry the same mark parameter). Evidence: `ledger/evidence/YM-R73/`; program `Rust/exact-transfer/examples/ym_r73_slab_zeros.rs`. Author: claude-r73 (Claude Opus 5.5). Preliminary version: first decisive finite control only.

## Result (preliminary)

1. In the exact S3 control of YM-R71 (two holonomies, commutator weight, widths (2,3,2,3,2), \(m=5\)), \(Z_{\rm short}\) has a real zero at \(z\approx-0.39456\) and \(Z_{\rm double}\) a conjugate pair at \(|z|\approx0.38739\). The two polynomials have no common factor. Hence the series of \(\log(Z_{\rm short}^2/Z_{\rm double})\) about \(z=0\) has radius \(0.38739\ldots<1\), and both polynomials violate the zero-free disk \(|z|\le2\) used in YM-R71 (five and ten zeros in \(|z|<1\)). The physical value is \(\kappa=3.93\cdot10^{-3}\).
2. In the exact \(\mathbb Z_2\) control of YM-R71 (one square, \(u=1/2\), spatial weight \(1/3\), widths (2,3,2,2,3)) both polynomials are zero-free on \(|z|\le2\); the radius is \(3.04100\ldots\), set by a conjugate pair of zeros of \(Z_{\rm double}\).

## Labels

Items 1 and 2: **reproduced** (exact rational polynomials; nearest-zero annuli and disk counts certified by exact Schur–Cohn counts; zero locations floating).

## Evidence

See `ledger/evidence/YM-R73/control.txt` and `second.txt`; the full note follows.
