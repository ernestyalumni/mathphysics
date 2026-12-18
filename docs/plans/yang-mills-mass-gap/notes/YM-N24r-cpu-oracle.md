# YM-N24r. Independent small HOTRG tensor oracle

## Result

All eight registered finite O(3) cases pass the dense merge
and Casimir spectrum diagnostics. The alternate arithmetic path
passes again. This is a CPU calibration for N24 A, with no
compressed-tensor production measurements and no physical gap claim.

The initial Cartesian polynomial moments, direct six-index merge,
and angular Casimir method are independent of the prospective
CUDA producer. The maximum weighted spectral discrepancy with
the dense Gram is below (10^{-14}), and both deliberate wrong
conventions exceed the registered thresholds in every case.
The same-spatial-section partition comparison and the alternate
merge axis pass. The eight cases are now sealed. Hold the detailed
reference data until the CUDA producer freezes its independent
implementation.

## Evidence

- Design and independent reader frozen at `cd743852c`.
- The first run completed all eight cases and emitted finite JSON,
  with NumPy floating-point status warnings on matrix products.
  The direct index-summation check was registered in `46e69686c`.
  A syntax-only failure in its commutator expression was fixed
  and frozen at `ac3bdacb4` before direct comparison.
- The second run produced eight finite rows with zero stderr.
  Comparing the two streams gave maximum relative partition
  error (1.078\times10^{-15}), maximum spectral difference
  divided by largest eigenvalue (6.616\times10^{-16}), maximum
  retained fraction difference (3.331\times10^{-16}), and
  maximum absolute cost difference (1.777\times10^{-15}).
  All 24 rank decisions agree.
- SHA-256 of dense arithmetic stream:
  `a2022f54a6f599796132c15e4c4dae4dd5cb23a856b4d9235ae45e7aecbcd7c6`.
- SHA-256 of direct arithmetic stream:
  `223ad784701b56b3ed36c015945e619f19b62076e0a1464bc4dca7dd28d0bc0d`.

Both routes share the polynomial moments and eigensolver, so this
is an arithmetic cross-check by one family, not an independent
model-family verification. The initial independent CPU reader is
ready for the other-family CUDA implementation. The rank caps in
this oracle optimize Gram eigenvalue weights; actual repeated
compression still needs the full tensor and spectral checks.

## Resume here

A CUDA producer should implement N24 A without inspecting the
detailed CPU outputs until its own sources and decision rule are
frozen. Then compare against the sealed reference, including
multiplicity and rank decisions, with agreed basis conventions.
The full alternating ladder and its convergence criterion remain
to be tested.
