# N24r. Independent CPU initial tensor and Gram oracle

Dependency: N24 design 844114bd2. This is the independent CPU reader
for gate A, before the symmetry-preserving CUDA producer exists.
Use Cartesian monomial moments on the probability sphere for
harmonics of degree at most two; use a direct 48-node Legendre
integral for the link multiplier. Form the actual six-index merge
and its dense Gram. Identify total-spin subspaces by the Casimir
of the real angular generators, and parity separately, without
using the producer's Clebsch-Gordan arrays. Check the spectrum
including magnetic multiplicity, optimal retained Gram weight
at the specified caps, and the direct two-site row transfer
against the merged tensor at twice the period.

All eight cases beta 0.1, 0.3, 0.8, 1.2 and ell 1,2 are fixed.
Predictions: moment orthonormality and skew generators 1e-13;
Casimir multiplicity exact; normalized Gram commutator,
magnetic splitting and ordered eigenvalue match 1e-10;
direct two-site transfer and alternate-axis merge agree 1e-10.
Predicted failures of deliberately incorrect one-leg-generator
sign and omitted magnetic multiplicity: relative defect above
1e-10 in every case. Output full multiplet spectra, retained
weights at caps 8,16,24, and same-spatial-section partition
functions on periods 2 and 4. These are FP64 diagnostics
on finite regulated tensors. The independent reader of
different family must freeze its implementation before any
comparison to these emitted values. No GPU or continuation
ladder is part of this run. Use one low-priority CPU on a
machine with enough memory, after recording its resource
claim; release when finished. No physical mass-gap claim.
