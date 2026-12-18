# Follow-up direct summation check

The first Mac NumPy run from frozen cd743852c completed all eight
registered cases and emitted finite JSON. Accelerate-backed NumPy
reported floating-point status warnings during matrix products
despite finite results and all internal gates passing. Keep those
results provisional. Add an independent explicit-index summation
path for every matrix multiplication and the two tensor contractions
(the same mathematical input, a different arithmetic path).
Prediction: direct mode emits no floating-point status warnings;
all eight cases and identities pass again, with the same labels
and partition/trace results and relative Gram eigenvalue differences
below 1e-10. Compare retained weight fractions within 1e-10; exact
optimal budget ranks may depend on rounding of tied or zero weights.
Do not suppress warnings. Retain both outputs and the first-run
diagnostics; a second model family still needs to check the
implementation and the CUDA producer against this oracle.
