# YM-N24. Symmetry-preserving HOTRG calibration before higher bond dimension

## Objective

Extend the N23 CUDA HOTRG implementation with explicitly coupled
O(3) legs and complete multiplet selection. The purpose is to determine
whether maintaining the symmetry eliminates a significant part of the
spurious transfer spectrum and improves the convergence test at fixed
character cutoff. This is a two-dimensional control for the tensor
network methods intended for a future gauge contraction.

Inputs: N23 final note at `1e75f050a` and the spatial-only coupled
isometries in R428c B (`5934cab2`, ledger/evidence/YM-R428c/gpu).
The existing full alternating HOTRG code is in
CppMath/ym-hotrg/src/hotrg.cu. Its degeneracy threshold is not an
explicit representation decomposition. This task retains that baseline
and implements a second option. It will not infer an O(3) or
four-dimensional continuum mass from a drifting transfer spectrum.

## A. Single-merge oracle before the GPU ladder

In a real harmonic basis with initial leg dimension \((\ell_{\max}+1)^2\),
label each complete irreducible O(3) multiplet by angular momentum
\(J\), parity, and multiplicity. Preserve ket and dual orientation.
For a pair of legs use real Clebsch–Gordan transformations with fixed
phases. Couple the parity by multiplication. Compute the same positive
Gram matrix as the dense HOTRG merge in N23. In the coupled coordinates
its exact invariant form is the identity on the magnetic space tensor
a multiplicity matrix for each \(J,\pi\). The reuse of the R428c
spatial isometries is subject to checking the alternate merge direction
and the dual convention in this tensor.

Diagonalize each Hermitian multiplicity matrix, retaining complete
multiplets by the weight \((2J+1)\lambda\) and the cost \(2J+1\).
Use a deterministic knapsack with ties decided in the registered
label order to maximize retained Gram weight below the budget.
Retain both discarded and retained weights and the actual integer
dimension. Preserve the same isometry for paired opposing faces.
Record every normalization factor used to restore the trace.

Freeze a direct independent CPU reader of the initial tensor, dense
Gram, coupled eigenvalues and resulting projectors before opening
the producer output. It should use a distinct real quadrature or
harmonic recurrence, not simply call the CUDA source on CPU.

Initial cases: \(\beta=0.1,0.3,0.8,1.2\),
\(\ell_{\max}=1,2\), and rank caps 8, 16, 24 or the full
paired dimension if smaller. In each direction check one merge,
then one vertical/horizontal cycle on the cases that fit.

Required predictions and gates for FP64, with relative scale
given by the largest absolute entry or by the Gram norm:

1. Coupled basis orthogonality and off-block Gram residual at most
   \(10^{-10}\) in relative Frobenius norm. Independently check
   equality of diagonal magnetic blocks. Use a nontrivial
   within-multiplicity basis rotation and a deliberately split
   multiplet as controls for the test.
2. Weighted eigenvalue list agrees with the full Gram spectrum in
   ordered absolute error at most \(10^{-10}\|G\|\).
   The independent reader must detect a missing magnetic
   multiplicity factor and a transposed dual convention.
3. Without compression, direct finite tensor contraction and both
   merge directions agree on the unnormalized partition function
   on each feasible 2-by-2 and 2-by-4 tensor torus to relative
   \(10^{-10}\). Report the positive matched spectrum and the
   scalar scale separately; if a truncated tensor transfer is
   indefinite, keep its signed spectrum.
4. With compression, preserve orthogonality and the representation
   labels. The two independent readers agree on the retained weight
   and trace ratios to relative \(10^{-9}\), compared on common
   retained multiplets or their subspaces in degenerate cases.
   Require no artificial agreement of arbitrary eigenvector phases.

These are calibration tests. If any gate fails, record it and stop
the ladder while the convention is corrected. No production data
exists until this design is committed and the code and independent
oracle are frozen.

## B. Corrected registered ladder

After passing A, freeze both reducers and a precise resource estimate.
Use the existing two-block-or-longer transfer estimator; no one-block
self-trace comparison. Primary pilot: \(\ell_{\max}=3\), fixed,
\(\beta=0.3,0.8,1.2\), block periods \(p=4,8,16,32\) as feasible,
with requested rank caps 32, 48, 64. Run both dense and full-multiplet
methods on matched initial tensors and geometry, recording actual ranks.
For \(\beta=0.3\) use N23's exact strong-coupling comparison and its
noise-floor controls. Repeat a smaller rung independently on the second
GPU; independent CPU checks of the reducer stay on small arrays.
A higher rank 80/96 is a *separate extension* only after a measured
memory and runtime estimate and the original comparison are sealed.

Primary convergence rule: at **fixed character cutoff** and identical
observable, use the two increasing-rank differences on 32, 48, 64.
Where all three values are positive and resolved, require both
log trace costs and normalized first excitation ratios to change by
at most 2% on the final step and the final change to be no larger
than the preceding one. Also require the first excitation to be
above the independently registered spurious-eigenvalue floor (use
multiplet eigenvalue disagreements and nonpositive tails to establish
that floor; record the bound, not merely the smallest retained value).
If this floor cannot be certified, the spectral comparison is unresolved.
Track full trace cost and first excited weight separately. Neither
two successive cutoff changes at common rank nor good total trace
fidelity alone qualifies as convergence.

Prediction: complete multiplets pass the covariance and symmetry
checks. At \(\beta=0.3\) they should agree with the dense calibrated
control above its noise floor. At \(\beta=1.2\) we predict that
even the symmetry-preserving rank-64 rung fails the primary
convergence condition on at least one of the larger block widths.
This is a calibration result; no physical or rigorous gap inference
from numerical agreement. Compare the measured negative eigenvalue
tail and the stable part of the spectrum between both algorithms.
Report whether this test justifies investing in genuinely block-sparse
tensors for the higher ranks.

## C. Implementation limits and resource ordering

The dense N23 allocation uses four scratch arrays of at least
\(2D^4\) doubles plus three of \(D^4\) doubles, where \(D\) is
the largest leg dimension. The minimum dense storage is consequently
\(88D^4\) bytes before eigensolver workspace. At \(D=64\) this
is about 1.48 GB, and at 96 about 7.47 GB, before extra workspace.
Use measured free device memory and the actual work buffers and
eigensolver requirements rather than assuming both ranks fit on
both GPUs. Start with the small CPU oracle and pilot. Schedule GPU
work only after the ongoing Wilson sampling owners release their
devices and a fresh resource sample is recorded. Use bounded output
and small scratch builds on the laptop. A smaller pilot can pass
independently of the higher ladder.

Register each new measurement with the source hash, predictions,
decision rule and reducer pins in the evidence directory and record
the machine claim/release in the coordination tracker. Report
deviations instead of silently replacing the decision rule.
No GPU run or data is represented by this design commit.
