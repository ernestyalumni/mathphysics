# YM-R483a. Exact modular validation of the full coarse Hessian

Use R483 at 11c2f78f, \(L=4\), \(d=2,3,4\).
Number the directions \(0,\ldots,d-1\). The readout for
\(q,\mu\) is for \(w_{a,\mu}=(-1)^{q\cdot(a/2)}\), with
all other components zero, and the bit mask \(q\)
uses its lowest bit for direction zero. Use the distinct
keys \((1,0),(1,1),(3,1),(2^d-1,1)\).
Use the primes 1000000007, 1000000009, 998244353.

For each key emit the classical norm and three traces
in R483 (3), including the factor \(1/2\) in the
longitudinal trace. Require invertible \(D_0\) in each
field. Record its determinant as a separate check.
A singular matrix fails that arithmetic arm and must
be reported. Emit nonnegative least residues in the
following rows, sorted by integer key.

    DET p d det_d0
    HESS p d q mu classical longitudinal transverse phase total

Primary implementation groups free-link indices by parity
type and reduces each periodic convolution with Walsh
characters. Independent implementation may assemble real
space plaquettes directly or derive the backward-step
phase independently, may use a different spanning forest,
and must check sign conventions with the disk control.
For a changed forest require agreement of the classical and
summed one-loop terms. Individual traces and the base
determinant should be compared only after using the same
forest. The d=2 mark \((1,1)\) has classical norm \(4\) and
total \(-13/2\); d=2 marks \((3,1)\) give the same values.
In all dimensions \((1,0)\) is a pure coarse gradient and
gives zero classical and total. Report other signs as
exploratory if rational reconstruction is ambiguous.
No sign assumption on the transverse trace. A normalized
trace reconstruction requires independent bounds or enough
primes to validate, and agreement on residues alone is not
an exact rational reconstruction guarantee.

Freeze code and paths before opening these outputs. An
independent implementation uses a different model family.
One niced CPU per host suffices. Only use GPUs if the
registered modular calculation needs them. These data
concern an exact perturbative Wilson coefficient at fixed
finite volume. No repeated renormalization step is tested.
