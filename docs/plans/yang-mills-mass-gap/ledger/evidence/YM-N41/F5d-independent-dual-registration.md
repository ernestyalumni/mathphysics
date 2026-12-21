# F5d independent exact dual verification

Prospective source freeze before sealed candidate dispatch. No candidate
vectors, weights, primary scout source, or reduced physical data have been
read for this implementation. The registered seven target/bound pairs and
sparse dual witness schema are taken from the F5d design. The independent
Cartesian reconstruction is F5r at b3401e48f, reused byte-for-byte via
its public Python functions (SHA-256
35f6cff668a71f67c4a3b695a87912aa2a8c48bdda7ab77e198167944891be01).
The source reconstructs the original 125-dimensional real Hermitian Gram
from the sealed F4r and D0d inputs, checks the exact forward/inverse maps,
the signed conjugations and eight group metrics, and compares all six
full moment polynomials and fourteen directed bilinear/Hermitian
polynomials in the independent Cartesian sphere-reduction basis.

For each sealed F5d candidate with decision OBSTRUCTED check the exact
fraction strings, unique zero-based sparse indices, nonzero entries,
nonnegative rational weights and the original-sector traces
\[
 \sum_j\alpha_j\sum_{e\in n}v_{j,e}^2=d_n,\quad
 d_n=\prod_{i=1}^3(n_i+1).
\]
Explicit exact upper-triangular quadratic summation doubles the
off-diagonal contributions. Independently compute the rational
negative trace, require exact equality with the sealed reported trace,
and require strict negativity. An UNRESOLVED row must have a null witness;
it provides no obstruction. Unknown, repeated or incomplete targets fail
the packet. No floating calculation, search solver or primary scout
module enters the verifier.

Eight independent synthetic checks include a nontrivial rational
dual with an off-diagonal cross term, negative-weight mutation, duplicate
index, sector-trace mutation, reported-trace mutation, self-consistent
nonnegative trace mutation, and both unresolved-status cases.
The exact candidate file hash must be supplied by the PI after seal.
The five input seals are checked by the unchanged reference values
before reading any input tables, followed by their existing validation.
The reference source seal is checked before import.

Execute only after both freezes and PI dispatch on one niced desktop
CPU, 300 s wall and 512 MiB virtual memory, with fresh ym-mon and
registered resource claim/release. Output uses exclusive file creation.
Keep raw table, candidate, report, stdout and resource logs private.
No new measurement or GPU; no retries unless prospectively amended.

    python3 -B F5d-independent-dual.py --forward FORWARD --inverse INVERSE --mean MEAN --pairs PAIRS --chart CHART --candidates SEALED_JSON --candidate-sha256 SHA256 --report NEW_REPORT

A verified strict negative trace excludes the restricted diagonal shift
class, including non-strict PSD shifts with weighted total shift zero.
It does not contradict the prior Bernstein signs or exclude other Gram
representations. A positive-semidefinite dual with zero trace does not
qualify. This is an independent implementation within the same model
family.
