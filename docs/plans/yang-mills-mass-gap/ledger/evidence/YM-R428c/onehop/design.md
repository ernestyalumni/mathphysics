# L2b. One extra hop for a Wilson return estimate

## Purpose

[L1a](../../../notes/YM-R428c-opencube-isostep.md)
measured the boundary shells. L1b charged their whole
norm for each departure. L2a `6ed8ebe0` now supplies
all moves needed for the actual departure map
\(C_R=(1-P_R)AP_R\) with \(A=S/12\), \(R=24,28,32\).
The physical spatial graph remains one open SU(2) cube
and the ten equal Wilson couplings of L1a remain fixed.

This stage measures the powers and exit columns. The
spectral reductions have a separate registration. We
predict a path charge materially smaller than L1b at
2.3898 for R=24, and a full upper ratio below one at
that beta with at least one of the three graphs. This
is a finite-volume test.

## Fixed data and two constructions

Use all states with total label at most R+4, in the
word order of the L2a graph with SHA-256
`52a5ed203f7c26d8beaba2e50ea6c2775729e9f59713c255001efe45494cbd9a`.
External degree is 20. Use all 291 external column orbits
on 8,168 rows in earliest-word order. Use the full orbits
with degree R+2 or R+4 as boundary groups. Those groups
include any unreachable words. Retain all rows. A column
of degree greater than R sends **nothing**. Use row
major CSR, with column indices in increasing order.

Form the magnitudes and signs in L1a with \(Q=2^{60}\)
using the two rational moves in each direction. Check
all adjacent pairs against the metric, row and column
limits and the five generators of cube symmetries.
The first construction uses integer residual square
root steps and prime valuations for the metric. A
separate converter via Pi starts from the binary graph
and the same weight file. Require the complete CSR
files, all groups and all generated weights to agree.
Use the L1a weights through power 80, first verified
in two different constructions there. Append a zero to
each of their ten rows. Check that stripping the added
zeros recovers the L1a weights.

## Power measurement

Take exterior columns and step in the enlarged space with
\[
        F_R=P_{R+4}AP_R =
        \begin{pmatrix} A_R&0\\C_R&0\end{pmatrix}.
\]
As before \(A_R=P_R A P_R\) on the interior. Starting
from \(e_b\), step by the L1a fixed-point recurrence
with its exact integer row sums, round-half-away rule
and no normalization after a step. At step j from 1 to
81, save the F and O of L1a on just the exterior
\(P_{R+4}-P_R\) as the pair for k=j−1. They measure
\(C_R A_R^k e_b\). The extra step must never feed
back into an interior row. Save the ten low blocks Z
with no change to L1a weights. Maintain the original
output layout with 81 pairs and ten columns of length
8,168 per start. For comparison one may store a zero
pair at step zero on each machine and remove it in a
separate checked pass. The R=24 low blocks must match
all L1a bytes even if none of the nonzero exterior
squares do. Higher R need not reproduce those blocks.

Use the same CUDA method on the two designated RTX
devices with batches if needed. Use Kimi's independent
scalar reader from L1a on one low-priority Mac core
with the input shape relaxed to allow interior rows
between the external rows and the exits. Register fresh
hardware availability. Start with a three-column
comparison on each R and require agreement before the
corresponding full production run. Run the smallest
R first. Ceiling for the full run on a machine is 30
minutes per R, with a target below 8 minutes. Announce
shorter resource claims based on pilot times, renewing
with a fresh sample if necessary. Keep all heavy binary
files in private scratch. Require equality of output
bytes between the RTX devices and ARM64 for both phases,
and that the pilot be the exact prefix in the full data.

## Numerical limits and negative controls

The populations inside for R=24,28,32 are 30388, 99784,
294741. The populations through R+4 are 99784, 294741,
798849. As in L1a the rounded matrix differs in operator
norm by at most \(96/Q\). Use constants
\[
 (c_R,h_R,z_R)=(200,270,25000),\ (270,380,30000),\
                 (400,560,40000)
\]
respectively. For any starting column at step k the
interior norm error is at most \(c_R k/Q\). The
combined norm error at step k+1 is bounded by
\((c_R k+h_R)/Q\) since only interior rows send.
In each bound add 96 times the previous column norm
and half the square root of the corresponding number
of coordinates in grid units. Verify these inequalities
with integer ceilings before using the data. The Z
columns have norm error at most \(z_R/Q\) since
\(80c_R+81(2+46)+8\le z_R\).

Require the squared bounds on F, \(F\le O\le48 F\),
and exact forbidden zeros if the starting degree plus
\(4(k+1)\) does not exceed R. Require all 291 external
representatives to reach the boundary at some step
and at least one strict orbit improvement. Check all
stabilizers on Z and a maximum representative asymmetry
of \(2z_R\) in grid units. Report reach, forbidden
checks, symmetry discrepancies, and strict improvement
counts per R. Any discrepancy in the two input tables,
in the three power outputs, in the earlier R=24 low
columns, or any failed arithmetic control stops use
of that dataset until a documented correction and replay.
No predicted improvement is a hard acceptance gate.
