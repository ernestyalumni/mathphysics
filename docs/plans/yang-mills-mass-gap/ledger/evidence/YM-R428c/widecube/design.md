# L2a. Wider graph for a measured one-hop Wilson exit

## Question

L1b `23d6395e` charged the full boundary projection for
every exit. Its test was inconclusive at equal Wilson beta
2.3898, with the path allowance of the same size as the
vacuum. The exact factor needed is \((1-P_R)AP_R\),
where \(A=S/12\), S is the sum of six face traces on
one open spatial cube and \(P_R\) cuts the total label
at R. One hop from \(P_R\) lands in \(P_{R+4}\). Build
the complete physical graph through 36 for use with
\(R=24,28,32\). This stage registers only the graph.
Subsequent power measurements and spectral comparisons
will need their own registration.

## Construction

Reuse the rational trivalent action in K5c1 `8745f2a9`.
Each label is at most one quarter the total by the closed
strand argument there. Radix ten on the first eight links
suffices through degree 36. Use two identical CUDA
calculations on the designated RTX devices. Use the
separate K5c1 polynomial spinor calculation on a niced
ARM CPU, expanding the ranges without replacing its
vertex arithmetic with the CUDA formulas. The primary
slices through the first eight links and uses the four
remaining triangle ranges. The second descends recursively
over links with incremental tests. Require triangle and
parity, total degree and link bounds on every state. The
polynomial reader must check the Fock norms and adjoints
on the enlarged set. Stream output in the original K5c1
format and order. Use a 64-bit size count. Keep the
GPU output batches within 64 MiB each. Check active
scratch mounts and adequate space before allocating.
Do not store large reports in the repository.

## Predictions and decision

Require agreement on every state and signed rational move,
including bytewise equality of the three binary files.
Use a streaming restriction of the new graph through 24,
remapping dense state indices. It must match the original
K5c1 file byte for byte, with 30,388 states and 687,912
entries. For each R=24,28,32 report the retained size,
the directed moves leaving that subspace and the reached
exterior states. Require all exterior moves to leave from
R or R minus two and land at R plus two or four. Expect
both exit degrees and both signs at every R. Verify the
right number of raised and lowered face links for every
crossing. A discarded exit or a lost sign would change
the controls. Compute the elementary integer word and
rational coefficient bounds before relying on the graph.
A feasible target is fewer than four million states,
with the actual count unknown. If the guard fails, retain
the count and revise memory handling before computing
moves. All hardware, claims and compiler inputs are to
be checked as in L1a.
