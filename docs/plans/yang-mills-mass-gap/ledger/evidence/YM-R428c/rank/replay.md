## Implementation clarification before the directed replay

The initial combined report sorted by displayed upper U and q
rounded upward at 15 places. Two distinct exact bounds could tie
in the displayed table. The per-cell flags and E1 through E4 were
already computed with exact comparisons. Select the combined bound
by the exact rational U, since the denominator is common to each
beta. Retain both initial output checksums and compare after replay.
Predict unchanged flags, choices and directed values on this grid.
A change must be reported and the weaker output superseded. No new
cells or altered test conditions.
