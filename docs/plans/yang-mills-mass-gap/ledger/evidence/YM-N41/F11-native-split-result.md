# F11 native paired split comparison and selected timing path

Pure synthetic exact comparison PASS at source 00551cf8e.
Every one of 14 full paired degree-eight large-integer arrays
agreed exactly with the old F3 midpoint routine, including all
ten edges and a four-split mixed chain, 1,871,100 output
coefficients and exact scales. Native helper SHA-256
e71b033955792842783a293890c76eda6d6f1f5c3a532ef0530d1834f47c161b.
Synthetic report SHA-256
1736432d3d11ca6e1b1ea6aeaed2f82927b7e6cabe38c1671efeae68f9656b25.
Compile exit zero, .91 s/116,316 KiB. Synthetic exit zero,
9.78 s/126,288 KiB. Fresh monitor/claim/release completed.
Native split was slower in every tested instance (.31-.45 s)
than the existing reference routine (.21-.33 s), despite
exact agreement. Accordingly retain the existing F3 bisection
as the default. Native acceleration of the root conversion
remains unchanged and verified.

For separately dispatched future charts on this branch use the
predeclared leaves-only upper-witness policy, with reference
split. It evaluates the exact upper companion at a negative
control's visited terminal unresolved leaf (depth/node cap)
instead of each negative internal split. This may defer or miss
a failure witness, leaving UNRESOLVED; it does not weaken any
PASS certificate or alter the strict definition of FAIL.
Root/node/depth and per-invocation resource caps are unchanged.
Original active chart driver and outputs are separate and
unaltered. The new scheduler passes --split-kernel reference
--witness-policy leaves and otherwise retains its original CLI.
The native split option is still available for a future
explicitly registered experiment, not used by this scheduler.
No physical coefficient values were read in the synthetic
comparison, and no physical claim follows from the timing change.
