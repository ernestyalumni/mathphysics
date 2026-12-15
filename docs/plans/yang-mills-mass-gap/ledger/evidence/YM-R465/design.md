# YM-R465. Native expanded Wilson sign and link refresh

Reuse R461 frozen geometry and sampler setup at 79746054 with
its cell IDs 0,2,4,5 and the corresponding shapes, beta, stage
targets, burn, frame and stride values. The two endpoints change
the registered target faces to +1 or -1. Every other face
uses the same weight as R461. Use a fixed log bias b for the
minus endpoint: 0 on cell 0, 0.49 on cell 2, 0.53 on cell 4,
0.86 on cell 5. The three nonzero biases were chosen from
R461's local conditional diagnostic before any new data.

Use two controlled modes, 0 (sign given full field) and 1
(sign jointly refreshed with its marked links). At each barrier
perform four existing native composite updates for that label,
each with one full heat-bath and two overrelaxation sweeps. Then
take the registered
Gibbs refresh. The burn, frame stride and replay counters are
in full field updates. All are multiples of four. Initialize
hot or cold according to replica parity and initialize label
to that parity, with 1 denoting minus. Use a common
continuously increasing CUDA sweep counter across label changes.
Use two fixed-sign GPU handles and upload the current field to
the new handle on a label change. In mode 1 update marked links
using the new sign before continuing, even if the label stayed
the same. Do not change the underlying production crate.

Seed each chain as
`9465000000+10000*CELL+1000*MODE+100*REPLICA`, four replicas
per cell and mode, 0,1 on desktop and 2,3 on laptop. Verify seed
disjointness. The label draw uses epoch equal to the count of
completed field updates, link counter zero, the same replica,
and seed XOR 0x81aa38f0986d4b57. Marked link refreshes use seed
XOR 0x637d21be1744a905, epoch equal to completed field updates,
and the native indexed link counter. Take the first open unit
interval uniform from the label stream. Use raw Gibbs
probability for mode 0 and the exact SU(2) conditional weights
of R461 for mode 1. In mode 1 draw each marked link from its
conditional SU(2) heat bath independently.

Header `R465 CELL MODE REPLICA SEED L0 L1 L2 L3 BETA BIAS FIRST OFFSETS BURN FRAMES STRIDE`.
Frame `FRAME ID UPDATE BEFORE AFTER UNIFORM POSTERIOR`, followed by
exactly the R461 coordinate-sorted LINK rows for the field
*before the Gibbs refresh* and `END ID COUNT`.
BEFORE and AFTER are minus-label bits, UNIFORM is the saved
label draw, POSTERIOR is the actual draw probability.
End with `DONE FRAMES POSTBURN_REFRESHES POSTBURN_SWITCHES`;
the last two counts cover all barriers after burn, including
ones between printed frames. Set precision at least 17
significant digits. CPU and GPU code paths must preserve the
same Philox counter labels.

The two independently implemented reducers reconstruct the two
posteriors and the Philox draw on every printed frame, requiring
absolute probability agreement within 2e-11, exact draw agreement,
and the exact AFTER decision except a floating tie within the
same comparison tolerance, which fails the gate for inspection.
A successfully matched beta-zero control requires all posterior
values exactly one half, with both labels occupied in every
chain. Use that gate before acquiring the nonzero cells. All
nonzero chains must visit both labels and switch at least 1% of
postburn refreshes. Compare matched point estimates and
nonoverlapping eight-frame influence variances of the label,
full posterior and multihit posterior in each mode. Predict
increased empirical switch fraction in mode 1 in at least
two of the three nonzero cells. This is a diagnostic prediction
on these streams. Its failure does not refute the independent
draw variance identity.

Freeze both readers and both binary digests before the gate.
Each launch is at most 15 minutes per GPU. Fresh claims and
releases. Compare acquisition cost and conditional variance
with the corresponding R461 diagnostic. Keep logs and raw
fields private. No full seam ratio, equilibrium interval,
N22 analysis, or continuum claim.
