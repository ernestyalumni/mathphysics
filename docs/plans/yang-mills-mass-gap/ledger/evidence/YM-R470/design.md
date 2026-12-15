# YM-R470. Complete 16-plaquette seam expanded-ensemble pilot

Use isotropic fundamental SU(2) Wilson theory on 4^4. The
01 stack is at x0=x1=3, ordered by j=4*x2+x3, j=0..15. Stage
k, 0..16, has signs -1 on j<k and +1 elsewhere. Short-run
controls compare ordinary full-field categorical Gibbs (mode
0) and the joint checkerboard Gibbs in the R470 note (mode 1).
At every barrier take four native composite field updates at
the current stage, each heat bath plus two overrelaxation
sweeps. Carry the global sweep counter through every stage
change. At a barrier compute color (UPDATE/4)%2, and mark the
direction-zero links with that checkerboard transverse
parity in mode 1. In mode 0 also compute the counterfactual
conditioned endpoint probabilities on recorded frames.
Stage k initial at floor(16*REPLICA/3); hot for even replica,
cold for odd.

| Cell | Beta | Bias b_k | Burn updates | Frames | Stride |
|---:|---:|---|---:|---:|---:|
| 0 | 0 | 0 | 64 | 32 | 4 |
| 1 | 0.5 | 0 | 1024 | 256 | 8 |
| 2 | 2.3898 | (2/5) min(k,16-k) | 4096 | 512 | 16 |

Use sequence seed 9470000000+10000*CELL+1000*MODE+100*REPLICA.
Four replicas per cell and mode. Desktop 0 and 1, laptop 2
and 3. Check seed disjointness. New label uniform uses seed
XOR 0x174be963a8c0536d, count of completed composite updates,
link index 0, and same replica. Use the first open01 uniform.
Each new marked heat bath uses seed XOR 0x6e15d0283c94fa57,
the same epoch and its native link index. Evaluate conditional
logits by the prefix rule in the note, normalize after
subtracting the largest, and choose the first cumulative
probability strictly above the uniform in ascending stage order.
Force the final cumulative limit to one to handle a final
floating sum. Distinct histories can use separate fixed-stage
GPU handles with upload of the state and continuous counters.
Use the pinned native lattice-gauge tree and change no core code.

Header `R470 CELL MODE REPLICA SEED BETA BURN FRAMES STRIDE`.
Each record `FRAME ID UPDATE COLOR BEFORE AFTER UNIFORM P0 P16`
gives the pre-refresh field and the two endpoint probabilities
actually used for the draw. Then follow sorted R461
`LINK X0 X1 X2 X3 MU Q0 Q1 Q2 Q3` and `END ID COUNT`.
Include exactly the union of boundaries of all stack faces
and all faces incident to the selected color's marked links.
Finish `DONE FRAMES POSTBURN_REFRESHES POSTBURN_SWITCHES`.
Write 17 or more significant digits. Keep fields private.
An independent reader must recompute both posterior vectors,
the Philox draw and categorical decision on each printed frame.
Emit per-frame `sheet CELL MODE REPLICA ID BEFORE AFTER RAW_P0 RAW_P16 JOINT_P0 JOINT_P16`
and final `switches CELL MODE REPLICA REFRESHES SWITCH_COUNT`.
Require probabilities to match within absolute 2e-11, exact
label decisions and complete keys. Opening a tie within the
comparison tolerance requires inspection before interpretation.

Predict beta-zero endpoint weights exactly within 2e-15 of
1/17 and a canonical predicted log ratio of zero in both
modes. Require all control comparisons before interactions.
For Cell 2 predict both empirical posterior endpoint means
exceed .005 in each mode. Compare occupancy, stage-switching,
mean absolute jump between logged old and new stage, two
halves and multiple nonoverlapping block lengths of each
trajectory, and the observed log-ratio influence variance.
Compare the same posterior conditioned on the two modes.
A statistical interpretation of time averages would require
separate mixing evidence. No equilibrium confidence interval
is registered. The target is a candidate method for obtaining
later primitive trace data for R462, not an N22 measurement.

Freeze both readers, driver, and both binaries before the
gate. Each device claim up to 15 minutes per cell, sampled
beforehand and released on exit. No official seed trajectory
or continuum claim.
