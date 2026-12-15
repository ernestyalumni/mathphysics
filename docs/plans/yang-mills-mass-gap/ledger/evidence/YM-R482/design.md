# YM-R482. Frozen-bias full-sheet mixing and end-to-end diagnostics

Use the same Wilson 4^4 box, complete 16-face seam,
normalizer, exact joint checkerboard refresh, label laws
and staging path as R470 at 2469a98b. Keep source physics
fixed. Change the bias, length and seeds. External model
review may use the public source and sealed prior summaries.

Use the previously sealed cell 2 pooled **after** counts

    1440 563 258 118 106 77 82 102 249 95 62 43 68 67 103 199 464

Let n_k denote those counts. Take b_k equal to the
following integers divided by 100. They are obtained by
rounding 100[(2/5)min(k,16-k) - (4/5)ln((n_k+1)/(n_0+1))].

    0 115 217 320 368 433 468 491 460 497 490 479 403 364 290 198 90

Keep the schedule below fixed after registration. Full
field and joint have the same b vector. Correct all
endpoint odds and block summaries by b_0 - b_16 = -0.9
in cell 2. Thus equilibrium would give the same result
for either bias and for either posterior formula. No new
data choose parameters or revise any gate.

| Cell | Beta | Bias | Burn updates | Frames | Stride |
|---:|---:|:---|---:|---:|---:|
| 0 | 0 | zero | 64 | 32 | 4 |
| 1 | 0.5 | zero | 1024 | 256 | 8 |
| 2 | 2.3898 | frozen | 65536 | 2048 | 64 |

Four replicas per mode and cell. Sequence seed is
9482000000+10000*CELL+1000*MODE+100*REPLICA.
Emit the R470 format with R482 in the first header.
Use native CUDA desktop 0,1 and laptop 2,3. The
same R470 conditional probabilities and decision checks,
checked independently by quaternion and matrix readers,
are required on every logged frame. Every aggregate
must carry the correction and both conditional formulas.
All before and after labels and footer counts are audited.
Retain separate quarter and half diagnostics per mode and
replica, after-label occupancy, complete endpoint paths
in the *recorded* subsequence (first hit zero then 16
then zero, or the reverse), the R470 length-adjusted
variance through 512, and the same data divided by device.

Predict the beta-zero uniform control and cell 1
mode gap under .15. Predict for cell 2 both after-label
largest to smallest counts ratio below 6, all eight
replicas make a complete recorded endpoint trip, the
primary posterior log-ratio difference across modes
at most .15, and separately each mode's absolute
first-to-second-half difference at most .15. Report
observed bias-corrected numbers for failed predictions.
Block variance at the largest scales has only a few
degrees of freedom and remains diagnostic. The numerical
agreement and state-space design establish no calibrated
coverage or mixing rate. No N22 seed or continuum result.

Freeze the unchanged pinned geometry and acquisition
and both independent reader families before seeing new
spin fields. Budget at most an hour on each RTX device
for the cell 2 jobs after a fresh claim. Seal private
raw fields under the measurement rules. Release all
machines on exit.
