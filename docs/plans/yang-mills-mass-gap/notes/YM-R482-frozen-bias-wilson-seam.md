# YM-R482. Both Wilson seam samplers still drift with longer frozen bias

The independent quaternion and Kimi-derived matrix readers
agree on all 18,688 frames and their Philox stage decisions
over the three cells. The largest probability discrepancy
is \(2.84\cdot10^{-15}\). The inputs were sealed before
reduction. The interacting control reports are in the
R482 evidence directory.

At \(\beta=2.3898\) on \(4^4\), after 65,536 burn updates
and 2,048 frames per replica with stride 64, both update
modes use the same bias selected from R470. All eight
replicas cross from an endpoint to the other and back
in their recorded subsequences. The largest to smallest
after-occupancy count is 2.4771 in full mode and 2.6603
in joint mode. Both predicted thresholds of six pass.
The switching probabilities are .36049 and .43053.
Mode agreement of the main time averages within .15
also passes.

| Mode | Full trajectory | First half | Second half | Absolute half difference |
|---|---:|---:|---:|---:|
| Full field | -1.44194 | -1.58121 | -1.31253 | .26869 |
| Joint checkerboard | -1.41717 | -1.58240 | -1.25810 | .32430 |

These are bias-corrected finite-trajectory log odds.
Both half-stability predictions fail, and both modes
drift upward together. The changes relative to R470
combine a new frozen bias, a longer run and new seeds,
so the comparison does not isolate a causal effect of
the bias or update type. The second control checks all
paired arithmetic at beta .5 but also misses the
descriptive log-odds mode-difference threshold by about
.00601.

Endpoint excursions and mode agreement alone leave this
slow variation unresolved. There is no equilibrium
estimate, confidence interval, R462 primitive trace
input, N22 update, or continuum claim from R482.
