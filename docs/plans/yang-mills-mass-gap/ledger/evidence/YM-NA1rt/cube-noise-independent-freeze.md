# NA1rt sealed t40 independent decomposition adapter

Adapted from the independently frozen t20 reader at b6a2fe746 and the
t40 registration b850e624f. Only the source description, N=600, C=32,
40 inner composites, seed pair 7311001100/1, and sealed input SHA-256
b33d490a602e9b41b10eac154d268987f31f52a32f3688494c6581bfec013b42 change.
Geometry, component ordering, proposal checks, calculation formulas,
jackknife partitions, negative-A handling, exact output schema and t40
cost proxy remain identical to the t20 source. The independent t20
reader remains preserved at its original path and commit.

The screen field replays the prior nominal cost/share calculation as a
diagnostic; it does not authorize or determine another screen following
t40. The actual future-acquisition decision uses the separately
registered NA1rt rule: the primary outcome and 12/25 diagnostic first,
then the positive planning margins, projected confirmation cost with
measured t40 timing and 20% reserve, and only the separately registered
t80 alternative when eligible. Do not pool t20 and t40 samples.

No t40 raw data or other t40 reducer source has been opened, and no
execution occurs before both adapters are frozen and the PI authorizes
the deterministic replay. Retain the sealed output and its hash before
any reader comparison, with the 60-second and 512 MiB limits.
