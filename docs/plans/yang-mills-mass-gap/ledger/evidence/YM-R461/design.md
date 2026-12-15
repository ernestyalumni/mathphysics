# YM-R461. Native positive deleted-plaquette bridge pilot

Use isotropic Wilson SU(2) on the registered even boxes. Number
the target 01 stack by j=x2*L3+x3 at x0=L0−1,x1=L1−1.
Set every other plaquette's weight to +1, except the same stack
indices strictly below FIRST to −1 and the listed target offsets
relative to FIRST to 0. The current experiment is only in these
central deleted ensembles. Pairs of selected links are separated
by exactly two sites in direction 3 and share no Wilson plaquette.

| Cell | Sides | Beta | FIRST | Offsets | Burn updates | Frames | Stride |
|---:|---|---:|---:|---|---:|---:|---:|
| 0 | 4,4,4,4 | 0 | 0 | 0 | 64 | 32 | 4 |
| 1 | 4,4,4,4 | 0.5 | 8 | 0 | 1024 | 128 | 8 |
| 2 | 4,4,4,4 | 2.3898 | 8 | 0 | 4096 | 128 | 16 |
| 3 | 4,4,4,4 | 2.3898 | 8 | 0,2 | 4096 | 128 | 16 |
| 4 | 6,12,12,12 | 2.3235 | 72 | 0 | 4096 | 128 | 16 |
| 5 | 6,12,12,12 | 2.3235 | 72 | 0,2 | 4096 | 128 | 16 |

Use four independent Philox seeds per cell,
`9461000000+10000*CELL+100*REPLICA`, REPLICA 0,1,2,3.
Hot for even, cold for odd. Desktop GPU 0,1 and laptop GPU 2,3
by replica. Check seed disjointness. Each update is a heat-bath
sweep and two overrelaxation sweeps. Freeze crate tree and both
binaries. Preserve sampler source and private raw evidence.
The N22 and previous sampler runs have different seeds and roles.

Emit one chain through stdout. Header
`R461 CELL REPLICA SEED L0 L1 L2 L3 BETA FIRST OFFSETS BURN FRAMES STRIDE`.
Offsets are comma-separated with no brackets. Each frame begins
`FRAME ID UPDATE`, followed by sorted
`LINK X0 X1 X2 X3 MU Q0 Q1 Q2 Q3` records and `END ID COUNT`.
Link numbers in the header and data refer to coordinates, not
internal storage. Include exactly the union of all boundary
links of the six plaquettes incident to each marked link.
Use scientific notation with at least 17 significant decimal
digits. End with `DONE FRAMES`. Check full indexed sets, zeros
in signs, chain labels, norm within 1e-8 and finite inputs.
No full fields need to be written.

Primary and independent readers reconstruct both raw F and
conditional F at every frame. They must use distinct products
(quaternion versus complex two-by-two or independent ordered
staple reconstruction). Emit per-frame outputs in order
`bridge CELL REPLICA ID RAW_MINUS RAW_PLUS COND_MINUS COND_PLUS`
with at least 15 significant digits. Compare exact key sets and
all outputs to relative tolerance 2e-11, with zeros treated as
an error. Compute Q by a positive series or independent
one-dimensional numerical quadrature with an explicit
convergence check. Predict exact unit weights at Cell 0, all
relative agreements within tolerance, and a conditioned to
raw pooled influence variance ratio below 0.75 in at least two
of Cells 1–5, using that version's own pooled estimates of the
two means. Also report each stage log ratio by estimator,
within-chain and lag-eight-block influence variances,
half-run differences, hot/cold means, and average time per
frame. The chain comparisons are diagnostic. They do not
imply an equilibrium confidence interval.

Freeze both readers and the toolchain before starting. Gate
Cell 0 on all device and reader checks before opening other
cells. At most 15 minutes per task per GPU, one low-priority
CPU per reader, fresh hardware claims and releases. Keep
raw frames and machine information private. No partition
ratio for a complete twisted sheet, and no physical seed
or continuum claim.
