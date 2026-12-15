# YM-R460. Sealed replay with a packed primal compatibility reducer

Reuse the already sealed R453 raw streams and their unchanged mask
records. There is no new chain or field acquisition. This separate
technical replay does not change the original R453 gate, its CPU
budget, or its possible plane-only report. The primary writer must
see only the R453 acquisition design and header, this plan, and
geometry. Keep exact or incomplete classifications from earlier
readers blind until this source is frozen.

For an active face the primal equation is the mod-two sum of its
four indexed positive boundary links, with right-hand side one on
the canonical 01 stack and zero elsewhere. Test the same stack for
both sampling backgrounds. Solve the simultaneous equations by
deterministic packed binary elimination, or return unknown when
accumulated XOR source word spans would exceed 250 million 64-bit
updates in one frame. A row reduced to no links and a nonzero
right-hand side is a proved incompatibility. Packed rows need no
pivot storage beyond the last occupied word. Recompute the pure 01
plane witness independently at every frame. That witness supplies
an exact incompatibility with no solver work. Validate every
registered chain header, padding, count, witness and completion
marker before publishing any rows.

Emit the canonical R453 status stream, with a per-frame diagnostic
of work and timing on stderr. For Cells 0–2 classify every frame
exactly. For Cell 3 require exact classification on the first
16 frames of each chain, continued plane classifications on all
other records, and unknown for uncovered nonwitnesses. All other
exact classifications are optional if they arise from a separately
recorded repeat. The independent Grok 4.7 solver frozen on R453 at
`f1db1514` works in the dual inactive-face representation. Require
exact agreement on all small-cell classifications and on at least
128 jointly exact first-subset G6 records. Also require all 1,024
G6 plane witness comparisons. Use the same sealed stream digests
in every reader. Any jointly exact discrepancy fails the replay.
If exact G6 coverage is insufficient, report which solver under
its own budget stopped. Predict 128/128 joint exact G6 checks and
all plane witnesses unchanged. Do not use these 128 trajectories
as an equilibrium interval or retroactive proof of the original
1,024-frame R453 performance prediction.

One niced CPU per implementation, no GPU. Permit up to 300 MiB per
packed solver and ten minutes per chain. Keep raw data and timings
private, save source, decisions and canonical summaries publicly.
