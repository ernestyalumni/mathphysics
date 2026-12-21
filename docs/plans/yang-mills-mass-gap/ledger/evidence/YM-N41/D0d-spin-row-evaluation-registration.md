# N41 D0d independent physical cap-one spin moment row evaluator

Independent of the Cartesian interpolation/cover author.
The D0d rank-selector primary and independent verifier
have fixed the deterministic table of 99 realizable
quaternion input triples. This source freeze locks that
input. Do not execute until the complete independent
rank comparison passes and both moment evaluation
adapters are frozen. No GPU, cap extension or signed
row-domain cover is part of this acquisition.

Input points.csv exact SHA-256:
21df3f3090b429c8ad83efe59d043f1bdcd02734b3397be9ff1184d22484e96c.
The rank-selector registration is at 11592b8dc.
The 99 data rows plus header have schema

    row_id,grid_index,s,u,v,w,z,h,
    x12_0,x12_1,x12_2,x12_3,
    x13_0,x13_1,x13_2,x13_3,
    x23_0,x23_1,x23_2,x23_3

on a single CSV header. Exact rational fields are
parsed using Fraction. Input row_id must be 0,...,98,
with a unit quaternion at each rim coordinate.
A different hash, nonconsecutive row, or nonunit
quaternion stops the calculation.

The physical spin evaluator uses the independently
verified D0c coefficient enclosure and lower-grid
rounding (source 088015385, result 82c06ac74) with
the unchanged D0b spin tensor and D0a helper sources.
No Cartesian moment code, interpolation matrix,
interpolation coefficients, or signed targets are
read. Every row activates all three rims at K=1,
beta_t=beta_s=11949/5000. Only the central rounded
coefficients are substituted in the existing
spin engine. The already validated exact rational
raw error allowance is below 10^-12 per moment.
The six moments are output unnormalized at that
rational coefficient grid, as in D0c.

Primary spin adapter: d0d_spin_rows.py.
Command:

    python3 -B d0d_spin_rows.py POINTS_CSV START STOP OUTPUT_CSV

Exactly three batches, [0,33), [33,66), [66,99),
with a new output file per batch, one run each.
Each output CSV header is
row_id,moment,numerator,denominator.
Order increasing row_id and within each row
M,Z,U,V,U0,V0. Use exact reduced rational numerators
and denominators. Each batch has 198 data rows
plus header; all three together contain 594 unique
keys. All row quaternion controls and the D0c
mean lower Mhat-epsilon>1/8 must pass. Compare
every exact rational field to the separately frozen
Cartesian evaluator after both readers' tables seal.
No fitting or post-acquisition changes to the
registered source or coefficient grid. The 99
inputs are extraction data only, not tests of a
uniform row sign. The interpolation coefficients
and subsequent uniform chart cover require their
own separately frozen certificates.

Each batch one niced desktop CPU, 300-second wall
limit, 512 MiB virtual-memory cap. Fresh ym-mon
and private machine claim/release before/after each
batch; preserve partial outputs on failure.
Do not retry a failed batch or extend row count
without a separate registration. The independent
reader may use another machine under its registered
limits. No acquisition until the PI confirms
all required freezes and the rank table replay.

## Spin evaluation result

Complete rank replay 40713386c and Cartesian adapter
f788d90cd were confirmed before the three spin batch
executions. Every registered batch exited zero with all
unit quaternion and positive mean controls. No retry,
cap extension, parameter alteration, or source change.

| row interval | data fields | bytes | elapsed s | peak RSS KiB |
|---|---:|---:|---:|---:|
| [0,33) | 198 | 154445 | 74.87 | 22608 |
| [33,66) | 198 | 155236 | 79.31 | 22652 |
| [66,99) | 198 | 155007 | 79.21 | 22740 |

The three sealed CSV SHA-256 values in batch order:

    3d8cf1f579848cbc388cd20f77cde0092f2abdc528b4f5870c7fc72b68cfba38
    9f683cd7c766dd550696eaf659e9d09b8eade84cd4a1c426993ffcca11f08d88
    32a68aba25e30ce9e61eceed5c7ed44453097a8eedba2bd6f4a494ef027dbd05

Combine the original tables by keeping one identical
header and all data rows in order. The exact combined
table has 594 unique keys and 464616 bytes, SHA-256

    c795a885238ae02ad47e913808ecec318ea1ea1d46da1e0311150739027da154

All four sealed files remain in the private evidence
archive. Every expected key is present in order,
and no data value is changed by concatenation. All
machine claims released. The PI subsequently verified exact byte-identical
raw Cartesian agreement on all 594 fields before
the separately registered coefficient solve.
