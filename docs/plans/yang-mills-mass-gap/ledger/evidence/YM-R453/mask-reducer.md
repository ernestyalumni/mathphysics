# R453 sparse compatibility reducer

The input is one complete raw chain stream in the registered external
mask format. stdout is reserved for classified frame rows. stderr gives
the per-chain compatible interval, witness and active fractions, both
half-sequence summaries, exact sparse XOR work, and solver times.

```sh
python3 -I -B mask_reduce.py chain.mask > chain.frames 2> chain.reduce.log
python3 -I -B mask_reduce.py --first 16 --wall-seconds 120 chain.mask \
    > chain.frames 2> chain.reduce.log
```

A successful exit validates the full registered header, seed, frame
IDs, complete update counts, active counts, lowercase hexadecimal
encoding, padding, plane flags and footer. The beta-zero cell must have
empty masks throughout. There are no classified outputs until the
footer has been validated. The reducer checks the claimed witness from
the external mask independently on every row, even after the diagnostic
frame or elapsed budget has been exhausted.

Each output row has seven fields.

```text
frame CELL C R ID WITNESS STATUS
```

The output witness is zero or one. Status is `yes`, `no`, or
`unknown`. An exact coordinate-plane witness gives `no`. A mask with
no active face on the 01 stack has zero right-hand side and gives
`yes`. These two exact tests apply to every frame. The optional
`--first N` limits sparse elimination to frame IDs below N. Later
nontrivial frames return `unknown`; their external masks and counters
still receive full validation.

## Independent topology and exact budget

The reducer builds positive link incidences from the lexicographic
coordinates in the registration and XORs the four occurrences in each
oriented plaquette. Its last coordinate varies fastest. The right-hand
side is one only on the canonical 01 stack. The code verifies that each
indexed face footprint is closed and that each proposed coordinate
01 plane is a closed face sum with odd stack intersection. The
coordinate plane test is performed directly on the little-endian
external face mask.

For the other active sets, eliminate only the active rows, taking the
largest indexed link as pivot. The right-hand bit is separate. An
eliminated zero-link row with right-hand side one proves
incompatibility. Processing all rows without that contradiction proves
compatibility, even when the rank is deficient. Each sparse XOR charges
the sum of the two input link-index lengths. The allowance is 25
million per frame, and `--xor-budget` may lower it. An operation that
would cross the allowance is skipped and the frame is unresolved.
Stored pivot supports are immutable tuples. The reducer does not
allocate a dense face-by-link matrix or any new tables of configurations.

The optional `--wall-seconds 120` stops further sparse work after 120
elapsed seconds in the invocation. The validation of all external
masks and the two exact fast tests still run to completion. Elapsed
time includes setup, reading and validation, so this is an allowance for
sparse work and not a limit on the complete validation time.

## Downstream comparison

Use the separately frozen independent solver for the registered exact
and witness comparisons before interpreting results. The lower
compatible count includes exact `yes` only. The upper count also
includes `unknown`. For each twist class average chain fractions
with equal chain weights, then take the harmonic means of the two
lower endpoints and of the two upper endpoints. If the independently
checked first sixteen G6 frames per chain are insufficient, use only
the registered plane-witness cap for G6. Per-chain summaries are
empirical descriptions of correlated trajectories. The reducer
does not infer confidence intervals, equilibration, or a physical
seed bound.
