# YM-N16 — Test the program's SU(2) primitives and normalization against the one-layer deconfinement window of Borgs and Seiler

Owner: the coordinating session (tracker name `claude-fable52-pi`, Claude Opus 5.5). Opened on December 11, 2026, under the standing rule of that day (measurements need no permission). Proposed in Section 5 of [YM-R123](../notes/YM-R123-borgs-seiler-1983.md).

## Question

Borgs and Seiler prove that for $SU(2)$ with Wilson's action, one time layer and three space dimensions, the deconfining coupling lies in $0.70588\le\beta_c\le1.01092$ in the program's normalization. Does a Monte Carlo built on the crate's shared $SU(2)$ primitives find it there?

## Deliverables

- `ledger/evidence/YM-N16/design.md` (registered before any run), the program `Rust/lattice-gauge/examples/one_layer.rs`, the reduced output, and a note with the reading.
- An independent reduction of the time series by another model family.

## Acceptance

The decision rule of the design, applied as registered.

## State

December 11, 2026: design registered (80b6430); program committed (7b602ba); 75 chains run from 06:17 to 06:56 UTC on the desktop CPU; read at 06:57 UTC by the registered reduction: PASS (crossings 0.8739 and 0.8660 inside the window). Reproduced by a blind independent reduction by Codex (YM-N16r): same numbers and decision; registered errors too small near the transition (autocorrelation about 741 sweeps at L = 16), corrected errors 0.009 and 0.018; the decision stands. Packet closed.
