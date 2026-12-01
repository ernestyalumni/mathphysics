# exact-transfer

Exact rational computations on small positive transfer chains, for the finite controls of the Yang–Mills program (`docs/plans/yang-mills-mass-gap/`). Everything is a rational number until it is printed; floats appear only in logarithms and square roots of exact quantities.

| Module | Scope |
|---|---|
| `exact` | Rationals, integer matrices on a common denominator, logarithms accurate near one and for very long integers, exact float summation, number formats that match Python's `g` and `e` |
| `ladder` | The staged-seam ladder: stage weights on a common configuration space, enumeration, transfer in time, stage statistics, temporal blocks and their budgets |
| `column` | The same weights contracted along the ring; homogeneous rings of many sites; spatial blocks |

`examples/ym_r66.rs` is the checker of packet YM-R66. From this directory:

    cargo test --release --offline
    cargo run --release --offline --example ym_r66 -- stage1
    cargo run --release --offline --example ym_r66 -- compare FILE_A FILE_B

The stored tables, the design with its registered predictions, and the first implementation in standard-library Python (kept as an independent validator in a second language; its output is byte-identical) are in `docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R66/`.

**Performance note.** The `num` rational type reduces after every operation, and its gcd measured about six times slower than CPython's on integers of 40,000 bits or more. A sum of many fractions with unrelated denominators is therefore never formed term by term here: integers are accumulated on a common denominator and reduced once. With that the checker runs in about 105 s against about 195 s for the Python version.
