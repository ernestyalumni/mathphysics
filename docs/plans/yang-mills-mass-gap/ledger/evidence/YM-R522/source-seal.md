# R522 solver and independent complex arithmetic source seal

The design and exact center-flip control are `9ceb67d2` and
`bd4655ca`. The primary C++ program uses native
scalar-first quaternions, cyclic scalar traces for the left
derivative, fixed-length geodesic steps, and recomputed
reference and candidate gradients. It emits the frozen binary
schema and its Wilson energy and displacement reductions.

A local offline Qwen model supplied the complex-matrix
multiplication, adjoint and Pauli exponential step functions.
Its initial energy word omitted the adjoint on the third face
factor. That function was discarded before the source freeze
or any simulation. A narrowed second request specified the
fixed five-step face word and returned the included function.
The two generated code blocks were extracted, the first
energy-word definition and unused `cmath` import were
removed, and the second energy-word definition was inserted.
The model did not see the solver, its values or any raw field.

| Offline receipt | SHA-256 |
| --- | --- |
| First request | `487e216afb30e7a1bef44bccfdb41c72f5788891f60ccf0542a340e011781079` |
| First completion | `1c832deb788f282d369848974dc2e232c31336da71e6f53c4d384159b8e12bc1` |
| Face word request | `9e9cccc9ef821deccb370ecfdb74e039c607ba94d3aa853002f0a815e674edc5` |
| Face word completion | `a66079874e4e70f77044f11ba090ee8749c2b0f5475a230119993321d4695de0` |

The independent wrapper builds its own coordinate and forest
tables, reconstructs the reference and controls using complex
matrices, and compares sampled gradients by Richardson
differences of the incident plaquette energies. Its gauge
transport check covers every candidate field and exported
left gradient. `compare.py` collects the four case receipts
and retains all failed gates.

Check `sources.sha256` from the repository root. Build in a
dedicated directory, with `R522_BUILD` set to that directory.

```sh
c++ -std=c++17 -O3 -Wall -Wextra -Wpedantic -Werror -ffp-contract=off \
    docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R522/saddle_solver.cpp \
    -o "$R522_BUILD/r522"
sha256sum "$R522_BUILD/r522"
```

Once the source and executable checksums are sealed, run
`r522 CASE` for case indices 0 through 3 with raw output
in a private receipt directory. Read each successful case
with `python3 -B independent_reader.py RAW` and name its
receipt `c0.json` through `c3.json`. Aggregate with
`python3 -I -B compare.py CASE_DIRECTORY`. Running neither
source on a data fixture is part of this pre-acquisition
source check.
