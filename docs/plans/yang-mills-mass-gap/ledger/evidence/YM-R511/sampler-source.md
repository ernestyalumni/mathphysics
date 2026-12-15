# R511 nested sampler and primary receipt reader

The preregistration is `b9331ede`. The sampler has one
unmasked outer handle and a separate masked inner handle.
The inner handle is re-uploaded for each branch and context.
Its update history, sweep counter and random stream reset at
that time. The only outer links copied into either branch
start are the fixed forest edges and prescribed halves.
The native replica selector is always the outer replica
index, with distinct registered inner seeds for the two
branches and for different contexts.

The geometry header uses the native scalar-first plus-Pauli
quaternion product. It compares the rooted prescribed values
with the original straight two-link products before putting
the exact direct products on the fixed halves. It verifies
the forest representation before assigning bitwise identity.
The audit records preserve both original and rooted fields
as well as the copied reference and the independent branch
starts. The reader checks the full audit fields and the
reference plaquettes, including at each periodic seam.

The primary reader emits the following canonical records.
`SNAP` is 0 through 4 for outer, A256, B256, A512, B512.
`PHASE` is 0 for the early pair and 1 for the late pair.

```text
R511ROW CELL REPLICA CONTEXT SNAP M P0 P2
R511PAIR CELL REPLICA CONTEXT PHASE CROSS0 CROSS2 WITHIN0 WITHIN2
R511MARK CELL REPLICA CONTEXT SNAP MARK STORED RECOVERED
R511GEOM CELL REPLICA CONTEXT REL0 REL1 REL2 REL3
```

The moment and pair records appear for every context. Audit
records appear only for contexts 0, 31 and 63. Each chain has
320 frame moment records, 128 pair records, 240 audit mark
records and three relative quaternion records. Treat partially
written output as provisional until exit and counts are checked.

## Build

Set `R511_BUILD` to a dedicated build directory. From the
repository root verify and build the following exact inputs.

```sh
sha256sum -c <<'R511_DIGESTS'
08051dbb0d2b2fb5332aebd2e275748f37da4e0b653ec0a07e8f49aed58f4de0  Rust/lattice-gauge/cuda/su2_update.cu
0e6de2d896ad14b2d5598d73b8a7dd4f25eee23ae186cde591a4bb1b1f3686d5  docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R511/geometry.hpp
d6cffd31aa8e4c3cf047d19f80e3887d2544e6b230a1c68a0228916313dd6a39  docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R511/nested_sampler.cpp
c57306ebbf1463e63efbb911ee7e97c5fa2d790d937384c674d385c7f927803e  docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R511/primary_reader.cpp
R511_DIGESTS
nvcc -std=c++17 -O3 -arch=sm_86 --fmad=false -Xcompiler=-ffp-contract=off \
    docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R511/nested_sampler.cpp \
    Rust/lattice-gauge/cuda/su2_update.cu -o "$R511_BUILD/r511"
c++ -std=c++17 -O3 -Wall -Wextra -Wpedantic -Werror -ffp-contract=off \
    docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R511/primary_reader.cpp \
    -o "$R511_BUILD/r511-reader"
sha256sum "$R511_BUILD/r511" "$R511_BUILD/r511-reader"
```

Both C++ sources passed syntax checks with warnings as errors.
Once the independent source and common seal are complete,
invoke `r511 CELL REPLICA` on the registered device and
`r511-reader RAW` for the primary receipt.
