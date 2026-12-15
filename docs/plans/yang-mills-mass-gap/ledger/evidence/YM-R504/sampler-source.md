# R504 sampler and primary reader

The design is `f5d39f32`. The sampler adapts the hard-flat R491
wrapper, retaining its hot initialization, class masking, exact
fixed-link check and native CUDA update sequence. The native
source is unchanged. The new sampler checks mutual inverses
of forward and backward neighbors, the free-link count, class
separation on every plaquette, and that all 32 marked links
are free and distinct.

The geometry uses radices \(1,8,32,128\) for time and the three
spatial coordinates. There are 512 sites, 2048 links, 1440
unfixed links and 608 fixed links. The sampler emits the
registered mark vectors plus full fields in the eight audit
frames after checking all links in all downloaded fields.

The primary reader does not call the sampler. It interprets the
binary64 words explicitly, independently reconstructs the mask
and marked link addresses, and accumulates frame products in
`long double`. Its canonical records are

```text
R504ROW CELL REPLICA FRAME M P0 P1 P2 P3
R504AUDIT CELL REPLICA FRAME MARK STREAM RECONSTRUCTED
```

All floating values print in scientific notation with 17 digits
after the decimal point. Audit rows follow the corresponding
frame row. Treat a reader's output as provisional until it
has exited successfully and its full record count is verified.

## Builds and source checks

With `R504_BUILD` naming a dedicated build directory, run from
the repository root on each build host. The following digest
checks ensure that the wrapper and both paths linked into the
staged programs match their frozen sources.

```sh
sha256sum -c <<'R504_DIGESTS'
08051dbb0d2b2fb5332aebd2e275748f37da4e0b653ec0a07e8f49aed58f4de0  Rust/lattice-gauge/cuda/su2_update.cu
60f6835f65682101a7db3c23f3ba5974bdae27a95dad14f28b5fbec6c107d485  docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R504/masked_rectangular_sampler.cpp
0053a1228f8e9944a8fbfd89e5f75f49e9777ae3b0d96452990cd463f780edd8  docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R504/primary_reader.cpp
R504_DIGESTS
nvcc -std=c++17 -O3 -arch=sm_86 --fmad=false -Xcompiler=-ffp-contract=off \
    docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R504/masked_rectangular_sampler.cpp \
    Rust/lattice-gauge/cuda/su2_update.cu -o "$R504_BUILD/r504"
c++ -std=c++17 -O3 -Wall -Wextra -Wpedantic -Werror -ffp-contract=off \
    docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R504/primary_reader.cpp \
    -o "$R504_BUILD/r504-reader"
sha256sum "$R504_BUILD/r504" "$R504_BUILD/r504-reader"
```

Both C++ sources passed syntax checks with warnings as errors.
The commands only prepare executables. Acquire on the registered
devices after the common source, binary and comparison seal
with `r504 CELL REPLICA`. Decode the private stream with
`r504-reader RAW`, preserving paired output by cell and replica.
