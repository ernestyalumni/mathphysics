# YM-R491 masked CUDA sampler

The sampler uses the native CUDA C ABI with a list containing
only the free links of the hard-flat factor-two fiber.
In the site index, direction zero varies fastest. Within a
site the link direction varies fastest. The forest removes
the first nonzero parity coordinate. The prescribed second
halves are fixed at the identity along with the forest.
The update class is twice the direction plus the sum of the
transverse coordinates modulo two. Empty classes are removed.
The driver verifies the fixed mask, every active class, and
every pair of links sharing a plaquette before initializing
the device.

Each composite update consists of a heat bath and two
overrelaxation sweeps. A fresh chain starts at native sweep
zero, and every native sweep increments that counter.
The first saved frame follows burn-in and one full stride.
For an even replica, a separate MT19937-64 stream with seed
equal to the registered chain seed XOR `0xa83cf6d1d03576e9`
provides the four Gaussian components of each Haar draw.
Only free links are randomized at hot start. Odd replicas
start with all links at the identity.

The stock `Rust/lattice-gauge/cuda/su2_update.cu` at
`b10ed651` has SHA-256
`08051dbb0d2b2fb5332aebd2e275748f37da4e0b653ec0a07e8f49aed58f4de0`.
Verify that digest on each build host before compiling.
The registered devices use the following build invocation
from a checkout of the pinned sources.

```sh
nvcc -std=c++17 -O3 -arch=sm_86 --fmad=false -Xcompiler=-ffp-contract=off \
    docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R491/masked_sampler.cpp \
    Rust/lattice-gauge/cuda/su2_update.cu -o "$R491_BUILD/r491"
```

Record the deployed binary SHA-256 before acquisition.
After the common seal, invoke `r491 CELL REPLICA`.
Standard output is one registered ASCII header with a final
newline followed by exactly 1024 binary frames. Each has
4^d d quaternions in the registered order, written as
explicit little-endian IEEE 754 doubles in the native
scalar-first, plus-Pauli convention. The driver checks every
frame's finite squared norms within 1e-10 of one and
checks fixed links for bitwise identity. The payload has
1,048,576 bytes for dimension two and 33,554,432 bytes for
dimension four. Diagnostics go to standard error. The
acquisition should preserve the stream privately and accept
it only after the child exits successfully and the registered
readers verify its header and complete size.
