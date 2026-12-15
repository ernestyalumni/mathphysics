# R474a direct CUDA marked effects

The producer constructs the ordinary transfer from its electric
boundary lengths and the magnetic bit factors of the registered
open strip. It represents each dyadic coefficient directly in
each prime using the inverse of two. Matrix powers, signed entries
of the complement, and all reductions use integer field arithmetic.

The CUDA batches form $P_i=W^i(I-W)^{n-i}$ directly and then form
$B^{\mathsf T}P_jB$ with the left matrix explicitly transposed.
The trace kernel contracts that result with $P_i$, with exchanged
row and column indices on $P_i$, before applying both binomial
coefficients. The output indices are $i,j$ in that order.
The maximum explicit device allocation is 377,988 bytes. The four
primes are processed sequentially.

For each fixture and prime the producer checks the binomial sum
against the Frobenius norm squared of $B$. The separate scalar
$q=1$ calculation XORs the indexed physical edges of each
selected square to compute the diagonal electric factor. It
then sums the squared amplitudes of the three allowed transitions
from every input mask with the two diagonal effects. Every
$q=1$ residue is checked. Equal heat placements must give symmetric
rows, and any missed asymmetry prediction for unequal heat
placements is reported to stderr.

The canonical stdout stream contains 9,576 rows across 96 fixtures.
The ratio labels are `1`, `1/2`, and `3/4`. The source computes
four congruences for each registered marked weight.

## Build and replay

Build from the frozen worktree. Use a dedicated build directory on
the mounted data drive, and pin each device's binary. The commands
show the `sm_86` architecture for the two registered RTX devices.

```sh
nvcc -std=c++17 -O3 -arch=sm_86 \
    docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R474a/marked_effects.cu \
    -o "$R474_BUILD/r474a-marked-effects"
sha256sum "$R474_BUILD/r474a-marked-effects"
```

Once both reader sources and binary digests are frozen, use the
registered hardware claim and capture one complete packet.

```sh
"$R474_BUILD/r474a-marked-effects" > "$R474_MARK_ROWS" 2> "$R474_MARK_LOG"
```
