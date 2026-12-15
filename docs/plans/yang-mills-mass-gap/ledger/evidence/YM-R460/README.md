# R460 packed primal compatibility reducer

Build with GCC or Clang from the frozen worktree after both reader pins and the
input digests are recorded. Put the binary and output in the designated replay
directory.

```sh
c++ -std=c++17 -O3 -Wall -Wextra -pedantic \
    docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R460/packed_primal.cpp \
    -o "$R460_BUILD/packed-primal"
nice -n 10 "$R460_BUILD/packed-primal" < "$R460_CHAIN" \
    > "$R460_STATUS" 2> "$R460_DIAGNOSTICS"
```

Run once per sealed R453 chain. The reader checks the cell, sector, replica,
seed, shape, frame schedule, mask padding, active count, independently
computed plane witness, and completion marker before any output. Malformed
input exits with a nonzero status. Standard output contains
`frame CELL C R ID WITNESS STATUS`, where `STATUS` is `yes`, `no`, or
`unknown`. Standard error records the classification reason, charged words,
and elapsed classification microseconds per frame.

Each active face contributes its four directed links as columns in
site-major order. The canonical 01 stack contributes the same right-hand
side for both sampling backgrounds. The reducer streams the active rows
through a basis indexed by their highest occupied columns. It stores
each pivot row from its first to its last occupied word and charges that
entire source span before each XOR. An update that would exceed
250 million words returns `unknown`. A reduced equation with zero links
and right-hand side one proves incompatibility. The independent plane check
counts active 01 faces at each pair of transverse coordinates, and a
complete plane proves incompatibility directly.

Cells 0–2 use elimination on every nonwitness frame. Their largest shape
allows at most 1,536 input rows, 1,024 pivot cancellations per row,
and 16 words per cancellation, which fits the frame allowance. Cell 3 uses
elimination on frame IDs 0–15 and the plane test on every frame. A
nonwitness outside the prefix is `unknown` under the default replay. On the
large shape the 41,472 link columns give 648 possible pivot words. The
maximum pivot payload is `64 × (1 + … + 648)` words, about 103 MiB. The
geometry, scratch row, mask buffers, and pivot metadata fit separately
within the registered 300 MiB allowance.
