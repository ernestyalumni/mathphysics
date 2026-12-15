# R477a direct CUDA shell and pair counts

The shell kernel visits each ordered nonnegative coordinate triple
through squared radius 262,144. For each positive coordinate it
counts both signs. It checks the first eight shell counts before
using the histogram for pair counts.

The pair kernel computes the strict cumulative for each integer
threshold from 32 through 512. For a first shell index $0<n<T^2$,
the second index must satisfy $m<(T-\sqrt{n})^2$. Its largest
allowed integer is $T^2+n-\lfloor\sqrt{4T^2n}\rfloor-1$.
A double-precision square root seeds each integer root, and 64-bit
integer comparisons correct the seed to the exact floor. The
positive-shell prefix excludes the zero photon mode. Multiplicities
are multiplied for ordered pairs. Differences of the strict
cumulatives at $k$ and $k+1$ include their lower endpoint.

The producer checks monotonicity of all the strict cumulatives.
The canonical stdout stream contains 262,145 `SHELL` rows in ascending
shell order, then 480 `PAIR` rows in the registered radius and bin order.
The shell buffer, prefix buffer, and pair partial sums allocate
2,220,296 explicit device bytes. The CUDA context is additional.

## Build and replay

Build from the frozen worktree into a dedicated directory on the
mounted data drive. The example architecture covers both registered
RTX devices.

```sh
nvcc -std=c++17 -O3 -arch=sm_86 \
    docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R477a/maxwell_counts.cu \
    -o "$R477_BUILD/r477a-maxwell-counts"
sha256sum "$R477_BUILD/r477a-maxwell-counts"
```

Record the independent source and both deployed binary digests before
acquisition. Under the registered GPU claim, capture one complete stream.

```sh
timeout 120 "$R477_BUILD/r477a-maxwell-counts" > "$R477_ROWS" 2> "$R477_LOG"
```
