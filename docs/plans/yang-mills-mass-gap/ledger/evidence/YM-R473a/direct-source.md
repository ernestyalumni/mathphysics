# R473a direct curvature histogram

The CUDA producer indexes every positive-direction link and every
oriented plaquette at its base site. A face row XORs its four boundary
link indices, keeping the two directed links of a side-two period
distinct. Row reduction of the transposed face rows gives the
curvature image basis. The producer checks ranks 22 and 14 and
reduces the all-negative face pattern against those pivots.

For each cube, a mask records the faces on its boundary. A second
mask records double incidences in the stencil. The producer checks
the Bianchi relation on the face rows and verifies even negative
face counts during Gray enumeration. The histogram key has two bits
per cube and stores half that count. Image elements occur once in
this enumeration. On the two shapes, each curvature represents
2^14 and 2^10 link fields, respectively. This factor
cancels in the uniform independent-link Haar mean. The checks include
the image total, the two extreme curvatures and complement reversal.

The larger shape uses four disjoint histogram tiles. The CUDA kernel
repeats the Gray sequence for each tile and counts signatures whose
bins lie in that tile. The smaller shape uses one tile. Peak explicit
device allocation is 16,777,588 bytes, plus the CUDA runtime and context.
The private binary stream begins with `R473A-HIST-1`. Each shape has
an ASCII `HIST nx ny nz rank bins` line, then that many little-endian
32-bit multiplicities. `DONE` marks completion.

The CPU program constructs an exact energy histogram for every
distinct requested allocation and checks reversal of every coefficient.
For $q=p/s$, it uses degree $D=6\sum_c\alpha_c$. The unreduced
numerator sums the occupancy counts times $p^E s^{D-E}$, and the
denominator is $2^{\operatorname{rank}} s^D$. It reduces each
fraction with arbitrary-precision integer arithmetic and performs
the slab and cube inequalities by cross multiplication. The canonical
stream contains 368 `Z` rows, 96 `SLAB` rows and 32 `CUBE` rows.
Equality and inequality gate failures preserve the canonical rows
and return a nonzero status. A missed strict spike prediction appears
in the diagnostics.

## Build and replay

From the frozen worktree, use a dedicated build directory on the mounted
data drive. The CPU reducer requires the Boost Multiprecision headers.
The commands show the `sm_86` architecture for either registered RTX.

```sh
r473_src=docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R473a
nvcc -std=c++17 -O3 -arch=sm_86 "$r473_src/cube_histogram.cu" \
    -o "$R473_BUILD/r473a-cube-histogram"
c++ -std=c++17 -O3 "$r473_src/direct_reduce.cpp" -o "$R473_BUILD/r473a-direct"
sha256sum "$R473_BUILD/r473a-cube-histogram" "$R473_BUILD/r473a-direct"
```

Record the independent source and binary pins before replay. With the
registered device claim, capture the histogram, retain its digest, and
run the exact reducer.

```sh
timeout 120 "$R473_BUILD/r473a-cube-histogram" > "$R473_HIST" 2> "$R473_GPU_LOG"
sha256sum "$R473_HIST"
nice -n 10 "$R473_BUILD/r473a-direct" < "$R473_HIST" \
    > "$R473_ROWS" 2> "$R473_REDUCER_LOG"
```
