# R496a CUDA Fourier variance reduction

The input manifest is `(L,N) = (2,8), (4,16), (8,32), (16,64), (32,128)`
in that order, with beta equal to one. The optional `--stretch`
selector emits only `(64,256)` and needs the registered
second-family check. The discrete reduction is deterministic.

For a grid index $k$, the Laplacian factor is
$A(k)=4\sin^2(\pi k/N)$. Since $N=4L$, the separation factor
$B(k)=|1-e^{2\pi i Lk/N}|^2$ takes the exact values 0, 2, 4, 2
by the residue of $k$ modulo four. The squared Dirichlet window
$D(k)$ is $B(k)/A(k)$ for positive $k$, and $D(0)=L^2$.
The host checks the folded Parseval identity before upload.

The producer pairs $k$ with $N-k$ in each axis. Zero and Nyquist
indices have multiplicity one. All other folded indices have
multiplicity two. The planar table combines both oriented current
components $D(k_0)B(k_1)+B(k_0)D(k_1)$. The transverse table
carries the extra factor $D(k_2)D(k_3)/L^4$ for path averaging.
Each nonzero mode uses the sum of the four Laplacian factors.
The zero-current control is evaluated on the device.

The CUDA kernel uses compensated FP64 sums within each thread and
a fixed tree reduction within each planar block. The host sums the
block partials in long double and divides by $N^4$. The explicit
CUDA allocation is 236,616 bytes at the largest core length and
931,912 bytes at the optional stretch length. The producer emits
`VAR L N line average` and checks the registered bounds to the
specified absolute tolerance.

## Build and replay

Use a dedicated build directory on the mounted data drive. The
registered RTX devices use the same source and architecture.

```sh
nvcc -std=c++17 -O3 -arch=sm_86 --fmad=false -Xcompiler=-Wall,-Wextra,-Werror \
    docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R496/maxwell_variance.cu \
    -o "$R496_BUILD/r496-maxwell"
sha256sum "$R496_BUILD/r496-maxwell"
```

With the independent reader and deployed binaries frozen and a
device claim in place, capture the five-row core stream.

```sh
"$R496_BUILD/r496-maxwell" > "$R496_ROWS" 2> "$R496_LOG"
```

## Compile-only verification

Both builds used the source digest
`c06712cb63f10194f2bcdb1aa2d98e79913822d63429356c9709ad2f4b21c29f`.

| Host role | CUDA toolkit | Binary SHA-256 |
|---|---|---|
| Desktop | 13.0 | `871cb44becf555d5f1a69ccb91ef1e4f71ebe93b8eaf372abe3f5d82ce564a27` |
| Laptop | 12.6 | `5a4032f32d21cf69ac288a0f51045ff9b33591a35391b72f851e139c8875bd86` |
