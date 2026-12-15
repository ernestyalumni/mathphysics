# R485 direct Wilson fiber determinant response

The producer indexes the positive fine links of one parity cell,
marks the rooted forest and the prescribed second halves, and forms
the oriented four-link plaquettes with their coarse-cell offsets.
There are three free link types in dimension two and 45 in dimension
four. The host solves the external harmonic continuation by complex
Cholesky and checks the free curl residual before forming the local
plaquette angles. Each external fine amplitude includes its own
coarse-offset phase before the construction of theta, alpha, and ell.

For each internal batch the CUDA stencil assembles the fine curl
square. The batched lower Cholesky factors check positive definiteness.
Two batched triangular solves give the inverse, and a matrix product
checks the largest entrywise inverse residual. The implementation
processes batches of 128 momenta and uses about 29 MB of explicit
matrix storage at the larger dimension, plus the library workspace
and CUDA context. [NVIDIA cuSOLVER batched Cholesky](https://docs.nvidia.com/cuda/archive/12.6.0/cusolver/index.html#cusolverdn-t-potrfbatched) [NVIDIA cuBLAS batched triangular solve](https://docs.nvidia.com/cuda/archive/12.6.3/cublas/index.html#cublas-t-trsmbatched)

The longitudinal second derivative contributes half its trace.
The transverse quadratic term uses its full trace. For the phase
term, the producer forms the two products `G(p+q) M` and `M G(p)`.
Their Frobenius inner product is the unsigned phase trace. The
reported phase is minus its Brillouin-zone average. All three
pieces share the same internal mesh. The classical field is the
squared harmonic curl norm of the unit complex coarse source.
The `total` field is the sum of the three determinant pieces.

The `SYM d n qid mu classical longitudinal transverse phase total`
rows include the compact set of registered external momenta for one
mesh. For the core meshes the producer checks the exact dimension-two
control and the longitudinal pure-gradient response. The latter
checks the classical and total responses, allowing cancellation
among the reported determinant pieces. Finite zero-momentum values
and every soft-momentum row are emitted as calculated. The mesh
comparator can form the requested finite differences from those rows.

## Build and replay

Build from the frozen worktree into a dedicated directory on the
mounted data drive. The commands use the architecture of the two
registered RTX devices and the toolchain's cuBLAS and cuSOLVER.

```sh
nvcc -std=c++17 -O3 -arch=sm_86 \
    docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R485/wilson_fourier.cu \
    -lcusolver -lcublas -o "$R485_BUILD/r485"
sha256sum "$R485_BUILD/r485"
```

Once the registered source and binary pins are recorded and the
device claim is active, run one requested mesh. The registered
stretch meshes use `stretch` in place of `core`.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$R485_BUILD/r485" D N core \
    > "$R485_ROWS" 2> "$R485_LOG"
```

The CUDA installation's library directory must be visible to the
dynamic loader. The diagnostic stream records the largest inverse
residual and imaginary part of a contracted trace.
