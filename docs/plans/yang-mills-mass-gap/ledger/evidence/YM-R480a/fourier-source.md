# R480a direct CUDA parity-star Fourier control

For each signed pair of distinct axes, the producer builds the four
oriented links around the central face, starting at the center.
Each negative step uses the positive link at the preceding base
with reversed sign. The positive-orientation raw faces give the six
terms in the fine curvature norm. Both finite fields use powers of
their registered order-`2N` roots. The conjugate path reverses the
phase exponents and uses the conjugate gradient amplitude.

For each field the host inverts the graph Laplacian after grounding
vertex seven. The GPU applies the grounded solve separately to the
original and conjugate face arrays and subtracts the node gradient.
It checks that the resulting divergences vanish. The four sign
coefficients are obtained by averaging each projected face quartet
against `1`, `sigma`, `-tau`, and `sigma*tau`. The producer checks
that the graph-edge norm is four times the sum of the three
coefficient norms. The reported value is
`(33*total0 + 2*totalA + 3*totalB + 5*totalC)/4` by equation (1) of R480
with the registered arithmetic weights.

The canonical stdout stream has 26,112 `FOURIER` rows in side,
momentum, and amplitude order. Each norm and value contains both
field residues. The producer checks the zero modes, pure gradients,
and the specified A/C control before publishing the complete stream.
Explicit CUDA allocations total about 1.1 MiB for the larger side.

## Build and replay

With the source frozen, build in a dedicated directory on the mounted
data drive. The command shows the `sm_86` architecture for the RTX devices.

```sh
nvcc -std=c++17 -O3 -arch=sm_86 \
    docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R480a/parity_fourier.cu \
    -o "$R480_BUILD/r480a-parity-fourier"
sha256sum "$R480_BUILD/r480a-parity-fourier"
```

With the registered binary pins and hardware claim in place, capture
one complete replay.

```sh
"$R480_BUILD/r480a-parity-fourier" > "$R480_ROWS" 2> "$R480_LOG"
```
