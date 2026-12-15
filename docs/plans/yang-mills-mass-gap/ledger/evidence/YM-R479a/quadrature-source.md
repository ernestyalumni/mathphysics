# R479a direct CUDA angular quadrature

The producer generates symmetric Gauss–Legendre rules in long double
and checks that their positive weights sum to two. Orders 96 and 192
apply to all three integration coordinates. The radial and angular
weights include the normalized Haar densities after the sine radial
substitution. Every angular node below the equator is evaluated together
with its reflected node. With projection $u=r\cos s>0$, the positive
first-moment factor is `-expm1(-2*h*u)` and the even-moment factor is
two minus that value. Both multiply the shifted exponential evaluated
at the positive projection.

For the pair integral, the kernel accumulates the mass, axial first
moment, and the two difference-spin covariance numerators and one
transverse sum-spin covariance numerator. It uses the direct angular
factors $(4-r^2)\sin^2s/3$, $(4-r^2)(2+\cos^2s)/9$, and
$r^2\sin^2s/3$ for those covariances. The host divides by the pair
mass and integrates the positive outer moments with the registered
shifted Gaussian radius and pair normalizer. It evaluates the
three stiffness expressions in equation (1) of the R479 note.
Channel C uses the difference of two integrated positive terms.

The maximum explicit CUDA allocation is 17,664 bytes, with 10,240
bytes of shared memory per active block. There is one block per outer
radius and one live order at a time. The canonical stdout stream has
64 `QUAD d beta channel order value` rows in dimension, coupling,
channel, and order sequence. Dimension two emits C. Dimension four
emits A, B, and C. The rows provide the direct floating-point check
against the directed intervals in the registration.

## Build and replay

Build from the frozen worktree into a dedicated directory on the
mounted data drive. The example architecture applies to the two
registered RTX devices.

```sh
nvcc -std=c++17 -O3 -arch=sm_86 --fmad=false \
    docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R479a/center_quadrature.cu \
    -o "$R479_BUILD/r479a-center-quadrature"
sha256sum "$R479_BUILD/r479a-center-quadrature"
```

With the registered source and binary pins and a device claim in
place, capture one replay.

```sh
timeout 300 "$R479_BUILD/r479a-center-quadrature" > "$R479_QUAD_ROWS" 2> "$R479_QUAD_LOG"
```
