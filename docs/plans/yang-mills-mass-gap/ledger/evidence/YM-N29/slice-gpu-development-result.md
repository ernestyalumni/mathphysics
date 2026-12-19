# YM-N29A GPU slice development calibration

## Status

The registered synthetic controls and parent-generated J0/J1
physical pilot inputs all completed on the desktop RTX3060,
with the frozen CPU direct and CUDA split contractions agreeing.
The local degree-four intertwiner tables were not produced
by this runner. The physical execution is explicitly a development
comparison, SAME_FAMILY_CPU_GPU, with no other-family reader
yet frozen. Independent-family review and local recoupling
verification are required before program reliance.
No higher electric label cap was evaluated.

## Build, run order and receipts

Producer frozen at efe3f541d, indexed runner at 926b55312 and
its registered synthetic parser checks passed at 182279247.
Build with NVCC 13.0 sm_86 completed in 5.12 s, max RSS
358784 KiB, zero compiler stderr.
CUDA binary SHA-256
e7c2be15c86331278fedf9fc955969c4b32e6523d3b137c67a1b09839639ef93.
The actual device was selected by GPU UUID to avoid
ambiguous CUDA integer-order selection.

The CPU/GPU synthetic run passed all 12 valid case-mode checks.
The two readers rejected all 14 malformed input combinations.
The synthetic run took 3.09 s, peak RSS 99484 KiB.
Its private receipt SHA-256:
a3a6af5ca2c155bc2f884935f3d01a42ad79a7b629229ae7e8b76ca950d302ec.

The first physical command passed the pilot-input directory
to the frozen runner instead of its index file and stopped
before reading or executing any input cases. Retained as a
private preflight failure. The corrected command used the
actual index.json; no source, input or gate changed.
The parent-approved development pilot then completed all 297
registered cases, including 9 structural zeros and 288 pairs
of executed CPU/GPU contractions. Index-file SHA-256:
c73fc83405c90fd5b2520543f1995e7c8003cdd51de7638796cf3b22c652fc47.
The physical receipt SHA-256:
3f7389196d6be36162c253749596a2bdbd0c9e8d60715be157d001b437c8c9ea.
The complete physical run took 76.43 s, peak recorded RSS
99624 KiB. The maximum reported array plan was 7112 bytes;
all cases met the registered limits. GPU resources were
released for the next independent tensor controls upon completion.

## Comparison results

All modular case pairs agree exactly at both registered primes.
All FP64 case pairs meet the individual contraction gates.
Maximum absolute difference \(2.843\times10^{-14}\), maximum
relative difference \(8.473\times10^{-16}\) over nonzero real
contractions. There are 33 completed marked response groups,
216 symmetry records including 84 full-orbit records, and
21 derived purity-cost response records. No partial or incomplete
combined response groups remain in this development pilot.

The rank controls recover the full J1 physical two-cube
electric dimension 868 in unit weight. At J0, the unperturbed
trace is exactly 1, the first marked response \(R_p=11p/4\),
and the reconstructed quadratic purity-cost response is zero
as predicted. This distinguishes the exact spatial exponential
projected onto the electric subspace from the exponential of
the compressed magnetic operator even at J0.

Selected same-family floating-point values for the two-cube
J1 electric projection at temporal parameter 2.3898:

| p | Z_p | R_p |
|---:|---:|---:|
| 1 | 2.797365585410660 | 7.918999051457668 |
| 2 | 1.046525333708929 | 6.448967008182561 |
| 4 | 1.000131511770065 | 12.371836457686486 |

The corresponding quadratic derivatives of
\(\kappa_p(s)=2\log Z_p(s)-\log Z_{2p}(s)\) at \(s=0\)
are approximately -0.5005107213284106 at p=1 and
-0.04567853512959097 at p=2. These are development
results in the exact-spatial-exponential electric compression,
rather than a new theorem about the untruncated interacting
spectrum. They have no directed full-spin error bound from
this runner. No prediction of the sign in J1 was registered.
The local tables and combined response require an independent
model-family reader before use in the program.

## Remaining work

The registered J2/J3 cases and full finite nonzero spatial
magnetic contraction were not attempted here. The present
contractions include the actual noncollapsed two-cube
degree-four intertwiners and individual marked lags, but are
bounded finite electric-projection controls. There is no
physical seed exclusion, continuum limit, or gap conclusion.
