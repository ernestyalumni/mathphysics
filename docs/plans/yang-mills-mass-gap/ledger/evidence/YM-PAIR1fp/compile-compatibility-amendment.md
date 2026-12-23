# PAIR1fp pre-data CUDA header compatibility amendment

Primary 9134e1de6 and independent a7b487c6c were frozen
before CPU-only controls and compilation. The primary
exact mathematical control reader passed at exit zero,
0.05 seconds wall and 17,084 KiB maximum RSS. Its JSON
sealed at

    24d6016ee1faf82288984765a7255251f06b9c3353f2a07d109194352ef070cc

The first CPU compile stopped with exit 2, 1.03 seconds
wall and 299,648 KiB maximum RSS. CUDA 13 reported that
CUDART_INF was undefined in the two interval failure
sentinels. No binary or geometry export was produced.
The original compile logs, failure status, resource
receipt and frozen source are retained. All claims were
released, and no GPU or sampler data were involved.

The installation's CUDA 13 math_constants.h declares
CUDART_INF. Add that standard header to the interval
helper. This is the only source change; all interval
formulas, physical kernels, rejection rules, schemas,
seeds, controls and staged decisions remain as registered.
The primary reducer is unchanged. Prospective one
header-only compatibility retry under the same CPU-only
compile/geometry limits, with fresh ym-mon claim
and release, requires coordinator dispatch. No physical
or synthetic sampler output before the independent gates.
